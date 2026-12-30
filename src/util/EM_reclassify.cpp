#include "Parameters.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "Matcher.h"
#include "FastSort.h"
#include "FileUtil.h"
#include "Timer.h"
#include "EMTargetGroups.h"
#include "EMUnits.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef OPENMP
#include <omp.h>
#endif

namespace {

using EMUnits::UnitInterval;
using EMUnits::Units;

const double LOG_COMPATIBILITY_MIN = -60.0;
const double LOG_FRAGMENT_MIN = -120.0;
const double STEP_LENGTH_MIN = 1.0;
const double STEP_LENGTH_CAP = 1.0e4;
const double STEP_LENGTH_GROWTH = 4.0;
const int MIN_ITERATIONS = 6;
const unsigned int NONE = EMTargetGroups::NONE;

int usableThreads(int threads) {
#ifdef OPENMP
    return std::max(1, threads);
#else
    (void)threads;
    return 1;
#endif
}

size_t countRecords(const char *data) {
    size_t records = 0;
    char *cursor = const_cast<char *>(data);
    while (*cursor != '\0') {
        ++records;
        cursor = Util::skipLine(cursor);
    }
    return records;
}

// read name -> fragment name: the mate suffix /1 or /2 is removed, so 'x/1' and 'x/2' (and two reads both named
// 'x', as createdb names Illumina 1.8+ mates) form one fragment
std::string fragmentOfReadName(const std::string &name) {
    const size_t n = name.size();
    if (n > 2 && name[n - 2] == '/' && (name[n - 1] == '1' || name[n - 1] == '2')) {
        return name.substr(0, n - 2);
    }
    return name;
}

struct Model {
    // reads (DB entries with hits) and their hits
    std::vector<unsigned int> queryKey;
    std::vector<size_t> queryOffset;
    std::vector<int> hitScore;
    std::vector<unsigned int> hitGroup;
    std::vector<double> hitPhi;              // phi_qp
    std::vector<double> hitPhiQG;            // sum of phi over the read's hits in the same group
    std::vector<Matcher::result_t> hitResult;
    bool hasBacktrace = false;
    bool hasOrfPosition = false;

    // fragments: queries of a fragment, CSR
    std::vector<size_t> unitOffset;
    std::vector<unsigned int> unitQuery;
    std::vector<unsigned int> unitOfQuery;
    // fragment x group compatibilities, CSR over fragments
    std::vector<size_t> ugOffset;
    std::vector<unsigned int> ugGroup;
    std::vector<double> ugPhi;

    std::vector<double> groupLength;

    size_t units() const { return unitOffset.size() - 1; }
    size_t groupCount() const { return groupLength.size(); }
};

// ------------------------------------------------------------------------------------------- loading
// The DB is read in blocks of about LOAD_BLOCK_BYTES (in file order, LINEAR_ACCCESS): a block's records are counted and
// then parsed while its pages are still in the page cache, so the DB is read from disk once even when it is larger
// than the free memory (counting the whole DB first and parsing it afterwards read it twice).
const size_t LOAD_BLOCK_BYTES = static_cast<size_t>(1) << 30;

void loadHits(DBReader<unsigned int> &reader, Model &m, int threads) {
    const int nThreads = usableThreads(threads);
    std::vector<size_t> entryIds;
    size_t totalBytes = 0;
    for (size_t i = 0; i < reader.getSize(); ++i) {
        if (reader.getEntryLen(i) > 1) {
            entryIds.push_back(i);
            totalBytes += reader.getEntryLen(i);
        }
    }
    const size_t E = entryIds.size();
    m.queryKey.resize(E);
    m.queryOffset.assign(E + 1, 0);
    for (size_t q = 0; q < E; ++q) {
        m.queryKey[q] = reader.getDbKey(entryIds[q]);
    }
    std::vector<char> sawBt(nThreads, 0), sawOrf(nThreads, 0);
    size_t doneBytes = 0;
    for (size_t b = 0; b < E;) {
        size_t e = b, blockBytes = 0;
        while (e < E && (e == b || blockBytes < LOAD_BLOCK_BYTES)) {
            blockBytes += reader.getEntryLen(entryIds[e]);
            ++e;
        }
#pragma omp parallel for schedule(dynamic, 64) num_threads(nThreads)
        for (size_t q = b; q < e; ++q) {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
            m.queryOffset[q + 1] = countRecords(reader.getData(entryIds[q], thread_idx));
        }
        for (size_t q = b; q < e; ++q) {
            m.queryOffset[q + 1] += m.queryOffset[q];
        }
        const size_t hits = m.queryOffset[e];
        doneBytes += blockBytes;
        if (hits > m.hitResult.capacity()) {    // extrapolate the hit count from the bytes read (+10%), so that the
            const double perByte = static_cast<double>(hits) / static_cast<double>(std::max<size_t>(1, doneBytes));
            const size_t want = std::max(hits, static_cast<size_t>(1.1 * perByte * static_cast<double>(totalBytes)));
            m.hitResult.reserve(want);          // arrays are rarely reallocated (a reallocation briefly needs twice
            m.hitScore.reserve(want);           // their memory)
        }
        m.hitResult.resize(hits);
        m.hitScore.resize(hits);
#pragma omp parallel num_threads(nThreads)
        {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
            const char *entry[255];
#pragma omp for schedule(dynamic, 64)
            for (size_t q = b; q < e; ++q) {
                char *data = reader.getData(entryIds[q], thread_idx);
                size_t h = m.queryOffset[q];
                while (*data != '\0') {
                    const size_t columns = Util::getWordsOfLine(data, entry, 255);
                    if (columns < Matcher::ALN_RES_WITHOUT_BT_COL_CNT) {
                        Debug(Debug::ERROR) << "Invalid alignment result record in query " << m.queryKey[q] << ".\n";
                        EXIT(EXIT_FAILURE);
                    }
                    if (columns == Matcher::ALN_RES_WITH_BT_COL_CNT || columns == Matcher::ALN_RES_WITH_ORF_AND_BT_COL_CNT) {
                        sawBt[thread_idx] = 1;
                    }
                    if (columns == Matcher::ALN_RES_WITH_ORF_POS_WITHOUT_BT_COL_CNT || columns == Matcher::ALN_RES_WITH_ORF_AND_BT_COL_CNT) {
                        sawOrf[thread_idx] = 1;
                    }
                    Matcher::result_t r = Matcher::parseAlignmentRecord(data, true);
                    m.hitScore[h] = r.score;
                    m.hitResult[h] = std::move(r);
                    ++h;
                    data = Util::skipLine(data);
                }
            }
        }
        b = e;
    }
    const size_t hitCount = m.queryOffset.back();
    m.hitGroup.resize(hitCount);
    m.hitPhi.resize(hitCount);
    m.hitPhiQG.resize(hitCount);
    for (int t = 0; t < nThreads; ++t) {
        m.hasBacktrace = m.hasBacktrace || sawBt[t];
        m.hasOrfPosition = m.hasOrfPosition || sawOrf[t];
    }
}

// hit -> group.  Genomes (genomeOfKey, --target-groups) come first with their summed length over the whole target DB;
// every other hit target is a group of its own, numbered after them, with its own length.  Targets without a hit
// get no group, so a large target DB costs nothing without --target-groups.
void assignGroups(Model &m, const std::vector<unsigned int> &genomeOfKey, const std::vector<double> &genomeLength,
                  int threads) {
    const size_t H = m.hitResult.size();
    unsigned int maxKey = 0;
#pragma omp parallel for schedule(static) reduction(max:maxKey) num_threads(usableThreads(threads))
    for (size_t h = 0; h < H; ++h) {
        maxKey = std::max(maxKey, m.hitResult[h].dbKey);
    }
    m.groupLength = genomeLength;
    std::vector<unsigned int> ownGroup(H > 0 ? static_cast<size_t>(maxKey) + 1 : 0, NONE);
    for (size_t h = 0; h < H; ++h) {
        const unsigned int key = m.hitResult[h].dbKey;
        if (key < genomeOfKey.size() && genomeOfKey[key] != NONE) {
            m.hitGroup[h] = genomeOfKey[key];
            continue;
        }
        if (ownGroup[key] == NONE) {
            ownGroup[key] = static_cast<unsigned int>(m.groupLength.size());
            m.groupLength.push_back(static_cast<double>(std::max(1u, m.hitResult[h].dbLen)));
        }
        m.hitGroup[h] = ownGroup[key];
    }
}

// fragments: every read alone, or (--mate-pair 1) the reads whose .lookup names agree up to a trailing /1 or /2
void buildFragments(Model &m, const std::string &queryDb, bool matePair) {
    const size_t Q = m.queryKey.size();
    m.unitOfQuery.resize(Q);
    for (size_t q = 0; q < Q; ++q) {
        m.unitOfQuery[q] = static_cast<unsigned int>(q);
    }
    size_t U = Q;
    if (matePair) {
        std::unordered_map<unsigned int, unsigned int> qOfKey;
        qOfKey.reserve(Q);
        for (size_t q = 0; q < Q; ++q) {
            qOfKey[m.queryKey[q]] = static_cast<unsigned int>(q);
        }
        std::unordered_map<std::string, unsigned int> fragOfName;
        fragOfName.reserve(Q);
        std::vector<char> named(Q, 0);
        U = 0;
        const bool hasLookup = EMTargetGroups::forEachLookup(queryDb, [&](unsigned int key, const std::string &name, unsigned int) {
            std::unordered_map<unsigned int, unsigned int>::const_iterator q = qOfKey.find(key);
            if (q == qOfKey.end()) {
                return;
            }
            std::pair<std::unordered_map<std::string, unsigned int>::iterator, bool> it =
                    fragOfName.emplace(fragmentOfReadName(name), static_cast<unsigned int>(U));
            U += it.second ? 1 : 0;
            m.unitOfQuery[q->second] = it.first->second;
            named[q->second] = 1;
        });
        if (!hasLookup) {
            Debug(Debug::ERROR) << queryDb << ".lookup is missing: --mate-pair 1 needs the read names.\n";
            EXIT(EXIT_FAILURE);
        }
        for (size_t q = 0; q < Q; ++q) {
            if (!named[q]) {
                m.unitOfQuery[q] = static_cast<unsigned int>(U++);     // not in the .lookup: a fragment of its own
            }
        }
    }
    m.unitOffset.assign(U + 1, 0);
    for (size_t q = 0; q < Q; ++q) {
        m.unitOffset[m.unitOfQuery[q] + 1]++;
    }
    for (size_t u = 0; u < U; ++u) {
        m.unitOffset[u + 1] += m.unitOffset[u];
    }
    m.unitQuery.resize(Q);
    std::vector<size_t> fill(m.unitOffset.begin(), m.unitOffset.end() - 1);
    for (size_t q = 0; q < Q; ++q) {
        m.unitQuery[fill[m.unitOfQuery[q]]++] = static_cast<unsigned int>(q);
    }
}

// phi_qp, phi_qg and the fragment x group compatibilities
struct ReadGroup {
    unsigned int group;
    double logPhi;
    bool operator<(const ReadGroup &o) const { return group < o.group; }
};
struct UnitGroup {
    unsigned int group;
    double phi;
};

void buildCompatibilities(Model &m, double lambda, int threads) {
    const size_t Q = m.queryKey.size();
#pragma omp parallel for schedule(dynamic, 256) num_threads(usableThreads(threads))
    for (size_t q = 0; q < Q; ++q) {
        const size_t b = m.queryOffset[q], e = m.queryOffset[q + 1];
        int smax = std::numeric_limits<int>::min();
        for (size_t h = b; h < e; ++h) {
            smax = std::max(smax, m.hitScore[h]);
        }
        for (size_t h = b; h < e; ++h) {
            m.hitPhi[h] = std::exp(std::max(LOG_COMPATIBILITY_MIN, -lambda * static_cast<double>(smax - m.hitScore[h])));
        }
        // phi_qg: hits of one read are few, a quadratic pass is cheaper than a map
        for (size_t h = b; h < e; ++h) {
            double s = 0.0;
            for (size_t k = b; k < e; ++k) {
                if (m.hitGroup[k] == m.hitGroup[h]) {
                    s += m.hitPhi[k];
                }
            }
            m.hitPhiQG[h] = s;
        }
    }

    const size_t U = m.units();
    std::vector<std::vector<UnitGroup> > perUnit(U);
    size_t keptLenient = 0, withCommon = 0;
#pragma omp parallel num_threads(usableThreads(threads))
    {
        std::vector<ReadGroup> logPhi;     // (group, log phi_qg) over the unit's reads
        struct Merged { unsigned int group; double logPhi; unsigned int mates; };
        std::vector<Merged> merged;
#pragma omp for schedule(dynamic, 256) reduction(+:keptLenient, withCommon)
        for (size_t u = 0; u < U; ++u) {
            logPhi.clear();
            unsigned int matesHit = 0;
            for (size_t j = m.unitOffset[u]; j < m.unitOffset[u + 1]; ++j) {
                const unsigned int q = m.unitQuery[j];
                const size_t b = m.queryOffset[q], e = m.queryOffset[q + 1];
                if (b == e) {
                    continue;
                }
                ++matesHit;
                for (size_t h = b; h < e; ++h) {
                    bool first = true;
                    for (size_t k = b; k < h; ++k) {
                        if (m.hitGroup[k] == m.hitGroup[h]) {
                            first = false;
                            break;
                        }
                    }
                    if (first) {
                        ReadGroup rg = { m.hitGroup[h], std::log(m.hitPhiQG[h]) };
                        logPhi.push_back(rg);
                    }
                }
            }
            std::stable_sort(logPhi.begin(), logPhi.end());
            merged.clear();
            for (size_t i = 0; i < logPhi.size(); ++i) {
                if (!merged.empty() && merged.back().group == logPhi[i].group) {
                    merged.back().logPhi += logPhi[i].logPhi;
                    merged.back().mates += 1;
                } else {
                    Merged mg = { logPhi[i].group, logPhi[i].logPhi, 1u };
                    merged.push_back(mg);
                }
            }
            bool anyFull = false;
            for (size_t i = 0; i < merged.size(); ++i) {
                anyFull = anyFull || merged[i].mates == matesHit;
            }
            if (anyFull && matesHit > 1) {
                ++withCommon;
            } else if (matesHit > 1) {
                ++keptLenient;
            }
            double mx = -std::numeric_limits<double>::infinity();
            for (size_t i = 0; i < merged.size(); ++i) {
                if (!anyFull || merged[i].mates == matesHit) {
                    mx = std::max(mx, merged[i].logPhi);
                }
            }
            std::vector<UnitGroup> &out = perUnit[u];
            for (size_t i = 0; i < merged.size(); ++i) {
                if (anyFull && merged[i].mates != matesHit) {
                    continue;
                }
                UnitGroup ug = { merged[i].group, std::exp(std::max(LOG_FRAGMENT_MIN, merged[i].logPhi - mx)) };
                out.push_back(ug);
            }
        }
    }
    m.ugOffset.assign(U + 1, 0);
    for (size_t u = 0; u < U; ++u) {
        m.ugOffset[u + 1] = m.ugOffset[u] + perUnit[u].size();
    }
    m.ugGroup.resize(m.ugOffset.back());
    m.ugPhi.resize(m.ugOffset.back());
    for (size_t u = 0; u < U; ++u) {
        for (size_t i = 0; i < perUnit[u].size(); ++i) {
            m.ugGroup[m.ugOffset[u] + i] = perUnit[u][i].group;
            m.ugPhi[m.ugOffset[u] + i] = perUnit[u][i].phi;
        }
        std::vector<UnitGroup>().swap(perUnit[u]);
    }
    Debug(Debug::INFO) << U << " fragments, " << m.ugOffset.back() << " fragment x group candidates";
    if (withCommon + keptLenient > 0) {
        Debug(Debug::INFO) << "; " << withCommon << " mate pairs with a group common to both mates, "
                           << keptLenient << " without (their mates' candidates are kept)";
    }
    Debug(Debug::INFO) << ".\n";
}

// ------------------------------------------------------------------------------------------- EM
struct EmState {
    std::vector<double> theta;
    std::vector<double> gamma;        // per fragment x group candidate
    std::vector<char> active;         // per group: has a candidate
    std::vector<char> dropped;        // per fragment: left unassigned by the group filter; empty: none
    bool isDropped(size_t u) const { return !dropped.empty() && dropped[u]; }
};

// one EM map x -> M(x); also fills gamma
std::vector<double> emMap(const Model &m, EmState &s, const std::vector<double> &x, const std::vector<double> &invLen,
                          double priorTerm, int threads) {
    const size_t U = m.units(), G = m.groupCount();
    std::vector<double> dens(G);
    for (size_t g = 0; g < G; ++g) {
        dens[g] = s.active[g] ? x[g] * invLen[g] : 0.0;
    }
    const int nThreads = usableThreads(threads);
    std::vector<std::vector<double> > partial(nThreads, std::vector<double>(G, 0.0));
#pragma omp parallel num_threads(nThreads)
    {
        int t = 0;
#ifdef OPENMP
        t = omp_get_thread_num();
#endif
        std::vector<double> &acc = partial[t];
#pragma omp for schedule(static)
        for (size_t u = 0; u < U; ++u) {
            if (s.isDropped(u)) {
                std::fill(s.gamma.begin() + m.ugOffset[u], s.gamma.begin() + m.ugOffset[u + 1], 0.0);
                continue;
            }
            double den = 0.0;
            for (size_t i = m.ugOffset[u]; i < m.ugOffset[u + 1]; ++i) {
                const double w = m.ugPhi[i] * dens[m.ugGroup[i]];
                s.gamma[i] = w;
                den += w;
            }
            for (size_t i = m.ugOffset[u]; i < m.ugOffset[u + 1]; ++i) {
                s.gamma[i] = den > 0.0 ? s.gamma[i] / den : 0.0;
                acc[m.ugGroup[i]] += s.gamma[i];
            }
        }
    }
    std::vector<double> next(G, 0.0);
    double sum = 0.0;
    for (size_t g = 0; g < G; ++g) {
        if (!s.active[g]) {
            continue;
        }
        double r = priorTerm;
        for (int t = 0; t < nThreads; ++t) {
            r += partial[t][g];
        }
        next[g] = r;
        sum += r;
    }
    if (sum > 0.0) {
        for (size_t g = 0; g < G; ++g) {
            next[g] /= sum;
        }
    }
    return next;
}

double logLikelihood(const Model &m, const EmState &s, const std::vector<double> &x, const std::vector<double> &invLen,
                     int threads) {
    const size_t U = m.units();
    const int nThreads = usableThreads(threads);
    std::vector<double> partial(nThreads, 0.0);        // per-thread sums over static chunks: the same on every run
    std::vector<size_t> count(nThreads, 0);
#pragma omp parallel num_threads(nThreads)
    {
        int t = 0;
#ifdef OPENMP
        t = omp_get_thread_num();
#endif
#pragma omp for schedule(static)
        for (size_t u = 0; u < U; ++u) {
            if (s.isDropped(u)) {
                continue;
            }
            double mix = 0.0;
            for (size_t i = m.ugOffset[u]; i < m.ugOffset[u + 1]; ++i) {
                const unsigned int g = m.ugGroup[i];
                if (s.active[g]) {
                    mix += m.ugPhi[i] * x[g] * invLen[g];
                }
            }
            if (mix > 0.0) {
                partial[t] += std::log(mix);
                ++count[t];
            }
        }
    }
    double ll = 0.0;
    size_t n = 0;
    for (int t = 0; t < nThreads; ++t) {
        ll += partial[t];
        n += count[t];
    }
    return n > 0 ? ll / static_cast<double>(n) : 0.0;
}

void projectSimplex(std::vector<double> &x, const std::vector<char> &active) {
    double sum = 0.0;
    for (size_t g = 0; g < x.size(); ++g) {
        if (!active[g] || x[g] < 0.0) {
            x[g] = 0.0;
        }
        sum += x[g];
    }
    if (sum > 0.0) {
        for (size_t g = 0; g < x.size(); ++g) {
            x[g] /= sum;
        }
    }
}

// start: theta of the previous fit (refit after the group filter) when given, else every fragment split over its
// candidates in proportion to phi
void runEm(const Model &m, EmState &s, const std::vector<double> &invLen, double priorMass, int maxIter, double tol,
           int threads, const std::vector<double> *start = NULL) {
    const size_t U = m.units(), G = m.groupCount();
    size_t activeGroups = 0;
    for (size_t g = 0; g < G; ++g) {
        activeGroups += s.active[g] ? 1 : 0;
    }
    size_t kept = U;
    for (size_t u = 0; u < s.dropped.size(); ++u) {
        kept -= s.dropped[u] ? 1 : 0;
    }
    const double priorTerm = activeGroups > 0 ? std::max(0.0, priorMass) * static_cast<double>(kept) / static_cast<double>(activeGroups) : 0.0;

    std::vector<double> x0(G, 0.0);
    double startSum = 0.0;
    if (start != NULL) {
        for (size_t g = 0; g < G; ++g) {
            x0[g] = s.active[g] ? (*start)[g] : 0.0;
            startSum += x0[g];
        }
    }
    for (size_t u = 0; startSum <= 0.0 && u < U; ++u) {
        if (s.isDropped(u)) {
            continue;
        }
        double den = 0.0;
        for (size_t i = m.ugOffset[u]; i < m.ugOffset[u + 1]; ++i) {
            den += s.active[m.ugGroup[i]] ? m.ugPhi[i] : 0.0;
        }
        for (size_t i = m.ugOffset[u]; den > 0.0 && i < m.ugOffset[u + 1]; ++i) {
            if (s.active[m.ugGroup[i]]) {
                x0[m.ugGroup[i]] += m.ugPhi[i] / den;
            }
        }
    }
    projectSimplex(x0, s.active);

    double stepMax = STEP_LENGTH_MIN;
    int iter = 0;
    bool converged = false;
    for (; iter < maxIter; ++iter) {
        const std::vector<double> x1 = emMap(m, s, x0, invLen, priorTerm, threads);
        const std::vector<double> x2 = emMap(m, s, x1, invLen, priorTerm, threads);
        double nr = 0.0, nv = 0.0;
        for (size_t g = 0; g < G; ++g) {
            const double r = x1[g] - x0[g];
            const double v = x2[g] - 2.0 * x1[g] + x0[g];
            nr += r * r;
            nv += v * v;
        }
        double a = nv > 0.0 ? -std::sqrt(nr / nv) : -STEP_LENGTH_MIN;
        if (!std::isfinite(a)) {
            a = -STEP_LENGTH_MIN;
        }
        a = std::max(-stepMax, std::min(-STEP_LENGTH_MIN, a));
        const bool capBinding = a <= -stepMax + 1e-12;
        std::vector<double> xn(G);
        for (size_t g = 0; g < G; ++g) {
            const double r = x1[g] - x0[g];
            const double v = x2[g] - 2.0 * x1[g] + x0[g];
            xn[g] = x0[g] - 2.0 * a * r + a * a * v;
        }
        projectSimplex(xn, s.active);
        const double llEm = logLikelihood(m, s, x2, invLen, threads);
        const double llAcc = logLikelihood(m, s, xn, invLen, threads);
        if (std::isfinite(llAcc) && llAcc >= llEm - 1e-12) {
            if (capBinding) {
                stepMax = std::min(STEP_LENGTH_CAP, stepMax * STEP_LENGTH_GROWTH);
            }
        } else {
            xn = x2;
            stepMax = std::max(STEP_LENGTH_MIN, stepMax / STEP_LENGTH_GROWTH);
        }
        double change = 0.0;
        for (size_t g = 0; g < G; ++g) {
            change = std::max(change, std::fabs(xn[g] - x0[g]));
        }
        x0.swap(xn);
        if (change < tol && iter + 1 >= MIN_ITERATIONS) {
            converged = true;
            ++iter;
            break;
        }
    }
    s.theta = x0;
    // posteriors at the final theta (the M-step output is not needed)
    emMap(m, s, s.theta, invLen, priorTerm, threads);
    Debug(Debug::INFO) << "EM over " << kept << " fragments and " << activeGroups << " groups: "
                       << (converged ? "converged after " : "stopped at the iteration limit, ") << iter << " SQUAREM iterations.\n";
}

// gamma of the (fragment of read q, group of hit h) candidate, 0 if the pair rule removed it
double fragmentGroupPosterior(const Model &m, const EmState &s, unsigned int q, size_t h) {
    const unsigned int u = m.unitOfQuery[q];
    for (size_t i = m.ugOffset[u]; i < m.ugOffset[u + 1]; ++i) {
        if (m.ugGroup[i] == m.hitGroup[h]) {
            return s.gamma[i];
        }
    }
    return 0.0;
}

// ------------------------------------------------------------------------------------------- group filter
// --filter-breadth-ratio, as in Metabuli's em species filter.  After the EM every active group g is judged on
//   breadth ratio = breadth / expected breadth.  g (length L, summed over its targets laid end to end) is cut into
//                   B = min(L, 65535) bins.  Hit h of read q on g covers the bins of its target interval and is there
//                   with probability w_h = gamma_ug phi_qh / phi_qg (the read's posterior on that hit):
//                     breadth  = sum_bins [1 - prod_{hits covering the bin} (1 - w_h)] / B
//                     expected = 1 - prod_hits (1 - w_h c_h / B)        (c_h bins covered by h, placed at random)
//                   about 1 for hits spread over g whatever their number, low for hits piled on a few regions.
// The groups failing it leave the EM, and so do the fragments they topped (highest phi_ug theta_g / L_g among the active
// groups of the fragment; ties to the smaller group): these stay unassigned and are not moved to another group.  The EM is
// refitted from the current theta on what is left, until no group is removed.
const double NO_BREADTH = -1.0;
const uint64_t MAX_BREADTH_BINS = 65535;

struct GroupStats {
    std::vector<double> mass;
    std::vector<double> ratio;     // NO_BREADTH: not evaluated
    std::vector<unsigned int> topOf;   // per fragment: its top group (NONE: no active candidate)
};

GroupStats groupStats(const Model &m, const EmState &s, const std::vector<double> &invLen,
                      const std::vector<uint64_t> &keyOffset, int threads) {
    const size_t U = m.units(), Q = m.queryKey.size(), G = m.groupCount();
    const int nThreads = usableThreads(threads);
    GroupStats st;
    st.mass.assign(G, 0.0);
    st.ratio.assign(G, NO_BREADTH);
    st.topOf.assign(U, NONE);
    {
        std::vector<std::vector<double> > pm(nThreads, std::vector<double>(G, 0.0));
#pragma omp parallel num_threads(nThreads)
        {
            int t = 0;
#ifdef OPENMP
            t = omp_get_thread_num();
#endif
#pragma omp for schedule(static)
            for (size_t u = 0; u < U; ++u) {
                if (s.isDropped(u)) {
                    continue;
                }
                size_t best = SIZE_MAX;
                double bestW = 0.0;
                for (size_t i = m.ugOffset[u]; i < m.ugOffset[u + 1]; ++i) {
                    const unsigned int g = m.ugGroup[i];
                    if (!s.active[g]) {
                        continue;
                    }
                    pm[t][g] += s.gamma[i];
                    const double w = m.ugPhi[i] * s.theta[g] * invLen[g];
                    if (w > bestW) {          // candidates are sorted by group: a tie keeps the smaller group
                        bestW = w;
                        best = i;
                    }
                }
                if (best != SIZE_MAX) {
                    st.topOf[u] = m.ugGroup[best];
                }
            }
        }
        for (int t = 0; t < nThreads; ++t) {
            for (size_t g = 0; g < G; ++g) {
                st.mass[g] += pm[t][g];
            }
        }
    }
    std::vector<uint64_t> bins(G, 0), binOffset(G + 1, 0);
    for (size_t g = 0; g < G; ++g) {
        const uint64_t L = static_cast<uint64_t>(std::max(1.0, m.groupLength[g]));
        bins[g] = s.active[g] && st.mass[g] > 0.0 ? std::min(L, MAX_BREADTH_BINS) : 0;
        binOffset[g + 1] = binOffset[g] + bins[g];
    }
    std::vector<double> logUncovered(binOffset[G], 0.0);
    std::vector<std::vector<double> > logExp(nThreads, std::vector<double>(G, 0.0));
#pragma omp parallel num_threads(nThreads)
    {
        int t = 0;
#ifdef OPENMP
        t = omp_get_thread_num();
#endif
        std::vector<double> &le = logExp[t];
#pragma omp for schedule(dynamic, 256)
        for (size_t q = 0; q < Q; ++q) {
            const unsigned int u = m.unitOfQuery[q];
            const std::vector<unsigned int>::const_iterator gb = m.ugGroup.begin() + m.ugOffset[u],
                                                            ge = m.ugGroup.begin() + m.ugOffset[u + 1];
            for (size_t h = m.queryOffset[q]; h < m.queryOffset[q + 1]; ++h) {
                const unsigned int g = m.hitGroup[h];
                if (bins[g] == 0) {
                    continue;
                }
                const std::vector<unsigned int>::const_iterator it = std::lower_bound(gb, ge, g);
                if (it == ge || *it != g) {
                    continue;                       // removed by the pair rule
                }
                const double gamma = s.gamma[m.ugOffset[u] + (it - gb)];
                const double w = std::min(1.0, gamma * m.hitPhi[h] / m.hitPhiQG[h]);
                if (w <= 0.0) {
                    continue;
                }
                const Matcher::result_t &r = m.hitResult[h];
                const double L = std::max(1.0, m.groupLength[g]);
                const uint64_t off = r.dbKey < keyOffset.size() ? keyOffset[r.dbKey] : 0;
                const double lo = std::min(L - 1.0, static_cast<double>(off + std::max(0, std::min(r.dbStartPos, r.dbEndPos))));
                const double hi = std::min(L - 1.0, static_cast<double>(off + std::max(0, std::max(r.dbStartPos, r.dbEndPos))));
                const uint64_t B = bins[g];
                const uint64_t b0 = std::min(B - 1, static_cast<uint64_t>(lo * B / L));
                const uint64_t b1 = std::min(B - 1, static_cast<uint64_t>(hi * B / L));
                const double l1w = std::log1p(-w);       // -inf for a read certainly on this hit
                for (uint64_t b = b0; b <= b1; ++b) {
                    double &cell = logUncovered[binOffset[g] + b];
#pragma omp atomic
                    cell += l1w;
                }
                le[g] += std::log1p(-w * static_cast<double>(b1 - b0 + 1) / static_cast<double>(B));
            }
        }
    }
    for (size_t g = 0; g < G; ++g) {
        if (bins[g] == 0) {
            continue;
        }
        double covered = 0.0;
        for (uint64_t b = binOffset[g]; b < binOffset[g + 1]; ++b) {
            covered += 1.0 - std::exp(logUncovered[b]);
        }
        double logE = 0.0;
        for (int t = 0; t < nThreads; ++t) {
            logE += logExp[t][g];
        }
        const double expected = 1.0 - std::exp(logE);
        if (expected > 0.0) {
            st.ratio[g] = (covered / static_cast<double>(bins[g])) / expected;
        }
    }
    return st;
}

// removes the failing groups and refits until none fails; returns the number removed
size_t filterGroups(const Model &m, EmState &s, const std::vector<double> &invLen, const std::vector<uint64_t> &keyOffset,
                    const Parameters &par) {
    const size_t G = m.groupCount(), U = m.units();
    size_t removedTotal = 0, droppedTotal = 0;
    Debug(Debug::INFO) << "Group filter: breadth / expected breadth >= " << par.emFilterBreadthRatio << ", refitting after each round; "
                       << "fragments topped by a removed group stay unassigned.\n";
    s.dropped.assign(U, 0);
    for (int round = 1;; ++round) {
        const GroupStats st = groupStats(m, s, invLen, keyOffset, par.threads);
        size_t removed = 0, left = 0;
        double massRemoved = 0.0;
        for (size_t g = 0; g < G; ++g) {
            if (!s.active[g]) {
                continue;
            }
            if (st.ratio[g] != NO_BREADTH && st.ratio[g] < par.emFilterBreadthRatio) {
                s.active[g] = 0;
                ++removed;
                massRemoved += st.mass[g];
            } else {
                ++left;
            }
        }
        removedTotal += removed;
        size_t droppedNow = 0;
        if (removed > 0) {
            for (size_t u = 0; u < U; ++u) {
                if (st.topOf[u] != NONE && !s.active[st.topOf[u]]) {
                    s.dropped[u] = 1;
                    ++droppedNow;
                }
            }
            droppedTotal += droppedNow;
        }
        Debug(Debug::INFO) << "  round " << round << ": " << removed << " groups removed (read mass " << massRemoved << "), " << left << " left; "
                           << droppedNow << " fragments left unassigned.\n";
        if (removed == 0) {
            break;
        }
        const std::vector<double> theta = s.theta;
        runEm(m, s, invLen, par.reclassifyPriorMass, par.reclassifyMaxIterations, par.reclassifyTolerance, par.threads, &theta);
    }
    Debug(Debug::INFO) << "Group filter left " << droppedTotal << " fragments unassigned.\n";
    return removedTotal;
}

// ------------------------------------------------------------------------------------------- unit scores
// With --unit-file.  A unit is a set of members (the lines of --unit-file, e.g. the genes of a gene cluster).  Every read
// counts for the members its top hit (highest posterior) lies on, by the midpoint of the hit:
//   member score a_j = mean identity (seqId) of its reads, 0 without a read
//   unit score   S_r = mean of a_j over ALL members of r in the target DB
// so a unit scores high when its members are hit throughout and by similar sequences, and low when the reads pile on a
// few conserved members.  The null "the hit members of r have nothing to do with each other" is a decoy unit: as many
// members as r, drawn at random from the members of all units.  With D(c) = decoys of score >= c per decoy set and
// T(c) = units with reads of score >= c, the q-value of a unit is min_{c <= S_r} D(c) / T(c).
// --unit-fdr a > 0 (default 0.05): the units with q > a fail, and they are removed together with the units on which no read
// has its top hit:
//   a read whose top hit lies on a failed unit is written unassigned.  It is not moved to another unit: a refit without the
//     failed units sends such reads to the next similar unit, and the zero members it leaves behind lower the decoys, i.e.
//     loosen the cut round after round
//   every other read loses its hits on removed units and shares its posterior among the hits left, in the same proportions.
//     Its top hit stays the same
// A hit that also lies on a unit that is left stays, and so do the hits outside all units.
// Units with too few members are not tested: they get a score but no q-value, always keep their reads, and neither they
// nor their members enter D and T.  A decoy of one or two members reaches the highest scores as soon as it draws hit
// members, so many tiny units (e.g. small pathways) would fail the large ones as well.  Which sizes are left out follows
// from the data, see untestableSize().
const size_t DECOY_SETS = 200;            // Monte Carlo size of D(c), not a model parameter
const size_t NO_HIT = std::numeric_limits<size_t>::max();

// SplitMix64: the same decoys on every machine and for any number of threads
uint64_t nextRandom(uint64_t &state) {
    uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

struct UnitScore {
    size_t members = 0, membersHit = 0;
    size_t reads = 0;            // reads on its members (a read on two overlapping members counts once per member)
    double idSum = 0.0;          // sum of their identities
    double score = 0.0;
    double q = 1.0;
    bool tested = true;          // false: too few members, see untestableSize()
    bool fails(double fdr) const { return membersHit > 0 && tested && fdr > 0.0 && q > fdr; }
    bool removed(double fdr) const { return fdr > 0.0 && (membersHit == 0 || fails(fdr)); }
};

// order of a read's hits in the output: posterior, score, then the usual hit order
bool betterHit(const Model &m, const std::vector<double> &hitPost, size_t a, size_t b) {
    if (hitPost[a] != hitPost[b]) {
        return hitPost[a] > hitPost[b];
    }
    if (m.hitScore[a] != m.hitScore[b]) {
        return m.hitScore[a] > m.hitScore[b];
    }
    return Matcher::compareHits(m.hitResult[a], m.hitResult[b]);
}

std::vector<size_t> topHits(const Model &m, const std::vector<double> &hitPost, int threads) {
    const size_t Q = m.queryKey.size();
    std::vector<size_t> top(Q, NO_HIT);
#pragma omp parallel for schedule(dynamic, 256) num_threads(usableThreads(threads))
    for (size_t q = 0; q < Q; ++q) {
        for (size_t h = m.queryOffset[q]; h < m.queryOffset[q + 1]; ++h) {
            if (hitPost[h] > 0.0 && (top[q] == NO_HIT || betterHit(m, hitPost, h, top[q]))) {
                top[q] = h;
            }
        }
    }
    return top;
}

// fills everything of us but q and tested, and the score of every member
void scoreUnits(const Model &m, const Units &ui, const std::vector<size_t> &top, std::vector<UnitScore> &us, std::vector<double> &member) {
    const size_t M = ui.unitOfMember.size(), R = ui.names.size();
    std::vector<double> idSum(M, 0.0);
    std::vector<size_t> reads(M, 0);
    for (size_t q = 0; q < top.size(); ++q) {      // serial: the sums do not depend on the number of threads
        if (top[q] != NO_HIT) {
            const Matcher::result_t &r = m.hitResult[top[q]];
            forUnitIntervals(ui, r, [&](const UnitInterval &iv) {
                idSum[iv.member] += r.seqId;
                ++reads[iv.member];
            });
        }
    }
    us.assign(R, UnitScore());
    member.assign(M, 0.0);
    for (size_t j = 0; j < M; ++j) {
        UnitScore &x = us[ui.unitOfMember[j]];
        ++x.members;
        if (reads[j] > 0) {
            member[j] = idSum[j] / static_cast<double>(reads[j]);
            ++x.membersHit;
            x.reads += reads[j];
            x.idSum += idSum[j];
            x.score += member[j];
        }
    }
    for (size_t r = 0; r < R; ++r) {
        if (us[r].membersHit > 0) {
            us[r].score /= static_cast<double>(us[r].members);
        }
    }
}

// q-values of the units of more than skipSize members; returns how many of them have q <= fdr
size_t testUnits(const Units &ui, std::vector<double> member, std::vector<UnitScore> &us, size_t skipSize, double fdr, int threads) {
    const size_t M = member.size(), R = us.size();
    std::vector<uint32_t> hit;                     // tested units with reads, by increasing score
    for (size_t r = 0; r < R; ++r) {
        us[r].q = 1.0;
        us[r].tested = us[r].members > skipSize;
        if (us[r].membersHit > 0 && us[r].tested) {
            hit.push_back(static_cast<uint32_t>(r));
        }
    }
    size_t P = 0;                                  // members of the tested units: the decoys are drawn from member[0, P)
    for (size_t j = 0; j < M; ++j) {
        if (us[ui.unitOfMember[j]].tested) {
            member[P++] = member[j];
        }
    }
    std::sort(hit.begin(), hit.end(), [&](uint32_t a, uint32_t b) {
        return us[a].score != us[b].score ? us[a].score < us[b].score : a < b;
    });
    if (hit.empty()) {
        return 0;
    }
    std::vector<double> cuts(hit.size());
    for (size_t i = 0; i < hit.size(); ++i) {
        cuts[i] = us[hit[i]].score;
    }
    // decoys: only the number of them between two unit scores is needed
    const int nThreads = usableThreads(threads);
    std::vector<std::vector<size_t> > below(nThreads, std::vector<size_t>(cuts.size() + 1, 0));
#pragma omp parallel num_threads(nThreads)
    {
        int t = 0;
#ifdef OPENMP
        t = omp_get_thread_num();
#endif
#pragma omp for schedule(dynamic, 64)
        for (size_t r = 0; r < R; ++r) {
            uint64_t state = static_cast<uint64_t>(r) * 0xD1B54A32D192ED03ULL + 1;
            for (size_t d = 0; us[r].members > 0 && us[r].tested && d < DECOY_SETS; ++d) {
                double x = 0.0;
                for (size_t j = 0; j < us[r].members; ++j) {
                    x += member[nextRandom(state) % P];
                }
                x /= static_cast<double>(us[r].members);
                ++below[t][std::upper_bound(cuts.begin(), cuts.end(), x) - cuts.begin()];   // cuts <= x
            }
        }
    }
    double decoys = 0.0;                           // of score >= cuts[i], per decoy set
    std::vector<double> ratio(cuts.size());        // D / T
    for (size_t i = cuts.size(); i-- > 0;) {
        for (int t = 0; t < nThreads; ++t) {
            decoys += static_cast<double>(below[t][i + 1]) / static_cast<double>(DECOY_SETS);
        }
        const size_t first = std::lower_bound(cuts.begin(), cuts.end(), cuts[i]) - cuts.begin();       // ties
        ratio[i] = decoys / static_cast<double>(cuts.size() - first);
    }
    double q = 1.0;
    size_t passed = 0;
    for (size_t i = 0; i < cuts.size();) {         // ties share the value of their lowest index (all their decoys)
        q = std::min(q, ratio[i]);
        size_t j = i;
        for (; j < cuts.size() && cuts[j] == cuts[i]; ++j) {
            us[hit[j]].q = q;
            passed += q <= fdr;
        }
        i = j;
    }
    return passed;
}

// The size up to which a unit cannot be told from chance; leaves us tested with it.
// Let p be the share of the members of the tested units that have a read.  All n members of a random unit are hit with
// probability p^n, so a unit of n members cannot do better than that, however well it is hit.  Its size is testable when
//   p^n <= fdr * (units that pass) / (tested units)
// (Tarone 1990, Gilbert 2005: hypotheses that cannot become significant are left out).  When the smallest tested size
// meets this, the random units that are hit completely are at most a share fdr of the units that pass, so the small units
// cannot fail the large ones.  The number that passes depends on the size, so the sizes are tried in increasing order.
// When no size meets it (e.g. nothing passes because no unit is in the sample), the units with p^n <= fdr are tested.
size_t untestableSize(const Units &ui, const std::vector<double> &member, std::vector<UnitScore> &us, double fdr, int threads) {
    struct Size { size_t units = 0, unitsHit = 0, membersHit = 0; };
    std::map<size_t, Size> sizes;                  // the units by their number of members
    Size rest;                                     // sum over the current size and all larger ones
    size_t restMembers = 0;
    for (size_t r = 0; r < us.size(); ++r) {
        if (us[r].members > 0) {
            Size &x = sizes[us[r].members];
            ++x.units;
            x.unitsHit += us[r].membersHit > 0;
            x.membersHit += us[r].membersHit;
            ++rest.units;
            rest.unitsHit += us[r].membersHit > 0;
            rest.membersHit += us[r].membersHit;
            restMembers += us[r].members;
        }
    }
    size_t skip = 0, fallback = sizes.empty() ? 0 : sizes.rbegin()->first;
    bool found = false;
    for (std::map<size_t, Size>::const_iterator it = sizes.begin(); it != sizes.end(); ++it) {
        const double full = std::pow(static_cast<double>(rest.membersHit) / static_cast<double>(restMembers), static_cast<double>(it->first));
        if (full <= fdr) {
            if (!found) {
                fallback = skip;
                found = true;
            }
            const double share = fdr / static_cast<double>(rest.units);
            if (full <= share * static_cast<double>(rest.unitsHit) &&              // not more than these can pass
                full <= share * static_cast<double>(testUnits(ui, member, us, skip, fdr, threads))) {
                return skip;
            }
        }
        skip = it->first;
        rest.units -= it->second.units;
        rest.unitsHit -= it->second.unitsHit;
        restMembers -= it->first * it->second.units;
        rest.membersHit -= it->second.membersHit;
    }
    testUnits(ui, member, us, fallback, fdr, threads);
    return fallback;
}

std::string fixedDouble(double v, int digits) {
    std::ostringstream o;
    o.setf(std::ios::fixed);
    o.precision(digits);
    o << v;
    return o.str();
}

const char *unitStatus(const UnitScore &x, double fdr) {
    if (fdr > 0.0 && x.membersHit == 0) {
        return "no_read";
    }
    if (!x.tested) {
        return "not_tested";
    }
    return fdr <= 0.0 ? "scored" : x.fails(fdr) ? "failed" : "passed";
}

// <output DB>.unit_scores.tsv for em-abundance, see EMUnits::UNIT_COLUMNS
void writeUnitScores(const std::string &file, const Units &ui, const std::vector<UnitScore> &us, double fdr) {
    std::ofstream out(file.c_str());
    if (!out) {
        Debug(Debug::ERROR) << "Cannot write " << file << ".\n";
        EXIT(EXIT_FAILURE);
    }
    std::vector<uint32_t> order(us.size());
    for (size_t r = 0; r < us.size(); ++r) {
        order[r] = static_cast<uint32_t>(r);
    }
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
        return us[a].score != us[b].score ? us[a].score > us[b].score : ui.names[a] < ui.names[b];
    });
    out << EMUnits::UNIT_COLUMNS << '\n';
    for (size_t i = 0; i < order.size(); ++i) {
        const UnitScore &x = us[order[i]];
        const bool hit = x.membersHit > 0;
        out << ui.names[order[i]] << '\t' << x.members << '\t' << x.membersHit << '\t' << x.reads << '\t'
            << (hit ? fixedDouble(x.idSum / static_cast<double>(x.reads), 4) : std::string("NA")) << '\t' << fixedDouble(x.score, 4) << '\t';
        if (hit && x.tested) {
            out << x.q;
        } else {
            out << "NA";
        }
        out << '\t' << unitStatus(x, fdr) << '\n';
    }
}

} // namespace

int emreclassify(int argc, const char **argv, const Command &command) {
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);
    Timer timer;
    if (par.emUnitFile.empty() && par.PARAM_EM_UNIT_FDR.wasSet && par.emUnitFdr > 0.0) {
        Debug(Debug::ERROR) << "--unit-fdr needs --unit-file.\n";
        EXIT(EXIT_FAILURE);
    }

    // ---- genomes (--target-groups): groups and their lengths over the WHOLE target DB (hit or not)
    std::vector<unsigned int> genomeOfKey;
    std::vector<double> genomeLength;
    std::vector<uint64_t> keyOffset;          // start of a target in its genome, the genome's targets end to end
    if (!par.emTargetGroups.empty()) {
        DBReader<unsigned int> tdb(par.db2.c_str(), par.db2Index.c_str(), 1, DBReader<unsigned int>::USE_INDEX);
        tdb.open(DBReader<unsigned int>::NOSORT);
        unsigned int maxKey = 0;
        for (size_t i = 0; i < tdb.getSize(); ++i) {
            maxKey = std::max(maxKey, tdb.getDbKey(i));
        }
        EMTargetGroups::Groups groups = EMTargetGroups::load(par.db2, par.emTargetGroups, maxKey);
        genomeLength.assign(groups.names.size(), 0.0);
        keyOffset.assign(static_cast<size_t>(maxKey) + 1, 0);
        for (size_t i = 0; i < tdb.getSize(); ++i) {
            const unsigned int g = groups.groupOfKey[tdb.getDbKey(i)];
            if (g != NONE) {
                keyOffset[tdb.getDbKey(i)] = static_cast<uint64_t>(genomeLength[g]);
                genomeLength[g] += static_cast<double>(std::max<size_t>(1, tdb.getSeqLen(i)));
            }
        }
        Debug(Debug::INFO) << "Genomes from " << groups.how << ": " << groups.mapped << " of " << tdb.getSize()
                           << " targets in " << groups.names.size() << " genomes, the others each on their own.\n";
        tdb.close();
        genomeOfKey.swap(groups.groupOfKey);
    }

    // ---- hits, fragments, compatibilities
    Model m;
    DBReader<unsigned int> reader(par.db3.c_str(), par.db3Index.c_str(), par.threads,
                                  DBReader<unsigned int>::USE_INDEX | DBReader<unsigned int>::USE_DATA);
    reader.open(DBReader<unsigned int>::LINEAR_ACCCESS);
    loadHits(reader, m, par.threads);
    assignGroups(m, genomeOfKey, genomeLength, par.threads);
    std::vector<unsigned int>().swap(genomeOfKey);
    Debug(Debug::INFO) << "Loaded " << m.queryKey.size() << " reads with " << m.queryOffset.back() << " hits.\n";
    buildFragments(m, par.db1, par.emMatePair != 0);
    buildCompatibilities(m, par.reclassifyLambda, par.threads);
    const bool unitScores = !par.emUnitFile.empty();
    Units units;
    if (unitScores) {
        units = EMUnits::loadUnits(par.emUnitFile, par.db2);
    }
    if (FileUtil::fileExists(EMUnits::scoreFile(par.db4).c_str())) {
        FileUtil::remove(EMUnits::scoreFile(par.db4).c_str());       // of an earlier run with the same output DB
    }

    // ---- EM
    const size_t Q = m.queryKey.size(), G = m.groupCount();
    std::vector<double> invLen(G);
    for (size_t g = 0; g < G; ++g) {
        invLen[g] = 1.0 / std::max(1.0, m.groupLength[g]);
    }
    EmState s;
    s.gamma.assign(m.ugOffset.back(), 0.0);
    s.active.assign(G, 0);
    for (size_t i = 0; i < m.ugGroup.size(); ++i) {
        s.active[m.ugGroup[i]] = 1;               // genomes without a candidate stay out of the EM
    }
    runEm(m, s, invLen, par.reclassifyPriorMass, par.reclassifyMaxIterations, par.reclassifyTolerance, par.threads);
    if (par.emFilterBreadthRatio > 0.0) {
        const size_t removed = filterGroups(m, s, invLen, keyOffset, par);
        Debug(Debug::INFO) << "Group filter removed " << removed << " groups.\n";
    }
    std::vector<uint64_t>().swap(keyOffset);

    // ---- read-level posteriors and output
    std::vector<double> hitPost(m.queryOffset.back(), 0.0);
#pragma omp parallel for schedule(dynamic, 256) num_threads(usableThreads(par.threads))
    for (size_t q = 0; q < Q; ++q) {
        double sum = 0.0;
        for (size_t h = m.queryOffset[q]; h < m.queryOffset[q + 1]; ++h) {
            hitPost[h] = fragmentGroupPosterior(m, s, static_cast<unsigned int>(q), h) * m.hitPhi[h] / m.hitPhiQG[h];
            sum += hitPost[h];
        }
        for (size_t h = m.queryOffset[q]; h < m.queryOffset[q + 1]; ++h) {
            hitPost[h] = sum > 0.0 ? hitPost[h] / sum : 0.0;
        }
    }

    // ---- --unit-file: unit scores against decoy units, and the filter on them
    if (unitScores) {
        const double fdr = par.emUnitFdr;
        const std::vector<size_t> top = topHits(m, hitPost, par.threads);
        std::vector<UnitScore> us;
        std::vector<double> member;
        scoreUnits(m, units, top, us, member);
        const double level = fdr > 0.0 ? fdr : 0.05;     // report only: the size still needs a level
        const size_t skipSize = untestableSize(units, member, us, level, par.threads);
        size_t hit = 0, failed = 0, reads = 0, failedReads = 0, skipped = 0, skippedReads = 0;
        size_t passed[3] = { 0, 0, 0 };
        double cut = std::numeric_limits<double>::infinity();
        for (size_t r = 0; r < us.size(); ++r) {
            if (us[r].membersHit == 0) {
                continue;
            }
            ++hit;
            reads += us[r].reads;
            if (!us[r].tested) {
                ++skipped;
                skippedReads += us[r].reads;
                continue;
            }
            passed[0] += us[r].q <= 0.01;
            passed[1] += us[r].q <= 0.05;
            passed[2] += us[r].q <= 0.1;
            if (us[r].fails(fdr)) {
                ++failed;
                failedReads += us[r].reads;
            } else {
                cut = std::min(cut, us[r].score);
            }
        }
        Debug(Debug::INFO) << "Unit scores: " << hit << " of " << us.size() << " units with reads (" << reads
                           << " reads); q <= 0.01 / 0.05 / 0.1: " << passed[0] << " / " << passed[1] << " / " << passed[2] << " units";
        if (fdr > 0.0) {
            Debug(Debug::INFO) << "; " << failed << " units with q > " << fdr << " removed (" << failedReads
                               << " reads left unassigned), lowest score kept " << (failed + skipped < hit ? fixedDouble(cut, 6) : std::string("-"));
        }
        if (skipSize > 0) {
            Debug(Debug::INFO) << "; " << skipped << " units (" << skippedReads << " reads) of at most " << skipSize
                               << " members (size taken from the data) not tested and kept";
        }
        Debug(Debug::INFO) << ".\n";
        if (fdr > 0.0) {
            const auto onRemoved = [&](size_t h) {           // on a removed unit and on no other
                bool bad = false, good = false;
                forUnitIntervals(units, m.hitResult[h], [&](const UnitInterval &iv) {
                    (us[iv.unit].removed(fdr) ? bad : good) = true;
                });
                return bad && !good;
            };
            size_t sharedReads = 0;
            double sharedMass = 0.0;
#pragma omp parallel for schedule(dynamic, 256) num_threads(usableThreads(par.threads)) reduction(+:sharedReads, sharedMass)
            for (size_t q = 0; q < Q; ++q) {
                if (top[q] == NO_HIT) {
                    continue;
                }
                const size_t begin = m.queryOffset[q], end = m.queryOffset[q + 1];
                if (onRemoved(top[q])) {
                    std::fill(hitPost.begin() + begin, hitPost.begin() + end, 0.0);
                    continue;
                }
                double lost = 0.0, left = 0.0;
                for (size_t h = begin; h < end; ++h) {
                    if (hitPost[h] > 0.0 && onRemoved(h)) {
                        lost += hitPost[h];
                        hitPost[h] = 0.0;
                    }
                    left += hitPost[h];
                }
                if (lost > 0.0) {                            // left > 0: the top hit is still there
                    for (size_t h = begin; h < end; ++h) {
                        hitPost[h] /= left;
                    }
                    ++sharedReads;
                    sharedMass += lost;
                }
            }
            Debug(Debug::INFO) << "Hits on the failed units and on the " << us.size() - hit << " units without a top hit removed: "
                               << sharedReads << " assigned reads share a read mass of " << fixedDouble(sharedMass, 1)
                               << " among their other hits.\n";
        }
        writeUnitScores(EMUnits::scoreFile(par.db4), units, us, fdr);
    }

    DBWriter writer(par.db4.c_str(), par.db4Index.c_str(), par.threads, par.compressed, reader.getDbtype());
    writer.open();
    size_t assigned = 0;
#pragma omp parallel num_threads(usableThreads(par.threads)) reduction(+:assigned)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        char buffer[1024 + 32768 * 4];
        std::vector<size_t> order;
#pragma omp for schedule(dynamic, 16)
        for (size_t q = 0; q < Q; ++q) {
            order.clear();
            for (size_t h = m.queryOffset[q]; h < m.queryOffset[q + 1]; ++h) {
                if (hitPost[h] > 0.0) {
                    order.push_back(h);
                }
            }
            SORT_SERIAL(order.begin(), order.end(), [&](size_t a, size_t b) { return betterHit(m, hitPost, a, b); });
            assigned += order.empty() ? 0 : 1;
            writer.writeStart(thread_idx);
            for (size_t j = 0; j < order.size(); ++j) {
                Matcher::result_t r = m.hitResult[order[j]];
                r.seqId = static_cast<float>(hitPost[order[j]]);
                const size_t len = Matcher::resultToBuffer(buffer, r, m.hasBacktrace, false, m.hasOrfPosition, true);
                writer.writeAdd(buffer, len, thread_idx);
            }
            writer.writeEnd(m.queryKey[q], thread_idx);
        }
    }
    writer.close();
    reader.close();
    Debug(Debug::INFO) << assigned << " of " << Q << " reads assigned. Time: " << timer.lap() << "\n";
    return EXIT_SUCCESS;
}
