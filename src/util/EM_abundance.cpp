#include "Parameters.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "Matcher.h"
#include "FileUtil.h"
#include "NcbiTaxonomy.h"
#include "MappingReader.h"
#include "FastSort.h"
#include "EMCoverage.h"
#include "EMTargetGroups.h"
#include "EMUnits.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>
#include <sstream>
#include <unordered_map>
#include <vector>
#ifdef OPENMP
#include <omp.h>
#endif

namespace {

struct HitData {
    // per query: the reads with >= 1 hit.  The filter compacts deleted reads away, so after
    // filtering these are the surviving reads only.
    std::vector<unsigned int> queryKey;
    std::vector<size_t> queryOffset;          // queryCount + 1 entries

    // per hit, hot
    std::vector<unsigned int> hitTarget;      // dense index into targetKey
    std::vector<double> hitPosterior;         // EM posterior gamma_qt, from alignment column 3

    // per hit, cold: read by the coverage pass, which needs the CIGAR and the target span
    std::vector<Matcher::result_t> hitResult;

    // per target
    std::vector<unsigned int> targetKey;      // sorted, unique
    std::vector<unsigned int> targetLength;   // dbLen
    std::vector<double> abundance;            // read mass of the target
    std::vector<double> readMass;             // posterior mass of the EM's final E-step

    // --target-groups: abundance is that of a group of targets, not of a target.
    // Empty without --target-groups.  Groups that the alignments never hit are kept (named groups) but not reported.
    std::vector<unsigned int> targetGroup;    // dense target -> group
    std::vector<std::string> groupName;       // "" = a target in no group, its own group (named by the target)
    std::vector<int> groupOwnTarget;          // dense target of such an own group, -1 for named groups
    std::vector<double> groupLength;          // summed length of the group's targets over the WHOLE target DB
    std::vector<size_t> groupDbTargets;       // targets of the group in the target DB
    std::vector<double> groupMass;            // read mass of the group (sum of its targets')
    std::vector<unsigned int> groupOfKey;     // target DB key -> named group (NONE = in no group), for the units

    bool grouped() const { return !targetGroup.empty(); }
    size_t queryCount() const { return queryOffset.empty() ? 0 : (queryOffset.size() - 1); }
    size_t hitCount() const { return hitTarget.size(); }
    size_t targetCount() const { return targetKey.size(); }
};

struct TargetStats {
    unsigned int key;
    unsigned int targetLength;
    double abundance;
    double readMass;
    // Posterior-weighted coverage, using the EM assignment probabilities gamma_qt.
    //   coverageDepth     = mean expected read depth over the target = (1/L) * sum_p depth_p
    //   coveredLength     = expected number of covered residues = sum_p [1 - prod_hits(1 - gamma)]
    //   breadth           = coveredLength / L  (derived at write time)
    //   coverageEvenness  = how uniformly that depth is spread over the target (EMCoverage::evenness)
    double coverageDepth;
    double coveredLength;
    double coverageEvenness;
    double depthSum;            // sum_p depth_p     (for the group aggregates)
    double depthSqSum;          // sum_p depth_p^2
};

// --target-groups: one row per group, aggregated over the group's targets.
//   readMass       = sum of the posteriors of all hits on the group's targets (EM read mass)
//   abundance      = readMass scaled to 100 over the groups
//   coverageDepth  = sum_p depth_p / groupLength   (positions of all the group's targets, hit or not)
//   coveredLength  = sum of the targets' expected covered residues; breadth = coveredLength / groupLength
//   evenness       = (sum depth)^2 / (groupLength * sum depth^2), the target formula over the concatenated group
struct GroupStats {
    unsigned int group;
    double groupLength;
    size_t dbTargets;
    size_t hitTargets;
    double abundance;
    double readMass;
    double coverageDepth;
    double coveredLength;
    double coverageEvenness;
};


// --unit-file: the units of 'mmseqs em' (sets of target intervals, e.g. the genes of a gene cluster) with their scores and
// their abundance.  A hit counts for the members that contain its midpoint, as in em.
struct UnitTable {
    EMUnits::Units units;
    std::vector<std::vector<std::string> > score;   // per unit: its columns of EMUnits::UNIT_COLUMNS after the name
    std::vector<uint32_t> order;                     // the units as em ranked them (by decreasing score)
    std::vector<double> unitMass;                    // read mass of the unit; a hit on two of its members counts once
    std::vector<double> memberLength;                // per member (line of the unit file): its positions on its target
    std::vector<double> memberCovered, memberDepthSum, memberDepthSqSum;   // as in TargetStats, over these positions

    std::vector<char> removed;                       // per unit: em took its hits away (--unit-fdr), it is not reported

    bool active() const { return !units.names.empty(); }
    const std::string &column(size_t unit, size_t i) const { return score[unit][i]; }
};
enum { UNIT_MEMBERS, UNIT_MEMBERS_HIT, UNIT_READS, UNIT_IDENTITY, UNIT_SCORE, UNIT_Q, UNIT_STATUS, UNIT_SCORE_COLUMNS };


struct ReclassTaxContext {
    HitData hits;
    size_t hitCount;            // hits loaded from the input (before filtering)
    size_t backtraceHitCount;   // hits whose coverage came from the CIGAR
    size_t reverseStrandHits;   // hits with dbStartPos > dbEndPos (reverse-strand target)
    bool hasBacktrace;          // input records carry a backtrace column
    bool hasOrfPosition;        // input records carry the ORF position columns
    std::vector<unsigned int> emptyQueryKey;    // queries of the input DB without any hit

    ReclassTaxContext() : hitCount(0), backtraceHitCount(0), reverseStrandHits(0), hasBacktrace(false),
                          hasOrfPosition(false) {}
};

static double clamp01(double value);

static const size_t SCALAR_REDUCTION_BLOCKS = 64;

static int usableThreads(int threads) {
#ifdef OPENMP
    return std::max(1, threads);
#else
    (void)threads;
    return 1;
#endif
}


struct TargetHitIndex {
    std::vector<size_t> offset;
    std::vector<unsigned int> hit;
};

static TargetHitIndex groupHitsByTarget(const HitData &hits) {
    const size_t targetCount = hits.targetCount();
    const size_t hitCount = hits.hitCount();
    if (hitCount > static_cast<size_t>(std::numeric_limits<unsigned int>::max())) {
        Debug(Debug::ERROR) << "Cannot index " << hitCount
                            << " hits for the coverage pass; split the alignment DB.\n";
        EXIT(EXIT_FAILURE);
    }

    TargetHitIndex byTarget;
    byTarget.offset.assign(targetCount + 1, 0);
    for (size_t h = 0; h < hitCount; ++h) {
        ++byTarget.offset[hits.hitTarget[h] + 1];
    }
    for (size_t t = 0; t < targetCount; ++t) {
        byTarget.offset[t + 1] += byTarget.offset[t];
    }
    byTarget.hit.assign(hitCount, 0);
    std::vector<size_t> cursor(byTarget.offset.begin(), byTarget.offset.end() - 1);
    for (size_t h = 0; h < hitCount; ++h) {
        byTarget.hit[cursor[hits.hitTarget[h]]++] = static_cast<unsigned int>(h);
    }
    return byTarget;
}

static size_t countRecords(const char *data) {
    size_t records = 0;
    char *cursor = const_cast<char *>(data);
    while (*cursor != '\0') {
        ++records;
        cursor = Util::skipLine(cursor);
    }
    return records;
}

static void loadAlignmentDb(DBReader<unsigned int> &reader, ReclassTaxContext &ctx, int threads) {
    HitData &hits = ctx.hits;
    const int nThreads = usableThreads(threads);

    std::vector<size_t> entryIds;
    entryIds.reserve(reader.getSize());
    for (size_t i = 0; i < reader.getSize(); ++i) {
        if (reader.getEntryLen(i) <= 1) {
            ctx.emptyQueryKey.push_back(reader.getDbKey(i));
            continue;
        }
        entryIds.push_back(i);
    }
    std::vector<size_t> recordsPerQuery(entryIds.size(), 0);

    Debug::Progress countProgress(entryIds.size());
#pragma omp parallel num_threads(nThreads)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
#pragma omp for schedule(dynamic, 64)
        for (size_t q = 0; q < entryIds.size(); ++q) {
            countProgress.updateProgress();
            recordsPerQuery[q] = countRecords(reader.getData(entryIds[q], thread_idx));
        }
    }

    hits.queryKey.resize(entryIds.size());
    hits.queryOffset.resize(entryIds.size() + 1, 0);
    for (size_t q = 0; q < entryIds.size(); ++q) {
        hits.queryKey[q] = reader.getDbKey(entryIds[q]);
        hits.queryOffset[q + 1] = hits.queryOffset[q] + recordsPerQuery[q];
    }
    const size_t hitCount = hits.queryOffset.back();
    hits.hitTarget.resize(hitCount);
    hits.hitPosterior.resize(hitCount);
    hits.hitResult.resize(hitCount);

    std::vector<size_t> backtraceHits(nThreads, 0);
    std::vector<size_t> reverseHits(nThreads, 0);
    std::vector<char> sawBacktrace(nThreads, 0);
    std::vector<char> sawOrfPosition(nThreads, 0);
    // dbKey -> dbLen over every target seen. The key set is the target set.
    std::vector<std::unordered_map<unsigned int, unsigned int> > targetLengthByThread(nThreads);

    Debug::Progress progress(entryIds.size());
#pragma omp parallel num_threads(nThreads)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        const char *entry[255];
        std::unordered_map<unsigned int, unsigned int> &targetLength = targetLengthByThread[thread_idx];

#pragma omp for schedule(dynamic, 64)
        for (size_t q = 0; q < entryIds.size(); ++q) {
            progress.updateProgress();
            char *data = reader.getData(entryIds[q], thread_idx);
            size_t h = hits.queryOffset[q];
            while (*data != '\0') {
                const size_t columns = Util::getWordsOfLine(data, entry, 255);
                if (columns < Matcher::ALN_RES_WITHOUT_BT_COL_CNT) {
                    Debug(Debug::ERROR) << "Invalid alignment result record in query "
                                        << reader.getDbKey(entryIds[q]) << ".\n";
                    EXIT(EXIT_FAILURE);
                }
                if (columns == Matcher::ALN_RES_WITH_BT_COL_CNT
                    || columns == Matcher::ALN_RES_WITH_ORF_AND_BT_COL_CNT) {
                    sawBacktrace[thread_idx] = 1;
                }
                if (columns == Matcher::ALN_RES_WITH_ORF_POS_WITHOUT_BT_COL_CNT
                    || columns == Matcher::ALN_RES_WITH_ORF_AND_BT_COL_CNT) {
                    sawOrfPosition[thread_idx] = 1;
                }

                Matcher::result_t result = Matcher::parseAlignmentRecord(data, true);

                // Always use the 3rd alignment column (seqId) as posterior.
                // `mmseqs em` writes that column with resultToBuffer(..., highPrecisionSeqId=true),
                hits.hitPosterior[h] = clamp01(static_cast<double>(result.seqId));
                hits.hitTarget[h] = result.dbKey;  // raw dbKey until the remap below
                targetLength[result.dbKey] = result.dbLen;

                if (result.backtrace.empty() == false) {
                    ++backtraceHits[thread_idx];
                }
                if (result.dbStartPos > result.dbEndPos) {
                    ++reverseHits[thread_idx];
                }

                hits.hitResult[h] = std::move(result);
                ++h;
                data = Util::skipLine(data);
            }
        }
    }

    ctx.hitCount = hitCount;
    for (int t = 0; t < nThreads; ++t) {
        ctx.backtraceHitCount += backtraceHits[t];
        ctx.reverseStrandHits += reverseHits[t];
        ctx.hasBacktrace = ctx.hasBacktrace || (sawBacktrace[t] != 0);
        ctx.hasOrfPosition = ctx.hasOrfPosition || (sawOrfPosition[t] != 0);
    }

    std::unordered_map<unsigned int, unsigned int> targetLengthByKey;
    for (int t = 0; t < nThreads; ++t) {
        targetLengthByKey.insert(targetLengthByThread[t].begin(), targetLengthByThread[t].end());
        std::unordered_map<unsigned int, unsigned int>().swap(targetLengthByThread[t]);
    }


    hits.targetKey.reserve(targetLengthByKey.size());
    for (std::unordered_map<unsigned int, unsigned int>::const_iterator it = targetLengthByKey.begin();
         it != targetLengthByKey.end(); ++it) {
        hits.targetKey.push_back(it->first);
    }
    SORT_SERIAL(hits.targetKey.begin(), hits.targetKey.end());
    hits.targetLength.resize(hits.targetKey.size());
    for (size_t t = 0; t < hits.targetKey.size(); ++t) {
        hits.targetLength[t] = targetLengthByKey[hits.targetKey[t]];
    }
    const size_t targetCount = hits.targetKey.size();
    hits.abundance.assign(targetCount, 0.0);
    hits.readMass.assign(targetCount, 0.0);

#pragma omp parallel for schedule(static) num_threads(nThreads)
    for (size_t h = 0; h < hitCount; ++h) {
        const std::vector<unsigned int>::const_iterator found =
                std::lower_bound(hits.targetKey.begin(), hits.targetKey.end(), hits.hitTarget[h]);
        hits.hitTarget[h] = static_cast<unsigned int>(found - hits.targetKey.begin());
    }
}


static const char *WARNING_RULE =
        "========================================================================\n";


static void warningBanner(const std::string &headline, const std::string &detail) {
    Debug(Debug::WARNING) << "\n" << WARNING_RULE
                          << "  WARNING: " << headline << "\n"
                          << detail
                          << WARNING_RULE << "\n";
}

static void reportInputDiagnostics(const ReclassTaxContext &ctx) {
    const HitData &hits = ctx.hits;
    Debug(Debug::INFO) << ctx.hitCount << " hits; coverage source: "
                       << ctx.backtraceHitCount << " from backtrace, "
                       << (ctx.hitCount - ctx.backtraceHitCount) << " from aligned span";
    if (ctx.reverseStrandHits > 0) {
        Debug(Debug::INFO) << "; " << ctx.reverseStrandHits << " reverse-strand";
    }
    Debug(Debug::INFO) << ".\n";
    if (ctx.backtraceHitCount < ctx.hitCount) {
        warningBanner("Some hits carry no backtrace.",
                      "           You should run 'mmseqs search' with the '-a' parameter.\n"
                      "\n"
                      "           " + SSTR(ctx.hitCount - ctx.backtraceHitCount) + " of "
                      + SSTR(ctx.hitCount) + " hits have no backtrace, so their coverage is\n"
                      "           measured over the whole aligned span instead of the CIGAR.\n"
                      "           Indels are ignored and coverage is over-counted by the gap\n"
                      "           length, so coverage_depth and breadth_of_coverage are too high.\n");
    }

    const size_t queryCount = hits.queryCount();
    if (queryCount == 0) {
        return;
    }
    double deviationSum = 0.0;
    double maxDeviation = 0.0;
    size_t offQueries = 0;
    for (size_t q = 0; q < queryCount; ++q) {
        double posteriorSum = 0.0;
        for (size_t h = hits.queryOffset[q]; h < hits.queryOffset[q + 1]; ++h) {
            posteriorSum += hits.hitPosterior[h];
        }
        const double deviation = std::fabs(posteriorSum - 1.0);
        deviationSum += deviation;
        maxDeviation = std::max(maxDeviation, deviation);
        if (deviation > 1e-3) {
            ++offQueries;
        }
    }
    const double meanDeviation = deviationSum / static_cast<double>(queryCount);
    Debug(Debug::INFO) << "Posterior check: mean |sum(gamma) - 1| = " << meanDeviation
                       << ", max = " << maxDeviation << ", "
                       << offQueries << "/" << queryCount << " queries off by > 1e-3.\n";
    if (meanDeviation > 0.01) {
        warningBanner("You should run 'mmseqs em' first.",
                      "\n"
                      "           Alignment column 3 does not sum to 1 per query, so it does not\n"
                      "           hold EM posteriors -- it still holds sequence identities.\n"
                      "           mean |sum(gamma) - 1| = " + SSTR(meanDeviation)
                      + " over " + SSTR(queryCount) + " queries.\n"
                      "\n"
                      "           Every number below is meaningless until this DB has been\n"
                      "           through 'mmseqs em'.\n");
    }
}


// ------------------------------------------------------------------ read mass
// Read mass of every target: the reads the final EM abundance gives the target by posterior, sum_q gamma_qt.
// 'mmseqs em' runs one more E-step at its final theta and writes those gamma into column 3, so the sum of
// column 3 is that E-step's posterior mass: theta's own share of the reads without the uniform prior
// (--prior-mass).  With --target-groups the read mass of a group is the sum of its targets'.
static void computeReadMass(HitData &hits) {
    const size_t targetCount = hits.targetCount();
    hits.readMass.assign(targetCount, 0.0);
    for (size_t h = 0; h < hits.hitCount(); ++h) {
        hits.readMass[hits.hitTarget[h]] += hits.hitPosterior[h];
    }
    hits.abundance = hits.readMass;            // convertAbundanceToPercent scales it to 100
    if (hits.grouped()) {
        hits.groupMass.assign(hits.groupLength.size(), 0.0);
        for (size_t t = 0; t < targetCount; ++t) {
            hits.groupMass[hits.targetGroup[t]] += hits.readMass[t];
        }
    }
}

// also fills the coverage of the members of ut (--unit-file)
static std::vector<TargetStats> collectTargetStats(const ReclassTaxContext &ctx,
                                                   const TargetHitIndex &byTarget,
                                                   UnitTable &ut,
                                                   int threads) {
    const HitData &hits = ctx.hits;
    const size_t targetCount = hits.targetCount();
    const int nThreads = usableThreads(threads);
    (void)nThreads;

    // Posterior-weighted coverage per target, on a map sized to the target length. Every position is
    // confined to [0, targetLength), so coveredLength <= targetLength by construction (no clamping).
    std::vector<TargetStats> out(targetCount);
    Debug::Progress covProgress(targetCount);
#pragma omp parallel for num_threads(nThreads) schedule(dynamic, 1)
    for (size_t t = 0; t < targetCount; ++t) {
        covProgress.updateProgress();
        TargetStats &stats = out[t];
        stats.key = hits.targetKey[t];
        stats.targetLength = hits.targetLength[t];
        stats.abundance = hits.abundance[t];
        stats.readMass = hits.readMass[t];
        stats.coverageDepth = 0.0;
        stats.coveredLength = 0.0;
        stats.coverageEvenness = 0.0;
        stats.depthSum = 0.0;
        stats.depthSqSum = 0.0;
        if (stats.targetLength == 0) {
            continue;
        }
        // notCov[p] = prod over hits covering p of (1 - gamma); starts at 1 (uncovered).
        // depth[p]  = sum over hits covering p of gamma; the expected read depth at p.
        std::vector<double> notCov(stats.targetLength, 1.0);
        std::vector<double> depth(stats.targetLength, 0.0);
        for (size_t g = byTarget.offset[t]; g < byTarget.offset[t + 1]; ++g) {
            const size_t h = byTarget.hit[g];
            const Matcher::result_t &result = hits.hitResult[h];
            if (result.backtrace.empty() == false) {
                EMCoverage::paintBacktrace(notCov, depth, result.backtrace,
                                           result.dbStartPos, result.dbEndPos,
                                           hits.hitPosterior[h]);
            } else {
                EMCoverage::paintSpan(notCov, depth,
                                      result.dbStartPos, result.dbEndPos,
                                      hits.hitPosterior[h]);
            }
        }
        stats.coveredLength = EMCoverage::expectedCoveredLength(notCov);
        stats.coverageDepth = EMCoverage::meanDepth(depth);
        stats.coverageEvenness = EMCoverage::evenness(depth);
        for (size_t p = 0; p < depth.size(); ++p) {
            stats.depthSum += depth[p];
            stats.depthSqSum += depth[p] * depth[p];
        }
        if (stats.key < ut.units.byKey.size()) {
            const std::vector<EMUnits::UnitInterval> &members = ut.units.byKey[stats.key];   // every member is on one target
            for (size_t i = 0; i < members.size(); ++i) {
                const size_t end = std::min(static_cast<size_t>(members[i].end), depth.size());
                for (size_t p = static_cast<size_t>(members[i].start); p < end; ++p) {
                    ut.memberCovered[members[i].member] += 1.0 - notCov[p];
                    ut.memberDepthSum[members[i].member] += depth[p];
                    ut.memberDepthSqSum[members[i].member] += depth[p] * depth[p];
                }
            }
        }
    }

    // by abundance (read mass)
    std::sort(out.begin(), out.end(), [](const TargetStats &lhs, const TargetStats &rhs) {
        if (lhs.readMass != rhs.readMass) {
            return lhs.readMass > rhs.readMass;
        }
        return lhs.key < rhs.key;
    });
    return out;
}

static double clamp01(double value) {
    return std::max(0.0, std::min(1.0, value));
}

static void convertAbundanceToPercent(std::vector<TargetStats> &stats) {
    double total = 0.0;
    for (size_t i = 0; i < stats.size(); ++i) {
        total += stats[i].abundance;
    }

    for (size_t i = 0; i < stats.size(); ++i) {
        if (total <= 0.0) {
            stats[i].abundance = 0.0;
        } else {
            stats[i].abundance = 100.0 * (stats[i].abundance / total);
        }
    }
}

static const char *headerForKey(DBReader<unsigned int> &headerReader, unsigned int key, unsigned int threadIdx) {
    size_t id = headerReader.getId(key);
    if (id == UINT_MAX) {
        return NULL;
    }
    return headerReader.getData(id, threadIdx);
}

static std::string identifierForKey(DBReader<unsigned int> &headerReader, unsigned int key, unsigned int threadIdx) {
    const char *header = headerForKey(headerReader, key, threadIdx);
    if (header == NULL) {
        return SSTR(key);
    }
    std::string parsed = Util::parseFastaHeader(header);
    return parsed.empty() ? SSTR(key) : parsed;
}

// abundance_pct = read mass of a target (sum of its EM posteriors), scaled to sum to 100 over the targets.
static void writeProteinStats(const std::vector<TargetStats> &stats,
                              DBReader<unsigned int> &targetHeaderReader,
                              const std::string &path) {
    FILE *handle = FileUtil::openFileOrDie(path.c_str(), "w", false);
    fputs("target_key\ttarget_id\tabundance_pct\tcoverage_depth\tbreadth_of_coverage\t"
          "coverage_evenness\tcovered_length\ttarget_length\n", handle);

    for (size_t i = 0; i < stats.size(); ++i) {
        const unsigned int key = stats[i].key;
        const std::string targetId = identifierForKey(targetHeaderReader, key, 0);

        const double coveredLength = stats[i].coveredLength;
        const double breadthOfCoverage = (stats[i].targetLength > 0)
                ? coveredLength / static_cast<double>(stats[i].targetLength)
                : 0.0;

        fprintf(handle, "%u\t%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%u\n",
                key,
                targetId.c_str(),
                stats[i].abundance,
                stats[i].coverageDepth,
                breadthOfCoverage,
                stats[i].coverageEvenness,
                coveredLength,
                stats[i].targetLength);
    }

    fclose(handle);
}

// --target-groups: the target rows summed into one row per group that has at least one hit.
static std::vector<GroupStats> collectGroupStats(const HitData &hits, const std::vector<TargetStats> &targets) {
    const size_t G = hits.groupLength.size();
    std::vector<GroupStats> g(G);
    std::vector<double> depthSum(G, 0.0), depthSqSum(G, 0.0);
    std::vector<char> seen(G, 0);
    for (size_t i = 0; i < G; ++i) {
        g[i].group = static_cast<unsigned int>(i);
        g[i].groupLength = hits.groupLength[i];
        g[i].dbTargets = hits.groupDbTargets[i];
        g[i].hitTargets = 0;
        g[i].readMass = hits.groupMass.empty() ? 0.0 : hits.groupMass[i];
        g[i].abundance = g[i].readMass;
        g[i].coverageDepth = g[i].coveredLength = g[i].coverageEvenness = 0.0;
    }
    for (size_t i = 0; i < targets.size(); ++i) {
        const std::vector<unsigned int>::const_iterator it =
                std::lower_bound(hits.targetKey.begin(), hits.targetKey.end(), targets[i].key);
        const unsigned int grp = hits.targetGroup[static_cast<size_t>(it - hits.targetKey.begin())];
        seen[grp] = 1;
        g[grp].hitTargets += 1;
        g[grp].coveredLength += targets[i].coveredLength;
        depthSum[grp] += targets[i].depthSum;
        depthSqSum[grp] += targets[i].depthSqSum;
    }
    std::vector<GroupStats> out;
    for (size_t i = 0; i < G; ++i) {
        if (!seen[i]) {
            continue;
        }
        const double L = std::max(1.0, g[i].groupLength);
        g[i].coverageDepth = depthSum[i] / L;
        g[i].coverageEvenness = (depthSqSum[i] > 0.0) ? EMCoverage::clampUnit(depthSum[i] * depthSum[i] / (L * depthSqSum[i])) : 0.0;
        out.push_back(g[i]);
    }
    double total = 0.0;
    for (size_t i = 0; i < out.size(); ++i) {
        total += out[i].abundance;
    }
    for (size_t i = 0; i < out.size(); ++i) {
        out[i].abundance = (total <= 0.0) ? 0.0 : 100.0 * out[i].abundance / total;
    }
    std::sort(out.begin(), out.end(), [](const GroupStats &a, const GroupStats &b) {
        if (a.readMass != b.readMass) {
            return a.readMass > b.readMass;
        }
        return a.group < b.group;
    });
    return out;
}

static void writeGroupStats(const std::vector<GroupStats> &stats, const HitData &hits,
                            DBReader<unsigned int> &targetHeaderReader, const std::string &path) {
    FILE *handle = FileUtil::openFileOrDie(path.c_str(), "w", false);
    fputs("group_id\tabundance_pct\tread_mass\tcoverage_depth\tbreadth_of_coverage\tcoverage_evenness\t"
          "covered_length\tgroup_length\ttargets_with_hits\ttargets_in_group\n", handle);
    for (size_t i = 0; i < stats.size(); ++i) {
        const GroupStats &s = stats[i];
        std::string name = hits.groupName[s.group];
        if (name.empty() && hits.groupOwnTarget[s.group] >= 0) {
            name = identifierForKey(targetHeaderReader, hits.targetKey[hits.groupOwnTarget[s.group]], 0);
        }
        const double breadth = (s.groupLength > 0.0) ? s.coveredLength / s.groupLength : 0.0;
        fprintf(handle, "%s\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.0f\t%zu\t%zu\n",
                name.c_str(), s.abundance, s.readMass, s.coverageDepth, breadth, s.coverageEvenness,
                s.coveredLength, s.groupLength, s.hitTargets, s.dbTargets);
    }
    fclose(handle);
}

// a file next to the abundance table: abundance.tsv -> abundance.units.tsv
static std::string besideTable(const std::string &abundanceFile, const std::string &suffix) {
    std::string base = abundanceFile;
    if (base.size() > 4 && base.compare(base.size() - 4, 4, ".tsv") == 0) {
        base.erase(base.size() - 4);
    }
    return base + suffix;
}

// --target-groups: target -> group as in 'mmseqs em' (EMTargetGroups::load, same value), with the
// group length summed over every target of the group in the target DB (hit or not).  A hit target in no
// group is a group of its own.
static void assignTargetGroups(HitData &hits, const std::string &targetDb, const std::string &spec) {
    DBReader<unsigned int> tdb(targetDb.c_str(), (targetDb + ".index").c_str(), 1, DBReader<unsigned int>::USE_INDEX);
    tdb.open(DBReader<unsigned int>::NOSORT);
    unsigned int maxKey = 0;
    const size_t dbTargets = tdb.getSize();
    for (size_t i = 0; i < dbTargets; ++i) {
        maxKey = std::max(maxKey, tdb.getDbKey(i));
    }
    EMTargetGroups::Groups groups = EMTargetGroups::load(targetDb, spec, maxKey);
    const size_t named = groups.names.size();
    hits.groupName = groups.names;
    hits.groupOwnTarget.assign(named, -1);
    hits.groupLength.assign(named, 0.0);
    hits.groupDbTargets.assign(named, 0);
    for (size_t i = 0; i < tdb.getSize(); ++i) {
        const unsigned int key = tdb.getDbKey(i);
        const size_t len = std::max<size_t>(1, tdb.getSeqLen(i));
        const unsigned int g = groups.groupOfKey[key];
        if (g != EMTargetGroups::NONE) {
            hits.groupLength[g] += static_cast<double>(len);
            hits.groupDbTargets[g] += 1;
        }
    }
    tdb.close();
    const size_t T = hits.targetCount();
    hits.targetGroup.assign(T, 0);
    size_t own = 0;
    for (size_t t = 0; t < T; ++t) {
        const unsigned int key = hits.targetKey[t];
        unsigned int g = (key <= maxKey) ? groups.groupOfKey[key] : EMTargetGroups::NONE;
        if (g == EMTargetGroups::NONE) {
            g = static_cast<unsigned int>(hits.groupName.size());
            hits.groupName.push_back("");
            hits.groupOwnTarget.push_back(static_cast<int>(t));
            hits.groupLength.push_back(static_cast<double>(std::max(1u, hits.targetLength[t])));
            hits.groupDbTargets.push_back(1);
            ++own;
        }
        hits.targetGroup[t] = g;
    }
    hits.groupOfKey.swap(groups.groupOfKey);
    Debug(Debug::INFO) << "Groups from " << groups.how << ": " << groups.mapped << " of " << dbTargets
                       << " targets in " << named << " groups; " << own
                       << " hit targets in no group, each reported as its own group.\n";
}

// --unit-file: the units, with the scores that em left next to its output DB
static void loadUnitTable(UnitTable &ut, const std::string &unitFile, const std::string &targetDb, const std::string &emDb) {
    const std::string path = EMUnits::scoreFile(emDb);
    std::ifstream in(path.c_str());
    if (!in) {
        Debug(Debug::ERROR) << path << " is missing. You need to run 'mmseqs em' with the same --unit-file before em-abundance: it scores "
                            << "the units and writes this file next to its output DB (mvdb and cpdb leave it behind).\n";
        EXIT(EXIT_FAILURE);
    }
    ut.units = EMUnits::loadUnits(unitFile, targetDb);
    const size_t R = ut.units.names.size(), M = ut.units.unitOfMember.size();
    std::vector<size_t> members(R, 0);
    for (size_t j = 0; j < M; ++j) {
        ++members[ut.units.unitOfMember[j]];
    }
    std::unordered_map<std::string, uint32_t> unitOfName;
    for (size_t r = 0; r < R; ++r) {
        unitOfName.emplace(ut.units.names[r], static_cast<uint32_t>(r));
    }
    ut.score.resize(R);
    std::string line;
    bool same = std::getline(in, line) && line == EMUnits::UNIT_COLUMNS;
    while (same && std::getline(in, line)) {
        const std::vector<std::string> column = Util::split(line, "\t");
        const std::unordered_map<std::string, uint32_t>::const_iterator it = unitOfName.find(column.empty() ? "" : column[0]);
        same = column.size() == UNIT_SCORE_COLUMNS + 1 && it != unitOfName.end() && ut.score[it->second].empty()
               && column[1 + UNIT_MEMBERS] == SSTR(members[it->second]);
        if (same) {
            ut.score[it->second].assign(column.begin() + 1, column.end());
            ut.order.push_back(it->second);
        }
    }
    if (!same || ut.order.size() != R) {
        Debug(Debug::ERROR) << "The units of " << unitFile << " are not those of " << path << ". Give em-abundance the --unit-file of em.\n";
        EXIT(EXIT_FAILURE);
    }
    ut.removed.assign(R, 0);
    size_t removed = 0;
    for (size_t r = 0; r < R; ++r) {
        ut.removed[r] = EMUnits::removedStatus(ut.column(r, UNIT_STATUS));
        removed += ut.removed[r];
    }
    Debug(Debug::INFO) << removed << " of the " << R << " units were removed by em (--unit-fdr) and are not reported; their scores are in "
                       << path << ".\n";
    ut.unitMass.assign(R, 0.0);
    ut.memberLength.assign(M, 0.0);
    ut.memberCovered.assign(M, 0.0);
    ut.memberDepthSum.assign(M, 0.0);
    ut.memberDepthSqSum.assign(M, 0.0);
    DBReader<unsigned int> tdb(targetDb.c_str(), (targetDb + ".index").c_str(), 1, DBReader<unsigned int>::USE_INDEX);
    tdb.open(DBReader<unsigned int>::NOSORT);
    for (size_t i = 0; i < tdb.getSize(); ++i) {
        const unsigned int key = tdb.getDbKey(i);
        if (key < ut.units.byKey.size()) {
            const std::vector<EMUnits::UnitInterval> &v = ut.units.byKey[key];
            const int len = static_cast<int>(tdb.getSeqLen(i));
            for (size_t k = 0; k < v.size(); ++k) {
                ut.memberLength[v[k].member] = static_cast<double>(std::max(0, std::min(v[k].end, len) - v[k].start));
            }
        }
    }
    tdb.close();
}

static void computeUnitMass(const HitData &hits, UnitTable &ut) {
    std::vector<uint32_t> unitsOfHit;
    for (size_t h = 0; h < hits.hitCount(); ++h) {
        unitsOfHit.clear();
        EMUnits::forUnitIntervals(ut.units, hits.hitResult[h], [&](const EMUnits::UnitInterval &iv) {
            if (std::find(unitsOfHit.begin(), unitsOfHit.end(), iv.unit) == unitsOfHit.end()) {
                unitsOfHit.push_back(iv.unit);
                ut.unitMass[iv.unit] += hits.hitPosterior[h];
            }
        });
    }
}

// --unit-file: one row per unit with reads that em did not remove, by decreasing score.  The coverage columns are those of the group table over
// the members of the unit.
//   group_id      = (--target-groups) the group of its targets, "<n> groups" if they are in several
//   abundance_pct = read mass in percent of the read mass of all targets, like that of the targets and groups.  The units
//                   need not add up to 100: targets can be in no unit or in several
//   members ... unit_status: from em.  reads, identity and score count the reads with their top hit on the unit, read_mass and
//                   the coverage columns the posteriors of all hits
static void writeUnitStats(const HitData &hits, const UnitTable &ut, DBReader<unsigned int> &targetHeaderReader,
                           const std::string &path) {
    const size_t R = ut.units.names.size();
    std::vector<double> length(R, 0.0), covered(R, 0.0), depthSum(R, 0.0), depthSqSum(R, 0.0);
    for (size_t j = 0; j < ut.memberLength.size(); ++j) {
        const uint32_t r = ut.units.unitOfMember[j];
        length[r] += ut.memberLength[j];
        covered[r] += ut.memberCovered[j];
        depthSum[r] += ut.memberDepthSum[j];
        depthSqSum[r] += ut.memberDepthSqSum[j];
    }
    // the groups of a unit; a target in no group is a group of its own (keyed after the named groups)
    std::vector<std::vector<size_t> > groups(R);
    const size_t named = hits.groupName.size();
    if (hits.grouped()) {
        for (size_t key = 0; key < ut.units.byKey.size(); ++key) {
            const unsigned int g = key < hits.groupOfKey.size() ? hits.groupOfKey[key] : EMTargetGroups::NONE;
            for (size_t k = 0; k < ut.units.byKey[key].size(); ++k) {
                groups[ut.units.byKey[key][k].unit].push_back(g == EMTargetGroups::NONE ? named + key : g);
            }
        }
    }
    double total = 0.0;
    for (size_t t = 0; t < hits.readMass.size(); ++t) {
        total += hits.readMass[t];
    }
    FILE *handle = FileUtil::openFileOrDie(path.c_str(), "w", false);
    fprintf(handle, "unit_id\t%sabundance_pct\tread_mass\tcoverage_depth\tbreadth_of_coverage\tcoverage_evenness\tcovered_length\t"
                    "unit_length\tmembers\tmembers_hit\treads\tidentity\tscore\tq_value\tunit_status\n", hits.grouped() ? "group_id\t" : "");
    for (size_t i = 0; i < ut.order.size(); ++i) {
        const uint32_t r = ut.order[i];
        if (ut.removed[r] || ut.column(r, UNIT_READS) == "0") {
            continue;
        }
        fprintf(handle, "%s\t", ut.units.names[r].c_str());
        if (hits.grouped()) {
            std::vector<size_t> &g = groups[r];
            std::sort(g.begin(), g.end());
            g.erase(std::unique(g.begin(), g.end()), g.end());
            const std::string name = g.size() != 1 ? SSTR(g.size()) + " groups"
                                     : g[0] < named ? hits.groupName[g[0]]
                                     : identifierForKey(targetHeaderReader, static_cast<unsigned int>(g[0] - named), 0);
            fprintf(handle, "%s\t", name.c_str());
        }
        const double L = std::max(1.0, length[r]);
        fprintf(handle, "%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.0f", total > 0.0 ? 100.0 * ut.unitMass[r] / total : 0.0,
                ut.unitMass[r], depthSum[r] / L, covered[r] / L,
                depthSqSum[r] > 0.0 ? EMCoverage::clampUnit(depthSum[r] * depthSum[r] / (L * depthSqSum[r])) : 0.0, covered[r], length[r]);
        for (size_t c = 0; c < UNIT_SCORE_COLUMNS; ++c) {
            fprintf(handle, "\t%s", ut.column(r, c).c_str());
        }
        fputc('\n', handle);
    }
    fclose(handle);
}

// The surviving reads with their surviving hits, column 3 = renormalised posterior, best first.
// Deleted reads and reads that had no hit are written as empty entries, so the output holds every
// key of the input DB and `mmseqs convertalis` / `createsubdb` work on it unchanged.
static void writeFilteredDb(ReclassTaxContext &ctx,
                            int dbType,
                            const std::string &outDb,
                            const std::string &outIndex,
                            int threads,
                            bool compress) {
    HitData &hits = ctx.hits;
    const size_t queryCount = hits.queryCount();
    const size_t hitCount = hits.hitCount();
    DBWriter writer(outDb.c_str(), outIndex.c_str(), threads, compress, dbType);
    writer.open();

#pragma omp parallel for schedule(static) num_threads(usableThreads(threads))
    for (size_t h = 0; h < hitCount; ++h) {
        hits.hitResult[h].seqId = static_cast<float>(hits.hitPosterior[h]);
    }

    Debug::Progress progress(queryCount);
#pragma omp parallel num_threads(usableThreads(threads))
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        char buffer[1024 + 32768 * 4];
        std::vector<size_t> order;

#pragma omp for schedule(dynamic, 5)
        for (size_t q = 0; q < queryCount; ++q) {
            progress.updateProgress();
            const size_t begin = hits.queryOffset[q];
            const size_t end = hits.queryOffset[q + 1];
            order.clear();
            for (size_t h = begin; h < end; ++h) {
                order.push_back(h);
            }
            SORT_SERIAL(order.begin(), order.end(), [&hits](size_t lhs, size_t rhs) {
                if (hits.hitPosterior[lhs] != hits.hitPosterior[rhs]) {
                    return hits.hitPosterior[lhs] > hits.hitPosterior[rhs];
                }
                if (hits.hitResult[lhs].score != hits.hitResult[rhs].score) {
                    return hits.hitResult[lhs].score > hits.hitResult[rhs].score;
                }
                return Matcher::compareHits(hits.hitResult[lhs], hits.hitResult[rhs]);
            });
            writer.writeStart(thread_idx);
            for (size_t j = 0; j < order.size(); ++j) {
                // The backtrace was parsed with readCompressed=true.
                size_t len = Matcher::resultToBuffer(buffer, hits.hitResult[order[j]], ctx.hasBacktrace,
                                                     false, ctx.hasOrfPosition, true);
                writer.writeAdd(buffer, len, thread_idx);
            }
            writer.writeEnd(hits.queryKey[q], thread_idx);
        }
    }
    for (size_t i = 0; i < ctx.emptyQueryKey.size(); ++i) {
        writer.writeStart(0);
        writer.writeEnd(ctx.emptyQueryKey[i], 0);
    }
    writer.close();
    Debug(Debug::INFO) << "Alignment DB: " << queryCount << " reads with hits and " << ctx.emptyQueryKey.size()
                       << " reads without a hit written as empty entries.\n";
}

// Expected reads assigned directly to each taxon, kept fractional.

static std::unordered_map<TaxID, double> directCountsFromStats(const std::vector<TargetStats> &stats,
                                                               MappingReader &mapping,
                                                               size_t assignedReads) {
    std::unordered_map<TaxID, double> directCounts;
    directCounts.reserve(stats.size());
    for (size_t i = 0; i < stats.size(); ++i) {
        const TaxID taxId = mapping.lookup(stats[i].key);
        if (taxId == 0) {
            continue;
        }
        directCounts[taxId] += stats[i].abundance * static_cast<double>(assignedReads) / 100.0;
    }
    return directCounts;
}


// Lowest taxon that holds at least the share threshold of a read's posterior: every (taxon, posterior) counts for the taxon
// and for all its ancestors, then the path goes down from the root to the heaviest child while that child holds the share.
// Above 0.5 only one child can.  Follows the tree and not the ranks, so taxa without a rank (strains) are levels as well.
// 0 if no taxon is in the taxonomy.  taxa is sorted; clades is scratch space.
struct CladeMass {
    double mass;
    TaxID parent;
    TaxID heaviest;          // child with the highest mass, 0 = none
    double heaviestMass;
};
static TaxID lowestTaxonWithShare(std::vector<std::pair<TaxID, double> > &taxa, NcbiTaxonomy *taxonomy, double threshold,
                                  std::unordered_map<TaxID, CladeMass> &clades) {
    clades.clear();
    std::sort(taxa.begin(), taxa.end());
    double total = 0.0;
    TaxID root = 0;
    for (size_t i = 0; i < taxa.size();) {
        double mass = 0.0;                          // the hits of one taxon together: one walk to the root
        const TaxID taxId = taxa[i].first;
        for (; i < taxa.size() && taxa[i].first == taxId; ++i) {
            mass += taxa[i].second;
        }
        const TaxonNode *node = taxonomy->taxonNode(taxId, false);
        if (node == NULL) {
            continue;                               // not in the taxonomy
        }
        total += mass;                              // same terms, same order as in every common ancestor: 1.0 is exact
        while (true) {
            const CladeMass empty = { 0.0, node->parentTaxId, 0, 0.0 };
            clades.emplace(node->taxId, empty).first->second.mass += mass;
            root = node->taxId;
            const TaxonNode *parent = node->parentTaxId != node->taxId ? taxonomy->taxonNode(node->parentTaxId, false) : NULL;
            if (parent == NULL) {
                break;
            }
            node = parent;
        }
    }
    for (std::unordered_map<TaxID, CladeMass>::const_iterator it = clades.begin(); it != clades.end(); ++it) {
        const std::unordered_map<TaxID, CladeMass>::iterator parent = clades.find(it->second.parent);
        if (parent == clades.end() || it->second.parent == it->first) {
            continue;
        }
        CladeMass &p = parent->second;
        if (p.heaviest == 0 || it->second.mass > p.heaviestMass || (it->second.mass == p.heaviestMass && it->first < p.heaviest)) {
            p.heaviest = it->first;
            p.heaviestMass = it->second.mass;
        }
    }
    TaxID assigned = root;
    while (assigned != 0) {
        const CladeMass &c = clades.find(assigned)->second;
        if (c.heaviest == 0 || c.heaviestMass < threshold * total) {
            break;
        }
        assigned = c.heaviest;
    }
    return assigned;
}

static std::unordered_map<TaxID, double> directCountsByLca(const HitData &hits,
                                                          MappingReader &mapping,
                                                          NcbiTaxonomy *taxonomy,
                                                          double threshold,
                                                          int threads) {
    const size_t queryCount = hits.queryCount();
    const size_t blocks = std::min<size_t>(SCALAR_REDUCTION_BLOCKS, std::max<size_t>(1, queryCount));
    std::vector<std::unordered_map<TaxID, double> > partial(blocks);
    std::vector<size_t> bounds(blocks + 1, queryCount);
    bounds[0] = 0;
    for (size_t b = 1; b < blocks; ++b) {
        bounds[b] = queryCount * b / blocks;
    }

#pragma omp parallel for schedule(dynamic, 1) num_threads(usableThreads(threads))
    for (size_t b = 0; b < blocks; ++b) {
        std::unordered_map<TaxID, double> &local = partial[b];
        std::vector<std::pair<TaxID, double> > taxa;
        std::unordered_map<TaxID, CladeMass> clades;
        for (size_t q = bounds[b]; q < bounds[b + 1]; ++q) {
            taxa.clear();
            for (size_t h = hits.queryOffset[q]; h < hits.queryOffset[q + 1]; ++h) {
                const TaxID taxId = mapping.lookup(hits.targetKey[hits.hitTarget[h]]);
                if (taxId != 0 && hits.hitPosterior[h] > 0.0) {
                    taxa.push_back(std::make_pair(taxId, hits.hitPosterior[h]));
                }
            }
            const TaxID assigned = lowestTaxonWithShare(taxa, taxonomy, threshold, clades);
            if (assigned != 0) {                    // else falls through to the `U` row
                local[assigned] += 1.0;
            }
        }
    }

    std::unordered_map<TaxID, double> directCounts;
    for (size_t b = 0; b < blocks; ++b) {
        for (std::unordered_map<TaxID, double>::const_iterator it = partial[b].begin(); it != partial[b].end(); ++it) {
            directCounts[it->first] += it->second;
        }
    }
    return directCounts;
}

static std::unordered_map<TaxID, double> cladeCountsFromDirect(const std::unordered_map<TaxID, double> &directCounts,
                                                              NcbiTaxonomy *taxonomy) {
    std::unordered_map<TaxID, double> cladeCounts;
    for (std::unordered_map<TaxID, double>::const_iterator it = directCounts.begin(); it != directCounts.end(); ++it) {
        cladeCounts[it->first] += it->second;
        if (taxonomy->nodeExists(it->first) == false) {
            continue;
        }
        const TaxonNode *node = taxonomy->taxonNode(it->first);
        while (node->parentTaxId != node->taxId && taxonomy->nodeExists(node->parentTaxId)) {
            node = taxonomy->taxonNode(node->parentTaxId);
            cladeCounts[node->taxId] += it->second;
        }
    }
    return cladeCounts;
}

static char rankCodeOf(NcbiTaxonomy *taxonomy, const TaxonNode *node) {
    if (node == NULL) {
        return '-';
    }
    const char *rankStr = taxonomy->getString(node->rankIdx);
    if (rankStr == NULL) {
        return '-';
    }
    std::map<std::string, char>::const_iterator rankIt = NcbiShortRanks.find(std::string(rankStr));
    return (rankIt != NcbiShortRanks.end()) ? rankIt->second : '-';
}

static double lookupCount(const std::unordered_map<TaxID, double> &counts, TaxID taxId) {
    std::unordered_map<TaxID, double>::const_iterator it = counts.find(taxId);
    return (it != counts.end()) ? it->second : 0.0;
}

static void writeKrakenReport(const std::unordered_map<TaxID, double> &directCounts,
                             const std::unordered_map<TaxID, double> &cladeCounts,
                             const std::unordered_map<TaxID, std::vector<TaxID> > &parentToChildren,
                             NcbiTaxonomy *taxonomy,
                             size_t totalReads,
                             const std::string &path) {
    FILE *handle = FileUtil::openFileOrDie(path.c_str(), "w", false);
    const double denom = (totalReads > 0) ? static_cast<double>(totalReads) : 1.0;

    // Unclassified row, so the percentage column sums to 100.
    const double classified = lookupCount(cladeCounts, 1);
    const double unclassified = std::max(0.0, denom - classified);
    fprintf(handle, "%.4f\t%.2f\t%.2f\tU\t0\tunclassified\n",
            100.0 * unclassified / denom, unclassified, unclassified);

    std::vector<TaxID> stack;
    std::vector<int> depthStack;
    stack.push_back(1);
    depthStack.push_back(0);

    while (stack.empty() == false) {
        const TaxID taxId = stack.back();
        stack.pop_back();
        const int depth = depthStack.back();
        depthStack.pop_back();

        const double cladeCount = lookupCount(cladeCounts, taxId);
        if (cladeCount <= 0.0) {
            continue;
        }
        const double directCount = lookupCount(directCounts, taxId);
        const TaxonNode *node = taxonomy->taxonNode(taxId, false);
        const char *name = (node != NULL) ? taxonomy->getString(node->nameIdx) : "unclassified";

        for (int i = 0; i < depth; ++i) {
            fputs("  ", handle);
        }
        fprintf(handle, "%.4f\t%.2f\t%.2f\t%c\t%u\t%s\n",
                100.0 * cladeCount / denom, cladeCount, directCount,
                rankCodeOf(taxonomy, node), static_cast<unsigned int>(taxId), name);

        std::unordered_map<TaxID, std::vector<TaxID> >::const_iterator childIt = parentToChildren.find(taxId);
        if (childIt == parentToChildren.end()) {
            continue;
        }
        std::vector<std::pair<double, TaxID> > children;
        children.reserve(childIt->second.size());
        for (size_t i = 0; i < childIt->second.size(); ++i) {
            const TaxID child = childIt->second[i];
            const double count = lookupCount(cladeCounts, child);
            if (count > 0.0) {
                children.push_back(std::make_pair(count, child));
            }
        }
        std::sort(children.begin(), children.end(), [](const std::pair<double, TaxID> &lhs,
                                                      const std::pair<double, TaxID> &rhs) {
            if (lhs.first != rhs.first) {
                return lhs.first < rhs.first;
            }
            return lhs.second > rhs.second;
        });
        for (size_t i = 0; i < children.size(); ++i) {
            stack.push_back(children[i].second);
            depthStack.push_back(depth + 1);
        }
    }

    fclose(handle);
}

static void writeBrackenReport(const std::unordered_map<TaxID, double> &directCounts,
                              const std::unordered_map<TaxID, double> &cladeCounts,
                              NcbiTaxonomy *taxonomy,
                              size_t totalReads,
                              const std::string &path) {
    FILE *handle = FileUtil::openFileOrDie(path.c_str(), "w", false);
    fputs("name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n", handle);

    const double denom = (totalReads > 0) ? static_cast<double>(totalReads) : 1.0;

    // Sorted output: iterating the hash map directly made the row order differ between
    // runs on identical input, which makes results impossible to diff.
    std::vector<std::pair<double, TaxID> > rows;
    rows.reserve(cladeCounts.size());
    for (std::unordered_map<TaxID, double>::const_iterator it = cladeCounts.begin(); it != cladeCounts.end(); ++it) {
        if (it->second > 0.0) {
            rows.push_back(std::make_pair(it->second, it->first));
        }
    }
    std::sort(rows.begin(), rows.end(), [](const std::pair<double, TaxID> &lhs,
                                          const std::pair<double, TaxID> &rhs) {
        if (lhs.first != rhs.first) {
            return lhs.first > rhs.first;
        }
        return lhs.second < rhs.second;
    });

    for (size_t i = 0; i < rows.size(); ++i) {
        const TaxID taxId = rows[i].second;
        const double cladeCount = rows[i].first;
        const double directCount = lookupCount(directCounts, taxId);
        const TaxonNode *node = taxonomy->taxonNode(taxId, false);
        const char *name = (node != NULL) ? taxonomy->getString(node->nameIdx) : "unclassified";
        fprintf(handle, "%s\t%u\t%c\t%.2f\t%.2f\t%.2f\t%.12g\n",
                name,
                static_cast<unsigned int>(taxId),
                rankCodeOf(taxonomy, node),
                directCount,
                std::max(0.0, cladeCount - directCount),
                cladeCount,
                cladeCount / denom);
    }

    fclose(handle);
}
}

int emabundance(int argc, const char **argv, const Command &command) {
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);

    DBReader<unsigned int> reader(par.db3.c_str(), par.db3Index.c_str(), par.threads,
                                  DBReader<unsigned int>::USE_INDEX | DBReader<unsigned int>::USE_DATA);
    reader.open(DBReader<unsigned int>::LINEAR_ACCCESS);

    const bool withTaxonomy = (par.reclassifyTaxonomy == 1);
    if (withTaxonomy) {
        // fail before loading the alignments: without these files openTaxonomy / MappingReader stop with a bare
        // "file not found" that does not say how to make them
        std::vector<std::string> missing;
        if (!FileUtil::fileExists((par.db2 + "_mapping").c_str())) {
            missing.push_back(par.db2 + "_mapping");
        }
        if (!FileUtil::fileExists((par.db2 + "_taxonomy").c_str())
            && !(FileUtil::fileExists((par.db2 + "_nodes.dmp").c_str())
                 && FileUtil::fileExists((par.db2 + "_names.dmp").c_str())
                 && FileUtil::fileExists((par.db2 + "_merged.dmp").c_str()))) {
            missing.push_back(par.db2 + "_taxonomy");
        }
        if (!missing.empty()) {
            Debug(Debug::ERROR) << "--taxonomy 1 needs the taxonomy of the target DB, but " << missing[0]
                                << (missing.size() > 1 ? " and " + missing[1] + " are" : " is") << " missing.\n"
                                << "You need to run 'mmseqs createtaxdb " << par.db2 << " tmp' before you run em-abundance "
                                << "(or use --taxonomy 0 for the per-target table, which needs no taxonomy).\n";
            EXIT(EXIT_FAILURE);
        }
    }
    UnitTable ut;
    if (!par.emUnitFile.empty()) {
        loadUnitTable(ut, par.emUnitFile, par.db2, par.db3);
    } else if (FileUtil::fileExists(EMUnits::scoreFile(par.db3).c_str())) {
        Debug(Debug::INFO) << "'mmseqs em' scored units (" << EMUnits::scoreFile(par.db3) << "). Give em-abundance the same --unit-file to add "
                           << "them to the output.\n";
    }
    const bool withGroups = !par.emTargetGroups.empty();
    if (withGroups && withTaxonomy) {
        Debug(Debug::ERROR) << "--target-groups (one row per group) and --taxonomy 1 (a taxonomy report) cannot be combined.\n";
        EXIT(EXIT_FAILURE);
    }
    NcbiTaxonomy *taxonomy = NULL;
    MappingReader *mapping = NULL;
    if (withTaxonomy) {
        taxonomy = NcbiTaxonomy::openTaxonomy(par.db2);
        mapping = new MappingReader(par.db2);
    }

    ReclassTaxContext ctx;
    loadAlignmentDb(reader, ctx, par.threads);
    Debug(Debug::INFO) << "Loaded " << ctx.hits.queryCount() << " queries with hits and "
                       << ctx.hits.targetCount() << " unique targets.\n";
    reportInputDiagnostics(ctx);
    if (withGroups) {
        assignTargetGroups(ctx.hits, par.db2, par.emTargetGroups);
    }

    const size_t queryCount = ctx.hits.queryCount();
    Debug(Debug::INFO) << "Computing abundance from read mass...\n";
    computeReadMass(ctx.hits);
    if (ut.active()) {
        computeUnitMass(ctx.hits, ut);
    }
    const TargetHitIndex byTarget = groupHitsByTarget(ctx.hits);

    Debug(Debug::INFO) << "Collecting per-target statistics...\n";
    std::vector<TargetStats> allTargetStats = collectTargetStats(ctx, byTarget, ut, par.threads);
    convertAbundanceToPercent(allTargetStats);

    Debug(Debug::INFO) << "Writing the alignment DB...\n";
    writeFilteredDb(ctx, reader.getDbtype(), par.db4, par.db4Index, par.threads, par.compressed);

    Debug(Debug::INFO) << "Writing output...\n";
    if (withTaxonomy) {
        // The percentage basis is every read in the query DB, not just the reads that got a
        // hit (queryCount). Reads with no hit at all have
        // to be counted somewhere for the report to be comparable with Kraken2/Bracken, and
        // they land in the `U` row.
        DBReader<unsigned int> queryReader(par.db1.c_str(), par.db1Index.c_str(), par.threads,
                                           DBReader<unsigned int>::USE_INDEX);
        queryReader.open(DBReader<unsigned int>::NOSORT);
        const size_t totalReads = queryReader.getSize();
        queryReader.close();
        Debug(Debug::INFO) << totalReads << " reads in the query DB, " << queryCount
                           << " with at least one hit.\n";

        const std::vector<TargetStats> &targetStats = allTargetStats;

        const double lcaPosterior = std::max(0.0, std::min(1.0, par.abundanceLcaPosterior));
        if (lcaPosterior != par.abundanceLcaPosterior) {
            Debug(Debug::WARNING) << "--lca-posterior " << par.abundanceLcaPosterior
                                  << " is outside [0, 1] and was clamped to " << lcaPosterior
                                  << ". It is a cumulative posterior, not a percentage.\n";
        }
        std::unordered_map<TaxID, double> directCounts;
        if (lcaPosterior > 0.0) {
            Debug(Debug::INFO) << "--lca-posterior " << lcaPosterior << ": every read goes to the lowest taxon with at least this "
                               << "share of its posterior.\n";
            directCounts = directCountsByLca(ctx.hits, *mapping, taxonomy, lcaPosterior, par.threads);
        } else {
            directCounts = directCountsFromStats(targetStats, *mapping, queryCount);
        }
        const std::unordered_map<TaxID, double> cladeCounts =
                cladeCountsFromDirect(directCounts, taxonomy);
        const std::unordered_map<TaxID, std::vector<TaxID> > parentToChildren = taxonomy->getParentToChildren();

        writeKrakenReport(directCounts, cladeCounts, parentToChildren, taxonomy, totalReads, par.db5);
        writeBrackenReport(directCounts, cladeCounts, taxonomy, totalReads, par.db5 + ".bracken");
    }
    DBReader<unsigned int> targetHeaderReader((par.db2 + "_h").c_str(), (par.db2 + "_h.index").c_str(), par.threads,
                                              DBReader<unsigned int>::USE_INDEX | DBReader<unsigned int>::USE_DATA);
    targetHeaderReader.open(DBReader<unsigned int>::NOSORT);
    if (!withTaxonomy) {
        if (withGroups) {
            const std::vector<GroupStats> groupStats = collectGroupStats(ctx.hits, allTargetStats);
            Debug(Debug::INFO) << "Writing " << groupStats.size() << " groups (--target-groups) to " << par.db5 << ".\n";
            writeGroupStats(groupStats, ctx.hits, targetHeaderReader, par.db5);
        } else {
            writeProteinStats(allTargetStats, targetHeaderReader, par.db5);
        }
    }
    if (ut.active()) {
        const std::string unitPath = besideTable(par.db5, ".units.tsv");
        Debug(Debug::INFO) << "Writing the units (--unit-file) to " << unitPath << ".\n";
        writeUnitStats(ctx.hits, ut, targetHeaderReader, unitPath);
    }
    targetHeaderReader.close();

    delete mapping;
    delete taxonomy;
    reader.close();
    return EXIT_SUCCESS;
}
