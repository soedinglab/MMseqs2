#include "BacktraceTranslator.h"
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>

#define CHECK(cond) do { if (!(cond)) { std::cerr << "CHECK FAILED at line " << __LINE__ << ": " #cond "\n"; std::exit(EXIT_FAILURE); } } while (0)

const char* binary_name = "test_backtracetranslator";

static Matcher::result_t makeAln(int qStart, int dbStart, unsigned int qLen, unsigned int dbLen, const std::string &bt) {
    int qCons = 0, dbCons = 0;
    for (char c : bt) {
        qCons += (c == 'M' || c == 'I');
        dbCons += (c == 'M' || c == 'D');
    }
    int qEnd = qStart + qCons - 1;
    int dbEnd = dbStart + dbCons - 1;
    float qcov = SmithWaterman::computeCov(qStart, qEnd, qLen);
    float dbcov = SmithWaterman::computeCov(dbStart, dbEnd, dbLen);
    return Matcher::result_t(1, 50, qcov, dbcov, 0.8f, 1e-5, bt.size(), qStart, qEnd, qLen, dbStart, dbEnd, dbLen, bt);
}

static void checkInvariants(const Matcher::result_t &ab, const Matcher::result_t &bc, const Matcher::result_t &ac) {
    CHECK(ac.alnLength == ac.backtrace.size());
    CHECK(ac.qLen == ab.qLen);
    CHECK(ac.dbLen == bc.dbLen);
    if (ac.backtrace.empty()) {
        CHECK(ac.alnLength == 0);
        CHECK(ac.qcov == 0.0f && ac.dbcov == 0.0f);
        return;
    }
    CHECK(ac.backtrace.front() == 'M');
    CHECK(ac.backtrace.back() == 'M');
    CHECK(ac.backtrace.find("ID") == std::string::npos);
    CHECK(ac.backtrace.find("DI") == std::string::npos);
    int qCons = 0, dbCons = 0;
    for (char c : ac.backtrace) {
        CHECK(c == 'M' || c == 'I' || c == 'D');
        qCons += (c == 'M' || c == 'I');
        dbCons += (c == 'M' || c == 'D');
    }
    CHECK(ac.qEndPos - ac.qStartPos + 1 == qCons);
    CHECK(ac.dbEndPos - ac.dbStartPos + 1 == dbCons);
    CHECK(ac.qStartPos >= ab.qStartPos && ac.qEndPos <= ab.qEndPos && ac.qEndPos < static_cast<int>(ac.qLen));
    CHECK(ac.dbStartPos >= bc.dbStartPos && ac.dbEndPos <= bc.dbEndPos && ac.dbEndPos < static_cast<int>(ac.dbLen));

    // Verify compress/uncompress roundtrip (catches any leading gap -> "0M" corruption).
    std::string comp = Matcher::compressAlignment(ac.backtrace);
    std::string uncomp = Matcher::uncompressAlignment(comp);
    CHECK(uncomp == ac.backtrace);

    // Verify exact B-coordinate synchronization for every M pair.
    std::vector<int> aToB(ab.qLen, -1);
    {
        int aPos = ab.qStartPos, bPos = ab.dbStartPos;
        for (char c : ab.backtrace) {
            if (c == 'M') { aToB[aPos++] = bPos++; }
            else if (c == 'I') { aPos++; }
            else { bPos++; }
        }
    }
    std::vector<int> cToB(bc.dbLen, -1);
    {
        int bPos = bc.qStartPos, cPos = bc.dbStartPos;
        for (char c : bc.backtrace) {
            if (c == 'M') { cToB[cPos++] = bPos++; }
            else if (c == 'I') { bPos++; }
            else { cPos++; }
        }
    }
    // Verify exact B-coordinate synchronization at boundaries and after every gap.
    int aPos = ac.qStartPos, cPos = ac.dbStartPos;
    int prevAB = -1, prevCB = -1;
    CHECK(aToB[aPos] >= 0 && aToB[aPos] == cToB[cPos]);
    for (size_t idx = 0; idx < ac.backtrace.size(); ++idx) {
        char c = ac.backtrace[idx];
        if (c == 'M') {
            if (aToB[aPos] >= 0) {
                CHECK(aToB[aPos] > prevAB);
                prevAB = aToB[aPos];
            }
            if (cToB[cPos] >= 0) {
                CHECK(cToB[cPos] > prevCB);
                prevCB = cToB[cPos];
            }
            // Anchored M (first, last, or immediately after a gap) must match exact B residue.
            if (idx == 0 || idx + 1 == ac.backtrace.size() || ac.backtrace[idx - 1] != 'M') {
                CHECK(aToB[aPos] >= 0 && aToB[aPos] == cToB[cPos]);
            }
            aPos++;
            cPos++;
        } else if (c == 'I') {
            aPos++;
        } else {
            cPos++;
        }
    }
}

static void checkCase(BacktraceTranslator &tr, const char *name,
                      const Matcher::result_t &ab, const Matcher::result_t &bc,
                      const std::string &expBt, int expQs, int expQe, int expDs, int expDe) {
    Matcher::result_t ac;
    tr.translateResult(ab, bc, ac);
    checkInvariants(ab, bc, ac);
    if (ac.backtrace != expBt || ac.qStartPos != expQs || ac.qEndPos != expQe ||
        ac.dbStartPos != expDs || ac.dbEndPos != expDe) {
        std::cerr << "FAIL " << name << ": got bt=" << ac.backtrace
                  << " q=[" << ac.qStartPos << "," << ac.qEndPos << "]"
                  << " db=[" << ac.dbStartPos << "," << ac.dbEndPos << "]"
                  << " expected bt=" << expBt
                  << " q=[" << expQs << "," << expQe << "]"
                  << " db=[" << expDs << "," << expDe << "]\n";
        std::exit(EXIT_FAILURE);
    }
}

static std::string randBt(std::mt19937 &rng, int maxA, int maxB) {
    std::uniform_int_distribution<int> lenDist(1, std::min(maxA, maxB));
    std::uniform_int_distribution<int> opDist(0, 9);
    int nOps = lenDist(rng);
    std::string bt = "M";
    int a = 1, b = 1;
    for (int i = 1; i < nOps && a < maxA - 1 && b < maxB - 1; ++i) {
        int r = opDist(rng);
        if (r < 6) { bt.push_back('M'); a++; b++; }
        else if (r < 8) { bt.push_back('I'); a++; }
        else { bt.push_back('D'); b++; }
    }
    if (bt.back() != 'M') {
        bt.push_back('M');
    }
    return bt;
}

int main(int, const char**) {
    BacktraceTranslator translator;

    // 1. Original TestBacktraceTranslator case: (D, D) at col 2
    checkCase(translator, "orig_DD",
              makeAln(0, 0, 10, 15, "MMMDMM"),
              makeAln(2, 0, 15, 20, "MDMMM"),
              "MDDMM", 2, 4, 0, 4);

    // 2. Permanent frame shift test on (D, D)
    checkCase(translator, "DD_frameshift",
              makeAln(0, 0, 9, 10, "MMDMMMMMMM"),
              makeAln(0, 0, 10, 11, "MMDMMMMMMMM"),
              "MMDDMMMMMMM", 0, 8, 0, 10);

    // 3. Double insertion (I, I)
    checkCase(translator, "II_double",
              makeAln(0, 0, 10, 9, "MMIMMMMMMM"),
              makeAln(0, 0, 9, 8, "MMIMMMMMM"),
              "MMIIMMMMMM", 0, 9, 0, 7);

    // 4. (I, M) and (M, D)
    checkCase(translator, "IM_single",
              makeAln(0, 0, 10, 10, "MMIMMM"),
              makeAln(0, 0, 10, 10, "MMMMM"),
              "MMIMMM", 0, 5, 0, 4);
    checkCase(translator, "MD_single",
              makeAln(0, 0, 10, 10, "MMMMM"),
              makeAln(0, 0, 10, 10, "MMDMMM"),
              "MMDMMM", 0, 4, 0, 5);

    // 5. (D, I) cancellation
    checkCase(translator, "DI_cancel",
              makeAln(0, 0, 10, 10, "MMMDMM"),
              makeAln(1, 0, 10, 10, "MMIM"),
              "MMM", 1, 3, 0, 2);

    // 6. Simultaneous insertion (I, D) -> M + leftover I
    checkCase(translator, "ID_simultaneous",
              makeAln(0, 0, 10, 10, "MMIIIMM"),
              makeAln(0, 0, 10, 10, "MMDDMM"),
              "MMMMIMM", 0, 6, 0, 5);

    // 6b. Adjacent DI / ID runs from shifted deletions collapsed into M (zero ID/DI transitions)
    checkCase(translator, "DI_collapse_shifted",
              makeAln(0, 0, 10, 10, "MDMM"),
              makeAln(0, 0, 10, 10, "MMIM"),
              "MMM", 0, 2, 0, 2);
    checkCase(translator, "ID_collapse_multi",
              makeAln(0, 0, 12, 12, "MMIIMMM"),
              makeAln(0, 0, 12, 12, "MMIDMM"),
              "MMMIIMM", 0, 6, 0, 4);

    // 7. Leading gap trimmed (would previously serialize as "0M1D3M")
    checkCase(translator, "leading_D_trim",
              makeAln(0, 0, 6, 7, "MDMMMMM"),
              makeAln(1, 0, 7, 4, "MMMM"),
              "MMM", 1, 3, 1, 3);

    // 8. Trailing gap trimmed + end coordinates rolled back
    checkCase(translator, "trailing_D_trim",
              makeAln(0, 0, 5, 6, "MMMMDM"),
              makeAln(0, 0, 6, 5, "MMMMM"),
              "MMMM", 0, 3, 0, 3);

    // 9. Pre-overlap 'I' in AB and pre-overlap 'D' in BC
    checkCase(translator, "preoverlap_I",
              makeAln(0, 0, 7, 5, "MMIIMMM"),
              makeAln(2, 0, 5, 3, "MMM"),
              "MMM", 4, 6, 0, 2);
    checkCase(translator, "preoverlap_D",
              makeAln(0, 2, 3, 5, "MMM"),
              makeAln(0, 0, 5, 7, "MMDDMMM"),
              "MMM", 0, 2, 4, 6);

    // 10. Non-overlapping and all-cancelled overlaps
    checkCase(translator, "no_overlap",
              makeAln(0, 0, 10, 10, "MMM"),
              makeAln(5, 0, 10, 10, "MMM"),
              "", 0, 0, 0, 0);
    checkCase(translator, "only_DI_overlap",
              makeAln(0, 0, 10, 10, "MDM"),
              makeAln(1, 0, 10, 10, "MIM"),
              "", 0, 0, 0, 0);

    // 11. Randomized fuzzing: 20,000 random valid A-B and B-C local alignments
    std::mt19937 rng(42);
    std::uniform_int_distribution<int> lenDist(5, 40);
    for (int iter = 0; iter < 20000; ++iter) {
        int aLen = lenDist(rng), bLen = lenDist(rng), cLen = lenDist(rng);
        int aStart = std::uniform_int_distribution<int>(0, aLen - 3)(rng);
        int bStart1 = std::uniform_int_distribution<int>(0, bLen - 3)(rng);
        int bStart2 = std::uniform_int_distribution<int>(0, bLen - 3)(rng);
        int cStart = std::uniform_int_distribution<int>(0, cLen - 3)(rng);
        std::string btAB = randBt(rng, aLen - aStart, bLen - bStart1);
        std::string btBC = randBt(rng, bLen - bStart2, cLen - cStart);
        Matcher::result_t ab = makeAln(aStart, bStart1, aLen, bLen, btAB);
        Matcher::result_t bc = makeAln(bStart2, cStart, bLen, cLen, btBC);
        Matcher::result_t ac;
        translator.translateResult(ab, bc, ac);
        checkInvariants(ab, bc, ac);
    }

    Debug(Debug::INFO) << "All BacktraceTranslator tests (12 unit + 20000 fuzz) passed!\n";
    return EXIT_SUCCESS;
}
