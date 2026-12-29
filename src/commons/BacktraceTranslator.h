#ifndef BACKTRACE_TRANSLATOR_H
#define BACKTRACE_TRANSLATOR_H

#include "Matcher.h"

class BacktraceTranslator {
public:
    BacktraceTranslator() {
        // (AB state, BC state) -> (AC state, increment in AB cigar, increment in BC cigar)
        // AB consumes B on M and D (not I); BC consumes B on M and I (not D).
        // State 'B' denotes simultaneous insertion in A and C at the same gap in B (I + D).
        transitions[M][M] = Transition('M', 1, 1);
        transitions[I][M] = Transition('I', 1, 0);
        transitions[D][M] = Transition('D', 1, 1);

        transitions[M][D] = Transition('D', 0, 1);
        transitions[I][D] = Transition('B', 1, 1);
        transitions[D][D] = Transition('D', 0, 1);

        transitions[M][I] = Transition('I', 1, 1);
        transitions[I][I] = Transition('I', 1, 0);
        transitions[D][I] = Transition('\0', 1, 1);
    }

    /* translateResult takes pairwise alignments AB (resultAB) and BC (resultBC)
     * to infer a transitive local alignment AC (resultAC) synchronized on B.
     * If bCols != NULL, records the B residue index for each column of resultAC (-1 for gaps/collapsed ID/DI). */
    void translateResult(const Matcher::result_t& resultAB, const Matcher::result_t& resultBC, Matcher::result_t& resultAC,
                         std::vector<int> *bCols = NULL) {
        resultAC.backtrace.clear();
        if (bCols != NULL) {
            bCols->clear();
        }
        resultAC.dbKey = resultBC.dbKey;
        resultAC.score = resultBC.score;
        resultAC.seqId = resultBC.seqId;
        resultAC.eval = resultBC.eval;
        resultAC.qLen = resultAB.qLen;
        resultAC.dbLen = resultBC.dbLen;

        resultAC.qStartPos = 0;
        resultAC.qEndPos = 0;
        resultAC.dbStartPos = 0;
        resultAC.dbEndPos = 0;
        resultAC.alnLength = 0;
        resultAC.qcov = 0.0f;
        resultAC.dbcov = 0.0f;
        if (resultAB.backtrace.empty() || resultBC.backtrace.empty() ||
            resultAB.dbEndPos < resultBC.qStartPos || resultBC.qEndPos < resultAB.dbStartPos) {
            return;
        }

        int startBab = resultAB.dbStartPos;
        int startBbc = resultBC.qStartPos;
        int startAac = resultAB.qStartPos;
        int startCac = resultBC.dbStartPos;
        int offsetBab = 0;
        int offsetBbc = 0;
        const int backtraceABSize = static_cast<int>(resultAB.backtrace.size());
        const int backtraceBCSize = static_cast<int>(resultBC.backtrace.size());
        int bCur = std::max(startBab, startBbc);

        // Align starting positions on B and skip any pre-overlap insertions into A or C.
        if (startBab < startBbc) {
            int distanceInB = startBbc - startBab;
            int bOffset = 0;
            while (bOffset < distanceInB && offsetBab < backtraceABSize) {
                char c = resultAB.backtrace[offsetBab];
                bOffset += (c == 'M' || c == 'D');
                startAac += (c == 'M' || c == 'I');
                offsetBab++;
            }
            while (offsetBab < backtraceABSize && resultAB.backtrace[offsetBab] == 'I') {
                startAac++;
                offsetBab++;
            }
        } else if (startBab > startBbc) {
            int distanceInB = startBab - startBbc;
            int bOffset = 0;
            while (bOffset < distanceInB && offsetBbc < backtraceBCSize) {
                char c = resultBC.backtrace[offsetBbc];
                bOffset += (c == 'M' || c == 'I');
                startCac += (c == 'M' || c == 'D');
                offsetBbc++;
            }
            while (offsetBbc < backtraceBCSize && resultBC.backtrace[offsetBbc] == 'D') {
                startCac++;
                offsetBbc++;
            }
        }

        unsigned int qAlnLength = 0;
        unsigned int dbAlnLength = 0;
        unsigned int pendingI = 0;
        unsigned int pendingD = 0;
        while (offsetBab < backtraceABSize && offsetBbc < backtraceBCSize) {
            State ab = mapState(resultAB.backtrace[offsetBab]);
            State bc = mapState(resultBC.backtrace[offsetBbc]);
            const Transition &t = transitions[ab][bc];
            if (t.state == 'I') {
                pendingI++;
            } else if (t.state == 'D') {
                pendingD++;
            } else if (t.state == 'B') {
                pendingI++;
                pendingD++;
            } else if (t.state == 'M') {
                if (resultAC.backtrace.empty()) {
                    // Trim leading gaps before the first matched B residue.
                    startAac += static_cast<int>(pendingI);
                    startCac += static_cast<int>(pendingD);
                } else if (pendingI > 0 || pendingD > 0) {
                    // Collapse interior ID/DI gap runs into min(I, D) M's + remaining single-sided gaps.
                    unsigned int pairedM = std::min(pendingI, pendingD);
                    if (pairedM > 0) {
                        resultAC.backtrace.append(pairedM, 'M');
                    }
                    if (pendingI > pairedM) {
                        resultAC.backtrace.append(pendingI - pairedM, 'I');
                    } else if (pendingD > pairedM) {
                        resultAC.backtrace.append(pendingD - pairedM, 'D');
                    }
                    if (bCols != NULL) {
                        bCols->insert(bCols->end(), std::max(pendingI, pendingD), -1);
                    }
                    qAlnLength += pendingI;
                    dbAlnLength += pendingD;
                }
                pendingI = 0;
                pendingD = 0;
                resultAC.backtrace.push_back('M');
                if (bCols != NULL) {
                    bCols->push_back(bCur);
                }
                qAlnLength++;
                dbAlnLength++;
            }
            if (bCols != NULL) {
                char cab = resultAB.backtrace[offsetBab];
                char cbc = resultBC.backtrace[offsetBbc];
                if ((t.incAB && (cab == 'M' || cab == 'D')) || (t.incBC && (cbc == 'M' || cbc == 'I'))) {
                    bCur++;
                }
            }
            offsetBab += t.incAB;
            offsetBbc += t.incBC;
        }

        // Any remaining pendingI/pendingD are trailing gaps after the last 'M' and are trimmed.
        resultAC.alnLength = static_cast<unsigned int>(resultAC.backtrace.size());
        if (resultAC.alnLength > 0) {
            resultAC.qStartPos = startAac;
            resultAC.qEndPos = startAac + static_cast<int>(qAlnLength) - 1;
            resultAC.dbStartPos = startCac;
            resultAC.dbEndPos = startCac + static_cast<int>(dbAlnLength) - 1;
            resultAC.qcov = SmithWaterman::computeCov(resultAC.qStartPos, resultAC.qEndPos, resultAC.qLen);
            resultAC.dbcov = SmithWaterman::computeCov(resultAC.dbStartPos, resultAC.dbEndPos, resultAC.dbLen);
        }
    }

private:
    struct Transition {
        char state;
        unsigned char incAB;
        unsigned char incBC;
        Transition() : state('\0'), incAB(0), incBC(0) {}
        Transition(char s, unsigned char ab, unsigned char bc) : state(s), incAB(ab), incBC(bc) {}
    };

    Transition transitions[3][3];

    enum State {
        M = 0,
        I,
        D
    };

    State mapState(char state) {
        if (state == 'M') {
            return M;
        } else if (state == 'I') {
            return I;
        } else if (state == 'D') {
            return D;
        } else {
            Debug(Debug::ERROR) << "Invalid alignment state.\n";
            EXIT(EXIT_FAILURE);
        }
    }
};

#endif
