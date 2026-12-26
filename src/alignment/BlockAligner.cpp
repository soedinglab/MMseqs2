#include "BlockAligner.h"
#include "Sequence.h"
#include "Util.h"
#include "Parameters.h"
#include "SubstitutionMatrix.h"
#include "EvalueComputation.h"
#include "DistanceCalculator.h"
#include "SwipeAligner.h"
#include "simd.h"

#define MAX_SIZE 4096 //change
#define MIN_SIZE 32

#include <algorithm>
#include <climits>

static const int DIAG_GROUP = 6 * 2 * SSE_VECSIZE_INT;
static const int DIAG_MAX_STEP = 8;
static const int DIAG_MIN_SCORE = -2;
static const int DIAG_BYTE_SATURATED = 127 + DIAG_MIN_SCORE * DIAG_MAX_STEP;
static const int DIAG_WORD_SATURATED = 32767 + DIAG_MIN_SCORE * DIAG_MAX_STEP;
// targets per 16-bit vector
static const int UNGAPPED_VECTOR_LANES = VECSIZE_INT * 2;

BlockAligner::BlockAligner(
    int dbtype,
    BaseMatrix *m, SubstitutionMatrix::FastMatrix* fastMatrix, const SwipeAligner::BiasTable* compBiasTable, EvalueComputation * evaluer,
    bool compBiasCorrection,
    int8_t gapOpen, int8_t gapExtend, size_t memoryLimit, int threads
) : 
    memoryLimit(memoryLimit),
    threadMemory(memoryLimit / threads),
    gaps({gapOpen, gapExtend}),
    compBiasCorrection(compBiasCorrection),
    subMat((SubstitutionMatrix*) m),
    fastMatrix(fastMatrix),
    evaluer(evaluer),
    compBiasTable(compBiasTable) {
    range={MIN_SIZE, MAX_SIZE};
    
    if (Parameters::isEqualDbtype(dbtype, Parameters::DBTYPE_HMM_PROFILE) == false) {
        querySeqType = dbtype;
        matrix = block_new_simple_aamatrix(1, -1);
        for (int aa1 = 0; aa1 < subMat->alphabetSize; aa1++) {
			for (int aa2 = 0; aa2 < subMat->alphabetSize; aa2++) {
				// instead of num2aa, use aa directly
				block_set_aamatrix_num(matrix, aa1, aa2,
								subMat->subMatrix[aa1][aa2]);
			}
		}
    } else {
        Debug(Debug::ERROR) << "blockaligner for profile is not supported yet. \n";
        EXIT(EXIT_FAILURE);
    }
    blockTrace = NULL;
    cigar = NULL;
    diagSubMatrix = new int8_t[subMat->alphabetSize * subMat->alphabetSize];
    for (int a = 0; a < subMat->alphabetSize; a++) {
        for (int b = 0; b < subMat->alphabetSize; b++) {
            diagSubMatrix[a * subMat->alphabetSize + b] = static_cast<int8_t>(std::max(subMat->subMatrix[a][b], static_cast<short>(DIAG_MIN_SCORE)));
        }
    }
    const int vectorSize = VECSIZE_INT * 4;
    diagShuffleScores = new int8_t[subMat->alphabetSize * 2 * vectorSize];
    for (int a = 0; a < subMat->alphabetSize; a++) {
        for (int i = 0; i < 2 * vectorSize; i++) {
            const int b = i % 16 + (i / vectorSize) * 16;
            diagShuffleScores[a * 2 * vectorSize + i] = (b < subMat->alphabetSize) ? diagSubMatrix[a * subMat->alphabetSize + b] : 0;
        }
    }
    isDiagProfileStale = true;
    isDiagWordProfileStale = true;
    hasQueryCompBias = Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_AMINO_ACIDS) && compBiasCorrection;
    const int alphabetSize = subMat->alphabetSize;
    hasUngappedDiagonalTables = alphabetSize * alphabetSize <= 32 && hasQueryCompBias == false;
    if (hasUngappedDiagonalTables) {
        for (int p = 0; p < UNGAPPED_LANES; p++) {
            const int k = p % 16;
            ungappedDiagonalTables.rowOffsets[p] = (k < alphabetSize) ? k * alphabetSize : 0;
            for (int half = 0; half < 2; half++) {
                const int pair = half * 16 + k;
                ungappedDiagonalTables.pairScores[half][p] = static_cast<int8_t>((pair < alphabetSize * alphabetSize) ? subMat->subMatrix[pair / alphabetSize][pair % alphabetSize] ^ 0x80 : 0x80);
            }
            for (int s = 0; s < 4; s++) {
                const int step = 1 << s;
                ungappedDiagonalTables.transposeUp[s][p] = (k & step) ? k - step : k;
                ungappedDiagonalTables.transposeDown[s][p] = (k & step) ? k : k + step;
                ungappedDiagonalTables.transposeMask[s][p] = (k & step) ? -1 : 0;
            }
            for (int group = 0; group < VECSIZE_INT / 4; group++) {
                ungappedDiagonalTables.laneGroupMask[group][p] = (p / 16 == group) ? -1 : 0;
            }
        }
    }
    allocQuery(0);
    allocTarget(0);
}

BlockAligner::~BlockAligner() {
    if (cigar != NULL) {
        block_free_cigar(cigar);
        block_free_aa_trace_xdrop(blockTrace);
    }
    freeQuery();
    freeTarget();
    block_free_aamatrix(matrix);
    delete[] diagSubMatrix;
    delete[] diagShuffleScores;
}

void BlockAligner::allocQuery(size_t length) {
    queryCapacity = length;
    compBiasQuery = NULL;
    query = block_new_padded_aa(length, range.max);
    queryBias = block_new_pos_bias(length, range.max);
    queryRevNumSeq = new int8_t[length]();
    // zero, read even without compBiasCorrection
    queryCompBias = new int16_t[length]();
    queryCompBiasRev = new int16_t[length]();
    diagProfileWord = new int16_t[subMat->alphabetSize * (length + 4 * DIAG_GROUP)];
    diagProfileByte = new int8_t[subMat->alphabetSize * (length + 4 * DIAG_GROUP)];
}

void BlockAligner::freeQuery() {
    block_free_padded_aa(query);
    block_free_pos_bias(queryBias);
    delete[] queryRevNumSeq;
    delete[] queryCompBias;
    delete[] queryCompBiasRev;
    delete[] diagProfileWord;
    delete[] diagProfileByte;
}

// 8 bytes and 3 profile bytes per letter for each query residue
void BlockAligner::resizeQuery(size_t length) {
    if (length <= queryCapacity && (length == queryCapacity || queryCapacity * (8 + 3 * subMat->alphabetSize) <= threadMemory)) {
        return;
    }
    freeQuery();
    allocQuery(length);
}

void BlockAligner::allocTarget(size_t length) {
    targetCapacity = length;
    target = block_new_padded_aa(length, range.max);
    targetBias = block_new_pos_bias(length, range.max);
    targetRevNumSeq = new int8_t[length];
    targetCompBias = new int16_t[length]();
}

void BlockAligner::freeTarget() {
    block_free_padded_aa(target);
    block_free_pos_bias(targetBias);
    delete[] targetRevNumSeq;
    delete[] targetCompBias;
}

// 6 target bytes per target residue
size_t BlockAligner::reservePair(Sequence* currentTarget) {
    size_t bytes = static_cast<size_t>(currentTarget->L) * 6 + block_trace_bytes(queryLength, currentTarget->L, range.max);
    if (bytes > threadMemory) {
        Util::reserveMemory(bytes, memoryLimit);
    } else {
        bytes = 0;
    }
    if (static_cast<size_t>(currentTarget->L) > targetCapacity) {
        freeTarget();
        allocTarget(currentTarget->L);
    }
    return bytes;
}

void BlockAligner::releasePair(size_t bytes) {
    if (bytes == 0) {
        return;
    }
    freeTarget();
    allocTarget(0);
    block_free_cigar(cigar);
    block_free_aa_trace_xdrop(blockTrace);
    blockTrace = block_new_aa_trace_xdrop(0, 0, range.max);
    cigar = block_new_cigar(0, 0);
    Util::releaseMemory(bytes);
}

void BlockAligner::initQuery(Sequence* query){
    if (cigar == NULL) {
        blockTrace = block_new_aa_trace_xdrop(0, 0, range.max);
        cigar = block_new_cigar(0, 0);
    }
    initUngappedQuery(query);
    computeQueryCompBias();
    std::reverse_copy(queryNumSeq, queryNumSeq + queryLength, queryRevNumSeq);
    std::reverse_copy(queryCompBias, queryCompBias + queryLength, queryCompBiasRev);
}

void BlockAligner::initUngappedQuery(Sequence* query) {
    resizeQuery(query->L);
    currentQuery = query;
    querySeq = query->getSeqData();
    queryNumSeq = query->numSequence;
    queryLength = query->L;
    isDiagProfileStale = true;
}

const int16_t* BlockAligner::getQueryCompBias() {
    computeQueryCompBias();
    return queryCompBias;
}

// reuse the bias while the same query is set again
void BlockAligner::computeQueryCompBias() {
    if (compBiasQuery == currentQuery && compBiasQueryKey == currentQuery->getDbKey() && compBiasQueryLength == queryLength) {
        return;
    }
    compBiasQuery = currentQuery;
    compBiasQueryKey = currentQuery->getDbKey();
    compBiasQueryLength = queryLength;
    if (hasQueryCompBias){
        SwipeAligner::computeQueryBias(subMat, currentQuery, true, *compBiasTable, tmpCompBias);
        std::copy(tmpCompBias.begin(), tmpCompBias.end(), queryCompBias);
    } else {
        memset(queryCompBias, 0, queryLength * sizeof(int16_t));
    }
}

template <typename T, int VectorCount = (DIAG_GROUP + VECSIZE_INT * 4 / sizeof(T) - 1) / (VECSIZE_INT * 4 / sizeof(T))>
static void computeDiagonalMaxScores(const T* queryProfile, const unsigned char* dbSequence, size_t profileStride, int j, int dbEnd, T* maxScores) {
    const int vectorSize = VECSIZE_INT * 4 / sizeof(T);
    const int vectorCount = VectorCount;
    simd_int vScore[vectorCount], vMaxScore[vectorCount];
    for (int c = 0; c < vectorCount; c++) {
        vScore[c] = vMaxScore[c] = (sizeof(T) == 1) ? simdi8_set(-128) : simdi16_set(-32768);
    }
    for (; j + DIAG_MAX_STEP <= dbEnd; j += DIAG_MAX_STEP) {
        for (int k = 0; k < DIAG_MAX_STEP; k++) {
            const T* profileRow = queryProfile + dbSequence[j + k] * profileStride + j + k;
            for (int c = 0; c < vectorCount; c++) {
                simd_int vP = simdi_loadu((const simd_int*) (profileRow + c * vectorSize));
                vScore[c] = (sizeof(T) == 1) ? simdi8_adds(vScore[c], vP) : simdi16_adds(vScore[c], vP);
            }
        }
        for (int c = 0; c < vectorCount; c++) {
            vMaxScore[c] = (sizeof(T) == 1) ? simdi8_max(vMaxScore[c], vScore[c]) : simdi16_max(vMaxScore[c], vScore[c]);
        }
    }
    for (; j < dbEnd; j++) {
        const T* profileRow = queryProfile + dbSequence[j] * profileStride + j;
        for (int c = 0; c < vectorCount; c++) {
            simd_int vP = simdi_loadu((const simd_int*) (profileRow + c * vectorSize));
            vScore[c] = (sizeof(T) == 1) ? simdi8_adds(vScore[c], vP) : simdi16_adds(vScore[c], vP);
            vMaxScore[c] = (sizeof(T) == 1) ? simdi8_max(vMaxScore[c], vScore[c]) : simdi16_max(vMaxScore[c], vScore[c]);
        }
    }
    for (int c = 0; c < vectorCount; c++) {
        simdi_storeu((simd_int*) (maxScores + c * vectorSize), vMaxScore[c]);
    }
}

// computeDiagonalMaxScores<int8_t> of two adjacent groups in one pass
static void computeDiagonalMaxScoresTwoGroups(const int8_t* queryProfile, const unsigned char* dbSequence, size_t profileStride, int j, int secondDbEnd, int dbEnd, int8_t* maxScores) {
    const int vectorSize = VECSIZE_INT * 4;
    const int vectorCount = (2 * DIAG_GROUP + vectorSize - 1) / vectorSize;
    simd_int vScore[vectorCount], vMaxScore[vectorCount];
    for (int c = 0; c < vectorCount; c++) {
        vScore[c] = vMaxScore[c] = simdi8_set(-128);
    }
    // an AVX2 vector straddles the two groups at lane 48
    int8_t secondGroupBytes[VECSIZE_INT * 4];
    for (int lane = 0; lane < vectorSize; lane++) {
        secondGroupBytes[lane] = (lane >= DIAG_GROUP % vectorSize) ? -1 : 0;
    }
    simd_int secondGroupMask = simdi_loadu((const simd_int*) secondGroupBytes);
    int secondLastBlockEnd = j + std::max(0, secondDbEnd - j) / DIAG_MAX_STEP * DIAG_MAX_STEP;
    for (; j + DIAG_MAX_STEP <= secondLastBlockEnd; j += DIAG_MAX_STEP) {
        for (int k = 0; k < DIAG_MAX_STEP; k++) {
            const int8_t* profileRow = queryProfile + dbSequence[j + k] * profileStride + j + k;
            for (int c = 0; c < vectorCount; c++) {
                vScore[c] = simdi8_adds(vScore[c], simdi_loadu((const simd_int*) (profileRow + c * vectorSize)));
            }
        }
        for (int c = 0; c < vectorCount; c++) {
            vMaxScore[c] = simdi8_max(vMaxScore[c], vScore[c]);
        }
    }
    for (; j + DIAG_MAX_STEP <= dbEnd; j += DIAG_MAX_STEP) {
        for (int k = 0; k < DIAG_MAX_STEP; k++) {
            const int8_t* profileRow = queryProfile + dbSequence[j + k] * profileStride + j + k;
            for (int c = 0; c < vectorCount; c++) {
                vScore[c] = simdi8_adds(vScore[c], simdi_loadu((const simd_int*) (profileRow + c * vectorSize)));
            }
            for (int c = 0; c < vectorCount; c++) {
                if ((c + 1) * vectorSize <= DIAG_GROUP) {
                    continue;
                }
                simd_int candidate = simdi8_max(vMaxScore[c], vScore[c]);
                vMaxScore[c] = (c * vectorSize < DIAG_GROUP)
                    ? simdi8_blend(vMaxScore[c], candidate, secondGroupMask)
                    : candidate;
            }
        }
        for (int c = 0; c < vectorCount && c * vectorSize < DIAG_GROUP; c++) {
            vMaxScore[c] = simdi8_max(vMaxScore[c], vScore[c]);
        }
    }
    for (; j < dbEnd; j++) {
        const int8_t* profileRow = queryProfile + dbSequence[j] * profileStride + j;
        for (int c = 0; c < vectorCount; c++) {
            vScore[c] = simdi8_adds(vScore[c], simdi_loadu((const simd_int*) (profileRow + c * vectorSize)));
            vMaxScore[c] = simdi8_max(vMaxScore[c], vScore[c]);
        }
    }
    for (int c = 0; c < vectorCount; c++) {
        simdi_storeu((simd_int*) (maxScores + c * vectorSize), vMaxScore[c]);
    }
}

int BlockAligner::computeBestDiagonal(Sequence* currentTarget, int minDiag, int maxDiag) {
    if (isDiagProfileStale) {
        // locals avoid aliasing with the int8_t stores
        const unsigned char* querySeq = queryNumSeq;
        int queryLen = queryLength;
        diagProfileStride = queryLen + 4 * DIAG_GROUP;
        const int vectorSize = VECSIZE_INT * 4;
        const int vectorEnd = queryLen - queryLen % vectorSize;
        const int8_t* shuffleScores = diagShuffleScores;
        int8_t* profile = diagProfileByte + 2 * DIAG_GROUP;
        // shuffle gives 0 for a set high bit
        for (int i = 0; i < vectorEnd; i += vectorSize) {
            const simd_int letters = simdi_loadu((const simd_int*) (querySeq + i));
            const simd_int indexLow = simdui8_adds(letters, simdi8_set(0x70));
            const simd_int indexHigh = simdi8_adds(letters, simdi8_set(-16));
            for (int a = 0; a < subMat->alphabetSize; a++) {
                const simd_int* rowScores = (const simd_int*) (shuffleScores + a * 2 * vectorSize);
                simdi_storeu((simd_int*) (profile + a * diagProfileStride + i),
                             simdi_or(simdi8_shuffle(simdi_loadu(rowScores), indexLow), simdi8_shuffle(simdi_loadu(rowScores + 1), indexHigh)));
            }
        }
        for (int a = 0; a < subMat->alphabetSize; a++) {
            const int8_t* subScores = diagSubMatrix + a * subMat->alphabetSize;
            int8_t* profileRow = diagProfileByte + a * diagProfileStride;
            std::fill(profileRow, profileRow + 2 * DIAG_GROUP, DIAG_MIN_SCORE);
            for (int i = vectorEnd; i < queryLen; i++) {
                profileRow[2 * DIAG_GROUP + i] = subScores[querySeq[i]];
            }
            std::fill(profileRow + 2 * DIAG_GROUP + queryLen, profileRow + diagProfileStride, DIAG_MIN_SCORE);
        }
        isDiagProfileStale = false;
        isDiagWordProfileStale = true;
    }
    const unsigned char* dbSequence = currentTarget->numSequence;
    int dbLength = currentTarget->L;
    int endDiag = std::min(maxDiag + 1, queryLength);
    int64_t maxScore = -1;
    int maxDiagonal = 0;
    int8_t maxScoresByte[2 * DIAG_GROUP + VECSIZE_INT * 4];
    int16_t maxScoresWord[DIAG_GROUP + VECSIZE_INT * 2];
    for (int d0 = std::max(minDiag, -(dbLength - 1)); d0 < endDiag;) {
        // lane k scores query position d0 + j + k against dbSequence[j]
        int dbStart = std::max(0, -(d0 + DIAG_GROUP - 1));
        int dbEnd = std::min(dbLength, queryLength - d0);
        int secondDbStart = std::max(0, -(d0 + 2 * DIAG_GROUP - 1));
        bool twoGroups = (d0 + DIAG_GROUP < endDiag) && ((dbStart - secondDbStart) % DIAG_MAX_STEP == 0);
        if (twoGroups) {
            int secondDbEnd = std::min(dbLength, queryLength - d0 - DIAG_GROUP);
            computeDiagonalMaxScoresTwoGroups(diagProfileByte + 2 * DIAG_GROUP + d0, dbSequence, diagProfileStride, secondDbStart, secondDbEnd, dbEnd, maxScoresByte);
        } else {
            computeDiagonalMaxScores<int8_t>(diagProfileByte + 2 * DIAG_GROUP + d0, dbSequence, diagProfileStride, dbStart, dbEnd, maxScoresByte);
        }
        for (int group = 0; group < (twoGroups ? 2 : 1); group++, d0 += DIAG_GROUP) {
            const int8_t* groupMaxScores = maxScoresByte + group * DIAG_GROUP;
            int diagonalCount = std::min(DIAG_GROUP, endDiag - d0);
            int groupDbBegin = std::max(0, -(d0 + DIAG_GROUP - 1));
            int groupDbEnd = std::min(dbLength, queryLength - d0);
            int8_t groupMaxScore = -128;
            for (int k = 0; k < diagonalCount; k++) {
                groupMaxScore = std::max(groupMaxScore, groupMaxScores[k]);
            }
            // no lane saturated, the first maximum is the best
            if (groupMaxScore < DIAG_BYTE_SATURATED) {
                if (groupMaxScore + 128 > maxScore) {
                    maxScore = groupMaxScore + 128;
                    maxDiagonal = d0 + (std::find(groupMaxScores, groupMaxScores + diagonalCount, groupMaxScore) - groupMaxScores);
                }
                continue;
            }
            // rerun the saturated vectors in 16 bit, at once if several
            const int wordLanes = VECSIZE_INT * 2;
            unsigned int saturatedVectors = 0;
            for (int k = 0; k < diagonalCount; k++) {
                maxScoresWord[k] = groupMaxScores[k] + 128 - 32768;
                if (groupMaxScores[k] >= DIAG_BYTE_SATURATED) {
                    saturatedVectors |= 1u << (k / wordLanes);
                }
            }
            if (isDiagWordProfileStale) {
                std::copy(diagProfileByte, diagProfileByte + subMat->alphabetSize * diagProfileStride, diagProfileWord);
                isDiagWordProfileStale = false;
            }
            if ((saturatedVectors & (saturatedVectors - 1)) != 0) {
                computeDiagonalMaxScores<int16_t>(diagProfileWord + 2 * DIAG_GROUP + d0, dbSequence, diagProfileStride, groupDbBegin, groupDbEnd, maxScoresWord);
                saturatedVectors = 0;
            }
            for (int c = 0; (saturatedVectors >> c) != 0; c++) {
                if ((saturatedVectors >> c) & 1) {
                    computeDiagonalMaxScores<int16_t, 1>(diagProfileWord + 2 * DIAG_GROUP + d0 + c * wordLanes, dbSequence, diagProfileStride,
                                              groupDbBegin, groupDbEnd, maxScoresWord + c * wordLanes);
                }
            }
            for (int k = 0; k < diagonalCount; k++) {
                int64_t score = static_cast<int>(maxScoresWord[k]) + 32768;
                if (maxScoresWord[k] >= DIAG_WORD_SATURATED) {
                    int tailBegin = groupDbBegin + (groupDbEnd - groupDbBegin) / DIAG_MAX_STEP * DIAG_MAX_STEP;
                    int64_t wideScore = 0;
                    score = 0;
                    for (int j = groupDbBegin; j < groupDbEnd; j++) {
                        int queryPos = d0 + k + j;
                        int residueScore = (queryPos < 0 || queryPos >= queryLength)
                            ? DIAG_MIN_SCORE
                            : diagSubMatrix[dbSequence[j] * subMat->alphabetSize + queryNumSeq[queryPos]];
                        wideScore = std::max(static_cast<int64_t>(0), wideScore + residueScore);
                        if ((j - groupDbBegin + 1) % DIAG_MAX_STEP == 0 || j >= tailBegin) {
                            score = std::max(score, wideScore);
                        }
                    }
                }
                if (score > maxScore) {
                    maxScore = score;
                    maxDiagonal = d0 + k;
                }
            }
        }
    }
    return maxDiagonal;
}

template <int VectorCount>
static void ungappedAlignLanes(const int16_t* scores, int length, int16_t* maxScores, int16_t* startPositions, int16_t* endPositions) {
    const simd_int vZero = simdi_setzero();
    const simd_int vOne = simdi16_set(1);
    simd_int vScore[VectorCount], vStart[VectorCount], vMaxScore[VectorCount], vMaxStart[VectorCount], vMaxEnd[VectorCount];
    for (int c = 0; c < VectorCount; c++) {
        vScore[c] = vStart[c] = vMaxScore[c] = vMaxStart[c] = vMaxEnd[c] = vZero;
    }
    simd_int vPosition = vZero;
    for (int j = 0; j < length; j++) {
        simd_int vNextPosition = simdi16_add(vPosition, vOne);
        for (int c = 0; c < VectorCount; c++) {
            vScore[c] = simdi16_adds(vScore[c], simdi_loadu((const simd_int*) (scores + (j * VectorCount + c) * UNGAPPED_VECTOR_LANES)));
            simd_int vIsPositive = simdi16_gt(vScore[c], vZero);
            vScore[c] = simdi16_max(vScore[c], vZero);
            vStart[c] = simdi8_blend(vNextPosition, vStart[c], vIsPositive);
            simd_int vIsNewMax = simdi16_gt(vScore[c], vMaxScore[c]);
            vMaxScore[c] = simdi16_max(vMaxScore[c], vScore[c]);
            vMaxStart[c] = simdi8_blend(vMaxStart[c], vStart[c], vIsNewMax);
            vMaxEnd[c] = simdi8_blend(vMaxEnd[c], vPosition, vIsNewMax);
        }
        vPosition = vNextPosition;
    }
    for (int c = 0; c < VectorCount; c++) {
        simdi_storeu((simd_int*) (maxScores + c * UNGAPPED_VECTOR_LANES), vMaxScore[c]);
        simdi_storeu((simd_int*) (startPositions + c * UNGAPPED_VECTOR_LANES), vMaxStart[c]);
        simdi_storeu((simd_int*) (endPositions + c * UNGAPPED_VECTOR_LANES), vMaxEnd[c]);
    }
}

struct UngappedLane {
    int diagonal;
    int queryStart;
    int targetStart;
    int length;
};

void BlockAligner::ungappedAlignTargets(Sequence** targets, const int* diagonals, size_t count, UngappedAln_res* results, bool isExactDiagonal) {
    computeQueryCompBias();
    UngappedLane lanes[UNGAPPED_LANES];
    int length = 0;
    for (size_t i = 0; i < count; i++) {
        UngappedLane &lane = lanes[i];
        lane.diagonal = static_cast<unsigned short>(diagonals[i]);
        lane.diagonal -= (lane.diagonal < queryLength) ? 0 : 65536;
        lane.queryStart = std::max(lane.diagonal, 0);
        lane.targetStart = std::max(-lane.diagonal, 0);
        lane.length = std::max(0, std::min(queryLength - lane.queryStart, targets[i]->L - lane.targetStart));
        length = std::max(length, lane.length);
    }
    if (count == 0) {
        return;
    }
    int vectorCount = (count > static_cast<size_t>(UNGAPPED_VECTOR_LANES)) ? 2 : 1;
    size_t stride = vectorCount * UNGAPPED_VECTOR_LANES;
    if (laneScores.size() < length * stride) {
        laneScores.resize(length * stride);
    }
    // SHRT_MIN resets a lane past its end, its maximum stays
    std::fill(laneScores.begin(), laneScores.begin() + length * stride, SHRT_MIN);
    for (size_t k = 0; k < count; k++) {
        const UngappedLane &lane = lanes[k];
        const char* laneQuery = querySeq + lane.queryStart;
        const char* laneTarget = targets[k]->getSeqData() + lane.targetStart;
        const int16_t* laneBias = queryCompBias + lane.queryStart;
        for (int j = 0; j < lane.length; j++) {
            laneScores[j * stride + k] = fastMatrix->matrix[static_cast<unsigned char>(laneQuery[j])][static_cast<unsigned char>(laneTarget[j])] + laneBias[j];
        }
    }
    int16_t maxScores[UNGAPPED_LANES], startPositions[UNGAPPED_LANES], endPositions[UNGAPPED_LANES];
    if (vectorCount == 2) {
        ungappedAlignLanes<2>(laneScores.data(), length, maxScores, startPositions, endPositions);
    } else {
        ungappedAlignLanes<1>(laneScores.data(), length, maxScores, startPositions, endPositions);
    }
    for (size_t k = 0; k < count; k++) {
        const UngappedLane &lane = lanes[k];
        if (maxScores[k] == SHRT_MAX) {
            results[k] = ungappedAlign(targets[k], diagonals[k], isExactDiagonal);
            continue;
        }
        DistanceCalculator::LocalAlignment alignment;
        if (maxScores[k] > 0) {
            alignment = DistanceCalculator::LocalAlignment(static_cast<uint16_t>(startPositions[k]), static_cast<uint16_t>(endPositions[k]), maxScores[k]);
            alignment.diagonalLen = lane.length;
            alignment.distToDiagonal = std::abs(lane.diagonal);
            alignment.diagonal = lane.diagonal;
        }
        results[k] = getUngappedAlnRes(targets[k], alignment);
    }
}

// chunk to rescan with the scalar loop
struct UngappedDiagonalChunk {
    int begin;
    int end;
    DistanceCalculator::SubstitutionStartEndState beginState;

    UngappedDiagonalChunk() : begin(0), end(0) {}
};

DistanceCalculator::LocalAlignment BlockAligner::ungappedAlignDiagonal(Sequence* target, int diagonal) {
    if (hasUngappedDiagonalTables == false) {
        return DistanceCalculator::ungappedAlignmentByDiagonal(querySeq, queryLength, target->getSeqData(), target->L,
                                                               diagonal, fastMatrix->matrix, Parameters::RESCORE_MODE_ALIGNMENT,
                                                               compBiasCorrection ? queryCompBias : NULL);
    }
    DistanceCalculator::LocalAlignment alignment;
    unsigned int distance = abs(diagonal);
    alignment.distToDiagonal = distance;
    alignment.diagonal = diagonal;
    if ((diagonal >= 0 && distance >= static_cast<unsigned int>(queryLength)) || (diagonal < 0 && distance >= static_cast<unsigned int>(target->L))) {
        return alignment;
    }
    const int queryStart = std::max(diagonal, 0);
    const int targetStart = std::max(-diagonal, 0);
    const int length = std::min(queryLength - queryStart, target->L - targetStart);
    alignment.diagonalLen = length;
    const char* query = querySeq + queryStart;
    const char* targetSeq = target->getSeqData() + targetStart;
    const char** matrix = fastMatrix->matrix;
    DistanceCalculator::SubstitutionStartEndState state;
    int pos = 0;
    if (length >= UNGAPPED_LANES * 16) {
        const unsigned char* queryNum = queryNumSeq + queryStart;
        const unsigned char* targetNum = target->numSequence + targetStart;
        const simd_int vRowOffsets = simdi_loadu((const simd_int*) ungappedDiagonalTables.rowOffsets);
        const simd_int vPairsLow = simdi_loadu((const simd_int*) ungappedDiagonalTables.pairScores[0]);
        const simd_int vPairsHigh = simdi_loadu((const simd_int*) ungappedDiagonalTables.pairScores[1]);
        const simd_int vFifteen = simdi8_set(15);
        const simd_int vLowByte = simdi16_set(0xff);
        const simd_int vByteOffset = simdi16_set(128);
        const simd_int vZero = simdi_setzero();
        UngappedDiagonalChunk resetChunk;
        UngappedDiagonalChunk maxChunk;
        UngappedDiagonalChunk maxResetChunk;
        while (length - pos >= UNGAPPED_LANES * 16) {
            // 64 * 128 int8 scores fit a 16 bit sum
            const int chunk = std::min(64, (length - pos) / UNGAPPED_LANES) / 16 * 16;
            simd_int vScore[2], vMaxScore[2], vSum[2], vMaxSum[2];
            for (int c = 0; c < 2; c++) {
                vScore[c] = vMaxScore[c] = vSum[c] = vZero;
                vMaxSum[c] = simdi16_set(SHRT_MIN);
            }
            for (int j = 0; j < chunk; j += 16) {
                // window 16*group+k in row k
                simd_int rows[16];
                for (int m = 0; m < 16; m++) {
                    const unsigned char* rowQuery = queryNum + pos + m * chunk + j;
                    const unsigned char* rowTarget = targetNum + pos + m * chunk + j;
                    simd_int vQuery = simdi_loadu((const simd_int*) rowQuery);
                    simd_int vTarget = simdi_loadu((const simd_int*) rowTarget);
                    for (int group = 1; group < VECSIZE_INT / 4; group++) {
                        const simd_int vGroup = simdi_loadu((const simd_int*) ungappedDiagonalTables.laneGroupMask[group]);
                        const int offset = 16 * group * (chunk - 1);
                        vQuery = simdi8_blend(vQuery, simdi_loadu((const simd_int*) (rowQuery + offset)), vGroup);
                        vTarget = simdi8_blend(vTarget, simdi_loadu((const simd_int*) (rowTarget + offset)), vGroup);
                    }
                    simd_int vPair = simdi8_adds(simdi8_shuffle(vRowOffsets, vQuery), vTarget);
                    rows[m] = simdi8_blend(simdi8_shuffle(vPairsLow, vPair), simdi8_shuffle(vPairsHigh, vPair), simdi8_gt(vPair, vFifteen));
                }
                // transpose 16 x 16 bytes per 128 bit lane
                for (int s = 0; s < 4; s++) {
                    const int step = 1 << s;
                    const simd_int vUp = simdi_loadu((const simd_int*) ungappedDiagonalTables.transposeUp[s]);
                    const simd_int vDown = simdi_loadu((const simd_int*) ungappedDiagonalTables.transposeDown[s]);
                    const simd_int vStep = simdi_loadu((const simd_int*) ungappedDiagonalTables.transposeMask[s]);
                    for (int m = 0; m < 16; m++) {
                        if (m & step) {
                            continue;
                        }
                        simd_int vRow = rows[m];
                        rows[m] = simdi8_blend(vRow, simdi8_shuffle(rows[m + step], vUp), vStep);
                        rows[m + step] = simdi8_blend(simdi8_shuffle(vRow, vDown), rows[m + step], vStep);
                    }
                }
                for (int k = 0; k < 16; k++) {
                    // even and odd byte lanes to 16 bit
                    simd_int vCells[2];
                    vCells[0] = simdi16_sub(simdi_and(rows[k], vLowByte), vByteOffset);
                    vCells[1] = simdi16_sub(simdi16_srli(rows[k], 8), vByteOffset);
                    for (int c = 0; c < 2; c++) {
                        vScore[c] = simdi16_max(simdi16_add(vScore[c], vCells[c]), vZero);
                        vMaxScore[c] = simdi16_max(vMaxScore[c], vScore[c]);
                        vSum[c] = simdi16_add(vSum[c], vCells[c]);
                        vMaxSum[c] = simdi16_max(vMaxSum[c], vSum[c]);
                    }
                }
            }
            int16_t scores[UNGAPPED_LANES], maxScores[UNGAPPED_LANES], sums[UNGAPPED_LANES], maxSums[UNGAPPED_LANES];
            for (int c = 0; c < 2; c++) {
                simdi_storeu((simd_int*) (scores + c * UNGAPPED_VECTOR_LANES), vScore[c]);
                simdi_storeu((simd_int*) (maxScores + c * UNGAPPED_VECTOR_LANES), vMaxScore[c]);
                simdi_storeu((simd_int*) (sums + c * UNGAPPED_VECTOR_LANES), vSum[c]);
                simdi_storeu((simd_int*) (maxSums + c * UNGAPPED_VECTOR_LANES), vMaxSum[c]);
            }
            // join the chunks in order
            for (int l = 0; l < UNGAPPED_LANES; l++) {
                const int lane = (l & 1) * UNGAPPED_VECTOR_LANES + (l >> 4) * 8 + ((l & 15) >> 1);
                const int begin = pos + l * chunk;
                const int chunkMaxScore = std::max(static_cast<int>(maxScores[lane]), state.score + maxSums[lane]);
                if (chunkMaxScore > state.maxScore) {
                    maxChunk.begin = begin;
                    maxChunk.end = begin + chunk;
                    maxChunk.beginState = state;
                    maxResetChunk = resetChunk;
                    state.maxScore = chunkMaxScore;
                }
                if (scores[lane] >= state.score + sums[lane]) {
                    // save window containing or following reset
                    resetChunk.begin = begin;
                    resetChunk.end = begin + chunk;
                    resetChunk.beginState = state;
                    resetChunk.beginState.minPos = begin - 1;
                    state.score = scores[lane];
                } else {
                    state.score += sums[lane];
                }
            }
            pos += UNGAPPED_LANES * chunk;
        }
        // get the positions from the scalar loop
        DistanceCalculator::extendSubstitutionStartEndDistance(query, targetSeq, maxResetChunk.begin, maxResetChunk.end, matrix, NULL, maxResetChunk.beginState);
        maxChunk.beginState.minPos = maxResetChunk.beginState.minPos;
        DistanceCalculator::extendSubstitutionStartEndDistance(query, targetSeq, maxChunk.begin, maxChunk.end, matrix, NULL, maxChunk.beginState);
        DistanceCalculator::extendSubstitutionStartEndDistance(query, targetSeq, resetChunk.begin, resetChunk.end, matrix, NULL, resetChunk.beginState);
        state.minPos = resetChunk.beginState.minPos;
        state.maxStartPos = maxChunk.beginState.maxStartPos;
        state.maxEndPos = maxChunk.beginState.maxEndPos;
    }
    DistanceCalculator::extendSubstitutionStartEndDistance(query, targetSeq, pos, length, matrix, NULL, state);
    alignment.startPos = state.maxStartPos;
    alignment.endPos = state.maxEndPos;
    alignment.score = state.maxScore;
    return alignment;
}

BlockAligner::UngappedAln_res BlockAligner::ungappedAlign(
    Sequence* target, int diagonal, bool isExactDiagonal)
{
    computeQueryCompBias();
    DistanceCalculator::LocalAlignment alignment;
    if (isExactDiagonal) {
        DistanceCalculator::LocalAlignment onDiagonal = ungappedAlignDiagonal(target, diagonal);
        if (onDiagonal.score > alignment.score) {
            alignment = onDiagonal;
        }
    } else {
        // as computeUngappedAlignment
        for (unsigned int devisions = 1; devisions <= 1 + static_cast<unsigned int>(target->L) / 32768; devisions++) {
            DistanceCalculator::LocalAlignment onDiagonal = ungappedAlignDiagonal(target, -devisions * 65536 + static_cast<unsigned short>(diagonal));
            if (onDiagonal.score > alignment.score) {
                alignment = onDiagonal;
            }
        }
        for (unsigned int devisions = 0; devisions <= static_cast<unsigned int>(queryLength) / 65536; devisions++) {
            DistanceCalculator::LocalAlignment onDiagonal = ungappedAlignDiagonal(target, devisions * 65536 + static_cast<unsigned short>(diagonal));
            if (onDiagonal.score > alignment.score) {
                alignment = onDiagonal;
            }
        }
    }
    return getUngappedAlnRes(target, alignment);
}

BlockAligner::UngappedAln_res BlockAligner::getUngappedAlnRes(Sequence* target, const DistanceCalculator::LocalAlignment& alignment) {
    unsigned int distanceToDiagonal = alignment.distToDiagonal;
    int ungappedDiagonal = alignment.diagonal;
    int distance = alignment.score;

    int qUngappedStartPos, qUngappedEndPos, tUngappedStartPos, tUngappedEndPos;
    if (ungappedDiagonal >= 0) {
        qUngappedStartPos = alignment.startPos + distanceToDiagonal;
        qUngappedEndPos = alignment.endPos + distanceToDiagonal;
        tUngappedStartPos = alignment.startPos;
        tUngappedEndPos = alignment.endPos;
    } else {
        qUngappedStartPos = alignment.startPos;
        qUngappedEndPos = alignment.endPos;
        tUngappedStartPos = alignment.startPos + distanceToDiagonal;
        tUngappedEndPos = alignment.endPos + distanceToDiagonal;
    }

    //check ungapped criteria
    double evalue = evaluer->computeEvalue(alignment.score, currentQuery->L);
    int bitScore = static_cast<int>(evaluer->computeBitScore(distance) + 0.5);
    int alnLen = (qUngappedEndPos - qUngappedStartPos) + 1;

    float qCov = SmithWaterman::computeCov(qUngappedStartPos, qUngappedEndPos , queryLength);
    float tCov = SmithWaterman::computeCov(tUngappedStartPos, tUngappedEndPos , target->L);
    
    return UngappedAln_res(
        bitScore,
        qCov,
        tCov,
        evalue, 
        alnLen,
        qUngappedStartPos,
        tUngappedStartPos,
        qUngappedEndPos,
        tUngappedEndPos,
        alignment.diagonalLen,
        alignment.score,
        alignment.diagonal
    );
}

s_align BlockAligner::gappedLocalAlignForward(
    Sequence* currentTarget,
    int qIdx, int tIdx,
    Cigar* cigar, int32_t x_drop
) {
    s_align local_aln = {};

    AlignResult res;
    res.score = -1000000000;
    const unsigned char* qNum = currentQuery->numSequence;
    const unsigned char* tNum = currentTarget->numSequence;
    size_t qLen = currentQuery->L;
    size_t tLen = currentTarget->L;

    // forwards alignment starting at (qIdx, tIdx)
    int fqueryAlnLen = qLen - qIdx;
    int fqueryStartPos = qIdx;
    int ftargetAlnLen = tLen - tIdx;
    int ftargetStartPos = tIdx;
    block_set_bytes_padded_aa_numsequence(query, (uint8_t*)(qNum + fqueryStartPos), fqueryAlnLen, range.max);
    block_set_bytes_padded_aa_numsequence(target, (uint8_t*)(tNum + ftargetStartPos), ftargetAlnLen, range.max);
    
    // PosBias
    block_set_pos_bias(queryBias, queryCompBias + fqueryStartPos, fqueryAlnLen);
    block_set_pos_bias(targetBias, targetCompBias + ftargetStartPos, ftargetAlnLen);

    block_align_aa_trace_xdrop_posbias(blockTrace, query, queryBias, target, targetBias, matrix, gaps, range, x_drop);
    res = block_res_aa_trace_xdrop(blockTrace);

    // a failed x-drop yields SIZE_MAX indices, so validate before tracing back from an invalid cell
    if (res.query_idx == SIZE_MAX || res.reference_idx == SIZE_MAX
        || res.query_idx == 0 || res.reference_idx == 0) {
        local_aln.score1 = 0.0f;
        local_aln.qCov = 0.0f;
        local_aln.tCov = 0.0f;
        local_aln.evalue = -1.0f; // failure marker; caller must not read the (unwritten) CIGAR
        return local_aln;
    }

    block_cigar_aa_trace_xdrop(blockTrace, res.query_idx, res.reference_idx, cigar);
    if (block_len_cigar(cigar) == 0) { // invalid trace
        local_aln.score1 = 0.0f;
        local_aln.qCov = 0.0f;
        local_aln.tCov = 0.0f;
        local_aln.evalue = -1.0f;
        return local_aln;
    }

    // res.query_idx / res.reference_idx are counts, so the last aligned index is start + count - 1
    local_aln.qEndPos1 = qIdx + res.query_idx - 1;
    local_aln.dbEndPos1 = tIdx + res.reference_idx - 1;
    local_aln.score1 = res.score;

    return local_aln;
}

// note: traceback cigar string will be reversed, but UngappedAln_res will contain correct start and end positions
s_align BlockAligner::gappedLocalAlignBackward(
    Sequence* currentTarget,
    int qIdx, int tIdx,
    Cigar* cigar, int32_t x_drop
) {
    s_align local_aln = {};

    AlignResult res;
    res.score = -1000000000;
    size_t qLen = currentQuery->L;
    size_t tLen = currentTarget->L;
    
    const unsigned char* tNum = currentTarget->numSequence;
    // reversed alignment starting at the max score location from forwards alignment
    int fqueryAlnLen = qIdx +1;
    int fqueryStartPos = qLen - fqueryAlnLen;
    int ftargetAlnLen = tIdx +1;
    int ftargetStartPos = tLen - ftargetAlnLen;
	std::reverse_copy(tNum, tNum + tLen, targetRevNumSeq);

    block_set_bytes_padded_aa_numsequence(query, (uint8_t*)(queryRevNumSeq + fqueryStartPos), fqueryAlnLen, range.max);
    block_set_bytes_padded_aa_numsequence(target, (uint8_t*)(targetRevNumSeq + ftargetStartPos), ftargetAlnLen, range.max);
    
    //PosBias
    block_set_pos_bias(queryBias, queryCompBiasRev + fqueryStartPos, fqueryAlnLen);
    block_set_pos_bias(targetBias, targetCompBias + ftargetStartPos, ftargetAlnLen);

    block_align_aa_trace_xdrop_posbias(blockTrace, query, queryBias, target, targetBias, matrix, gaps, range, x_drop);
    res = block_res_aa_trace_xdrop(blockTrace);
    if (res.query_idx == SIZE_MAX || res.reference_idx == SIZE_MAX
        || res.query_idx == 0 || res.reference_idx == 0) {
        local_aln.score1 = 0.0f;
        local_aln.qCov = 0.0f;
        local_aln.tCov = 0.0f;
        local_aln.evalue = -1.0f; // failure marker; caller must not read the (unwritten) CIGAR
        return local_aln;
    }

    block_cigar_aa_trace_xdrop(blockTrace, res.query_idx, res.reference_idx, cigar);
    if (block_len_cigar(cigar) == 0) { // invalid trace
        local_aln.score1 = 0.0f;
        local_aln.qCov = 0.0f;
        local_aln.tCov = 0.0f;
        local_aln.evalue = -1.0f;
        return local_aln;
    }
    local_aln.score1 = res.score;
    return local_aln;
}


s_align
BlockAligner::bandedalignForward(
    Sequence* currentTarget,
    size_t qIdx,
    size_t tIdx,
    std::string& backtrace,
    int xdrop
) {
    //forward
    size_t pairBytes = reservePair(currentTarget);
    s_align local_aln = gappedLocalAlignForward(currentTarget, qIdx, tIdx, cigar, xdrop);
    // Forward failed: the CIGAR was not (re)written, so do not walk it (it would be stale).
    if (local_aln.evalue < 0) {
        releasePair(pairBytes);
        return local_aln;
    }

    int aaIds = 0;
    size_t cigarLength = block_len_cigar(cigar);
    int queryPos = 0;
    int targetPos = 0;
    const char* qNum = getIdentitySeq(currentQuery);
    const char* tNum = getIdentitySeq(currentTarget);
    int queryStartPos = qIdx;
    int targetStartPos = tIdx;
    // Note: 'M' signals either a match or mismatch
    for (size_t c = 0; c < cigarLength; c++) {
        OpLen o = block_get_cigar(cigar, c);
        if(o.op == 1){
            for(size_t j = 0; j < o.len; j++){
                // change traceback with int not char
                if(qNum[queryStartPos + j + queryPos] == tNum[targetStartPos + j + targetPos]){
                    aaIds++;
                }
            }
            queryPos += o.len;
            targetPos += o.len;
            backtrace.append(o.len,'M');
        }else if(o.op == 4){
            queryPos += o.len;
            backtrace.append(o.len,'I');
        }else if(o.op == 5){
            targetPos += o.len;
            backtrace.append(o.len,'D');
        }
    }
    releasePair(pairBytes);

    local_aln.qEndPos1 = qIdx + queryPos -1;
    local_aln.dbEndPos1 = tIdx + targetPos -1;
    if (cigarLength ==0){
        local_aln.qEndPos1 = qIdx;
        local_aln.dbEndPos1 = tIdx;
    }
    local_aln.score2 = 0;
    local_aln.ref_end2 = -1;
    local_aln.identicalAACnt = aaIds;
    return local_aln;
}

s_align
BlockAligner::bandedalignBackward(
    Sequence* currentTarget,
    size_t qIdx,
    size_t tIdx,
    std::string& backtrace,
    int xdrop
) {
    //Backward
    size_t pairBytes = reservePair(currentTarget);
    s_align local_aln = gappedLocalAlignBackward(currentTarget, qIdx, tIdx, cigar, xdrop);
    // Backward failed: the CIGAR was not (re)written, so do not walk it (it would be stale).
    if (local_aln.evalue < 0) {
        releasePair(pairBytes);
        return local_aln;
    }

    int aaIds = 0;
    size_t cigarLength = block_len_cigar(cigar);
    int queryPos = 0;
    int targetPos = 0;
    int queryStartPos = qIdx;
    int targetStartPos = tIdx;
    const char* qNum = getIdentitySeq(currentQuery);
    const char* tNum = getIdentitySeq(currentTarget);

    for (size_t c = 0; c < cigarLength; c++) {
        OpLen o = block_get_cigar(cigar, c);
        if(o.op == 1){
            for(size_t j = 0; j < o.len; j++){
                // change traceback with int not char
                if(qNum[-queryPos - j + queryStartPos] == tNum[-targetPos - j + targetStartPos]){
                    aaIds++;
                }
            }
            queryPos += o.len;
            targetPos += o.len;
            backtrace.append(o.len,'M');
        }else if(o.op == 4){
            queryPos += o.len;
            backtrace.append(o.len,'I');
        }else if(o.op == 5){
            targetPos += o.len;
            backtrace.append(o.len,'D');
        }
    }
    releasePair(pairBytes);

    std::reverse(backtrace.begin(), backtrace.end());
    
    local_aln.qStartPos1 = (qIdx + 1) - queryPos;
	local_aln.dbStartPos1 = (tIdx + 1) - targetPos;
    if (cigarLength ==0){
        local_aln.qStartPos1 = qIdx;
        local_aln.dbStartPos1 = tIdx;
    }
    local_aln.score2 = 0;
    local_aln.ref_end2 = -1;
    local_aln.identicalAACnt = aaIds;
    return local_aln;
}


s_align
BlockAligner::bandedalign(
    Sequence* currentTarget,
    size_t qIdx,
    size_t tIdx,
    std::string& backtrace,
    int xdrop,
    float covThr,
    int covMode
) {
    //Forward
    s_align local_aln = {};   // zero every field so failure returns never expose garbage (e.g. identicalAACnt)
    std::string backtrace_forward;
    s_align local_aln_Forward = bandedalignForward(currentTarget, qIdx, tIdx, backtrace_forward, xdrop);
    if (local_aln_Forward.evalue < 0) {   // forward extension failed
        local_aln.evalue = -1.0f;
        return local_aln;
    }
    float tmpqcov = SmithWaterman::computeCov(0, local_aln_Forward.qEndPos1, currentQuery->L);
    float tmptcov = SmithWaterman::computeCov(0, local_aln_Forward.dbEndPos1, currentTarget->L);
    bool hasCov = Util::hasCoverage(covThr, covMode, tmpqcov, tmptcov);
    if (!hasCov) {
        local_aln.score1 = 0.0f;
        local_aln.qCov = 0.0f;
        local_aln.tCov = 0.0f;
        local_aln.evalue = -1.0f; // this should avoid that the hit is added
        return local_aln;
    }

    //Backward
    s_align local_aln_Backward = {};
    std::string backtrace_backward;
    const bool backwardStitched = (qIdx > 0 && tIdx > 0);
    if (qIdx > 0 && tIdx > 0) {
        local_aln_Backward = bandedalignBackward(currentTarget, qIdx, tIdx, backtrace_backward, xdrop);

    } else {
        local_aln_Backward.qStartPos1 = qIdx;
        local_aln_Backward.dbStartPos1 = tIdx;
        local_aln_Backward.score1 = 0;
        local_aln_Backward.identicalAACnt = 0;
    }
    if (backwardStitched && local_aln_Backward.evalue < 0) {   // backward extension failed
        local_aln.evalue = -1.0f;
        return local_aln;
    }

    if (backtrace_backward.empty() == false && backtrace_backward.back() != 'M') {
        local_aln.score1 = 0.0f;
        local_aln.qCov = 0.0f;
        local_aln.tCov = 0.0f;
        local_aln.evalue = -1.0f; // this should avoid that the hit is added
        return local_aln;
    }
    if (backtrace_forward.empty() == false && backtrace_forward.front() != 'M') {
        local_aln.score1 = 0.0f;
        local_aln.qCov = 0.0f;
        local_aln.tCov = 0.0f;
        local_aln.evalue = -1.0f; // this should avoid that the hit is added
        return local_aln;
    }
    
    //combine backtrace
    if (backtrace_backward.empty() == false){
        backtrace = backtrace_backward;
        backtrace.pop_back(); // remove last character to avoid double counting the position at (qIdx, tIdx)
    }
    backtrace.append(backtrace_forward);
    
    local_aln.qStartPos1 = local_aln_Backward.qStartPos1;
    local_aln.dbStartPos1 = local_aln_Backward.dbStartPos1;
    local_aln.qEndPos1 = local_aln_Forward.qEndPos1;
    local_aln.dbEndPos1 = local_aln_Forward.dbEndPos1;
    // Keep the raw (pre-bitscore) score signed while stitching; seedScore can be negative.
    int rawScore = static_cast<int>(local_aln_Forward.score1) + static_cast<int>(local_aln_Backward.score1);
    local_aln.identicalAACnt = local_aln_Forward.identicalAACnt + local_aln_Backward.identicalAACnt;
    if (backwardStitched) {
        // Seed cell is counted by both forward and backward extensions; subtract one copy.
        const int seedScore = subMat->subMatrix[currentQuery->numSequence[qIdx]][currentTarget->numSequence[tIdx]]
                            + (compBiasCorrection ? queryCompBias[qIdx] : 0);
        rawScore -= seedScore;
        local_aln.identicalAACnt -= 1;
    }
    
    float qcov = SmithWaterman::computeCov(local_aln.qStartPos1, local_aln.qEndPos1, currentQuery->L);
    float tcov = SmithWaterman::computeCov(local_aln.dbStartPos1, local_aln.dbEndPos1, currentTarget->L);
    double evalue = evaluer->computeEvalue(rawScore, currentQuery->L);
    int bitScore = static_cast<int>(evaluer->computeBitScore(rawScore) + 0.5);
    
    local_aln.qCov = qcov;
    local_aln.tCov = tcov;
    local_aln.evalue = evalue;
    local_aln.score1 = bitScore;

    local_aln.score2 = 0;
    local_aln.ref_end2 = -1;
    return local_aln;
}
