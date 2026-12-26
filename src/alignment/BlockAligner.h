#ifndef BLOCKALIGNER_H
#define BLOCKALIGNER_H

#include "block_aligner.h"
#include "StripedSmithWaterman.h"
#include "SwipeAligner.h"
#include "DistanceCalculator.h"

class EvalueComputation;

class BlockAligner {
public:
    BlockAligner(
        int dbtype,
        BaseMatrix *m, SubstitutionMatrix::FastMatrix* fastMatrix, const SwipeAligner::BiasTable* compBiasTable, EvalueComputation * evaluer,
        bool compBiasCorrection,
        int8_t gapOpen, int8_t gapExtend, size_t memoryLimit, int threads
    );

    ~BlockAligner();

    void initQuery(Sequence* query);
    void initUngappedQuery(Sequence* query);
    const int16_t* getQueryCompBias();
    // nucleotides compare codes, letters may be IUPAC
    static const char* getIdentitySeq(Sequence* sequence) {
        return Parameters::isEqualDbtype(sequence->getSeqType(), Parameters::DBTYPE_NUCLEOTIDES) ? reinterpret_cast<const char*>(sequence->numSequence) : sequence->getSeqData();
    }

    typedef struct UngappedAln_res {
        int bitScore;
        float qcov;
        float tcov;
        double eval;
        int alnLen;
        int qStart;
        int tStart;
        int qEnd;
        int tEnd;
        int diagonalLen;
        int score;
        int diagonal;
        UngappedAln_res() : bitScore(0), qcov(0), tcov(0), eval(0), alnLen(0), qStart(0), tStart(0), qEnd(0), tEnd(0), diagonalLen(0), score(0), diagonal(0) {}
        UngappedAln_res(int bitScore, float qcov, float tcov, double eval, int alnLen, size_t qStart, size_t tStart, size_t qEnd, size_t tEnd, int diagonalLen, int score, int diagonal) :
            bitScore(bitScore), qcov(qcov), tcov(tcov), eval(eval), alnLen(alnLen), qStart(qStart), tStart(tStart), qEnd(qEnd), tEnd(tEnd), diagonalLen(diagonalLen), score(score), diagonal(diagonal) {}
    } UngappedAln_res;

    // without isExactDiagonal try all diagonals equal modulo 2^16
    BlockAligner::UngappedAln_res ungappedAlign(
        Sequence* target,
        int diagonal,
        bool isExactDiagonal = false
    );
    // up to UNGAPPED_LANES targets, query + target length <= 65536
    void ungappedAlignTargets(Sequence** targets, const int* diagonals, size_t count, UngappedAln_res* results, bool isExactDiagonal);
    static const int UNGAPPED_LANES = VECSIZE_INT * 4;
    // heuristic best ungapped diagonal (queryPos - dbPos)
    int computeBestDiagonal(Sequence* target, int minDiag, int maxDiag);

    s_align bandedalignForward(
        Sequence* currentTarget,
        size_t qIdx,
        size_t tIdx,
        std::string& backtrace,
        int xdrop
    );

    s_align bandedalign(
        Sequence* currentTarget,
        size_t qIdx,
        size_t tIdx,
        std::string& backtrace,
        int xdrop,
        float covThr,
        int covMode
    );

    s_align bandedalignBackward(
        Sequence* currentTarget,
        size_t qIdx,
        size_t tIdx,
        std::string& backtrace,
        int xdrop
    );

    s_align gappedLocalAlignBackward(
        Sequence* currentTarget,
        int qIdx, int tIdx,
        Cigar* cigar, int32_t x_drop
    );
    s_align gappedLocalAlignForward(
        Sequence* currentTarget,
        int qIdx, int tIdx,
        Cigar* cigar, int32_t x_drop
    );

   
private:
    // buffers above the thread share are freed after each pair
    size_t memoryLimit;
    size_t threadMemory;
    size_t queryCapacity;
    size_t targetCapacity;
    void allocQuery(size_t length);
    void freeQuery();
    void resizeQuery(size_t length);
    void allocTarget(size_t length);
    void freeTarget();
    size_t reservePair(Sequence* target);
    void releasePair(size_t bytes);

// holds values of the current active query
    Sequence * currentQuery;

    PaddedBytes* query;
    PaddedBytes* target;
    PosBias* queryBias;
    PosBias* targetBias;
    AAMatrix* matrix;
    BlockHandle blockTrace;
    Cigar* cigar;
    Gaps gaps;
    SizeRange range;

    bool compBiasCorrection;
    bool hasQueryCompBias;

    // costs to open and extend a gap

    // substitution matrix
    BaseMatrix* subMat=nullptr;
    SubstitutionMatrix::FastMatrix* fastMatrix ;
    // evalue
    EvalueComputation * evaluer;
    
    const char* querySeq;
    const unsigned char * queryNumSeq;
    int queryLength;
    int querySeqType;
    int16_t* queryCompBias;
    int16_t* targetCompBias;
    std::vector<int8_t> tmpCompBias;
    const SwipeAligner::BiasTable* compBiasTable;
    int8_t* queryRevNumSeq;
    int8_t* targetRevNumSeq;
    int16_t* queryCompBiasRev;
    Sequence* compBiasQuery;
    DBKeyType compBiasQueryKey;
    int compBiasQueryLength;
    void computeQueryCompBias();

    UngappedAln_res getUngappedAlnRes(Sequence* target, const DistanceCalculator::LocalAlignment& alignment);
    std::vector<int16_t> laneScores;

    // ungappedAlignmentByDiagonal, in byte lanes if hasUngappedDiagonalTables
    DistanceCalculator::LocalAlignment ungappedAlignDiagonal(Sequence* target, int diagonal);
    struct UngappedDiagonalTables {
        int8_t rowOffsets[UNGAPPED_LANES];
        int8_t pairScores[2][UNGAPPED_LANES];
        int8_t transposeUp[4][UNGAPPED_LANES];
        int8_t transposeDown[4][UNGAPPED_LANES];
        int8_t transposeMask[4][UNGAPPED_LANES];
        int8_t laneGroupMask[VECSIZE_INT / 4][UNGAPPED_LANES];
    } ungappedDiagonalTables;
    bool hasUngappedDiagonalTables;

    // computeBestDiagonal
    int8_t* diagSubMatrix;
    int8_t* diagShuffleScores;
    int16_t* diagProfileWord;
    int8_t* diagProfileByte;
    size_t diagProfileStride;
    bool isDiagProfileStale;
    bool isDiagWordProfileStale;
    
};

#endif
