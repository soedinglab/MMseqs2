//
// Created by mad on 12/15/15.
//

#ifndef MMSEQS_DIAGONALMATCHER_H
#define MMSEQS_DIAGONALMATCHER_H

#include "SubstitutionMatrix.h"
#include "FastHighBitMatcher.h"
#include "SequenceLookup.h"
class UngappedAlignment {

public:

    UngappedAlignment(const unsigned int maxSeqLen, BaseMatrix *substitutionMatrix,
                      SequenceLookup *sequenceLookup,
                      const unsigned char *dbRemap = NULL);

    ~UngappedAlignment();

    void createProfile(Sequence *seq, float *biasCorrection,
                       const unsigned char *numSeqOverride = NULL);

    // This function computes the diagonal score for each CounterResult object
    // it assigns the diagonal score to the CounterResult object
    void align(CounterResult *results,
               size_t resultSize);

    int scoreSingelSequenceByCounterResult(CounterResult &result);

    int scoreSingleSequence(std::pair<const unsigned char *, const unsigned int> dbSeq,
                            unsigned short diagonal,
                            unsigned short minDistToDiagonal);

    // align() returns min(peak, 255). Ranking can recover the full score for a capped hit.
    inline short getQueryBias() {
        return 0;
    }

private:
    unsigned char *profile;
    unsigned int queryLen;
    CounterResult **posMatches;
    unsigned char *posCounter;
    unsigned int posBinCap;
    BaseMatrix *subMatrix;
    SequenceLookup *sequenceLookup;
    const unsigned char *dbRemap;       // remap table for packed bytes from lookup (NULL = no remap)
    unsigned char *remapBuffer;         // pre-allocated buffer for remapped sequences
    unsigned int remapBufferSize;
};

#endif //MMSEQS_DIAGONALMATCHER_H
