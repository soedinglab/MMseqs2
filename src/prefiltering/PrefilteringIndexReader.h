#ifndef PREFILTERINGINDEXREADER_H
#define PREFILTERINGINDEXREADER_H

#include "BaseMatrix.h"
#include "IndexTable.h"
#include "DBReader.h"
#include <string>

struct PrefilteringIndexData {
    int maxSeqLength;
    int kmerSize;
    int compBiasCorr;
    int alphabetSize;
    int mask;
    int spacedKmer;
    int kmerThr;
    int seqType;
    int srcSeqType;
    int headers1;
    int headers2;
    int splits;
};


class PrefilteringIndexReader {
public:
    static unsigned int VERSION;
    static unsigned int ENTRIES;
    static unsigned int ENTRIESOFFSETS;
    static unsigned int ENTRIESGRIDSIZE;
    static unsigned int SEQINDEXDATA;
    static unsigned int SEQINDEXDATASIZE;
    static unsigned int SEQINDEXSEQOFFSET;
    static unsigned int ENTRIESNUM;
    static unsigned int SEQCOUNT;
    static unsigned int META;
    static unsigned int SCOREMATRIXNAME;
    static unsigned int SEEDSCOREMATRIXNAME;
    static unsigned int SCOREMATRIX2MER;
    static unsigned int SCOREMATRIX3MER;
    static unsigned int DBR1INDEX;
    static unsigned int DBR1DATA;
    static unsigned int DBR2INDEX;
    static unsigned int DBR2DATA;
    static unsigned int HDR1INDEX;
    static unsigned int HDR1DATA;
    static unsigned int HDR2INDEX;
    static unsigned int HDR2DATA;
    static unsigned int GENERATOR;
    static unsigned int SPACEDPATTERN;
    static unsigned int ALNINDEX;
    static unsigned int ALNDATA;
    static unsigned int DELTAMETA;
    static unsigned int DELTAFRAMEINDEX;
    static unsigned int DELTACLUSTERINDEX;
    static unsigned int DELTAALNDATA;

    static bool checkIfIndexFile(DBReader<DBKeyType> *reader);
    static std::string indexName(const std::string &outDB);

    static void createIndexFile(const std::string &outDb,
                                DBReader<DBKeyType> *dbr1, DBReader<DBKeyType> *dbr2,
                                DBReader<DBKeyType> *hdbr1, DBReader<DBKeyType> *hdbr2,
                                DBReader<DBKeyType> *alndbr,
                                BaseMatrix *seedSubMat, int maxSeqLen, bool spacedKmer, const std::string &spacedKmerPattern,
                                bool compBiasCorrection, int alphabetSize, int kmerSize, int maskMode,
                                int maskLowerCase, float maskProb, int maskNrepeats, int kmerThr, int targetSearchMode, int splits, int indexSubset = 0,
                                const std::string &inMappingPath = "", const std::string &outMappingPath = "");

    static DBReader<DBKeyType> *openNewHeaderReader(DBReader<DBKeyType>*dbr, unsigned int dataIdx, unsigned int indexIdx, int threads, bool touchIndex, bool touchData);

    static DBReader<DBKeyType> *openNewReader(DBReader<DBKeyType> *dbr, unsigned int dataIdx, unsigned int indexIdx, bool includeData, int threads, bool touchIndex, bool touchData);

    static DBReader<DBKeyType> *openNewDeltaReader(DBReader<DBKeyType> *dbr, int deltaMode, int threads, bool touchData);

    static SequenceLookup *getSequenceLookup(unsigned int split, DBReader<DBKeyType> *dbr, int preloadMode);

    static IndexTable *getIndexTable(unsigned int split, DBReader<DBKeyType> *dbr, int preloadMode);

    static void printSummary(DBReader<DBKeyType> *dbr);

    static PrefilteringIndexData getMetadata(DBReader<DBKeyType> *dbr);

    static std::string getSubstitutionMatrixName(DBReader<DBKeyType> *dbr);

    static std::string getSubstitutionMatrix(DBReader<DBKeyType> *dbr);

    static std::string getSpacedPattern(DBReader<DBKeyType> *dbr);

    static ScoreMatrix get2MerScoreMatrix(DBReader<DBKeyType> *dbr, int preloadMode);

    static ScoreMatrix get3MerScoreMatrix(DBReader<DBKeyType> *dbr, int preloadMode);

    static std::string searchForIndex(const std::string &pathToDB);

    static std::string dbPathWithoutIndex(const std::string &dbname);

private:
    static void printMeta(int *meta);
};

#endif
