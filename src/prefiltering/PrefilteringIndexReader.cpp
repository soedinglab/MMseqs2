#include "PrefilteringIndexReader.h"
#include "ClusterDelta.h"
#include "DBWriter.h"
#include "Prefiltering.h"
#include "ExtendedSubstitutionMatrix.h"
#include "FileUtil.h"
#include "IndexBuilder.h"
#include "Parameters.h"

extern const char* index_version_compatible;
unsigned int PrefilteringIndexReader::VERSION = 0;
unsigned int PrefilteringIndexReader::META = 1;
unsigned int PrefilteringIndexReader::SCOREMATRIXNAME = 2;
unsigned int PrefilteringIndexReader::SCOREMATRIX2MER = 3;
unsigned int PrefilteringIndexReader::SCOREMATRIX3MER = 4;
unsigned int PrefilteringIndexReader::DBR1INDEX = 5;
unsigned int PrefilteringIndexReader::DBR1DATA  = 6;
unsigned int PrefilteringIndexReader::DBR2INDEX = 7;
unsigned int PrefilteringIndexReader::DBR2DATA  = 8;
unsigned int PrefilteringIndexReader::ENTRIES = 9;
unsigned int PrefilteringIndexReader::ENTRIESOFFSETS = 10;
unsigned int PrefilteringIndexReader::ENTRIESGRIDSIZE = 11;
unsigned int PrefilteringIndexReader::ENTRIESNUM = 12;
unsigned int PrefilteringIndexReader::SEQCOUNT = 13;
unsigned int PrefilteringIndexReader::SEQINDEXDATA = 14;
unsigned int PrefilteringIndexReader::SEQINDEXDATASIZE = 15;
unsigned int PrefilteringIndexReader::SEQINDEXSEQOFFSET = 16;
unsigned int PrefilteringIndexReader::HDR1INDEX = 18;
unsigned int PrefilteringIndexReader::HDR1DATA = 19;
unsigned int PrefilteringIndexReader::HDR2INDEX = 20;
unsigned int PrefilteringIndexReader::HDR2DATA = 21;
unsigned int PrefilteringIndexReader::GENERATOR = 22;
unsigned int PrefilteringIndexReader::SPACEDPATTERN = 23;
unsigned int PrefilteringIndexReader::ALNINDEX = 24;
unsigned int PrefilteringIndexReader::ALNDATA = 25;
unsigned int PrefilteringIndexReader::DELTAMETA = 26;
unsigned int PrefilteringIndexReader::DELTAFRAMEINDEX = 27;
unsigned int PrefilteringIndexReader::DELTACLUSTERINDEX = 28;
unsigned int PrefilteringIndexReader::DELTAALNDATA = 29;

extern const char* version;

bool PrefilteringIndexReader::checkIfIndexFile(DBReader<DBKeyType>* reader) {
    char * version = reader->getDataByDBKey(VERSION, 0);
    if(version == NULL){
        return false;
    }
    return (strcmp(version, index_version_compatible) == 0) ? true : false;
}

std::string PrefilteringIndexReader::indexName(const std::string &outDB) {
    std::string result(outDB);
    result.append(".idx");
    return result;
}

void PrefilteringIndexReader::createIndexFile(const std::string &outDB,
                                              DBReader<DBKeyType> *dbr1, DBReader<DBKeyType> *dbr2,
                                              DBReader<DBKeyType> *hdbr1, DBReader<DBKeyType> *hdbr2,
                                              DBReader<DBKeyType> *alndbr,
                                              BaseMatrix *subMat, int maxSeqLen,
                                              bool hasSpacedKmer, const std::string &spacedKmerPattern,
                                              bool compBiasCorrection, int alphabetSize, int kmerSize, int maskMode,
                                              int maskLowerCase, float maskProb, int maskNrepeats, int kmerThr, int targetSearchMode, int splits,
                                              int indexSubset,
                                              const std::string &inMappingPath, const std::string &outMappingPath) {
    const bool needKmerIndex = (indexSubset & Parameters::INDEX_SUBSET_NO_PREFILTER) == 0;
    const bool needSequenceLookup = (indexSubset & Parameters::INDEX_SUBSET_NO_SEQUENCE_LOOKUP) == 0;
    const bool useClusterDelta = ((indexSubset & Parameters::INDEX_SUBSET_CLUSTER_DELTA) != 0) && (dbr2 != NULL) && (alndbr != NULL);
    if (needKmerIndex == false) {
        splits = 1;
    }

    const int SPLIT_META = splits > 1 ? 0 : 0;
    const int SPLIT_SEQS = splits > 1 ? 1 : 0;
    const int SPLIT_INDX = splits > 1 ? 2 : 0;

    DBWriter writer(outDB.c_str(), std::string(outDB).append(".index").c_str(), splits > 1 ? splits + 2 : 1, Parameters::WRITER_ASCII_MODE, Parameters::DBTYPE_INDEX_DB);
    writer.open();

    Debug(Debug::INFO) << "Write VERSION (" << VERSION << ")\n";
    writer.writeData((char *) index_version_compatible, strlen(index_version_compatible) * sizeof(char), VERSION, SPLIT_META);
    writer.alignToPageSize(SPLIT_META);

    Debug(Debug::INFO) << "Write META (" << META << ")\n";
    const int biasCorr = compBiasCorrection ? 1 : 0;
    const int mask = maskMode > 0;
    const int spacedKmer = (hasSpacedKmer) ? 1 : 0;
    const int headers1 = (hdbr1 != NULL) ? 1 : 0;
    const int headers2 = (hdbr2 != NULL) ? 1 : 0;
    int seqType = dbr1->getDbtype();
    int srcSeqType = (dbr2 != NULL) ? dbr2->getDbtype() : seqType;
#ifdef RIBOSEEK
    if (Parameters::isEqualDbtype(seqType, Parameters::DBTYPE_NUCLEOTIDES) && Sequence::getAuxInfo(seqType) != NULL) {
        seqType = DBReader<unsigned int>::setExtendedDbtype(Parameters::DBTYPE_AMINO_ACIDS, DBReader<unsigned int>::getExtendedDbtype(seqType));
    }
    if (Parameters::isEqualDbtype(srcSeqType, Parameters::DBTYPE_NUCLEOTIDES) && Sequence::getAuxInfo(srcSeqType) != NULL) {
        srcSeqType = DBReader<unsigned int>::setExtendedDbtype(Parameters::DBTYPE_AMINO_ACIDS, DBReader<unsigned int>::getExtendedDbtype(srcSeqType));
    }
#endif
    int metadata[] = {maxSeqLen, kmerSize, biasCorr, alphabetSize, mask, spacedKmer, kmerThr, seqType, srcSeqType, headers1, headers2, splits};
    char *metadataptr = (char *) &metadata;
    writer.writeData(metadataptr, sizeof(metadata), META, SPLIT_META);
    writer.alignToPageSize(SPLIT_META);


    Debug(Debug::INFO) << "Write SCOREMATRIXNAME (" << SCOREMATRIXNAME << ")\n";
    char* subData = BaseMatrix::serialize(subMat->matrixName, subMat->matrixData);
    writer.writeData(subData, BaseMatrix::memorySize(subMat->matrixName, subMat->matrixData), SCOREMATRIXNAME, SPLIT_META);
    writer.alignToPageSize(SPLIT_META);
    free(subData);

    if (spacedKmerPattern.empty() == false) {
        Debug(Debug::INFO) << "Write SPACEDPATTERN (" << SPACEDPATTERN << ")\n";
        writer.writeData(spacedKmerPattern.c_str(), spacedKmerPattern.length(), SPACEDPATTERN, SPLIT_META);
        writer.alignToPageSize(SPLIT_META);
    }

    Debug(Debug::INFO) << "Write GENERATOR (" << GENERATOR << ")\n";
    writer.writeData(version, strlen(version), GENERATOR, SPLIT_META);
    writer.alignToPageSize(SPLIT_META);

    Debug(Debug::INFO) << "Write DBR1INDEX (" << DBR1INDEX << ")\n";
    char* data = DBReader<DBKeyType>::serialize(*dbr1);
    size_t offsetIndex = writer.getOffset(SPLIT_SEQS);
    writer.writeData(data, DBReader<DBKeyType>::indexMemorySize(*dbr1), DBR1INDEX, SPLIT_SEQS);
    writer.alignToPageSize(SPLIT_SEQS);

    Debug(Debug::INFO) << "Write DBR1DATA (" << DBR1DATA << ")\n";
    size_t offsetData = writer.getOffset(SPLIT_SEQS);
    writer.writeStart(SPLIT_SEQS);
    for(size_t fileIdx = 0; fileIdx < dbr1->getDataFileCnt(); fileIdx++) {
        writer.writeAdd(dbr1->getDataForFile(fileIdx), dbr1->getDataSizeForFile(fileIdx), SPLIT_SEQS);
    }
    writer.writeEnd(DBR1DATA, SPLIT_SEQS);
    writer.alignToPageSize(SPLIT_SEQS);
    free(data);

    if (useClusterDelta) {
        ClusterDelta::build(dbr1, dbr2, hdbr2, alndbr, subMat, writer, SPLIT_SEQS, 6,
                            inMappingPath, outMappingPath);
    } else if (dbr2 == NULL) {
        writer.writeIndexEntry(DBR2INDEX, offsetIndex, DBReader<DBKeyType>::indexMemorySize(*dbr1)+1, SPLIT_SEQS);
        writer.writeIndexEntry(DBR2DATA,  offsetData,  dbr1->getTotalDataSize()+1, SPLIT_SEQS);
    } else {
        Debug(Debug::INFO) << "Write DBR2INDEX (" << DBR2INDEX << ")\n";
        data = DBReader<DBKeyType>::serialize(*dbr2);
        writer.writeData(data, DBReader<DBKeyType>::indexMemorySize(*dbr2), DBR2INDEX, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);
        Debug(Debug::INFO) << "Write DBR2DATA (" << DBR2DATA << ")\n";
        writer.writeStart(SPLIT_SEQS);
        for(size_t fileIdx = 0; fileIdx < dbr2->getDataFileCnt(); fileIdx++) {
            writer.writeAdd(dbr2->getDataForFile(fileIdx), dbr2->getDataSizeForFile(fileIdx), SPLIT_SEQS);
        }
        writer.writeEnd(DBR2DATA, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);
        free(data);
    }

    if (hdbr1 != NULL) {
        Debug(Debug::INFO) << "Write HDR1INDEX (" << HDR1INDEX << ")\n";
        data = DBReader<DBKeyType>::serialize(*hdbr1);
        size_t offsetIndex = writer.getOffset(SPLIT_SEQS);
        writer.writeData(data, DBReader<DBKeyType>::indexMemorySize(*hdbr1), HDR1INDEX, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);

        Debug(Debug::INFO) << "Write HDR1DATA (" << HDR1DATA << ")\n";
        size_t offsetData = writer.getOffset(SPLIT_SEQS);
        writer.writeStart(SPLIT_SEQS);
        for(size_t fileIdx = 0; fileIdx < hdbr1->getDataFileCnt(); fileIdx++) {
            writer.writeAdd(hdbr1->getDataForFile(fileIdx), hdbr1->getDataSizeForFile(fileIdx), SPLIT_SEQS);
        }
        writer.writeEnd(HDR1DATA, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);
        free(data);
        if (hdbr2 == NULL && !useClusterDelta) {
            writer.writeIndexEntry(HDR2INDEX, offsetIndex, DBReader<DBKeyType>::indexMemorySize(*hdbr1)+1, SPLIT_SEQS);
            writer.writeIndexEntry(HDR2DATA,  offsetData, hdbr1->getTotalDataSize()+1, SPLIT_SEQS);
        }
    }
    if (hdbr2 != NULL && !useClusterDelta) {
        Debug(Debug::INFO) << "Write HDR2INDEX (" << HDR2INDEX << ")\n";
        data = DBReader<DBKeyType>::serialize(*hdbr2);
        writer.writeData(data, DBReader<DBKeyType>::indexMemorySize(*hdbr2), HDR2INDEX, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);
        Debug(Debug::INFO) << "Write HDR2DATA (" << HDR2DATA << ")\n";
        writer.writeStart(SPLIT_SEQS);
        for(size_t fileIdx = 0; fileIdx < hdbr2->getDataFileCnt(); fileIdx++) {
            writer.writeAdd(hdbr2->getDataForFile(fileIdx), hdbr2->getDataSizeForFile(fileIdx), SPLIT_SEQS);
        }
        writer.writeEnd(HDR2DATA, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);
        free(data);
    }
    if (alndbr != NULL && !useClusterDelta) {
        Debug(Debug::INFO) << "Write ALNINDEX (" << ALNINDEX << ")\n";
        data = DBReader<DBKeyType>::serialize(*alndbr);
        writer.writeData(data, DBReader<DBKeyType>::indexMemorySize(*alndbr), ALNINDEX, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);
        Debug(Debug::INFO) << "Write ALNDATA (" << ALNDATA << ")\n";
        writer.writeStart(SPLIT_SEQS);
        for(size_t fileIdx = 0; fileIdx < alndbr->getDataFileCnt(); fileIdx++) {
            writer.writeAdd(alndbr->getDataForFile(fileIdx), alndbr->getDataSizeForFile(fileIdx), SPLIT_SEQS);
        }
        writer.writeEnd(ALNDATA, SPLIT_SEQS);
        writer.alignToPageSize(SPLIT_SEQS);
        free(data);
    }

    Sequence seq(maxSeqLen, seqType, subMat, kmerSize, hasSpacedKmer, compBiasCorrection, true, spacedKmerPattern);
    // remove x (not needed in index)
    const int adjustAlphabetSize =
            (Parameters::isEqualDbtype(seqType, Parameters::DBTYPE_NUCLEOTIDES) || Parameters::isEqualDbtype(seqType, Parameters::DBTYPE_AMINO_ACIDS))
                ? alphabetSize -1: alphabetSize;

    ScoreMatrix s3;
    ScoreMatrix s2;
    if (Parameters::isEqualDbtype(seqType, Parameters::DBTYPE_HMM_PROFILE) == false && needKmerIndex == true) {
        int alphabetSize = subMat->alphabetSize;
        subMat->alphabetSize = subMat->alphabetSize-1;
        s3 = ExtendedSubstitutionMatrix::calcScoreMatrix(*subMat, 3);
        s2 = ExtendedSubstitutionMatrix::calcScoreMatrix(*subMat, 2);
        subMat->alphabetSize = alphabetSize;

        char* serialized3mer = ScoreMatrix::serialize(s3);
        Debug(Debug::INFO) << "Write SCOREMATRIX3MER (" << SCOREMATRIX3MER << ")\n";
        writer.writeData(serialized3mer, ScoreMatrix::size(s3), SCOREMATRIX3MER, SPLIT_META);
        writer.alignToPageSize(SPLIT_META);
        free(serialized3mer);

        char* serialized2mer = ScoreMatrix::serialize(s2);
        Debug(Debug::INFO) << "Write SCOREMATRIX2MER (" << SCOREMATRIX2MER << ")\n";
        writer.writeData(serialized2mer, ScoreMatrix::size(s2), SCOREMATRIX2MER, SPLIT_META);
        writer.alignToPageSize(SPLIT_META);
        free(serialized2mer);
    }

    for (int s = 0; s < splits; s++) {
        size_t dbFrom = 0;
        size_t dbSize = 0;
        dbr1->decomposeDomainByAminoAcid(s, splits, &dbFrom, &dbSize);
        if (dbSize == 0) {
            continue;
        }

        IndexTable * indexTable;
        if(needKmerIndex){
            indexTable = new IndexTable(adjustAlphabetSize, kmerSize, false);
        } else {
            indexTable = NULL;
        }
        SequenceLookup *sequenceLookup = NULL;
        if(needKmerIndex || needSequenceLookup){
            IndexBuilder::fillDatabase(indexTable, &sequenceLookup,
                                       *subMat, s3, s2, &seq, dbr1, dbFrom, dbFrom + dbSize, kmerThr,
                                       maskMode, maskLowerCase, maskProb, maskNrepeats, targetSearchMode);
            if (sequenceLookup == NULL) {
                Debug(Debug::ERROR) << "Invalid mask mode. No sequence lookup created!\n";
                EXIT(EXIT_FAILURE);
            }
        }
        unsigned int keyOffset = 1000 * s;
        if(needKmerIndex){
            indexTable->printStatistics(subMat->num2aa);
            // save the entries
            Debug(Debug::INFO) << "Write ENTRIES (" << (keyOffset + ENTRIES) << ")\n";
            char *entries = (char *) indexTable->getEntries();
            size_t entriesSize = indexTable->getTableEntriesNum() * indexTable->getSizeOfEntry();
            writer.writeData(entries, entriesSize, (keyOffset + ENTRIES), SPLIT_INDX + s);
            writer.alignToPageSize(SPLIT_INDX + s);

            // save the size
            Debug(Debug::INFO) << "Write ENTRIESOFFSETS (" << (keyOffset + ENTRIESOFFSETS) << ")\n";
            char *offsets = (char *) indexTable->getOffsets();
            size_t offsetsSize = (indexTable->getTableSize() + 1) * sizeof(size_t);
            writer.writeData(offsets, offsetsSize, (keyOffset + ENTRIESOFFSETS), SPLIT_INDX + s);
            writer.alignToPageSize(SPLIT_INDX + s);
            indexTable->deleteEntries();

            // ENTRIESNUM
            Debug(Debug::INFO) << "Write ENTRIESNUM (" << (keyOffset + ENTRIESNUM) << ")\n";
            uint64_t entriesNum = indexTable->getTableEntriesNum();
            char *entriesNumPtr = (char *) &entriesNum;
            writer.writeData(entriesNumPtr, 1 * sizeof(uint64_t), (keyOffset + ENTRIESNUM), SPLIT_INDX + s);
            writer.alignToPageSize(SPLIT_INDX + s);

        }

        if (needSequenceLookup) {
            // SEQCOUNT
            Debug(Debug::INFO) << "Write SEQCOUNT (" << (keyOffset + SEQCOUNT) << ")\n";
            size_t tablesize = sequenceLookup->getSequenceCount();
            char *tablesizePtr = (char *) &tablesize;
            writer.writeData(tablesizePtr, 1 * sizeof(size_t), (keyOffset + SEQCOUNT), SPLIT_INDX + s);
            writer.alignToPageSize(SPLIT_INDX + s);

            Debug(Debug::INFO) << "Write SEQINDEXDATASIZE (" << (keyOffset + SEQINDEXDATASIZE) << ")\n";
            int64_t seqindexDataSize = sequenceLookup->getDataSize();
            char *seqindexDataSizePtr = (char *) &seqindexDataSize;
            writer.writeData(seqindexDataSizePtr, 1 * sizeof(int64_t), (keyOffset + SEQINDEXDATASIZE), SPLIT_INDX + s);
            writer.alignToPageSize(SPLIT_INDX + s);
            size_t *sequenceOffsets = sequenceLookup->getOffsets();
            size_t sequenceCount = sequenceLookup->getSequenceCount();
            Debug(Debug::INFO) << "Write SEQINDEXSEQOFFSET (" << (keyOffset + SEQINDEXSEQOFFSET) << ")\n";
            writer.writeData((char *) sequenceOffsets, (sequenceCount + 1) * sizeof(size_t), (keyOffset + SEQINDEXSEQOFFSET), SPLIT_INDX + s);
            writer.alignToPageSize(SPLIT_INDX + s);
            Debug(Debug::INFO) << "Write SEQINDEXDATA (" << (keyOffset + SEQINDEXDATA) << ")\n";
            writer.writeData(sequenceLookup->getData(), (sequenceLookup->getDataSize() + 1) * sizeof(char), (keyOffset + SEQINDEXDATA), SPLIT_INDX + s);
            writer.alignToPageSize(SPLIT_INDX + s);

            delete sequenceLookup;
        }
        if(indexTable != NULL){
            delete indexTable;
        }
    }

    if (Parameters::isEqualDbtype(seqType, Parameters::DBTYPE_HMM_PROFILE) == false && needKmerIndex == true) {
        ExtendedSubstitutionMatrix::freeScoreMatrix(s3);
        ExtendedSubstitutionMatrix::freeScoreMatrix(s2);
    }

    writer.close(false);
}

DBReader<DBKeyType> *PrefilteringIndexReader::openNewHeaderReader(DBReader<DBKeyType>*dbr, unsigned int dataIdx, unsigned int indexIdx, int threads,  bool touchIndex, bool touchData) {
    size_t indexId = dbr->getId(indexIdx);
    if (indexId == DB_ENTRY_NOT_FOUND) {
        return NULL;
    }
    char *indexData = dbr->getData(indexId, 0);
    if (touchIndex) {
        dbr->touchData(indexId);
    }

    size_t dataId = dbr->getId(dataIdx);
    if (dataId == DB_ENTRY_NOT_FOUND) {
        return NULL;
    }
    char *data = dbr->getData(dataId, 0);

    size_t currDataOffset = dbr->getOffset(dataId);
    size_t nextDataOffset = dbr->findNextOffsetid(dataId);
    size_t dataSize = nextDataOffset-currDataOffset;

    if (touchData) {
        dbr->touchData(dataId);
    }

    DBReader<DBKeyType> *reader = DBReader<DBKeyType>::unserialize(indexData, threads);
    reader->open(DBReader<DBKeyType>::NOSORT);
    reader->setData(data, dataSize);
    reader->setMode(DBReader<DBKeyType>::USE_DATA);
    return reader;
}

DBReader<DBKeyType> *PrefilteringIndexReader::openNewReader(DBReader<DBKeyType>*dbr, unsigned int dataIdx, unsigned int indexIdx, bool includeData, int threads, bool touchIndex, bool touchData) {
    size_t id = dbr->getId(indexIdx);
    if (id == DB_ENTRY_NOT_FOUND) {
        return NULL;
    }
    char *data = dbr->getDataUncompressed(id);
    if (touchIndex) {
        dbr->touchData(id);
    }

    if (includeData) {
        id = dbr->getId(dataIdx);
        if (id == DB_ENTRY_NOT_FOUND) {
            return NULL;
        }
        if (touchData) {
            dbr->touchData(id);
        }

        DBReader<DBKeyType> *reader = DBReader<DBKeyType>::unserialize(data, threads);
        reader->open(DBReader<DBKeyType>::NOSORT);
        size_t currDataOffset = dbr->getOffset(id);
        size_t nextDataOffset = dbr->findNextOffsetid(id);
        size_t dataSize = nextDataOffset-currDataOffset;
        reader->setData(dbr->getDataUncompressed(id), dataSize);
        reader->setMode(DBReader<DBKeyType>::USE_DATA);
        return reader;
    }

    DBReader<DBKeyType> *reader = DBReader<DBKeyType>::unserialize(data, threads);
    reader->open(DBReader<DBKeyType>::NOSORT);
    return reader;
}

DBReader<DBKeyType> *PrefilteringIndexReader::openNewDeltaReader(DBReader<DBKeyType> *dbr, int deltaMode, int threads, bool touchData) {
    if (!ClusterDelta::Reader::hasClusterDelta(dbr)) {
        return NULL;
    }
    DBReader<DBKeyType> *bDbr = openNewReader(dbr, DBR1DATA, DBR1INDEX, true, threads, false, false);
    if (bDbr == NULL) {
        return NULL;
    }
    ClusterDelta::Reader *delta = new ClusterDelta::Reader(dbr, bDbr, threads, touchData);
    if (deltaMode == DBReader<DBKeyType>::DELTA_HDR && !delta->hasHeaders()) {
        delete delta;
        bDbr->close();
        delete bDbr;
        Debug(Debug::ERROR) << "ClusterDelta index was built without headers\n";
        EXIT(EXIT_FAILURE);
    }
    return new DBReader<DBKeyType>(delta, deltaMode, bDbr, threads);
}

SequenceLookup *PrefilteringIndexReader::getSequenceLookup(unsigned int split, DBReader<DBKeyType> *dbr, int preloadMode) {
    PrefilteringIndexData data = getMetadata(dbr);
    if (split >= (unsigned int)data.splits) {
        Debug(Debug::ERROR) << "Invalid split " << split << " out of " << data.splits << " chosen.\n";
        EXIT(EXIT_FAILURE);
    }

    unsigned int splitOffset = split * 1000;

    size_t id = dbr->getId(splitOffset + SEQINDEXDATA);
    if (id == DB_ENTRY_NOT_FOUND) {
        return NULL;
    }

    char * seqData = dbr->getDataUncompressed(id);

    size_t seqOffsetsId = dbr->getId(splitOffset + SEQINDEXSEQOFFSET);
    char * seqOffsetsData = dbr->getDataUncompressed(seqOffsetsId);

    size_t seqDataSizeId = dbr->getId(splitOffset + SEQINDEXDATASIZE);
    int64_t seqDataSize = *((int64_t *)dbr->getDataUncompressed(seqDataSizeId));

    size_t sequenceCountId = dbr->getId(splitOffset + SEQCOUNT);
    size_t sequenceCount = *((size_t *)dbr->getDataUncompressed(sequenceCountId));

    if (preloadMode == Parameters::PRELOAD_MODE_FREAD) {
        SequenceLookup *sequenceLookup = new SequenceLookup(sequenceCount, seqDataSize);
        sequenceLookup->initLookupByExternalDataCopy(seqData, (size_t *) seqOffsetsData);
        return sequenceLookup;
    }

    if (preloadMode == Parameters::PRELOAD_MODE_MMAP_TOUCH) {
        dbr->touchData(id);
        dbr->touchData(seqOffsetsId);
    }

    SequenceLookup *sequenceLookup = new SequenceLookup(sequenceCount);
    sequenceLookup->initLookupByExternalData(seqData, seqDataSize, (size_t *) seqOffsetsData);
    return sequenceLookup;
}

IndexTable *PrefilteringIndexReader::getIndexTable(unsigned int split, DBReader<DBKeyType> *dbr, int preloadMode) {
    PrefilteringIndexData data = getMetadata(dbr);
    if (split >= (unsigned int)data.splits) {
        Debug(Debug::ERROR) << "Invalid split " << split << " out of " << data.splits << " chosen.\n";
        EXIT(EXIT_FAILURE);
    }

    unsigned int splitOffset = split * 1000;
    size_t entriesNumId = dbr->getId(splitOffset + ENTRIESNUM);
    if (entriesNumId == DB_ENTRY_NOT_FOUND) {
        Debug(Debug::ERROR) << "Index was not built with `prefilter` support. Please rebuild the index with:\n\tcreateindex --index-subset 0\n";
        EXIT(EXIT_FAILURE);
    }

    int64_t entriesNum = *((int64_t *)dbr->getDataUncompressed(entriesNumId));
    size_t sequenceCountId = dbr->getId(splitOffset +SEQCOUNT);
    size_t sequenceCount = *((size_t *)dbr->getDataUncompressed(sequenceCountId));

    size_t entriesDataId = dbr->getId(splitOffset + ENTRIES);
    char *entriesData = dbr->getDataUncompressed(entriesDataId);

    size_t entriesOffsetsDataId = dbr->getId(splitOffset + ENTRIESOFFSETS);
    char *entriesOffsetsData = dbr->getDataUncompressed(entriesOffsetsDataId);

    int adjustAlphabetSize;
    if (Parameters::isEqualDbtype(data.seqType, Parameters::DBTYPE_NUCLEOTIDES) || Parameters::isEqualDbtype(data.seqType, Parameters::DBTYPE_AMINO_ACIDS)) {
        adjustAlphabetSize = data.alphabetSize - 1;
    } else {
        adjustAlphabetSize = data.alphabetSize;
    }

    if (preloadMode == Parameters::PRELOAD_MODE_FREAD) {
        IndexTable* table = new IndexTable(adjustAlphabetSize, data.kmerSize, false);
        table->initTableByExternalDataCopy(sequenceCount, entriesNum, (IndexEntryLocal*) entriesData, (size_t *)entriesOffsetsData);
        return table;
    }

    if (preloadMode == Parameters::PRELOAD_MODE_MMAP_TOUCH) {
        dbr->touchData(entriesNumId);
        dbr->touchData(sequenceCountId);
        dbr->touchData(entriesDataId);
        dbr->touchData(entriesOffsetsDataId);
    }

    IndexTable* table = new IndexTable(adjustAlphabetSize, data.kmerSize, true);
    table->initTableByExternalData(sequenceCount, entriesNum, (IndexEntryLocal*) entriesData, (size_t *)entriesOffsetsData);
    return table;
}

void PrefilteringIndexReader::printSummary(DBReader<DBKeyType> *dbr) {
    Debug(Debug::INFO) << "Index version: " << dbr->getDataByDBKey(VERSION, 0) << "\n";

    size_t id;
    if ((id = dbr->getId(GENERATOR)) != DB_ENTRY_NOT_FOUND) {
        Debug(Debug::INFO)
                       << "Generated by:  " << dbr->getDataUncompressed(id) << "\n";
    }

    char * subMatData = dbr->getDataByDBKey(SCOREMATRIXNAME, 0);
    size_t pos = 0;
    while(subMatData[pos]!='\0') {
        if (subMatData[pos] == '.'
            && subMatData[pos + 1] == 'o'
            && subMatData[pos + 2] == 'u'
            && subMatData[pos + 3] == 't'
            && subMatData[pos + 4] == ':') {
            break;
        }
        pos++;
    }
    Debug(Debug::INFO) << "ScoreMatrix:  " << std::string(subMatData, pos+4) << "\n";
}

void PrefilteringIndexReader::printMeta(int *metadata_tmp) {
    Debug(Debug::INFO) << "MaxSeqLength: " << metadata_tmp[0] << "\n";
    Debug(Debug::INFO) << "KmerSize:     " << metadata_tmp[1] << "\n";
    Debug(Debug::INFO) << "CompBiasCorr: " << metadata_tmp[2] << "\n";
    Debug(Debug::INFO) << "AlphabetSize: " << metadata_tmp[3] << "\n";
    Debug(Debug::INFO) << "Masked:       " << metadata_tmp[4] << "\n";
    Debug(Debug::INFO) << "Spaced:       " << metadata_tmp[5] << "\n";
    Debug(Debug::INFO) << "KmerScore:    " << metadata_tmp[6] << "\n";
    Debug(Debug::INFO) << "SequenceType: " << Parameters::getDbTypeName(metadata_tmp[7]) << "\n";
    Debug(Debug::INFO) << "SourcSeqType: " << Parameters::getDbTypeName(metadata_tmp[8]) << "\n";
    Debug(Debug::INFO) << "Headers1:     " << metadata_tmp[9] << "\n";
    Debug(Debug::INFO) << "Headers2:     " << metadata_tmp[10] << "\n";
    // Keep compatible to index version 15
    Debug(Debug::INFO) << "Splits:       " << (metadata_tmp[11] == 0 ? 1 : metadata_tmp[11]) << "\n";
}

PrefilteringIndexData PrefilteringIndexReader::getMetadata(DBReader<DBKeyType> *dbr) {
    int *meta = (int *)dbr->getDataByDBKey(META, 0);

    PrefilteringIndexData data;
    data.maxSeqLength = meta[0];
    data.kmerSize = meta[1];
    data.compBiasCorr = meta[2];
    data.alphabetSize = meta[3];
    data.mask = meta[4];
    data.spacedKmer = meta[5];
    data.kmerThr = meta[6];
    data.seqType = meta[7];
    data.srcSeqType = meta[8];
    data.headers1 = meta[9];
    data.headers2 = meta[10];
    // Keep compatible to index version 15, where meta[11] would have been zero due to the alignment padding
    data.splits = meta[11] == 0 ? 1 : meta[11];

    return data;
}

std::string PrefilteringIndexReader::getSubstitutionMatrixName(DBReader<DBKeyType> *dbr) {
    DBKeyType key = dbr->getDbKey(SCOREMATRIXNAME);
    if (key == DB_KEY_INVALID) {
        return "";
    }
    const char *data = dbr->getData(key, 0);
    size_t len = dbr->getEntryLen(key) - 1;
    std::string matrixName;
    bool found = false;
    for (size_t pos = 0; pos < std::max(len, (size_t)4) - 4 && found == false; pos++) {
        if (data[pos] == '.'
            && data[pos + 1] == 'o'
            && data[pos + 2] == 'u'
            && data[pos + 3] == 't'
            && data[pos + 4] == ':') {
            matrixName = std::string(data, pos + 4);
            found = true;
        }
    }
    if (found == false) {
        matrixName = std::string(data);
    }
    return matrixName;
}

std::string PrefilteringIndexReader::getSubstitutionMatrix(DBReader<DBKeyType> *dbr) {
    return std::string(dbr->getDataByDBKey(SCOREMATRIXNAME, 0));
}

std::string PrefilteringIndexReader::getSpacedPattern(DBReader<DBKeyType> *dbr) {
    size_t id = dbr->getId(SPACEDPATTERN);
    if (id == DB_ENTRY_NOT_FOUND) {
        return "";
    }
    return std::string(dbr->getDataUncompressed(id));
}

ScoreMatrix PrefilteringIndexReader::get2MerScoreMatrix(DBReader<DBKeyType> *dbr, int preloadMode) {
    size_t id = dbr->getId(SCOREMATRIX2MER);
    if (id == DB_ENTRY_NOT_FOUND) {
        return ScoreMatrix();
    }

    // read alphabetsize to remove x (not needed in index)
    PrefilteringIndexData meta = getMetadata(dbr);

    char *data = dbr->getDataUncompressed(id);
    if (preloadMode == Parameters::PRELOAD_MODE_FREAD) {
        return ScoreMatrix::unserializeCopy(data, meta.alphabetSize-1, 2);
    }

    if (preloadMode == Parameters::PRELOAD_MODE_MMAP_TOUCH) {
        dbr->touchData(id);
    }
    return ScoreMatrix::unserialize(data, meta.alphabetSize-1, 2);
}

ScoreMatrix PrefilteringIndexReader::get3MerScoreMatrix(DBReader<DBKeyType> *dbr, int preloadMode) {
    size_t id = dbr->getId(SCOREMATRIX3MER);
    if (id == DB_ENTRY_NOT_FOUND) {
        return ScoreMatrix();
    }

    // read alphabetsize to remove x (not needed in index)
    PrefilteringIndexData meta = getMetadata(dbr);

    char *data = dbr->getDataUncompressed(id);
    if (preloadMode == Parameters::PRELOAD_MODE_FREAD) {
        return ScoreMatrix::unserializeCopy(data, meta.alphabetSize-1, 3);
    }

    if (preloadMode == Parameters::PRELOAD_MODE_MMAP_TOUCH) {
        dbr->touchData(id);
    }
    return ScoreMatrix::unserialize(data, meta.alphabetSize-1, 3);
}

std::string PrefilteringIndexReader::searchForIndex(const std::string &pathToDB) {
    std::string outIndexName = pathToDB + ".idx";
    if (FileUtil::fileExists((outIndexName + ".dbtype").c_str()) == true) {
        const bool ignore = getenv("MMSEQS_IGNORE_INDEX") != NULL;
        if (ignore) {
            Debug(Debug::WARNING) << "Ignoring precomputed index, since environment variable MMSEQS_IGNORE_INDEX is set\n";
            return "";
        }
        return outIndexName;
    }
    return "";
}

std::string PrefilteringIndexReader::dbPathWithoutIndex(const std::string& dbname) {
    std::string rawname = dbname;
    // check for .idx
    size_t idxlastpos = dbname.rfind(".idx");
    if(idxlastpos != std::string::npos && dbname.size() - idxlastpos == 4){
        rawname  = dbname.substr(0, idxlastpos);
    }
    // check for .linidx
    size_t linidxlastpos = dbname.rfind(".linidx");
    if(linidxlastpos != std::string::npos && dbname.size() - linidxlastpos == 7){
        rawname  = dbname.substr(0, linidxlastpos);
    }
    return rawname;
}
