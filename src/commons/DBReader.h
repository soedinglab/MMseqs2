#ifndef DBREADER_H
#define DBREADER_H

// Written by Martin Steinegger & Maria Hauser mhauser@genzentrum.lmu.de
//
// Manages DB read access.
//
#include "MemoryTracker.h"
#include <cstddef>
#include <map>
#include <utility>
#include <vector>
#include <string>
#include "IndexTypes.h"
#include "Sequence.h"
#include "Parameters.h"
#include "FileUtil.h"
#include "Debug.h"
#include "BatchReader.h"

#define ZSTD_STATIC_LINKING_ONLY // ZSTD_findDecompressedSize
#include <zstd.h>

struct DBFiles {
    enum Files {
        DATA              = (1ull << 0),
        DATA_INDEX        = (1ull << 1),
        DATA_DBTYPE       = (1ull << 2),
        HEADER            = (1ull << 3),
        HEADER_INDEX      = (1ull << 4),
        HEADER_DBTYPE     = (1ull << 5),
        LOOKUP            = (1ull << 6),
        SOURCE            = (1ull << 7),
        TAX_MAPPING       = (1ull << 8),
        TAX_NAMES         = (1ull << 9),
        TAX_NODES         = (1ull << 10),
        TAX_MERGED        = (1ull << 11),
        CA3M_DATA         = (1ull << 12),
        CA3M_INDEX        = (1ull << 13),
        CA3M_SEQ          = (1ull << 14),
        CA3M_SEQ_IDX      = (1ull << 15),
        CA3M_HDR          = (1ull << 16),
        CA3M_HDR_IDX      = (1ull << 17),
        TAX_BINARY        = (1ull << 18),


        GENERIC           = DATA | DATA_INDEX | DATA_DBTYPE,
        HEADERS           = HEADER | HEADER_INDEX | HEADER_DBTYPE,
        TAXONOMY          = TAX_MAPPING | TAX_NAMES | TAX_NODES | TAX_MERGED | TAX_BINARY,
        SEQUENCE_DB       = GENERIC | HEADERS | TAXONOMY | LOOKUP | SOURCE,
        SEQUENCE_ANCILLARY= SEQUENCE_DB & (~GENERIC),
        SEQUENCE_NO_DATA_INDEX = SEQUENCE_DB & (~DATA_INDEX),

        ALL               = (size_t) -1,
    };
};

class MemoryMapped;

template <typename T>
class DBReader : public MemoryTracker {
public:
    struct Index {
        T id;
        size_t offset;
        size_t length;

        // we need a non-strict-weak ordering function here
        // so our upper_bound call works correctly
        static bool compareByIdOnly(const Index &x, const Index &y) {
            return x.id <= y.id;
        }

        static bool compareById(const Index &x, const Index &y) {
            if (x.id < y.id)
                return true;
            if (y.id < x.id)
                return false;
            if (x.offset < y.offset)
                return true;
            if (y.offset < x.offset)
                return false;
            if (x.length < y.length)
                return true;
            if (y.length < x.length)
                return false;
            return false;
        }

        static bool compareByOffset(const Index &x, const Index &y) {
            if (x.offset < y.offset)
                return true;
            if (y.offset < x.offset)
                return false;
            if (x.id < y.id)
                return true;
            if (y.id < x.id)
                return false;
            if (x.length < y.length)
                return true;
            if (y.length < x.length)
                return false;
            return false;
        }

        // strict-weak ordering by length, then offset, then id
        static bool compareByLength(const Index &x, const Index &y) {
            if (x.length < y.length)
                return true;
            if (y.length < x.length)
                return false;
            if (x.offset < y.offset)
                return true;
            if (y.offset < x.offset)
                return false;
            return x.id < y.id;
        }
    };

    struct LookupEntry {
        T id;
        std::string entryName;
        DBKeyType fileNumber;

        // we need a non-strict-weak ordering function here
        // so our upper_bound call works correctly
        static bool compareByIdOnly(const LookupEntry& x, const LookupEntry& y) {
            return x.id <= y.id;
        }

        static bool compareById(const LookupEntry& x, const LookupEntry& y) {
            if (x.id < y.id)
                return true;
            if (y.id < x.id)
                return false;
            if (x.entryName < y.entryName)
                return true;
            if (y.entryName < x.entryName)
                return false;
            if (x.fileNumber < y.fileNumber)
                return true;
            if (y.fileNumber < x.fileNumber)
                return false;
            return false;
        }

        static bool compareByAccessionOnly(const LookupEntry& x, const LookupEntry& y){
            return x.entryName.compare(y.entryName) <= 0;
        }

        static bool compareByAccession(const LookupEntry& x, const LookupEntry& y) {
            if (x.entryName < y.entryName)
                return true;
            if (y.entryName < x.entryName)
                return false;
            if (x.id < y.id)
                return true;
            if (y.id < x.id)
                return false;
            if (x.fileNumber < y.fileNumber)
                return true;
            if (y.fileNumber < x.fileNumber)
                return false;
            return false;
        }
    };

    struct SourceEntry{
        T id;
        std::string fileName;

        static bool compareByIdOnly(const SourceEntry& x, const SourceEntry& y) {
            return x.id <= y.id;
        }

        static bool compareById(const SourceEntry& x, const SourceEntry& y) {
            if (x.id < y.id)
                return true;
            if (y.id < x.id)
                return false;
             return (x.fileName < y.fileName);
        }

        static bool compareByFileNameOnly(const SourceEntry& x, const SourceEntry& y){
            return x.fileName.compare(y.fileName) <= 0;
        }

        static bool compareByFileName(const SourceEntry& x, const SourceEntry& y) {
            return (x.fileName < y.fileName);
        }
    };

    // = USE_DATA|USE_INDEX
    DBReader(const char* dataFileName, const char* indexFileName, int threads, int mode);

    DBReader(Index* index, size_t size, size_t aaDbSize, T lastKey,
             int dbType, size_t maxSeqLen, int threads);

    void setDataFile(const char* dataFileName);

    virtual ~DBReader();

    bool open(int sort);

    void close();

    const char* getDataFileName() { return dataFileName; }

    const char* getIndexFileName() { return indexFileName; }

    size_t getAminoAcidDBSize();

    size_t getDataSize() { return dataSize; }
    void setDataSize(size_t newSize) { dataSize = newSize; }

    char* getData(size_t id, int thrIdx);

    char* getDataCompressed(size_t id, int thrIdx);

    char* getUnpadded(size_t id, int thrIdx);

    char* getDataUncompressed(size_t id);

    void touchData(size_t id);

    char* getDataByDBKey(T key, int thrIdx);

    char * getDataByOffset(size_t offset);

    size_t getSize() const;

    size_t getMaxSeqLen(){
            return (Parameters::isEqualDbtype(dbtype, Parameters::DBTYPE_HMM_PROFILE ) ) ?
                    (std::max(maxSeqLen, (size_t) 1)) / Sequence::PROFILE_READIN_SIZE :
                    (std::max(maxSeqLen, (size_t) 2));
    }

    T getDbKey(size_t id);


    size_t getSeqLen(size_t id){
        if (id >= size){
            Debug(Debug::ERROR) << "Invalid database read for id=" << id << ", database index=" << indexFileName << "\n";
            Debug(Debug::ERROR) << "getSeqLen: local id (" << id << ") >= db size (" << size << ")\n";
            EXIT(EXIT_FAILURE);
        }
        size_t length;
        if (local2id != NULL) {
            length=index[local2id[id]].length;
        }else if (index2dbfile != NULL) {
            length=getEntryLen(id);
        }else{
            length=index[id].length;
        }

        if(Parameters::isEqualDbtype(dbtype, Parameters::DBTYPE_HMM_PROFILE ) ){
            // -1 null byte
            return (std::max(length, (size_t) 1) - 1) / Sequence::PROFILE_READIN_SIZE;
        }else{
            // -2 newline and null byte
            return (std::max(length, (size_t) 2) - 2);
        }
    }

    size_t getEntryLen(size_t id){
        if (id >= size){
            Debug(Debug::ERROR) << "Invalid database read for id=" << id << ", database index=" << indexFileName << "\n";
            Debug(Debug::ERROR) << "getEntryLen: local id (" << id << ") >= db size (" << size << ")\n";
            EXIT(EXIT_FAILURE);
        }
        if (local2id != NULL) {
            return index[local2id[id]].length;
        }else if (index2dbfile != NULL) {
            if (entryOffsetsFileNames.empty() == false) {
                size_t pos = findLoadedEntryOffsetsPos(id);
                return loadedBuffer.entryOffsets[pos + 1] - loadedBuffer.entryOffsets[pos];
            }
            return index[findIdRange(id)].length;
        }else{
            return index[id].length;
        }
    }

    size_t getSeqLenFromLoadedIndex(size_t id) {
        size_t length = getEntryLenFromLoadedIndex(id);
        if (Parameters::isEqualDbtype(dbtype, Parameters::DBTYPE_HMM_PROFILE)) {
            return (std::max(length, (size_t) 1) - 1) / Sequence::PROFILE_READIN_SIZE;
        }
        return std::max(length, (size_t) 2) - 2;
    }

    size_t getEntryLenFromLoadedIndex(size_t id) {
        if (indexFirst == 0 && indexSize == size) {
            return getEntryLen(id);
        }
        return index[findLoadedIndexPos(id)].length;
    }

    size_t maxCount(char c);

    void remapData();

    // linfinity, or standard after openBatchReader
    void loadData(size_t idBegin, size_t idEnd);
    void prefetchData(size_t idBegin, size_t idEnd);
    void loadData(const std::vector<DBKeyType> &ids, size_t freeIdEnd = SIZE_MAX, size_t keepIdEnd = SIZE_MAX);
    // all threads of a team call it with the same ids
    void prefetchData(const std::vector<DBKeyType> &ids);
    void openBatchReader();
    void openMarkedEntries(int indexFd = -1, const std::string &indexFile = "");
    bool markEntry(size_t id) {
        uint64_t bit = 1ull << (id % 64);
        return (__sync_fetch_and_or(&entryMarks[id / 64], bit) & bit) == 0;
    }
    bool isEntryMarked(size_t id) const {
        return ((__atomic_load_n(&entryMarks[id / 64], __ATOMIC_RELAXED) >> (id % 64)) & 1) != 0;
    }

    void loadMarkedEntries(size_t bytes, char *buffer = NULL, size_t bufferSize = 0);
    size_t getMarkedEntriesMemory() const { return (size / 64 + 1) * (sizeof(uint64_t) + sizeof(LoadedEntries)); }

    static const size_t MARKED_READ_SIZE = 1024 * 1024;
    // linfinity
    void startLoadData(size_t idBegin, size_t idEnd, size_t readSize);
    size_t waitForLoadedData();
    size_t getPrefetchBufferSize(size_t idBegin, size_t idEnd);
    void setBlockCacheSize(size_t cacheSize);
    size_t getIdBlock(size_t id) const;
    // a pinned block stays in the block cache, so the entries in it can be read after the lock around loadData
    void pinBlock(size_t block) { __sync_fetch_and_add(&blockPins[block], 1); }
    void unpinBlock(size_t block) { __sync_fetch_and_sub(&blockPins[block], 1); }
    const std::vector<size_t> &getBlockIdOffsets() const { return blockIdOffsets; }
    // linfinity local copy
    void setLocalBlocks(const std::string &localDataFileName, const std::vector<char> &blocks);

    void setLocalBlock(size_t block);
    void setLocalBlockCacheSize(size_t cacheSize) { localBlockCacheSize = cacheSize; }

    void setLocalCopyFiles(const std::vector<int> &fds, const std::vector<std::string> *names) { localCopyFds = fds; localCopyNames = names; }
    int writeLoadedData(const std::vector<int> &fds);

    // linfinity headers
    size_t getHeadersSize(size_t idBegin, size_t idEnd);

    // linfinity cluster databases
    size_t findEntryByOffset(size_t offset) {
        return findEntryByIndexColumn(1, offset);
    }
    size_t findEntryByKey(size_t key) {
        return findEntryByIndexColumn(0, key);
    }
    Index getIndexEntry(size_t id);
    void readIndexPairs(size_t first, size_t last, uint64_t *indexPairs);
    void readData(size_t offset, size_t bytes, char *destination);
    int getBufferedFd() const { return bufferedFds[0]; }
    char *getDataFromLoadedBuffer(size_t key);

    struct LoadedBufferCursor {
        LoadedBufferCursor() : range(SIZE_MAX), block(SIZE_MAX), cachedBlock(NULL), requestEnd(SIZE_MAX) {}
        size_t range;
        size_t block;
        const BatchReader::ReadRequest *cachedBlock;
        size_t requestEnd;
    };
    char *getDataFromLoadedBuffer(size_t key, LoadedBufferCursor &cursor);

    size_t bsearch(const Index * index, size_t size, T value);

    // does a binary search in the index and returns index of the entry with dbKey
    // returns DB_ENTRY_NOT_FOUND if the key is not contained in index
    size_t getId (T dbKey);

    // does a binary search in the lookup and returns index of the entry
    size_t getLookupSize() const;
    size_t getLookupIdByKey(T dbKey);
    size_t getLookupIdByAccession(const std::string& accession);
    T getLookupKey(size_t id);
    std::string getLookupEntryName(size_t id);
    DBKeyType getLookupFileNumber(size_t id);
    LookupEntry* getLookup() { return lookup; };

    size_t getSourceSize() const;
    std::string getSourceFileName(size_t id);
    size_t getSourceIdByFileName(const std::string& fileName);
    T getSourceKey(size_t id);

    void sortSourceById(); // temporary way to sort source by id
    void sortSourceByFileName(); // temporary way to sort source by filename

    static const int NOSORT = 0;
    static const int SORT_BY_LENGTH = 1;
    static const int LINEAR_ACCCESS = 2;
    static const int SORT_BY_ID     = 3;
    static const int SORT_BY_LINE   = 4; // the local IDs correspond to the line number in the original index file
    static const int SHUFFLE        = 5;
    static const int HARDNOSORT = 6; // do not even sort by ids.
    static const int SORT_BY_ID_OFFSET = 7;
    static const int SORT_BY_OFFSET = 8; // only offset sorting saves memory and does not support random access
    static const int SORT_BY_WEIGHTS= 9;


    static const unsigned int USE_INDEX      = 0;
    static const unsigned int USE_DATA       = 1;
    static const unsigned int USE_WRITABLE   = 2;
    static const unsigned int USE_FREAD      = 4;
    static const unsigned int USE_LOOKUP     = 8;
    static const unsigned int USE_LOOKUP_REV = 16;
    static const unsigned int USE_SOURCE     = 32;
    static const unsigned int USE_SOURCE_REV = 64;
    static const unsigned int USE_LINFINITY  = 128;

    static const unsigned int USE_S3         = 256;

    static const unsigned int USE_LAZY_INDEX = 512;


    // compressed
    static const int UNCOMPRESSED    = 0;
    static const int COMPRESSED     = 1;

    char * getDataForFile(size_t fileIdx){
        return dataFiles[fileIdx];
    }

    size_t getDataFileCnt(){
        return dataFileCnt;
    }

    size_t getDataSizeForFile(size_t fileIdx){
        return dataSizeOffset[fileIdx+1]-dataSizeOffset[fileIdx];
    }

    std::vector<std::string> getDataFileNames(){
        return dataFileNames;
    }

    size_t getTotalDataSize(){
        return totalDataSize;
    }

    static void moveDatafiles(const std::vector<std::string>& files, const std::string& destination);

    static void moveDb(const std::string &srcDbName, const std::string &dstDbName);

    static void removeDb(const std::string &databaseName);

    static void lookupEntryToBuffer(std::string& buffer, const LookupEntry& entry);

    static void aliasDb(const std::string &databaseName, const std::string &alias, DBFiles::Files dbFilesFlags = DBFiles::ALL);
    static void softlinkDb(const std::string &databaseName, const std::string &outDb, DBFiles::Files dbFilesFlags = DBFiles::ALL);
    static void copyDb(const std::string &databaseName, const std::string &outDb, DBFiles::Files dbFilesFlags = DBFiles::ALL);

    char *mmapData(FILE *file, size_t *dataSize);

    bool readIndex(char *data, size_t indexDataSize, Index *index, size_t & dataSize);

    void loadIndex(char *indexDataChar = NULL, size_t indexDataSize = 0);
    void loadIndex(int fd, const std::string &fileName, size_t first, size_t end);
    char *mapIndexData(MemoryMapped &indexData);

    void readIndexLines(char *data, size_t begin, size_t end, std::vector<Index> &records);

    void readLookup(char *data, size_t dataSize, LookupEntry *lookup);

    void readSource(char *data, size_t dataSize, SourceEntry *source);

    void readIndexId(T* id, char * line, const char** cols);

    DBKeyType indexIdToNum(T* id);

    void readMmapedDataInMemory();

    void mlock();

    void sortIndex(bool isSortedById);
    void sortIndex(float *weights);
    bool isSortedByOffset();

    void setSortedByOffset(bool sorted) { sortedByOffset = sorted; }

    bool hasPlainEntries() const { return compression == UNCOMPRESSED && padded == 0; }

    void unmapData();

    size_t getDataOffset(T i);


    Index* getIndex() {
        if (entryOffsetsFileNames.empty() == false) {
            Debug(Debug::ERROR) << "Call of getIndex is not allowed for the headers or clusters of a linfinity database " << dataFileName << "\n";
            EXIT(EXIT_FAILURE);
        }
        return index;
    }

    size_t getIndexSize() const {
        return indexSize;
    }

    unsigned int getRangeDataFile(size_t range) const {
        return index2dbfile[range];
    }

    Index* getIndex(size_t id) {
        if (local2id != NULL) {
            return index + local2id[id];
        }
        return index + id;
    }


    void printMagicNumber();

    T getLastKey();

    static size_t indexMemorySize(const DBReader<DBKeyType> &idx);

    static char* serialize(const DBReader<DBKeyType> &idx);

    static DBReader<DBKeyType> *unserialize(const char* data, int threads);

    int getDbtype() const {
        return dbtype;
    }

    static inline uint16_t getExtendedDbtype(int dbtype) {
        // remove first (compressed) and last bit (compatbility for compressed)
        return (uint16_t)((uint32_t)dbtype >> 16) & 0x7FFE;
    }

    static inline int setExtendedDbtype(int dbtype, uint16_t extended) {
        return dbtype | ((extended & 0x7FFE) << 16);
    }

    const char* getDbTypeName() const {
        return Parameters::getDbTypeName(dbtype);
    }


    struct sortIndecesById {
        sortIndecesById(const Index * ind) : _ind(ind) {}
        bool operator() (size_t i, size_t j) const {
            return (_ind[i].id < _ind[j].id); 
        }
        const Index * _ind;
    };

    struct compareIndexLengthPairByIdKeepTrack {
        bool operator() (const std::pair<Index, std::pair<size_t, size_t> >& lhs, const std::pair<Index, std::pair<size_t, size_t> >& rhs) const{
            return (lhs.first.id < rhs.first.id);
        }
    };

    struct comparePairBySeqLength {
        bool operator() (const std::pair<size_t, size_t>& lhs, const std::pair<size_t, size_t>& rhs) const{
            if(lhs.second > rhs.second)
                return true;
            if(rhs.second > lhs.second)
                return false;
            if(lhs.first < rhs.first  )
                return true;
            if(rhs.first < lhs.first )
                return false;
            return false;
        }
    };

    struct comparePairByWeight {
        bool operator() (const std::pair<size_t, float>& lhs, const std::pair<size_t, float>& rhs) const{
            if(lhs.second > rhs.second)
                return true;
            if(rhs.second > lhs.second)
                return false;
            if(lhs.first < rhs.first  )
                return true;
            if(rhs.first < lhs.first )
                return false;
            return false;
        }
    };

    struct comparePairByIdAndOffset {
        bool operator() (const std::pair<size_t, Index>& lhs, const std::pair<size_t, Index>& rhs) const{
            if(lhs.second.id < rhs.second.id)
                return true;
            if(rhs.second.id < lhs.second.id)
                return false;
            if(lhs.second.offset < rhs.second.offset  )
                return true;
            if(rhs.second.offset < lhs.second.offset )
                return false;
            return false;
        }
    };


    struct comparePairByOffset{
        bool operator() (const std::pair<size_t, size_t >& lhs, const std::pair<size_t, size_t >& rhs) const{
            return (lhs.second < rhs.second);
        }
    };

    void setData(char *data, size_t dataSize);

    void setMode(const int mode);

    size_t getOffset(size_t id);

    size_t findNextOffsetid(size_t id);

    int isCompressed(){
        return isCompressed(dbtype);
    }

    static int isCompressed(int dbtype);

    void setSequentialAdvice();

    void releaseDataPages();
    void decomposeDomainByAminoAcid(size_t worldRank, size_t worldSize, size_t *startEntry, size_t *numEntries);

    // linfinity
    std::vector<size_t> getFileKeyOffsets(size_t fileCount);
    std::vector<size_t> getEvenNodeKeyOffsets(size_t nodeCount);

    std::vector<size_t> getSplitKeyOffsets(size_t idBegin, size_t idEnd, size_t splitSize, size_t keySize);
    size_t findIdRange(size_t id);
    size_t getRangeEndId(size_t range);
    size_t getSeqLenFromRange(size_t &range, size_t id);

    size_t getRangeRepresentativeCount(size_t range) const {
        return rangeRepresentativeCounts[range];
    }
    // seventh index column of a createsubdb subset
    size_t getRangeSeedMemberCount(size_t range) const {
        return rangeSeedMemberCounts[range];
    }

private:
    void checkClosed() const;
    size_t findLoadedEntryOffsetsPos(size_t id);
    bool isEntryLoaded(size_t id) const {
        return loadedEntries != NULL && ((loadedEntries[id / 64].marks >> (id % 64)) & 1) != 0;
    }
    size_t findLoadedIndexPos(size_t id) const {
        if (markedIndexFd >= 0) {
            return loadedEntries[id / 64].indexOffset + __builtin_popcountll(loadedEntries[id / 64].marks & ((1ull << (id % 64)) - 1));
        }
        return id - indexFirst;
    }
    size_t findEntryInDataFile(const Index &entry, size_t &fileOffset, size_t &readLength);
    size_t findEntryByIndexColumn(size_t column, size_t value);
    size_t planReadRequests(size_t idBegin, size_t idEnd, bool isReadingOffsets, std::vector<BatchReader::ReadRequest> &readRequests,
                            std::vector<size_t> &entryOffsets, std::vector<size_t> &keys,
                            std::vector<BatchReader::ReadRequest> &compressedReadRequests, std::vector<size_t> &requestFirstIds);
    size_t getLoadBufferSize(size_t idBegin, size_t idEnd);
    void locateIdEntry(size_t id, size_t &block, BatchReader::ReadRequest &entry);
    size_t planIdReadRequests(const std::vector<DBKeyType> &ids, const std::vector<BatchReader::ReadRequest> *entryRequests,
                              std::vector<BatchReader::ReadRequest> &readRequests, std::vector<size_t> &requestFirstIds);
    void loadIds(size_t idBegin, size_t idEnd, const std::vector<DBKeyType> *ids, size_t freeIdEnd = SIZE_MAX, size_t keepIdEnd = SIZE_MAX);
    void decompressLoadedBuffer();
    size_t getIdOffset(size_t range, size_t id);
    char *allocateReadBuffer(size_t bytes);
    void readMarkedEntries(bool isReadingIndex);

    int threads;

    int dataMode;

    char* dataFileName;
    char* indexFileName;

    // number of entries in the index
    size_t size;

    // offset for all datafiles
    char** dataFiles;
    size_t * dataSizeOffset;
    size_t dataFileCnt;
    size_t totalDataSize;
    std::vector<std::string> dataFileNames;


    // summed up size of all entries
    size_t dataSize;
    // Last Key in Index
    T lastKey;
    // max seqLen
    size_t maxSeqLen;
    // flag to check if db was closed
    int closed;
    // stores the dbtype (if dbtype file exists)
    int dbtype;
    int compression;
    int padded;
    // set when the DB packs two alphabets into one byte; see the note in the DBReader constructor
    bool packedAlphabet;
    char ** compressedBuffers;
    size_t * compressedBufferSizes;
    ZSTD_DStream ** dstream;

    size_t indexSize;
    Index * index;
    // id of index[0]
    size_t indexFirst;
    size_t lookupSize;
    LookupEntry * lookup;
    size_t sourceSize;
    SourceEntry * source;
    bool sortedByOffset;

    // local indices into this reader's own arrays (0..size); DBLocalId is 32-bit by default and
    // 64-bit under MMSEQS_INT64_IDS, so this stays 4 bytes/entry in the default build.
    DBLocalId * id2local;
    DBLocalId * local2id;

    // linfinity: data file of each range
    unsigned int * index2dbfile;
    // header offsets or binary cluster index
    std::vector<std::string> entryOffsetsFileNames;
    std::vector<size_t> rangeRepresentativeCounts;
    std::vector<size_t> rangeSeedMemberCounts;
    // range of every 2^idRangeShift-th key
    std::vector<size_t> idRangeTable;
    size_t idRangeShift;
    // uint64 (key, offset) pairs in <clu>.index.<node>
    bool hasBinaryIndex;
    // zstd seekable headers
    std::vector<std::vector<size_t> > frameOffsets;
    std::vector<size_t> uncompressedFrameSizes;
    std::vector<int> dataFds;
    // without O_DIRECT for key loads and index searches
    std::vector<int> bufferedFds;
    void openDataFile(const std::string &fileName, size_t fileSize, std::vector<int> &fds, std::vector<int> &bufferedFds);
    BatchReader * batchReader;
    struct EntryReadBuffer {
        char *buffer;
        size_t allocatedSize;
        size_t idBegin;
        size_t idEnd;
        std::vector<BatchReader::ReadRequest> readRequests;
        std::vector<size_t> entryOffsets;
        std::vector<size_t> keys;
        std::vector<BatchReader::ReadRequest> compressedReadRequests;
        std::vector<size_t> requestFirstIds;
        bool isIdLoad;
        bool isPrefetched;
        // blocks of the last read requests
        std::vector<size_t> blocks;
    };
    EntryReadBuffer loadedBuffer, prefetchBuffer;
    // one request per id of prefetchData
    std::vector<BatchReader::ReadRequest> prefetchIdRequests;

    // marked entries of 64 ids
    struct LoadedEntries {
        uint64_t marks;
        size_t indexOffset;
        size_t bufferOffset;
    };
    uint64_t *entryMarks;
    LoadedEntries *loadedEntries;
    int markedIndexFd;
    std::string markedIndexFile;

    // startLoadData
    size_t readChunkIdEnd;
    size_t readChunkSize;

    // block cache
    void cacheBlocks(EntryReadBuffer &buffer);
    void freeBlocks(size_t idEnd, size_t neededSize, bool isLocal = false, size_t loadId = 0, size_t keepIdEnd = SIZE_MAX);
    std::map<size_t, BatchReader::ReadRequest>::iterator freeCachedBlock(std::map<size_t, BatchReader::ReadRequest>::iterator cached);
    size_t getFreeCacheSize(bool isLocal) const;
    bool isLocalBlock(size_t block) const { return localBlocks.empty() == false && localBlocks[block]; }
    std::vector<size_t> blockIdOffsets;
    std::vector<size_t> blockMissSizes;
    std::vector<unsigned int> blockPins;
    bool isBlockPinned(size_t block) const { return __atomic_load_n(&blockPins[block], __ATOMIC_ACQUIRE) != 0; }
    std::map<size_t, BatchReader::ReadRequest> cachedBlocks;
    size_t blockCacheSize;
    size_t blockCacheUsedSize;
    std::vector<char> localBlocks;
    std::vector<int> localDataFds;
    std::vector<int> localBufferedFds;
    size_t localBlockCacheSize;
    size_t localBlockCacheUsedSize;
    std::vector<int> localCopyFds;
    const std::vector<std::string> *localCopyNames;
    bool prepareBufferToLoad(EntryReadBuffer &buffer, size_t idBegin, size_t idEnd, const std::vector<DBKeyType> *ids,
                             const std::vector<BatchReader::ReadRequest> *entryRequests, size_t freeIdEnd = SIZE_MAX, size_t keepIdEnd = SIZE_MAX);

    bool dataMapped;
    int accessType;

    bool externalData;

    bool didMlock;

    // needed to prevent the compiler from optimizing away the loop
    char magicBytes;

};

// Defined in DBReaderSortIndex.cpp
template<> void DBReader<std::string>::sortIndex(bool isSortedById);
template<> void DBReader<DBKeyType>::sortIndex(bool isSortedById);
template<> void DBReader<DBKeyType>::sortIndex(float *weights);

#endif
