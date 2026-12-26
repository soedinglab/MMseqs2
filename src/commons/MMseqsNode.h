#ifndef MMSEQS_NODE_H
#define MMSEQS_NODE_H

#include "IndexTypes.h"
#include "Debug.h"

#include <cstdio>
#include <ctime>
#include <string>
#include <vector>

class BatchWriter;
template <typename T> class DBReader;

struct ClusterPair {
    DBKeyType repKey;
    DBKeyType memberKey;

    static bool compareByMember(const ClusterPair &first, const ClusterPair &second) {
        return first.memberKey < second.memberKey;
    }

    static bool compareByRep(const ClusterPair &first, const ClusterPair &second) {
        if (first.repKey != second.repKey) {
            return first.repKey < second.repKey;
        }
        if ((first.memberKey == first.repKey) != (second.memberKey == second.repKey)) {
            return first.memberKey == first.repKey;
        }
        return first.memberKey < second.memberKey;
    }
};

class MMseqsNode {
public:
    static const unsigned int MASTER = 0;

    static unsigned int rank;
    static unsigned int nodeCount;

    static void init();
    static inline bool isMaster() {
        return rank == MASTER;
    }
    // with two or more nodes the master only clusters
    static inline unsigned int getFirstAlignNode() {
        return (nodeCount > 1) ? 1 : 0;
    }

    static void reportUnusableLocalTmp(const std::string &reason);
    static std::string checkLocalTmp(const std::string &localTmp, const std::string &dbFile);

    class WaitWarning {
    public:
        WaitWarning();
        void check(const std::string &what);
        void reset();

    private:
        time_t start;
        size_t nextSeconds;
    };

    static void publishRunFile(const std::string &file, const std::string &content);
    static std::string waitForRunFile(const std::string &file);

    struct ProgressFile {
        ProgressFile() : fd(-1), isDirectoryRefreshChecked(false), isOpenedPerRead(false), invalidLineSince(0), invalidLineAttempts(0) {}
        ProgressFile(const ProgressFile &) = delete;
        ProgressFile &operator=(const ProgressFile &) = delete;
        ~ProgressFile();
        void publish(const std::string &content);
        bool read(std::string &content);
        size_t read(char *data, size_t size, size_t offset);

        std::string file;
        int fd;
        bool isDirectoryRefreshChecked;
        bool isOpenedPerRead;
        std::vector<char> buffer;
        time_t invalidLineSince;
        unsigned int invalidLineAttempts;

    private:
        void checkDirectoryRefresh();
    };

    static void checkExchangeFile(const std::string &fileName, size_t size, uint64_t exchangeFileNumber, const char *stage, bool mayRewrite);
    static size_t readExchangeIndexLines(ProgressFile &index, size_t firstLine, size_t wordsPerLine, std::vector<uint64_t> &lines);
    static const size_t EXCHANGE_FILE_HEADER_SIZE = 2 * sizeof(uint64_t);
    static FILE *createExchangeFile(const std::string &fileName, uint64_t exchangeFileNumber);
    static void writeExchangeFile(const std::string &fileName, uint64_t exchangeFileNumber, const char *data, size_t size, const std::string &indexFile,
                                  const std::vector<uint64_t> &line);
    static int tryOpenExchangeFile(const std::string &file, size_t expectedSize, uint64_t expectedNumber,
                                   size_t &observedSize, uint64_t &observedNumber, int &lastError, int openFlags = 0);
    static int waitForExchangeFile(const std::string &file, size_t size, uint64_t exchangeFileNumber);
    static uint64_t getRecordChecksum(const char *data, size_t size);
    static std::string describeExchangeFile(size_t size, size_t observedSize, uint64_t fileNumber, uint64_t observedFileNumber, int error);
    static void checkRecordChecksum(const char *data, size_t size, uint64_t checksum, const char *fileName, size_t fileOffset);

    static std::string barrier(const std::string &file, const std::string &content = "");
    static std::string removeOnceRead(const std::string &file, const std::string &content = "");

    // phase, rank and seconds
    static void addPhaseTime(std::string &phaseTimes, const std::string &phase, Timer &timer);
    static void printPhaseTimes(const std::string &phaseTimes);
    struct PrintedProgress {
        PrintedProgress() : printedPermille(0), printedSeconds(0) {}
        Timer timer;
        size_t printedPermille;
        double printedSeconds;
    };
    static void printProgress(PrintedProgress &progress, size_t before, size_t after, size_t total);
    static std::string formatBytes(size_t bytes);

    class SplitQueue {
    public:
        SplitQueue(const std::string &name, size_t splitCount);
        size_t takeNextSplit();
        void removeTakenSplitFiles();
        size_t getSplitCount(size_t node) const;

    private:
        bool takeSplit(size_t item);
        size_t getSplit(size_t node, size_t round) const;

        const std::string name;
        const size_t splitCount;
        size_t nextRound;
        std::vector<size_t> splitsLeft;
        size_t nextNode;
    };

    // host:device of a directory on local flash, empty otherwise
    static std::string getLocalDevice(const std::string &dir);
    static size_t getSmallestMemoryLimit(const std::string &file, size_t memoryLimit, int threads = 0, const std::string &localDirectory = "", size_t *localNodeCount = NULL);

    struct ExchangeReader {
        FILE *file;
        std::string fileName;
        size_t pos;
        size_t end;
        std::vector<char> buffer;
        size_t bufferPos;
        size_t bufferEnd;
        size_t recordEnd;
        size_t lastRecord;
        char *ownRecords;
        size_t punchEnd;
        std::vector<char> encoded;
        size_t encodedPos;
        size_t encodedEnd;
        ClusterPair previous;
    };

    // threadOffsets and cutOffsets become encoded offsets
    static void encodeExchangeRecords(const char *records, std::vector<size_t> &threadOffsets, std::vector<size_t> &cutOffsets, size_t skipBegin, size_t skipEnd,
                                      bool isClusterPair, bool (*compare)(const ClusterPair &, const ClusterPair &), std::vector<std::vector<char> > &threadRecords);

    static size_t writeExchangeTable(int fd, const std::string &fileName, const std::vector<size_t> &flushOffsets, size_t columnCount, const std::vector<size_t> &tail, size_t tableOffset);
    static void readExchangeTableColumns(int fd, const std::string &fileName, size_t tableOffset, size_t flushCount, size_t column, std::vector<size_t> &offsets);
    static void closeExchangeTableFile(FILE *file, const std::string &fileName, const std::vector<size_t> &flushOffsets, size_t columnCount, size_t tableOffset);
    static int openExchangeTableFile(const std::string &fileName, size_t &tableOffset, size_t &flushCount);
    static void addExchangeFlush(std::vector<size_t> &indexData, size_t &writtenSize, const std::vector<size_t> &nodeOffsets, size_t lineBegin, size_t lineEnd);
    static void keepOwnExchangeRecords(const std::string &exchange, char *records, size_t size);
    static std::string closeExchange(FILE *file, const std::string &fileName, const std::string &indexFile, const std::vector<size_t> &indexData);
    static void openExchange(const std::string &index, const std::string &prefix, std::vector<ExchangeReader> &readers, std::vector<FILE *> &files);
    static size_t readExchangeRecordsUpTo(std::vector<ExchangeReader> &readers, size_t bufferMemory, size_t (*getRecordSize)(const char *, size_t),
                                          bool (*compare)(const ClusterPair &, const ClusterPair &), const ClusterPair &last,
                                          std::vector<char> &records, std::vector<size_t> *recordOffsets, const std::string &prefix);
    static size_t readExchangeCompressedBlocks(std::vector<ExchangeReader> &readers, const std::vector<std::vector<std::pair<size_t, size_t> > > &readerLengthOffsets, size_t bufferMemory, size_t maxCompressedBlockSize,
                                               size_t bufferBegin, size_t bufferEnd, char *buffer, std::vector<std::pair<size_t, size_t> > *compressedBlocks, const std::string &prefix);
    static void closeExchangeFiles(std::vector<FILE *> &files, const std::string &prefix);

    struct ClusterPairWriter {
        ClusterPairWriter(const std::string &exchange, size_t pairCapacity, bool (*compare)(const ClusterPair &, const ClusterPair &), const std::vector<size_t> &nodeKeyOffsets,
                          std::vector<size_t> *balancedKeyOffsets = NULL);
        ~ClusterPairWriter();
        void add(DBKeyType repKey, DBKeyType memberKey) {
            if (pairCount == pairCapacity) {
                flush();
            }
            pairs[pairCount].repKey = repKey;
            pairs[pairCount].memberKey = memberKey;
            pairCount++;
        }

        void flush();
        std::string close(const uint64_t *singletonBits = NULL, size_t firstKey = 0, size_t keyCount = 0);

        const std::string exchange;
        const std::string fileName;
        FILE *file;
        ClusterPair *pairs;
        const size_t pairCapacity;
        size_t pairCount;
        bool (*compare)(const ClusterPair &, const ClusterPair &);
        const std::vector<size_t> &nodeKeyOffsets;
        std::vector<size_t> *balancedKeyOffsets;
        std::vector<size_t> binOffsets;
        std::vector<size_t> binByteOffsets;
        std::vector<size_t> indexData;
        size_t writtenSize;
        size_t keptPairCount;
    };

    static std::string sendClusterPairs(const std::string &clu, bool withRepresentative, bool (*compare)(const ClusterPair &, const ClusterPair &), const std::vector<size_t> &nodeKeyOffsets,
                                        const std::string &exchange, const std::string &receivedIndex = "", const std::string &receivedPrefix = "",
                                        uint64_t *representativeBits = NULL, const std::vector<size_t> &cluKeyOffsets = std::vector<size_t>(), size_t firstKey = 0, size_t keyCount = 0,
                                        std::vector<size_t> *balancedKeyOffsets = NULL);
    static void removeExchanges(const std::string &prefix, const std::string &lastExchange, const std::vector<std::string> &exchanges, const std::string &phaseTimes = "");
    static size_t findSplitEnd(DBReader<DBKeyType> &cluDb, size_t splitBegin, size_t splitOffset, size_t splitSize, size_t splitEntries, size_t entryEnd);
    static std::string getSeedMemberRequestsFile(const std::string &db, size_t node);
    static size_t findHeaderSplitEnd(DBReader<DBKeyType> &headers, size_t keyBegin, size_t keyEnd, size_t splitSize);

    static uint64_t *readRepresentativeBits(const std::string &db, const std::vector<size_t> &fileKeyOffsets, size_t firstKey, size_t keyCount);
    static void writeRepresentativeBits(const std::string &db, DBReader<DBKeyType> &seqDbr, const uint64_t *bits, size_t firstKey, size_t keyCount,
                                        const std::vector<size_t> &rangeSeedMemberCounts = std::vector<size_t>());
    static void gatherRepresentativeIndex(const std::string &db);

    static std::vector<size_t> getClusterKeyOffsets(const std::string &barrierFile, const std::string &clu, size_t keyCount, const std::string &firstKeySource = "");
    static std::vector<size_t> getBalancedClusterKeyOffsets(const std::string &file, const std::string &clu, size_t keyCount);
    static void readClusterKeys(const std::string &clu, const std::vector<size_t> &cluKeyOffsets, size_t keyBegin, size_t keyEnd, std::vector<DBKeyType> &keys);
    static void writeClusterThreadEntries(BatchWriter &batchWriter, FILE *dataFile, const std::string &dataFileName, FILE *indexFile, const std::string &indexFileName,
                                          std::vector<std::string> &threadBuffers, std::vector<std::vector<uint64_t> > &threadEntries, size_t &dataSize, size_t &indexSize);
    static void closeClusterFiles(FILE *dataFile, const std::string &dataFileName, FILE *indexFile, const std::string &indexFileName, size_t dataSize, size_t indexSize);
    static void writeClustering(const std::string &index, const std::string &prefix, const std::string &clu, const uint64_t *singletonBits, size_t firstKey, size_t keyCount);
};

#endif
