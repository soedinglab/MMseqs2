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
    static void writeRepresentativeBits(const std::string &db, DBReader<DBKeyType> &seqDbr, const uint64_t *bits, size_t firstKey, size_t keyCount,
                                        const std::vector<size_t> &rangeSeedMemberCounts = std::vector<size_t>());
    static void gatherRepresentativeIndex(const std::string &db);
    static void writeClusterThreadEntries(BatchWriter &batchWriter, FILE *dataFile, const std::string &dataFileName, FILE *indexFile, const std::string &indexFileName,
                                          std::vector<std::string> &threadBuffers, std::vector<std::vector<uint64_t> > &threadEntries, size_t &dataSize, size_t &indexSize);
    static void closeClusterFiles(FILE *dataFile, const std::string &dataFileName, FILE *indexFile, const std::string &indexFileName, size_t dataSize, size_t indexSize);
};

#endif
