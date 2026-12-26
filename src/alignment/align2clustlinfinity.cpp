#include "align2clust.h"
#include "Alignment.h"
#include "DBWriter.h"
#include "FileUtil.h"
#include "MathUtil.h"
#include "S3Client.h"
#include "Timer.h"
#include "kmermatcher.h"

#include <algorithm>
#include <deque>
#include <queue>
#include <sys/stat.h>
#include <unistd.h>

#ifdef OPENMP
#include <omp.h>
#endif

static const size_t SEGMENT_LINE_WORDS = 6;
static const int FETCH_THREADS = 16;
static const int STEP_FETCH = 1;
static const int STEP_PACK = 2;
static const int STEP_WRITE = 4;
static const int STEP_CLUSTER = 8;
static const int STEP_COPY = 16;
static const int STEP_READ_ASSIGNED = 32;
static const int STEP_RECEIVE = 64;
static const int STEP_COUNT = 7;

struct LocalBlock {
    size_t block;
    size_t file;
    size_t offset;
    size_t size;
};

struct AssignedKeys {
    uint64_t *bits;

    bool operator()(DBKeyType key) const {
        return (__atomic_load_n(&bits[key / 64], __ATOMIC_RELAXED) >> (key % 64)) & 1;
    }

    void assign(DBKeyType key) {
        __sync_fetch_and_or(&bits[key / 64], 1ULL << (key % 64));
    }
};

struct SegmentReader {
    SegmentReader() : count(0), key(0), isLast(false), extra(0) {}
    MMseqsNode::ProgressFile index;
    size_t count;
    uint64_t key;
    bool isLast;
    uint64_t extra;
};

struct AcceptedLog {
    AcceptedLog() : pos(0) {}
    SegmentReader reader;
    // rep, member count, members
    std::vector<uint64_t> words;
    size_t pos;
};

struct PrefFile {
    DBReader<DBKeyType> *reader;
    size_t firstPartition;
    size_t partitionEnd;
    DBKeyType firstKey;
};

struct PrefRecord {
    DBKeyType rep;
    unsigned int sizeClass;
    size_t targetOffset;
    size_t targetCount;

    static bool compareByRep(const PrefRecord &first, const PrefRecord &second) {
        return first.rep < second.rep;
    }
};

// pinned loaded entries; the misses are valid until the next loadData
struct PinnedEntries {
    std::vector<const char *> data;
    std::vector<size_t> blocks;
    std::vector<size_t> misses;
};

struct Fetch {
    enum State { FREE, BUILT, REQUESTED, READY };
    Fetch() : state(FREE), number(0), orderBase(0), data(NULL), capacity(0), request(SIZE_MAX), missingNodes(0) {}
    int state;
    size_t number;
    uint64_t orderBase;
    // rep key, target count, targets
    std::vector<uint64_t> records;
    std::vector<size_t> recordOffsets;
    std::vector<DBKeyType> keys;
    std::vector<size_t> offsets;
    std::vector<char> isEmpty;
    char *data;
    size_t capacity;
    std::vector<DBKeyType> loadKeys;
    std::vector<std::vector<size_t> > nodeKeys;
    std::vector<size_t> receivedKeys;
    std::vector<size_t> nextParts;
    size_t request;
    size_t missingNodes;

    size_t find(DBKeyType key) const {
        return std::lower_bound(keys.begin(), keys.end(), key) - keys.begin();
    }
};

struct SentRequest {
    size_t number;
    size_t size;
    std::vector<size_t> offsets;
    bool isReceived;
};

struct ServedPart {
    size_t requestNode;
    size_t request;
    size_t number;
    size_t file;
    size_t fileSize;
    size_t offset;
    size_t size;
    size_t keyCount;
};

struct ServedRequest {
    size_t number;
    size_t size;
    size_t sectionBegin;
    size_t sectionEnd;
    bool isLoaded;
    std::vector<DBKeyType> keys;
    size_t nextKey;
    size_t nextPart;
};

struct NodeRequests {
    NodeRequests() : nextRead(0), nextRequest(0), receivedCount(0), isDone(false), failedSince(0), failedAttempts(0) {}
    MMseqsNode::ProgressFile progress;
    double nextRead;
    size_t nextRequest;
    size_t receivedCount;
    bool isDone;
    std::deque<ServedRequest> requests;
    std::vector<ServedPart> parts;
    time_t failedSince;
    unsigned int failedAttempts;
};

struct ServedBuffer {
    char *data;
    size_t size;
    std::vector<ServedPart> parts;
};

struct Candidate {
    DBKeyType rep;
    DBKeyType target;
    size_t targetIdx;
    size_t fetchedBegin;
    size_t fetchedEnd;
    bool isPassing;
};

struct ClusterIndex {
    ClusterIndex() : reader(NULL) {}
    DBReader<DBKeyType> *reader;
    std::vector<DBKeyType> blockKeys;
    std::vector<char> isBlockKeyRead;
    std::vector<std::vector<DBKeyType> > sampledKeys;
};

struct RepMapper {
    const Fetch *fetch;

    void operator()(Sequence &rep, BlockAligner &aligner, DBKeyType repKey) const {
        size_t idx = fetch->find(repKey);
        rep.mapSequence(repKey, repKey, fetch->data + fetch->offsets[idx], fetch->offsets[idx + 1] - fetch->offsets[idx] - 2);
        aligner.initUngappedQuery(&rep);
    }
};

struct ThreadAligners {
    Aligners aligners;
    UngappedLanes ungappedLanes;
    std::vector<ClusterPair> pairs;
    // batches with targets in the SWIPE lanes
    std::vector<size_t> laneBatches;
    std::vector<size_t> repMemberCheckOffsets;
    std::vector<DBKeyType> repKeys;
    std::vector<size_t> checkCandidates;
    bool isYielding;

    ThreadAligners(const Parameters &par, AlignmentScoring &scoring, size_t maxSeqLen, bool isSwipeEnabled, bool hasMembers)
        : aligners(par, scoring, maxSeqLen, isSwipeEnabled, hasMembers, NULL),
          ungappedLanes(par, scoring, aligners.blockAligner, aligners.query, maxSeqLen), isYielding(false) {}
};

struct SetSplit {
    size_t offset;
    size_t end;
    // member count, rep, members
    std::vector<DBKeyType> words;
    size_t pos;
};

struct SetClass {
    SetClass() : fd(-1), fileWords(0) {}
    std::vector<SetCoverCandidate> sets;
    std::vector<DBKeyType> members;
    std::vector<SetSplit> splits;
    int fd;
    size_t fileWords;

    size_t size() const {
        return sets.size() * sizeof(SetCoverCandidate) + members.size() * sizeof(DBKeyType);
    }
};

struct NodeState {
    NodeState(Parameters &par, DBReader<DBKeyType> &seqDbr, AlignmentScoring &scoring) : par(par), seqDbr(seqDbr), scoring(scoring) {}
    Parameters &par;
    DBReader<DBKeyType> &seqDbr;
    AlignmentScoring &scoring;
    std::string clu;
    size_t dbSize;
    size_t paddedSize;
    unsigned int classCount;
    uint64_t endKey;
    unsigned int firstAlignNode;
    unsigned int alignNodes;
    bool isAligning;
    bool isSwipeEnabled;
    unsigned int targetBits;
    AssignedKeys assigned;
    size_t notifyCount;
    int threads;
    enum StepState { STEP_IDLE, STEP_DUE, STEP_RUNNING };
    int stepStates[STEP_COUNT];
    unsigned int stepWaits[STEP_COUNT];
    double stepTimes[STEP_COUNT];
    size_t waitingTasks;
    // pref read, filter and copy tasks that no thread has started
    size_t waitingFetchTasks;

    // target splits
    std::vector<size_t> splitKeyOffsets;
    std::vector<unsigned int> splitNodes;

    // prefilter partitions
    std::vector<PrefFile> prefFiles;
    std::vector<size_t> partitionFirstKeys;
    std::vector<size_t> partitionSizes;
    size_t nextPartition;
    size_t prefBufferSize;
    std::vector<FILE *> classFiles;
    unsigned int nextClass;
    std::vector<PrefRecord> prefRecords;
    std::vector<uint64_t> prefTargets;
    uint64_t prefOrderBase;
    size_t nextPrefRecord;
    bool isPrefRead;
    // pref records with only the unassigned targets, for buildFetch
    std::vector<PrefRecord> filteredRecords;
    std::vector<uint64_t> filteredTargets;
    std::vector<unsigned int> filteredSizes;
    uint64_t filteredOrderBase;
    size_t nextFilteredRecord;
    size_t nextFilteredTarget;
    size_t filterRecordCount;

    // fetches
    std::vector<Fetch> fetches;
    Fetch memberFetch;
    size_t fetchSize;
    size_t builtFetches;
    size_t alignedFetches;
    bool isAligningDone;
    // --local-tmp copy
    std::string localDir;
    std::vector<std::string> localCopies;
    std::vector<std::string> dataFiles;
    std::vector<LocalBlock> localBlocks;
    size_t copiedBlocks;
    std::vector<int> sourceFds;
    std::vector<int> copyFds;
    std::vector<char> copyBuffer;

    // requests of this node
    MMseqsNode::ProgressFile requestProgress;
    size_t requestCount;
    size_t receivedCount;
    std::deque<SentRequest> sentRequests;
    MMseqsNode::ProgressFile *servedProgress;
    std::vector<size_t> waitingKeys;
    std::vector<time_t> failedSince;
    std::vector<unsigned int> failedAttempts;
    std::vector<char> partData;

    // served sequences
    NodeRequests *nodeRequests;
    ServedBuffer servedBuffers[2];
    std::vector<char> servedStaged;
    size_t servedFileSize;
    size_t packedFiles;
    size_t writtenFiles;
    std::vector<size_t> filePartCounts;
    bool isServedProgressChanged;
    size_t nextRequestNode;
    MMseqsNode::ProgressFile ownServedProgress;
    bool isServingDone;

    // accepted pairs of this node
    std::string acceptedName;
    std::vector<uint64_t> handedWords;
    uint64_t handedKey;
    bool isHandedLast;
    size_t acceptedSegments;
    std::vector<uint64_t> acceptedWords;
    uint64_t lastAcceptedRep;
    size_t acceptedCount;
    uint64_t alignedKey;
    Timer acceptedTimer;
    std::vector<ClusterPair> donePairs;
    std::vector<char> isBatchDone;
    size_t loggedBatches;
    bool isWritingAccepted;

    // clustering
    AcceptedLog *logs;
    std::string assignedName;
    size_t assignedSegments;
    size_t removedAssignedSegments;
    SegmentReader assignedReader;
    std::vector<uint64_t> assignedWords;
    bool isAssignedRead;
    uint64_t clusteredKey;
    bool isClusteringDone;
    size_t maxSegmentPairs;
    std::vector<ClusterPair> assignedPairs;
    size_t clusteredMembers;
    std::vector<SetClass> setClasses;
    unsigned int setClass;
    bool isSetClassSorted;
    std::priority_queue<SetCoverCandidate, std::vector<SetCoverCandidate>, SetCoverComparator> sets;
    size_t setSize;
    size_t setLimit;
    std::string setsName;
    MMseqsNode::ClusterPairWriter *pairWriter;
    MMseqsNode::PrintedProgress progress;

    // round 2
    std::vector<size_t> cluKeyOffsets;
    ClusterIndex *cluIndexes;
    Timer progressTimer;
    double progressSeconds;
    std::vector<double> servedReads;

    bool isProgressDue(double &nextRead) {
        double now = progressTimer.getTimediff();
        if (now < nextRead) {
            return false;
        }
        nextRead = now + progressSeconds;
        return true;
    }

    ThreadAligners **threadAligners;
    size_t maxSeqLen;

    size_t servedBufferSize() const {
        return 2 * servedFileSize + 2 * maxSeqLen + 4096;
    }

    unsigned int getSplitNode(DBKeyType key) const {
        return splitNodes[std::upper_bound(splitKeyOffsets.begin(), splitKeyOffsets.end(), static_cast<size_t>(key)) - splitKeyOffsets.begin() - 1];
    }
};

static const char PACK_ALPHABET[] = "\0\nABCDEFGHIJKLMNOPQRSTUVWXYZ*-";
static const unsigned char RAW_ENTRY = 31;
static unsigned char packCodes[256];

static size_t getPackedSize(size_t len) {
    return (5 * len + 7) / 8;
}

static bool packEntry(const char *entry, size_t len, char *packed) {
    for (size_t i = 0; i < len; i += 8) {
        size_t group = std::min(static_cast<size_t>(8), len - i);
        uint64_t word = 0;
        for (size_t j = 0; j < group; j++) {
            unsigned char code = packCodes[static_cast<unsigned char>(entry[i + j])];
            if (code == RAW_ENTRY) {
                return false;
            }
            word |= static_cast<uint64_t>(code) << (5 * j);
        }
        if (group == 8) {
            memcpy(packed, &word, 5);
        } else {
            memcpy(packed, &word, getPackedSize(group));
        }
        packed += getPackedSize(group);
    }
    return true;
}

static void unpackEntry(const char *packed, size_t len, char *entry) {
    for (size_t i = 0; i < len; i += 8) {
        size_t group = std::min(static_cast<size_t>(8), len - i);
        uint64_t word = 0;
        if (group == 8) {
            memcpy(&word, packed, 5);
        } else {
            memcpy(&word, packed, getPackedSize(group));
        }
        packed += getPackedSize(group);
        for (size_t j = 0; j < group; j++) {
            entry[i + j] = PACK_ALPHABET[(word >> (5 * j)) & 31];
        }
    }
}

// under the reader lock, for the sorted keys of the last loadData
static void pinEntries(NodeState &s, const std::vector<DBKeyType> &keys, PinnedEntries &entries) {
    DBReader<DBKeyType>::LoadedBufferCursor cursor;
    entries.data.resize(keys.size());
    entries.blocks.clear();
    entries.misses.clear();
    for (size_t i = 0; i < keys.size(); i++) {
        entries.data[i] = s.seqDbr.getDataFromLoadedBuffer(keys[i], cursor);
        if (cursor.cachedBlock == NULL) {
            entries.misses.push_back(i);
        } else if (entries.blocks.empty() || entries.blocks.back() != cursor.block) {
            s.seqDbr.pinBlock(cursor.block);
            entries.blocks.push_back(cursor.block);
        }
    }
}

static void unpinEntries(NodeState &s, const PinnedEntries &entries) {
    for (size_t i = 0; i < entries.blocks.size(); i++) {
        s.seqDbr.unpinBlock(entries.blocks[i]);
    }
}

static void copyEntries(Fetch &fetch, const PinnedEntries &entries, size_t first, size_t begin, size_t end) {
    const std::vector<size_t> &own = fetch.nodeKeys[MMseqsNode::rank];
    for (size_t i = begin; i < end; i++) {
        if (entries.data[i - first] != NULL) {
            memcpy(fetch.data + fetch.offsets[own[i]], entries.data[i - first], fetch.offsets[own[i] + 1] - fetch.offsets[own[i]]);
        }
    }
}

static void packEntries(NodeState &s, const std::vector<DBKeyType> &keys, const PinnedEntries &entries, size_t first, const std::vector<size_t> &packedOffsets, char *packed,
                        size_t begin, size_t end, std::vector<size_t> &rawEntries) {
    size_t range = SIZE_MAX;
    for (size_t i = begin; i < end; i++) {
        size_t len = s.seqDbr.getSeqLenFromRange(range, keys[i]) + 2;
        if (packEntry(entries.data[i - first], len, packed + packedOffsets[i]) == false) {
            packed[packedOffsets[i]] = RAW_ENTRY;
            rawEntries.push_back(i);
        }
    }
}

static void unpackEntries(Fetch &fetch, const size_t *keys, const char *bitmap, const char *packed, const std::vector<size_t> &packedOffsets, size_t begin, size_t end,
                          std::vector<size_t> &rawEntries) {
    for (size_t k = begin; k < end; k++) {
        size_t idx = keys[k];
        if ((bitmap[k / 8] >> (k % 8)) & 1) {
            fetch.isEmpty[idx] = 1;
        } else if ((packed[packedOffsets[k]] & 31) == RAW_ENTRY) {
            rawEntries.push_back(k);
        } else {
            unpackEntry(packed + packedOffsets[k], fetch.offsets[idx + 1] - fetch.offsets[idx], fetch.data + fetch.offsets[idx]);
        }
    }
}

static void writeSegment(const std::string &name, size_t &count, const char *data, size_t size, uint64_t key, bool isLast, uint64_t extra) {
    std::vector<uint64_t> line = { count, size, key, isLast, extra, 0 };
    MMseqsNode::writeExchangeFile(name + "." + SSTR(count), count, data, size, name, line);
    count++;
}

static bool readSegment(SegmentReader &reader, std::vector<uint64_t> &words, bool removeSegment) {
    std::vector<uint64_t> line(SEGMENT_LINE_WORDS);
    if (reader.isLast || MMseqsNode::readExchangeIndexLines(reader.index, reader.count, SEGMENT_LINE_WORDS, line) == 0) {
        return false;
    }
    std::string file = reader.index.file + "." + SSTR(reader.count);
    int fd = MMseqsNode::waitForExchangeFile(file, MMseqsNode::EXCHANGE_FILE_HEADER_SIZE + line[1], reader.count);
    size_t begin = words.size();
    words.resize(begin + line[1] / sizeof(uint64_t));
    FileUtil::preadAll(fd, file.c_str(), reinterpret_cast<char *>(words.data() + begin), line[1], MMseqsNode::EXCHANGE_FILE_HEADER_SIZE);
    close(fd);
    if (removeSegment) {
        FileUtil::remove(file.c_str());
    }
    reader.key = line[2];
    reader.isLast = line[3];
    reader.extra = line[4];
    __atomic_store_n(&reader.count, reader.count + 1, __ATOMIC_RELAXED);
    return true;
}

static void createFile(const std::string &fileName) {
    FILE *file = FileUtil::openAndDelete(fileName.c_str(), "w");
    FileUtil::closeSharedFile(file, fileName);
}

static char *parseNumbers(char *line, std::vector<size_t> &numbers) {
    numbers.clear();
    while (*line != '\n' && *line != '\0') {
        numbers.push_back(Util::fast_atoi<size_t>(line));
        while (*line != '\t' && *line != ' ' && *line != '\n' && *line != '\0') {
            line++;
        }
        while (*line == '\t' || *line == ' ') {
            line++;
        }
    }
    return (*line == '\n') ? line + 1 : line;
}

static void openPrefPartitions(NodeState &s) {
    Parameters &par = s.par;
    std::string partitions = FileUtil::readFile(par.db2 + ".partitions");
    std::vector<size_t> splitBlocks;
    std::vector<size_t> keySplitKeys;
    std::vector<size_t> nodePartitions;
    std::vector<size_t> row;
    char *line = Util::skipLine(const_cast<char *>(partitions.c_str()));
    line = parseNumbers(line, splitBlocks);
    line = parseNumbers(line, keySplitKeys);
    line = parseNumbers(line, nodePartitions);
    while (*line != '\0') {
        line = parseNumbers(line, row);
        s.partitionFirstKeys.push_back(row[0]);
        s.partitionSizes.push_back(row[2]);
    }

    // snake order over the nodes
    const std::vector<size_t> &blockIdOffsets = s.seqDbr.getBlockIdOffsets();
    size_t splitCount = splitBlocks.size() - 1;
    for (size_t split = 0; split <= splitCount; split++) {
        s.splitKeyOffsets.push_back(blockIdOffsets[splitBlocks[split]]);
        if (split < splitCount) {
            unsigned int node = split % s.alignNodes;
            s.splitNodes.push_back(s.firstAlignNode + (((split / s.alignNodes) % 2 == 0) ? node : s.alignNodes - 1 - node));
        }
    }
    if (s.isAligning == false) {
        return;
    }

    unsigned int flags = DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY
                         | (S3Client::isEnabled() ? DBReader<DBKeyType>::USE_S3 : 0);
    size_t keySplitCount = keySplitKeys.size() - 1;
    for (size_t node = 0; node + 1 < nodePartitions.size(); node++) {
        for (size_t split = 0; split < splitCount; split++) {
            if (s.splitNodes[split] == MMseqsNode::rank && nodePartitions[node] < nodePartitions[node + 1]) {
                PrefFile file = { NULL, nodePartitions[node], nodePartitions[node + 1], static_cast<DBKeyType>(s.splitKeyOffsets[split]) };
                size_t number = keySplitCount + node * splitCount + split;
                file.reader = new DBReader<DBKeyType>((par.db2 + "." + SSTR(number)).c_str(), (par.db2 + ".index." + SSTR(number)).c_str(), 1, flags);
                s.prefFiles.push_back(file);
            }
        }
    }
    for (size_t keySplit = 0; keySplit < keySplitCount; keySplit++) {
        if (s.getSplitNode(keySplitKeys[keySplit]) == MMseqsNode::rank) {
            PrefFile file = { NULL, 0, s.partitionFirstKeys.size(), static_cast<DBKeyType>(keySplitKeys[keySplit]) };
            file.reader = new DBReader<DBKeyType>((par.db2 + "." + SSTR(keySplit)).c_str(), (par.db2 + ".index." + SSTR(keySplit)).c_str(), 1, flags);
            s.prefFiles.push_back(file);
        }
    }
    for (size_t i = 0; i < s.prefFiles.size(); i++) {
        s.prefFiles[i].reader->open(DBReader<DBKeyType>::NOSORT);
    }
}

static void readPrefPartition(const NodeState &s, size_t partition, std::vector<PrefRecord> &records, std::vector<uint64_t> &targets) {
    std::vector<PrefRecord> partitionRecords;
    std::vector<uint64_t> partitionTargets;
    for (size_t i = 0; i < s.prefFiles.size(); i++) {
        const PrefFile &file = s.prefFiles[i];
        if (partition < file.firstPartition || partition >= file.partitionEnd) {
            continue;
        }
        size_t id = partition - file.firstPartition;
        const char *data = file.reader->getData(id, 0);
        const char *dataEnd = data + file.reader->getEntryLen(id) - 1;
        DBKeyType rep = s.partitionFirstKeys[partition];
        while (data < dataEnd) {
            rep += Util::getVarint(data);
            PrefRecord record = { rep, static_cast<unsigned int>(Util::getVarint(data)), partitionTargets.size(), 0 };
            uint64_t previous = file.firstKey - 1;
            while (*data != '\0') {
                uint64_t code = (previous << s.targetBits) + Util::getVarint(data);
                partitionTargets.push_back(code);
                previous = code >> s.targetBits;
            }
            data++;
            record.targetCount = partitionTargets.size() - record.targetOffset;
            partitionRecords.push_back(record);
        }
    }
    std::stable_sort(partitionRecords.begin(), partitionRecords.end(), PrefRecord::compareByRep);
    for (size_t i = 0; i < partitionRecords.size(); i++) {
        if (i == 0 || partitionRecords[i].rep != partitionRecords[i - 1].rep) {
            PrefRecord record = { partitionRecords[i].rep, 0, targets.size(), 0 };
            records.push_back(record);
        }
        PrefRecord &record = records.back();
        record.sizeClass = std::max(record.sizeClass, partitionRecords[i].sizeClass);
        record.targetCount += partitionRecords[i].targetCount;
        targets.insert(targets.end(), partitionTargets.begin() + partitionRecords[i].targetOffset, partitionTargets.begin() + partitionRecords[i].targetOffset + partitionRecords[i].targetCount);
    }
}

static void appendPrefRecords(std::vector<PrefRecord> &records, std::vector<uint64_t> &targets, std::vector<PrefRecord> &partRecords, const std::vector<uint64_t> &partTargets) {
    for (size_t i = 0; i < partRecords.size(); i++) {
        partRecords[i].targetOffset += targets.size();
    }
    records.insert(records.end(), partRecords.begin(), partRecords.end());
    targets.insert(targets.end(), partTargets.begin(), partTargets.end());
}

static bool readPrefRecords(NodeState &s) {
    size_t partitionCount = s.partitionFirstKeys.size();
    if (s.nextPartition == partitionCount) {
        return false;
    }
    size_t begin = s.nextPartition;
    size_t end = begin;
    for (size_t size = 0; end < partitionCount && (end == begin || (size + s.partitionSizes[end]) * 2 * sizeof(uint64_t) <= s.prefBufferSize); end++) {
        size += s.partitionSizes[end];
    }
    for (size_t i = 0; i < s.prefFiles.size(); i++) {
        const PrefFile &file = s.prefFiles[i];
        size_t first = std::max(begin, file.firstPartition);
        size_t last = std::min(end, file.partitionEnd);
        if (first < last) {
            file.reader->loadData(first - file.firstPartition, last - file.firstPartition);
        }
    }

    std::vector<std::vector<PrefRecord> > records(end - begin);
    std::vector<std::vector<uint64_t> > targets(end - begin);
    __sync_fetch_and_add(&s.waitingFetchTasks, end - begin);
#pragma omp taskgroup
    for (size_t partition = begin; partition < end; partition++) {
#pragma omp task firstprivate(partition) shared(s, records, targets)
        {
            __sync_fetch_and_sub(&s.waitingFetchTasks, 1);
            readPrefPartition(s, partition, records[partition - begin], targets[partition - begin]);
        }
    }
    s.prefRecords.clear();
    s.prefTargets.clear();
    for (size_t partition = 0; partition < end - begin; partition++) {
        appendPrefRecords(s.prefRecords, s.prefTargets, records[partition], targets[partition]);
        std::vector<uint64_t>().swap(targets[partition]);
    }
    s.nextPartition = end;
    return true;
}

static void splitPrefBySizeClass(NodeState &s) {
    s.classFiles.resize(s.classCount);
    for (unsigned int sizeClass = 0; sizeClass < s.classCount; sizeClass++) {
        std::string file = s.clu + "_size_classes_" + SSTR(MMseqsNode::rank) + "." + SSTR(sizeClass);
        s.classFiles[sizeClass] = FileUtil::openAndDelete(file.c_str(), "w+");
    }
    while (readPrefRecords(s)) {
        for (size_t i = 0; i < s.prefRecords.size(); i++) {
            const PrefRecord &record = s.prefRecords[i];
            FILE *file = s.classFiles[std::min(record.sizeClass, s.classCount - 1)];
            uint64_t header[2] = { record.rep, record.targetCount };
            if (fwrite(header, sizeof(uint64_t), 2, file) != 2
                || fwrite(s.prefTargets.data() + record.targetOffset, sizeof(uint64_t), record.targetCount, file) != record.targetCount) {
                Debug(Debug::ERROR) << "Cannot write " << s.clu << "_size_classes_" << MMseqsNode::rank << "\n";
                EXIT(EXIT_FAILURE);
            }
        }
    }
    for (unsigned int sizeClass = 0; sizeClass < s.classCount; sizeClass++) {
        if (fflush(s.classFiles[sizeClass]) != 0) {
            Debug(Debug::ERROR) << "Cannot write " << s.clu << "_size_classes_" << MMseqsNode::rank << "\n";
            EXIT(EXIT_FAILURE);
        }
        rewind(s.classFiles[sizeClass]);
    }
    s.prefRecords.clear();
    s.nextClass = s.classCount;
}

static bool readNextPrefRecords(NodeState &s) {
    s.nextPrefRecord = 0;
    if (s.classCount == 1) {
        s.prefOrderBase = 0;
        return readPrefRecords(s);
    }
    s.prefRecords.clear();
    s.prefTargets.clear();
    while (s.prefRecords.empty() && s.nextClass > 0) {
        unsigned int sizeClass = s.nextClass - 1;
        FILE *file = s.classFiles[sizeClass];
        s.prefOrderBase = static_cast<uint64_t>(s.classCount - 1 - sizeClass) * s.paddedSize;
        uint64_t header[2];
        while (s.prefTargets.size() * sizeof(uint64_t) < s.prefBufferSize) {
            if (fread(header, sizeof(uint64_t), 2, file) != 2) {
                if (ferror(file)) {
                    Debug(Debug::ERROR) << "Cannot read " << s.clu << "_size_classes_" << MMseqsNode::rank << "\n";
                    EXIT(EXIT_FAILURE);
                }
                s.nextClass--;
                break;
            }
            PrefRecord record = { static_cast<DBKeyType>(header[0]), sizeClass, s.prefTargets.size(), static_cast<size_t>(header[1]) };
            s.prefTargets.resize(record.targetOffset + record.targetCount);
            if (fread(s.prefTargets.data() + record.targetOffset, sizeof(uint64_t), record.targetCount, file) != record.targetCount) {
                Debug(Debug::ERROR) << "Cannot read " << s.clu << "_size_classes_" << MMseqsNode::rank << "." << sizeClass << "\n";
                EXIT(EXIT_FAILURE);
            }
            s.prefRecords.push_back(record);
        }
    }
    return s.prefRecords.empty() == false;
}

static void publishRequestProgress(NodeState &s, bool isLast) {
    std::string content = SSTR(s.requestCount) + "\t" + SSTR(s.receivedCount) + "\t" + SSTR(isLast ? 1 : 0) + "\n";
    for (size_t i = 0; i < s.sentRequests.size(); i++) {
        const SentRequest &request = s.sentRequests[i];
        content += SSTR(request.number) + "\t" + SSTR(request.size);
        for (size_t node = 0; node < request.offsets.size(); node++) {
            content += "\t" + SSTR(request.offsets[node]);
        }
        content += "\n";
    }
    s.requestProgress.publish(content);
}

static void requestFetch(NodeState &s, Fetch &fetch) {
    SORT_SERIAL(fetch.keys.begin(), fetch.keys.end());
    fetch.keys.erase(std::unique(fetch.keys.begin(), fetch.keys.end()), fetch.keys.end());
    size_t keyCount = fetch.keys.size();
    fetch.offsets.resize(keyCount + 1);
    fetch.isEmpty.assign(keyCount, 0);
    fetch.nodeKeys.resize(MMseqsNode::nodeCount);
    fetch.receivedKeys.assign(MMseqsNode::nodeCount, 0);
    fetch.nextParts.assign(MMseqsNode::nodeCount, 0);
    for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
        fetch.nodeKeys[node].clear();
    }
    size_t size = 0;
    size_t range = SIZE_MAX;
    for (size_t i = 0; i < keyCount; i++) {
        fetch.offsets[i] = size;
        size += s.seqDbr.getSeqLenFromRange(range, fetch.keys[i]) + 2;
        fetch.nodeKeys[s.getSplitNode(fetch.keys[i])].push_back(i);
    }
    fetch.offsets[keyCount] = size;
    if (size > fetch.capacity) {
        free(fetch.data);
        fetch.data = static_cast<char *>(malloc(size));
        Util::checkAllocation(fetch.data, "Cannot allocate sequence memory in align2clust");
        fetch.capacity = size;
    }

    const std::vector<size_t> &own = fetch.nodeKeys[MMseqsNode::rank];
    PinnedEntries loaded;
    for (size_t begin = 0, end = 0; begin < own.size(); begin = end) {
        fetch.loadKeys.clear();
        for (size_t loadSize = 0; end < own.size() && (end == begin || loadSize < s.fetchSize); end++) {
            loadSize += fetch.offsets[own[end] + 1] - fetch.offsets[own[end]] + 2 * Util::getPageSize();
            fetch.loadKeys.push_back(fetch.keys[own[end]]);
        }
#pragma omp critical (a2cReader)
        {
            s.seqDbr.loadData(fetch.loadKeys);
            pinEntries(s, fetch.loadKeys, loaded);
            for (size_t i = 0; i < loaded.misses.size(); i++) {
                size_t idx = own[begin + loaded.misses[i]];
                memcpy(fetch.data + fetch.offsets[idx], loaded.data[loaded.misses[i]], fetch.offsets[idx + 1] - fetch.offsets[idx]);
                loaded.data[loaded.misses[i]] = NULL;
            }
        }
        size_t count = end - begin;
        size_t batches = std::min(static_cast<size_t>(s.par.threads), count / 1024 + 1);
        __sync_fetch_and_add(&s.waitingFetchTasks, batches);
#pragma omp taskgroup
        for (size_t batch = 0; batch < batches; batch++) {
#pragma omp task firstprivate(batch) shared(s, fetch, loaded)
            {
                __sync_fetch_and_sub(&s.waitingFetchTasks, 1);
                copyEntries(fetch, loaded, begin, begin + count * batch / batches, begin + count * (batch + 1) / batches);
            }
        }
        unpinEntries(s, loaded);
    }

    std::vector<char> payload;
    SentRequest request = { 0, 0, std::vector<size_t>(), false };
    size_t missingNodes = 0;
    for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
        request.offsets.push_back(payload.size());
        if (node == MMseqsNode::rank || fetch.nodeKeys[node].empty()) {
            continue;
        }
        DBKeyType previous = 0;
        for (size_t i = 0; i < fetch.nodeKeys[node].size(); i++) {
            DBKeyType key = fetch.keys[fetch.nodeKeys[node][i]];
            putVarint(payload, key - previous);
            previous = key;
        }
        missingNodes++;
        __sync_fetch_and_add(&s.waitingKeys[node], fetch.nodeKeys[node].size());
    }
    request.offsets.push_back(payload.size());
    request.size = payload.size();
    fetch.missingNodes = missingNodes;
#pragma omp critical (a2cRequest)
    {
        request.number = s.requestCount;
#pragma omp critical (a2cFetch)
        {
            fetch.request = (missingNodes > 0) ? s.requestCount++ : SIZE_MAX;
            fetch.state = (missingNodes > 0) ? Fetch::REQUESTED : Fetch::READY;
        }
        if (missingNodes > 0) {
            MMseqsNode::writeExchangeFile(s.clu + "_sequence_requests/" + SSTR(MMseqsNode::rank) + "." + SSTR(request.number), request.number, payload.data(), payload.size(), "",
                                          std::vector<uint64_t>());
            s.sentRequests.push_back(request);
            publishRequestProgress(s, false);
        }
    }
    __sync_fetch_and_add(&s.notifyCount, 1);
}

static void filterRecords(NodeState &s, size_t begin, size_t end, std::vector<PrefRecord> &records, std::vector<uint64_t> &targets, std::vector<unsigned int> &sizes) {
    size_t range = SIZE_MAX;
    for (size_t i = begin; i < end; i++) {
        const PrefRecord &record = s.prefRecords[i];
        if (s.assigned(record.rep)) {
            continue;
        }
        PrefRecord filtered = { record.rep, record.sizeClass, targets.size(), 0 };
        for (size_t j = 0; j < record.targetCount; j++) {
            uint64_t target = s.prefTargets[record.targetOffset + j];
            DBKeyType key = target >> s.targetBits;
            if (s.assigned(key) == false) {
                targets.push_back(target);
                sizes.push_back(static_cast<unsigned int>(s.seqDbr.getSeqLenFromRange(range, key) + 2));
            }
        }
        filtered.targetCount = targets.size() - filtered.targetOffset;
        if (filtered.targetCount > 0) {
            records.push_back(filtered);
        }
    }
}

// returns the number of pref records taken, 0 at the end
static size_t filterPrefRecords(NodeState &s, size_t count) {
    while (s.nextPrefRecord == s.prefRecords.size()) {
        if (readNextPrefRecords(s) == false) {
            return 0;
        }
    }
    size_t begin = s.nextPrefRecord;
    size_t end = std::min(s.prefRecords.size(), begin + count);
    size_t firstTarget = s.prefRecords[begin].targetOffset;
    size_t targetCount = s.prefRecords[end - 1].targetOffset + s.prefRecords[end - 1].targetCount - firstTarget;
    size_t parts = std::min(static_cast<size_t>(s.par.threads), targetCount / 1024 + 1);
    std::vector<size_t> partBegins(parts + 1, end);
    for (size_t i = begin, part = 0; i < end && part < parts; i++) {
        if (s.prefRecords[i].targetOffset - firstTarget >= targetCount * part / parts) {
            partBegins[part++] = i;
        }
    }
    std::vector<std::vector<PrefRecord> > records(parts);
    std::vector<std::vector<uint64_t> > targets(parts);
    std::vector<std::vector<unsigned int> > sizes(parts);
    __sync_fetch_and_add(&s.waitingFetchTasks, parts);
#pragma omp taskgroup
    for (size_t part = 0; part < parts; part++) {
#pragma omp task firstprivate(part) shared(s, partBegins, records, targets, sizes)
        {
            __sync_fetch_and_sub(&s.waitingFetchTasks, 1);
            filterRecords(s, partBegins[part], partBegins[part + 1], records[part], targets[part], sizes[part]);
        }
    }
    s.filteredRecords.clear();
    s.filteredTargets.clear();
    s.filteredSizes.clear();
    for (size_t part = 0; part < parts; part++) {
        appendPrefRecords(s.filteredRecords, s.filteredTargets, records[part], targets[part]);
        s.filteredSizes.insert(s.filteredSizes.end(), sizes[part].begin(), sizes[part].end());
    }
    s.filteredOrderBase = s.prefOrderBase;
    s.nextFilteredRecord = 0;
    s.nextFilteredTarget = 0;
    s.nextPrefRecord = end;
    return end - begin;
}

static bool buildFetch(NodeState &s, Fetch &fetch, bool &isPrefRead) {
    fetch.records.clear();
    fetch.recordOffsets.clear();
    fetch.keys.clear();
    size_t size = 0;
    size_t range = SIZE_MAX;
    size_t blockRecords = 0;
    while (isPrefRead == false) {
        if (s.nextFilteredRecord == s.filteredRecords.size()) {
            // a fetch that empties a whole block doubles the block for the next ones
            if (blockRecords == s.filterRecordCount) {
                s.filterRecordCount *= 2;
            }
            blockRecords = filterPrefRecords(s, s.filterRecordCount);
            isPrefRead = blockRecords == 0;
            continue;
        }
        if (fetch.recordOffsets.empty() == false && s.filteredOrderBase != fetch.orderBase) {
            break;
        }
        const PrefRecord &record = s.filteredRecords[s.nextFilteredRecord];
        if (s.assigned(record.rep)) {
            s.nextFilteredRecord++;
            s.nextFilteredTarget = 0;
            continue;
        }
        size_t recordOffset = fetch.records.size();
        size_t recordSize = s.seqDbr.getSeqLenFromRange(range, record.rep) + 2;
        fetch.records.push_back(record.rep);
        fetch.records.push_back(0);
        bool isFull = false;
        for (; s.nextFilteredTarget < record.targetCount; s.nextFilteredTarget++) {
            uint64_t target = s.filteredTargets[record.targetOffset + s.nextFilteredTarget];
            size_t targetSize = s.filteredSizes[record.targetOffset + s.nextFilteredTarget];
            if (size + recordSize + targetSize > s.fetchSize && (fetch.recordOffsets.empty() == false || fetch.records.size() > recordOffset + 2)) {
                isFull = true;
                break;
            }
            recordSize += targetSize;
            fetch.records.push_back(target);
            fetch.keys.push_back(target >> s.targetBits);
        }
        if (fetch.records.size() == recordOffset + 2) {
            fetch.records.resize(recordOffset);
        } else {
            fetch.orderBase = s.filteredOrderBase;
            fetch.records[recordOffset + 1] = fetch.records.size() - recordOffset - 2;
            fetch.recordOffsets.push_back(recordOffset);
            fetch.keys.push_back(record.rep);
            size += recordSize;
        }
        if (isFull) {
            break;
        }
        s.nextFilteredRecord++;
        s.nextFilteredTarget = 0;
    }
    return fetch.recordOffsets.empty() == false;
}

static bool readAssigned(NodeState &s) {
    if (s.isAssignedRead) {
        return false;
    }
    s.assignedWords.clear();
    if (readSegment(s.assignedReader, s.assignedWords, false) == false) {
        return false;
    }
    size_t keyCount = s.assignedWords[1];
    const char *data = reinterpret_cast<const char *>(s.assignedWords.data() + 2);
    DBKeyType key = 0;
    for (size_t i = 0; i < keyCount; i++) {
        key += Util::getVarint(data);
        DBKeyType rep = key - Util::getVarint(data);
        s.assigned.assign(key);
        if (rep != key && s.getSplitNode(key) == MMseqsNode::rank) {
            s.pairWriter->add(rep, key);
        }
    }
    if (s.assignedReader.isLast) {
#pragma omp critical (a2cFetch)
        s.isAssignedRead = true;
    }
    return true;
}

static void writeAssigned(NodeState &s, bool isLast) {
    SORT_SERIAL(s.assignedPairs.begin(), s.assignedPairs.end(), ClusterPair::compareByMember);
    std::vector<char> data(2 * sizeof(uint64_t));
    uint64_t header[2] = { s.clusteredKey, s.assignedPairs.size() };
    memcpy(data.data(), header, sizeof(header));
    DBKeyType previous = 0;
    for (size_t i = 0; i < s.assignedPairs.size(); i++) {
        putVarint(data, s.assignedPairs[i].memberKey - previous);
        putVarint(data, s.assignedPairs[i].memberKey - s.assignedPairs[i].repKey);
        previous = s.assignedPairs[i].memberKey;
    }
    data.resize((data.size() + sizeof(uint64_t) - 1) / sizeof(uint64_t) * sizeof(uint64_t), 0);
    writeSegment(s.assignedName, s.assignedSegments, data.data(), data.size(), s.clusteredKey, isLast, 0);
    s.assignedPairs.clear();
}

static void assignMember(NodeState &s, DBKeyType rep, DBKeyType member) {
    s.assigned.assign(member);
    s.clusteredMembers += (member != rep);
    if (MMseqsNode::nodeCount > 1) {
        ClusterPair pair = { rep, member };
        s.assignedPairs.push_back(pair);
    } else if (member != rep) {
        s.pairWriter->add(rep, member);
    }
}

static void writeSetSplit(NodeState &s) {
    unsigned int largest = 0;
    for (unsigned int i = 1; i < s.setClasses.size(); i++) {
        if (s.setClasses[i].size() > s.setClasses[largest].size()) {
            largest = i;
        }
    }
    SetClass &setClass = s.setClasses[largest];
    for (; largest == s.setClass && s.sets.empty() == false; s.sets.pop()) {
        setClass.sets.push_back(s.sets.top());
    }
    SORT_SERIAL(setClass.sets.begin(), setClass.sets.end(), SetCoverComparator());
    std::string name = s.setsName + "." + SSTR(largest);
    if (setClass.fd < 0) {
        setClass.fd = FileUtil::openSharedFd(name, O_RDWR | O_CREAT | O_TRUNC);
    }
    SetSplit split = { setClass.fileWords, setClass.fileWords, std::vector<DBKeyType>(), 0 };
    std::vector<DBKeyType> words;
    for (size_t i = setClass.sets.size(); i > 0; i--) {
        const SetCoverCandidate &candidate = setClass.sets[i - 1];
        const DBKeyType *members = setClass.members.data() + candidate.memberOffset;
        words.push_back(candidate.memberCount);
        words.push_back(candidate.representativeId);
        words.insert(words.end(), members, members + candidate.memberCount - 1);
        if (words.size() * sizeof(DBKeyType) >= BatchReader::MAX_READ_REQUEST_SIZE || i == 1) {
            FileUtil::pwriteAll(setClass.fd, name.c_str(), reinterpret_cast<const char *>(words.data()), words.size() * sizeof(DBKeyType), split.end * sizeof(DBKeyType));
            split.end += words.size();
            words.clear();
        }
    }
    setClass.fileWords = split.end;
    setClass.splits.push_back(split);
    s.setSize -= setClass.size();
    std::vector<SetCoverCandidate>().swap(setClass.sets);
    std::vector<DBKeyType>().swap(setClass.members);
}

static bool clusterAccepted(NodeState &s) {
    if (s.isClusteringDone) {
        return false;
    }
    bool hasRead = false;
    uint64_t doneKey = s.endKey;
    size_t readSegments = SIZE_MAX;
    for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
        AcceptedLog &log = s.logs[node];
        if (MMseqsNode::nodeCount == 1) {
#pragma omp critical (a2cFetch)
            {
                hasRead = s.handedWords.empty() == false || s.handedKey != log.reader.key || s.isHandedLast != log.reader.isLast;
                log.words.insert(log.words.end(), s.handedWords.begin(), s.handedWords.end());
                s.handedWords.clear();
                log.reader.key = s.handedKey;
                log.reader.isLast = s.isHandedLast;
            }
        }
        while ((log.words.size() - log.pos < s.maxSegmentPairs / s.alignNodes || log.words[log.pos] == log.reader.key) && MMseqsNode::nodeCount > 1
               && readSegment(log.reader, log.words, true)) {
            hasRead = true;
        }
        doneKey = std::min(doneKey, log.reader.key);
        readSegments = std::min(readSegments, static_cast<size_t>(log.reader.extra));
    }
    for (; s.removedAssignedSegments < std::min(readSegments, s.assignedSegments); s.removedAssignedSegments++) {
        FileUtil::remove((s.assignedName + "." + SSTR(s.removedAssignedSegments)).c_str());
    }

    bool isSetCover = s.classCount > 1;
    size_t assignedBefore = s.assignedPairs.size() + s.clusteredMembers;
    std::vector<DBKeyType> members;
    for (;;) {
        uint64_t rep = doneKey;
        for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
            const AcceptedLog &log = s.logs[node];
            if (log.pos < log.words.size()) {
                rep = std::min(rep, log.words[log.pos]);
            }
        }
        if (rep == doneKey || s.assignedPairs.size() >= s.maxSegmentPairs) {
            break;
        }
        DBKeyType repKey = rep % s.paddedSize;
        bool isRepAssigned = s.assigned(repKey);
        members.clear();
        for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
            AcceptedLog &log = s.logs[node];
            while (log.pos < log.words.size() && log.words[log.pos] == rep) {
                const uint64_t *logMembers = log.words.data() + log.pos + 2;
                for (size_t i = 0; i < log.words[log.pos + 1]; i++) {
                    if (isRepAssigned == false && s.assigned(logMembers[i]) == false) {
                        members.push_back(logMembers[i]);
                    }
                }
                log.pos += 2 + log.words[log.pos + 1];
            }
        }
        if (members.empty()) {
            continue;
        }
        if (isSetCover) {
            SetClass &setClass = s.setClasses[getBitWidth(members.size())];
            SetCoverCandidate candidate = { repKey, members.size() + 1, setClass.members.size() };
            setClass.sets.push_back(candidate);
            setClass.members.insert(setClass.members.end(), members.begin(), members.end());
            s.setSize += sizeof(SetCoverCandidate) + members.size() * sizeof(DBKeyType);
            if (s.setSize > s.setLimit) {
                writeSetSplit(s);
            }
            continue;
        }
        for (size_t i = 0; i < members.size(); i++) {
            assignMember(s, repKey, members[i]);
        }
        assignMember(s, repKey, repKey);
    }
    for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
        AcceptedLog &log = s.logs[node];
        if (log.pos * 2 >= log.words.size()) {
            log.words.erase(log.words.begin(), log.words.begin() + log.pos);
            log.pos = 0;
        }
    }

    size_t maxSetSize = (doneKey == s.endKey) ? 0 : (static_cast<size_t>(1) << (s.classCount - doneKey / s.paddedSize));
    // largest set first, ties by rep key
    while (isSetCover && s.setClass > 0 && (static_cast<size_t>(1) << (s.setClass - 1)) >= maxSetSize && s.assignedPairs.size() < s.maxSegmentPairs) {
        if (s.setSize > s.setLimit) {
            writeSetSplit(s);
        }
        SetClass &setClass = s.setClasses[s.setClass];
        if (s.isSetClassSorted == false) {
            SORT_SERIAL(setClass.sets.begin(), setClass.sets.end(), SetCoverComparator());
            s.isSetClassSorted = true;
        }
        SetCoverCandidate candidate = { 0, 0, 0 };
        size_t source = SIZE_MAX;
        for (size_t i = 0; i < setClass.splits.size(); i++) {
            SetSplit &split = setClass.splits[i];
            size_t loaded = split.words.size() - split.pos;
            while (split.offset < split.end && (loaded == 0 || loaded <= split.words[split.pos])) {
                split.words.erase(split.words.begin(), split.words.begin() + split.pos);
                split.pos = 0;
                size_t splitWords = std::max(static_cast<size_t>(4096), s.setLimit / 4 / sizeof(DBKeyType) / setClass.splits.size());
                size_t count = std::min(split.end - split.offset, std::max(splitWords, (loaded > 0) ? static_cast<size_t>(split.words[0]) + 1 : 0) - loaded);
                split.words.resize(loaded + count);
                FileUtil::preadAll(setClass.fd, (s.setsName + "." + SSTR(s.setClass)).c_str(), reinterpret_cast<char *>(split.words.data() + loaded), count * sizeof(DBKeyType),
                                   split.offset * sizeof(DBKeyType));
                split.offset += count;
                loaded += count;
            }
            if (loaded == 0) {
                continue;
            }
            SetCoverCandidate head = { static_cast<DBLocalId>(split.words[split.pos + 1]), static_cast<size_t>(split.words[split.pos]), split.pos + 2 };
            if (SetCoverComparator()(candidate, head)) {
                candidate = head;
                source = i;
            }
        }
        size_t splitCount = setClass.splits.size();
        if (setClass.sets.empty() == false && SetCoverComparator()(candidate, setClass.sets.back())) {
            candidate = setClass.sets.back();
            source = splitCount;
        }
        if (s.sets.empty() == false && SetCoverComparator()(candidate, s.sets.top())) {
            candidate = s.sets.top();
            source = splitCount + 1;
        }
        if (source == SIZE_MAX) {
            s.setSize -= setClass.size();
            if (setClass.fd >= 0) {
                close(setClass.fd);
                FileUtil::remove((s.setsName + "." + SSTR(s.setClass)).c_str());
            }
            setClass = SetClass();
            s.setClass--;
            s.isSetClassSorted = false;
            continue;
        }
        DBKeyType *setMembers = ((source < splitCount) ? setClass.splits[source].words.data() : setClass.members.data()) + candidate.memberOffset;
        if (source < splitCount) {
            setClass.splits[source].pos += candidate.memberCount + 1;
        } else {
            if (source == splitCount) {
                setClass.sets.pop_back();
            } else {
                s.sets.pop();
            }
            s.setSize -= sizeof(SetCoverCandidate);
        }
        if (s.assigned(candidate.representativeId)) {
            continue;
        }
        size_t valid = 0;
        for (size_t i = 0; i + 1 < candidate.memberCount; i++) {
            if (s.assigned(setMembers[i]) == false) {
                setMembers[valid++] = setMembers[i];
            }
        }
        if (valid == 0) {
            continue;
        }
        if (valid + 1 != candidate.memberCount) {
            candidate.memberCount = valid + 1;
            SetClass &smaller = s.setClasses[getBitWidth(valid)];
            bool isSorted = &smaller == &setClass;
            if (isSorted == false || source < splitCount) {
                candidate.memberOffset = smaller.members.size();
                smaller.members.insert(smaller.members.end(), setMembers, setMembers + valid);
                s.setSize += valid * sizeof(DBKeyType);
            }
            if (isSorted) {
                s.sets.push(candidate);
            } else {
                smaller.sets.push_back(candidate);
            }
            s.setSize += sizeof(SetCoverCandidate);
            continue;
        }
        for (size_t i = 0; i < valid; i++) {
            assignMember(s, candidate.representativeId, setMembers[i]);
        }
        assignMember(s, candidate.representativeId, candidate.representativeId);
    }

    bool isLast = doneKey == s.endKey && (isSetCover == false || s.setClass == 0);
    for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
        isLast = isLast && s.logs[node].reader.isLast && s.logs[node].words.empty();
    }
    bool hasAssigned = s.assignedPairs.size() + s.clusteredMembers > assignedBefore;
    if (hasRead == false && hasAssigned == false && isLast == false && doneKey == s.clusteredKey) {
        return false;
    }
    MMseqsNode::printProgress(s.progress, s.clusteredKey, doneKey, s.endKey);
    s.clusteredKey = doneKey;
    if (MMseqsNode::nodeCount > 1 && (s.assignedPairs.empty() == false || isLast)) {
        writeAssigned(s, isLast);
    }
    if (isLast) {
#pragma omp critical (a2cFetch)
        s.isClusteringDone = true;
    }
    return true;
}

static void publishServedProgress(NodeState &s) {
    std::string content;
    for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
        const std::vector<ServedPart> &parts = s.nodeRequests[node].parts;
        for (size_t i = 0; i < parts.size(); i++) {
            const ServedPart &part = parts[i];
            content += SSTR(part.requestNode) + "\t" + SSTR(part.request) + "\t" + SSTR(part.number) + "\t" + SSTR(part.file) + "\t" + SSTR(part.fileSize) + "\t"
                       + SSTR(part.offset) + "\t" + SSTR(part.size) + "\t" + SSTR(part.keyCount) + "\n";
        }
    }
    s.ownServedProgress.publish(content);
    s.isServedProgressChanged = false;
}

static int tryOpenSequenceFile(const std::string &file, size_t size, uint64_t number, time_t &failedSince, unsigned int &failedAttempts) {
    size_t observedSize;
    uint64_t observedNumber;
    int error;
    int fd = MMseqsNode::tryOpenExchangeFile(file, MMseqsNode::EXCHANGE_FILE_HEADER_SIZE + size, number, observedSize, observedNumber, error);
    if (fd >= 0) {
        failedAttempts = 0;
    } else if ((error != 0 && error != ENOENT && FileUtil::isTransientError(error) == false) || FileUtil::hasFailedTooLong(failedSince, failedAttempts)) {
        Debug(Debug::ERROR) << "Cannot open complete sequence exchange file " << file
                            << MMseqsNode::describeExchangeFile(MMseqsNode::EXCHANGE_FILE_HEADER_SIZE + size, observedSize, number, observedNumber, error) << "\n";
        EXIT(EXIT_FAILURE);
    }
    return fd;
}

static bool packServedFile(NodeState &s) {
    bool isServingDone;
#pragma omp critical (a2cFetch)
    isServingDone = s.isServingDone;
    if (isServingDone) {
        return false;
    }
    std::vector<size_t> finishedFiles;
    std::string content;
    bool isDone = true;
    size_t waitingFiles;
    for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
        NodeRequests &nodeRequests = s.nodeRequests[node];
        if (node == MMseqsNode::rank || nodeRequests.isDone) {
            continue;
        }
        isDone = false;
        if (s.isProgressDue(nodeRequests.nextRead) == false || nodeRequests.progress.read(content) == false || content.empty()) {
            continue;
        }
        char *line = const_cast<char *>(content.c_str());
        std::vector<size_t> row;
        line = parseNumbers(line, row);
        size_t requestCount = row[0];
        size_t receivedCount = row[1];
        bool isLast = row[2] != 0;
        while (*line != '\0') {
            line = parseNumbers(line, row);
            if (row[0] >= nodeRequests.nextRequest) {
                ServedRequest request = { row[0], row[1], row[2 + MMseqsNode::rank], row[3 + MMseqsNode::rank], false, std::vector<DBKeyType>(), 0, 0 };
                nodeRequests.requests.push_back(request);
                nodeRequests.nextRequest = row[0] + 1;
            }
        }
        if (receivedCount > nodeRequests.receivedCount) {
#pragma omp critical (a2cServed)
            {
                size_t kept = 0;
                for (size_t i = 0; i < nodeRequests.parts.size(); i++) {
                    if (nodeRequests.parts[i].request >= receivedCount) {
                        nodeRequests.parts[kept++] = nodeRequests.parts[i];
                    } else if (--s.filePartCounts[nodeRequests.parts[i].file] == 0) {
                        finishedFiles.push_back(nodeRequests.parts[i].file);
                    }
                }
                s.isServedProgressChanged = s.isServedProgressChanged || kept < nodeRequests.parts.size();
                nodeRequests.parts.resize(kept);
            }
            nodeRequests.receivedCount = receivedCount;
            while (nodeRequests.requests.empty() == false && nodeRequests.requests.front().number < receivedCount) {
                nodeRequests.requests.pop_front();
            }
        }
        nodeRequests.isDone = isLast && receivedCount == requestCount;
    }
    for (size_t i = 0; i < finishedFiles.size(); i++) {
        FileUtil::remove((s.clu + "_served_sequences/" + SSTR(MMseqsNode::rank) + "." + SSTR(finishedFiles[i])).c_str());
    }
#pragma omp critical (a2cServed)
    {
        waitingFiles = s.packedFiles - s.writtenFiles;
        if (waitingFiles == 0 && s.isServedProgressChanged) {
            publishServedProgress(s);
        }
    }
    if (isDone) {
        if (waitingFiles == 0) {
#pragma omp critical (a2cFetch)
            s.isServingDone = true;
            __sync_fetch_and_add(&s.notifyCount, 1);
        }
        return false;
    }
    if (waitingFiles == 2) {
        return false;
    }

    ServedBuffer &buffer = s.servedBuffers[s.packedFiles % 2];
    buffer.size = 0;
    buffer.parts.clear();
    size_t entrySize = 0;
    std::vector<DBKeyType> keys;
    std::vector<DBKeyType> loadKeys;
    PinnedEntries loaded;
    std::vector<char> &staged = s.servedStaged;
    std::vector<size_t> packedOffsets;
    std::vector<std::vector<size_t> > rawEntries;
    for (unsigned int i = 0; i < s.alignNodes && entrySize < s.servedFileSize; i++) {
        unsigned int node = s.firstAlignNode + (s.nextRequestNode + i) % s.alignNodes;
        NodeRequests &nodeRequests = s.nodeRequests[node];
        while (nodeRequests.requests.empty() == false && nodeRequests.requests.front().isLoaded && nodeRequests.requests.front().nextKey == nodeRequests.requests.front().keys.size()) {
            nodeRequests.requests.pop_front();
        }
        if (node == MMseqsNode::rank || nodeRequests.requests.empty()) {
            continue;
        }
        ServedRequest &request = nodeRequests.requests.front();
        if (request.isLoaded == false) {
            request.isLoaded = true;
            if (request.sectionBegin < request.sectionEnd) {
                std::string file = s.clu + "_sequence_requests/" + SSTR(node) + "." + SSTR(request.number);
                int fd = tryOpenSequenceFile(file, request.size, request.number, nodeRequests.failedSince, nodeRequests.failedAttempts);
                if (fd < 0) {
                    request.isLoaded = false;
                    continue;
                }
                std::vector<char> section(request.sectionEnd - request.sectionBegin);
                FileUtil::preadAll(fd, file.c_str(), section.data(), section.size(), MMseqsNode::EXCHANGE_FILE_HEADER_SIZE + request.sectionBegin);
                close(fd);
                DBKeyType key = 0;
                for (const char *data = section.data(); data < section.data() + section.size();) {
                    key += Util::getVarint(data);
                    request.keys.push_back(key);
                }
            }
            if (request.keys.empty()) {
                continue;
            }
        }

        keys.clear();
        size_t partSize = 0;
        size_t maxPackedSize = 0;
        size_t range = SIZE_MAX;
        size_t partEnd = request.nextKey;
        for (; partEnd < request.keys.size() && entrySize + partSize < s.servedFileSize; partEnd++) {
            size_t len = s.assigned(request.keys[partEnd]) ? 0 : s.seqDbr.getSeqLenFromRange(range, request.keys[partEnd]) + 2;
            if (buffer.size + (partEnd - request.nextKey) / 8 + 1 + maxPackedSize + getPackedSize(len) + len > s.servedBufferSize()) {
                break;
            }
            if (len > 0) {
                partSize += len;
                maxPackedSize += getPackedSize(len) + len;
                keys.push_back(request.keys[partEnd]);
            }
        }
        size_t partKeys = partEnd - request.nextKey;
        if (partKeys == 0) {
            break;
        }
        ServedPart part = { node, request.number, request.nextPart++, s.packedFiles, 0, buffer.size, 0, partKeys };
        char *bitmap = buffer.data + buffer.size;
        memset(bitmap, 0xFF, (partKeys + 7) / 8);
        char *packed = bitmap + (partKeys + 7) / 8;
        packedOffsets.assign(1, 0);
        for (size_t i = 0, k = request.nextKey; i < keys.size(); k++) {
            if (request.keys[k] == keys[i]) {
                bitmap[(k - request.nextKey) / 8] &= ~(1 << ((k - request.nextKey) % 8));
                packedOffsets.push_back(packedOffsets.back() + getPackedSize(s.seqDbr.getSeqLenFromRange(range, keys[i]) + 2));
                i++;
            }
        }
        packed += packedOffsets.back();
        for (size_t begin = 0, end = 0; begin < keys.size(); begin = end) {
            loadKeys.clear();
            for (size_t loadSize = 0; end < keys.size() && (end == begin || loadSize < s.fetchSize); end++) {
                loadSize += s.seqDbr.getSeqLenFromRange(range, keys[end]) + 2 + 2 * Util::getPageSize();
                loadKeys.push_back(keys[end]);
            }
#pragma omp critical (a2cReader)
            {
                s.seqDbr.loadData(loadKeys, 0);
                pinEntries(s, loadKeys, loaded);
                size_t stagedSize = 0;
                for (size_t i = 0; i < loaded.misses.size(); i++) {
                    stagedSize += s.seqDbr.getSeqLenFromRange(range, loadKeys[loaded.misses[i]]) + 2;
                }
                staged.resize(std::max(staged.size(), stagedSize));
                for (size_t i = 0, offset = 0; i < loaded.misses.size(); i++) {
                    size_t len = s.seqDbr.getSeqLenFromRange(range, loadKeys[loaded.misses[i]]) + 2;
                    memcpy(staged.data() + offset, loaded.data[loaded.misses[i]], len);
                    loaded.data[loaded.misses[i]] = staged.data() + offset;
                    offset += len;
                }
            }
            size_t count = end - begin;
            size_t batches = std::min(static_cast<size_t>(s.par.threads), count / 1024 + 1);
            rawEntries.assign(batches, std::vector<size_t>());
#pragma omp taskgroup
            for (size_t batch = 0; batch < batches; batch++) {
#pragma omp task firstprivate(batch) shared(s, keys, loaded, packedOffsets, bitmap, rawEntries)
                packEntries(s, keys, loaded, begin, packedOffsets, bitmap + (partKeys + 7) / 8, begin + count * batch / batches, begin + count * (batch + 1) / batches, rawEntries[batch]);
            }
            for (size_t batch = 0; batch < batches; batch++) {
                for (size_t i = 0; i < rawEntries[batch].size(); i++) {
                    size_t len = s.seqDbr.getSeqLenFromRange(range, keys[rawEntries[batch][i]]) + 2;
                    memcpy(packed, loaded.data[rawEntries[batch][i] - begin], len);
                    packed += len;
                }
            }
            unpinEntries(s, loaded);
        }
        request.nextKey = partEnd;
        part.size = packed - bitmap;
        buffer.size += part.size;
        buffer.parts.push_back(part);
        entrySize += partSize;
        if (partEnd < request.keys.size()) {
            s.nextRequestNode = (node - s.firstAlignNode + 1) % s.alignNodes;
        }
    }
    if (buffer.parts.empty()) {
        return false;
    }
    for (size_t i = 0; i < buffer.parts.size(); i++) {
        buffer.parts[i].fileSize = buffer.size;
    }
#pragma omp critical (a2cServed)
    s.packedFiles++;
    __sync_fetch_and_add(&s.notifyCount, 1);
    return true;
}

static bool writeServedFile(NodeState &s) {
    size_t file;
    bool isPacked;
#pragma omp critical (a2cServed)
    {
        file = s.writtenFiles;
        isPacked = s.writtenFiles < s.packedFiles;
    }
    if (isPacked == false) {
        return false;
    }
    ServedBuffer &buffer = s.servedBuffers[file % 2];
    MMseqsNode::writeExchangeFile(s.clu + "_served_sequences/" + SSTR(MMseqsNode::rank) + "." + SSTR(file), file, buffer.data, buffer.size, "", std::vector<uint64_t>());
#pragma omp critical (a2cServed)
    {
        for (size_t i = 0; i < buffer.parts.size(); i++) {
            s.nodeRequests[buffer.parts[i].requestNode].parts.push_back(buffer.parts[i]);
        }
        s.filePartCounts.push_back(buffer.parts.size());
        publishServedProgress(s);
        s.writtenFiles++;
    }
    __sync_fetch_and_add(&s.notifyCount, 1);
    return true;
}

static Fetch *findRequestFetch(NodeState &s, size_t request) {
    Fetch *fetch = NULL;
#pragma omp critical (a2cFetch)
    {
        if (s.memberFetch.state == Fetch::REQUESTED && s.memberFetch.request == request) {
            fetch = &s.memberFetch;
        }
        for (size_t i = 0; i < s.fetches.size(); i++) {
            if (s.fetches[i].state == Fetch::REQUESTED && s.fetches[i].request == request) {
                fetch = &s.fetches[i];
            }
        }
    }
    return fetch;
}

static bool receiveSequences(NodeState &s) {
    bool hasReceived = false;
    std::string content;
    std::vector<size_t> row;
    std::vector<size_t> packedOffsets;
    std::vector<std::vector<size_t> > rawEntries;
    for (unsigned int node = s.firstAlignNode; node < MMseqsNode::nodeCount; node++) {
        if (__sync_fetch_and_add(&s.waitingKeys[node], 0) == 0 || s.isProgressDue(s.servedReads[node]) == false || s.servedProgress[node].read(content) == false) {
            continue;
        }
        for (char *line = const_cast<char *>(content.c_str()); *line != '\0';) {
            line = parseNumbers(line, row);
            if (row[0] != MMseqsNode::rank) {
                continue;
            }
            Fetch *fetch = findRequestFetch(s, row[1]);
            if (fetch == NULL || fetch->nextParts[node] != row[2]) {
                continue;
            }
            std::string file = s.clu + "_served_sequences/" + SSTR(node) + "." + SSTR(row[3]);
            int fd = tryOpenSequenceFile(file, row[4], row[3], s.failedSince[node], s.failedAttempts[node]);
            if (fd < 0) {
                break;
            }
            s.partData.resize(std::max(s.partData.size(), row[6]));
            FileUtil::preadAll(fd, file.c_str(), s.partData.data(), row[6], MMseqsNode::EXCHANGE_FILE_HEADER_SIZE + row[5]);
            close(fd);

            const size_t *keys = fetch->nodeKeys[node].data() + fetch->receivedKeys[node];
            size_t keyCount = row[7];
            const char *bitmap = s.partData.data();
            const char *packed = bitmap + (keyCount + 7) / 8;
            packedOffsets.assign(keyCount + 1, 0);
            for (size_t k = 0; k < keyCount; k++) {
                bool isAssigned = (bitmap[k / 8] >> (k % 8)) & 1;
                packedOffsets[k + 1] = packedOffsets[k] + (isAssigned ? 0 : getPackedSize(fetch->offsets[keys[k] + 1] - fetch->offsets[keys[k]]));
            }
            size_t batches = std::min(static_cast<size_t>(s.par.threads), keyCount / 1024 + 1);
            rawEntries.assign(batches, std::vector<size_t>());
#pragma omp taskgroup
            for (size_t batch = 0; batch < batches; batch++) {
#pragma omp task firstprivate(batch) shared(fetch, keys, bitmap, packed, packedOffsets, rawEntries)
                unpackEntries(*fetch, keys, bitmap, packed, packedOffsets, keyCount * batch / batches, keyCount * (batch + 1) / batches, rawEntries[batch]);
            }
            const char *raw = packed + packedOffsets[keyCount];
            for (size_t batch = 0; batch < batches; batch++) {
                for (size_t i = 0; i < rawEntries[batch].size(); i++) {
                    size_t idx = keys[rawEntries[batch][i]];
                    memcpy(fetch->data + fetch->offsets[idx], raw, fetch->offsets[idx + 1] - fetch->offsets[idx]);
                    raw += fetch->offsets[idx + 1] - fetch->offsets[idx];
                }
            }
            fetch->receivedKeys[node] += keyCount;
            fetch->nextParts[node]++;
            __sync_fetch_and_sub(&s.waitingKeys[node], keyCount);
            hasReceived = true;
            if (fetch->receivedKeys[node] < fetch->nodeKeys[node].size() || --fetch->missingNodes > 0) {
                continue;
            }
            FileUtil::remove((s.clu + "_sequence_requests/" + SSTR(MMseqsNode::rank) + "." + SSTR(fetch->request)).c_str());
#pragma omp critical (a2cRequest)
            {
                for (size_t i = 0; i < s.sentRequests.size(); i++) {
                    s.sentRequests[i].isReceived = s.sentRequests[i].isReceived || s.sentRequests[i].number == fetch->request;
                }
                while (s.sentRequests.empty() == false && s.sentRequests.front().isReceived) {
                    s.sentRequests.pop_front();
                    s.receivedCount++;
                }
                publishRequestProgress(s, false);
            }
#pragma omp critical (a2cFetch)
            fetch->state = Fetch::READY;
            __sync_fetch_and_add(&s.notifyCount, 1);
        }
    }
    return hasReceived;
}

static Fetch *buildNextFetch(NodeState &s) {
    bool isPrefRead;
    Fetch *freeFetch = NULL;
#pragma omp critical (a2cFetch)
    {
        isPrefRead = s.isPrefRead;
        for (size_t i = 0; i < s.fetches.size() && isPrefRead == false; i++) {
            if (s.fetches[i].state == Fetch::FREE) {
                freeFetch = &s.fetches[i];
            }
        }
    }
    if (freeFetch == NULL) {
        return NULL;
    }
    bool isBuilt = buildFetch(s, *freeFetch, isPrefRead);
    freeFetch->number = s.builtFetches;
#pragma omp critical (a2cFetch)
    {
        freeFetch->state = isBuilt ? Fetch::BUILT : Fetch::FREE;
        s.builtFetches += isBuilt;
        s.isPrefRead = isPrefRead;
    }
    if (isBuilt == false) {
        __sync_fetch_and_add(&s.notifyCount, 1);
    }
    return isBuilt ? freeFetch : NULL;
}

static const size_t LOCAL_COPY_IO_SIZE = 64 * 1024 * 1024;

static std::string reserveLocalCopy(const std::string &db, const std::string &localDir, std::vector<std::string> &copies, size_t &reservedBytes,
                                    const std::vector<std::vector<std::pair<size_t, size_t> > > &fileRanges, size_t maxBytes) {
    std::vector<std::string> dataFiles = FileUtil::findDatafiles(db.c_str());
    if (dataFiles.empty()) {
        Debug(Debug::ERROR) << "No datafile could be found for " << db << "\n";
        EXIT(EXIT_FAILURE);
    }
    if (FileUtil::directoryExists(localDir.c_str()) == false && FileUtil::makeDir(localDir.c_str()) == false) {
        Debug(Debug::ERROR) << "Cannot create " << localDir << "\n";
        EXIT(EXIT_FAILURE);
    }
    std::string localDb = localDir + "/" + FileUtil::baseName(db);
    if (FileUtil::fileExists((localDb + ".dbtype").c_str())) {
        FileUtil::remove((localDb + ".dbtype").c_str());
    }
    std::vector<size_t> fileSizes(dataFiles.size());
    std::vector<std::pair<size_t, size_t> > chunks;
    std::vector<size_t> chunkBytes;
    for (size_t i = 0; i < dataFiles.size(); i++) {
        fileSizes[i] = FileUtil::getFileSize(dataFiles[i]);
        const std::vector<std::pair<size_t, size_t> > &ranges = fileRanges[i];
        for (size_t range = 0; range < ranges.size(); range++) {
            for (size_t offset = ranges[range].first; offset < ranges[range].second; offset += LOCAL_COPY_IO_SIZE) {
                chunks.emplace_back(i, offset);
                chunkBytes.push_back(std::min(LOCAL_COPY_IO_SIZE, ranges[range].second - offset));
            }
        }
    }
    std::vector<int> copyFds(dataFiles.size());
    size_t firstCopy = copies.size();
    for (size_t i = 0; i < dataFiles.size(); i++) {
        copies.push_back(localDb + dataFiles[i].substr(db.size()));
        copyFds[i] = ::open(copies.back().c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
        if (copyFds[i] < 0 || ftruncate(copyFds[i], fileSizes[i]) != 0) {
            Debug(Debug::ERROR) << "Cannot create " << copies.back() << " for " << dataFiles[i] << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
    std::string dbtype = FileUtil::readFile(db + ".dbtype");
    if (dbtype.size() != sizeof(int)) {
        Debug(Debug::ERROR) << "Invalid database type file: " << db << ".dbtype\n";
        EXIT(EXIT_FAILURE);
    }
    FileUtil::publishFile(localDb + ".dbtype", dbtype);
    copies.push_back(localDb + ".dbtype");
    // reserve a prefix of chunks
    size_t totalBytes = 0;
    size_t chunkCount = 0;
    for (; chunkCount < chunks.size() && chunkBytes[chunkCount] <= maxBytes - totalBytes; chunkCount++) {
        int fd = copyFds[chunks[chunkCount].first];
        int reserveError = FileUtil::tryReserve(fd, chunks[chunkCount].second, chunkBytes[chunkCount]);
        if (reserveError != 0 && reserveError != EOPNOTSUPP && reserveError != ENOSYS) {
            Debug(Debug::WARNING) << "Cannot reserve " << copies[firstCopy + chunks[chunkCount].first] << " at offset " << chunks[chunkCount].second << ": " << strerror(reserveError)
                                  << ", the copy ends there\n";
            FileUtil::punchHole(fd, copies[firstCopy + chunks[chunkCount].first], chunks[chunkCount].second, chunkBytes[chunkCount]);
            break;
        }
        totalBytes += chunkBytes[chunkCount];
    }
    for (size_t i = 0; i < dataFiles.size(); i++) {
        if (::close(copyFds[i]) != 0) {
            Debug(Debug::ERROR) << "Cannot close " << copies[firstCopy + i] << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
    reservedBytes = totalBytes;
    return localDb;
}

static void reserveLocalBlocks(NodeState &s, size_t blockCacheSize) {
    const Parameters &par = s.par;
    std::string reason = MMseqsNode::checkLocalTmp(par.localTmp, par.db1Index);
    if (reason.empty()) {
        const std::vector<size_t> &blockIdOffsets = s.seqDbr.getBlockIdOffsets();
        const DBReader<DBKeyType>::Index *index = s.seqDbr.getIndex();
        s.dataFiles = FileUtil::findDatafiles(par.db1.c_str());
        std::vector<std::vector<std::pair<size_t, size_t> > > fileRanges(s.dataFiles.size());
        size_t maxSize = 0;
        size_t ownSize = 0;
        for (size_t split = 0; split < s.splitNodes.size(); split++) {
            if (s.splitNodes[split] != MMseqsNode::rank) {
                continue;
            }
            for (size_t block = s.seqDbr.getIdBlock(s.splitKeyOffsets[split]); block + 1 < blockIdOffsets.size() && blockIdOffsets[block] < s.splitKeyOffsets[split + 1]; block++) {
                size_t firstRange = s.seqDbr.findIdRange(blockIdOffsets[block]);
                size_t lastRange = s.seqDbr.findIdRange(blockIdOffsets[block + 1] - 1);
                size_t begin = index[firstRange].offset + (blockIdOffsets[block] - index[firstRange].id) * index[firstRange].length;
                size_t end = index[lastRange].offset + (blockIdOffsets[block + 1] - index[lastRange].id) * index[lastRange].length;
                LocalBlock localBlock = { block, s.seqDbr.getRangeDataFile(firstRange), begin, end - begin };
                s.localBlocks.push_back(localBlock);
                std::vector<std::pair<size_t, size_t> > &ranges = fileRanges[localBlock.file];
                if (ranges.empty() == false && ranges.back().second == begin) {
                    ranges.back().second = end;
                } else {
                    ranges.push_back(std::make_pair(begin, end));
                }
                maxSize = std::max(maxSize, localBlock.size);
                ownSize += localBlock.size;
            }
        }
        if (ownSize <= blockCacheSize) {
            s.localBlocks.clear();
            return;
        }
        s.localDir = par.localTmp + "/" + FileUtil::baseName(s.clu) + ".sequences." + SSTR(MMseqsNode::rank);
        std::vector<std::string> oldCopies = FileUtil::findDatafiles((s.localDir + "/" + FileUtil::baseName(par.db1)).c_str());
        for (size_t i = 0; i < oldCopies.size(); i++) {
            FileUtil::remove(oldCopies[i].c_str());
        }
        size_t freeSize = FileUtil::getAvailableSpace(par.localTmp.c_str());
        size_t reservedSize = 0;
        std::string localDb = reserveLocalCopy(par.db1, s.localDir, s.localCopies, reservedSize, fileRanges, (freeSize == SIZE_MAX) ? 0 : freeSize);
        size_t count = 0;
        size_t localSize = 0;
        for (; count < s.localBlocks.size() && localSize + s.localBlocks[count].size <= reservedSize; count++) {
            localSize += s.localBlocks[count].size;
        }
        s.localBlocks.resize(count);
        s.seqDbr.setLocalBlockCacheSize(blockCacheSize - std::min(blockCacheSize, ownSize - localSize));
        if (count == 0) {
            reason = "no block of the sequences fits";
        } else {
            s.sourceFds.assign(s.dataFiles.size(), -1);
            s.copyFds.assign(s.dataFiles.size(), -1);
            for (size_t i = 0; i < count; i++) {
                size_t file = s.localBlocks[i].file;
                if (s.copyFds[file] < 0) {
                    s.sourceFds[file] = FileUtil::openSharedFd(s.dataFiles[file], O_RDONLY | O_CLOEXEC);
                    s.copyFds[file] = FileUtil::openSharedFd(s.localCopies[file], O_WRONLY | O_CLOEXEC);
                }
            }
            s.seqDbr.setLocalBlocks(localDb, std::vector<char>(blockIdOffsets.size() - 1, 0));
            s.copyBuffer.resize(maxSize);
        }
    }
    if (reason.empty() == false) {
        MMseqsNode::reportUnusableLocalTmp("Cannot copy the sequences of this node to --local-tmp " + par.localTmp + ": " + reason);
    }
}

static int copyRange(int sourceFd, const char *sourceName, int copyFd, char *buffer, size_t bytes, size_t offset) {
    FileUtil::preadAll(sourceFd, sourceName, buffer, bytes, offset);
    int writeError;
    if (FileUtil::tryPwriteAll(copyFd, buffer, bytes, offset, writeError) < bytes) {
        return writeError;
    }
    return 0;
}

static bool copyLocalBlock(NodeState &s) {
    if (s.copiedBlocks == s.localBlocks.size()) {
        return false;
    }
    const LocalBlock &localBlock = s.localBlocks[s.copiedBlocks];
    int error = copyRange(s.sourceFds[localBlock.file], s.dataFiles[localBlock.file].c_str(), s.copyFds[localBlock.file], s.copyBuffer.data(), localBlock.size, localBlock.offset);
    if (error != 0) {
        Debug(Debug::WARNING) << "Cannot write " << s.localCopies[localBlock.file] << " at offset " << localBlock.offset << ": " << strerror(error) << ", the copy ends there\n";
        s.localBlocks.resize(s.copiedBlocks);
        return false;
    }
#pragma omp critical (a2cReader)
    s.seqDbr.setLocalBlock(localBlock.block);
    s.copiedBlocks++;
    return true;
}

static bool runDueSteps(NodeState &s, bool isIdle) {
    bool isBusy = false;
    for (int i = 0; i < STEP_COUNT; i++) {
        int step = 1 << i;
        // with more fetch slots the idle threads build the fetches, so no aligning task holds the end of its fetch
        if (((step == STEP_COPY || (step == STEP_FETCH && s.par.threads >= FETCH_THREADS)) && isIdle == false) || __atomic_load_n(&s.stepStates[i], __ATOMIC_RELAXED) != NodeState::STEP_DUE
            || __sync_bool_compare_and_swap(&s.stepStates[i], NodeState::STEP_DUE, NodeState::STEP_RUNNING) == false) {
            continue;
        }
        size_t notifyCount = __sync_fetch_and_add(&s.notifyCount, 0);
        Fetch *fetch = NULL;
        bool isStepBusy = false;
        if (step == STEP_FETCH) {
            fetch = buildNextFetch(s);
            isStepBusy = fetch != NULL;
        } else if (step == STEP_PACK) {
            isStepBusy = packServedFile(s);
        } else if (step == STEP_WRITE) {
            isStepBusy = writeServedFile(s);
        } else if (step == STEP_CLUSTER) {
            isStepBusy = clusterAccepted(s);
        } else if (step == STEP_COPY) {
            isStepBusy = copyLocalBlock(s);
        } else if (step == STEP_READ_ASSIGNED) {
            isStepBusy = readAssigned(s);
        } else if (step == STEP_RECEIVE) {
            isStepBusy = receiveSequences(s);
        }
        s.stepWaits[i] = isStepBusy ? 0 : s.stepWaits[i] + 1;
        s.stepTimes[i] = s.progressTimer.getTimediff();
        // stay due after a notify
        bool isNotified = notifyCount != __sync_fetch_and_add(&s.notifyCount, 0);
        __atomic_store_n(&s.stepStates[i], (isStepBusy || isNotified) ? NodeState::STEP_DUE : NodeState::STEP_IDLE, __ATOMIC_SEQ_CST);
        if (fetch != NULL) {
            __sync_fetch_and_add(&s.notifyCount, 1);
            requestFetch(s, *fetch);
        }
        isBusy = isBusy || isStepBusy;
    }
    return isBusy;
}

static bool areStepsDone(NodeState &s, int steps) {
    bool isDone = true;
#pragma omp critical (a2cFetch)
    {
        if (steps & STEP_FETCH) {
            isDone = isDone && s.isAligningDone && (MMseqsNode::nodeCount == 1 || s.isAssignedRead);
        }
        if (steps & (STEP_PACK | STEP_WRITE)) {
            isDone = isDone && s.isServingDone;
        }
        if (steps & STEP_CLUSTER) {
            isDone = isDone && s.isClusteringDone;
        }
    }
    return isDone;
}

static void sleepInWait(NodeState &s, size_t notifyCount, unsigned int waits) {
    unsigned int waitTime = 10000u << std::min(waits, 4u);
    for (unsigned int slept = 0, sleepTime = 500; slept < waitTime && notifyCount == __sync_fetch_and_add(&s.notifyCount, 0); slept += sleepTime) {
        sleepTime = std::min(2 * sleepTime, waitTime - slept);
        usleep(sleepTime);
    }
}

static void clusterOnMaster(NodeState &s) {
    MMseqsNode::WaitWarning warning;
    unsigned int waits = 0;
    while (areStepsDone(s, STEP_CLUSTER) == false) {
        size_t notifyCount = __sync_fetch_and_add(&s.notifyCount, 0);
        if (clusterAccepted(s)) {
            waits = 0;
            warning.reset();
            continue;
        }
        sleepInWait(s, notifyCount, waits++);
        warning.check("accepted pairs of the aligning nodes");
    }
}

static void scheduleSteps(NodeState &s, int steps) {
    MMseqsNode::WaitWarning warning;
    size_t lastNotifyCount = SIZE_MAX;
    while (areStepsDone(s, steps) == false) {
        size_t notifyCount = __sync_fetch_and_add(&s.notifyCount, 0);
        double now = s.progressTimer.getTimediff();
        size_t dueSteps = 0;
        for (int i = 0; i < STEP_COUNT; i++) {
            if ((steps & (1 << i)) == 0) {
                continue;
            }
            if (__atomic_load_n(&s.stepStates[i], __ATOMIC_ACQUIRE) == NodeState::STEP_IDLE
                && (notifyCount != lastNotifyCount || now >= s.stepTimes[i] + 0.01 * (1u << std::min(s.stepWaits[i], 4u)))) {
                __sync_bool_compare_and_swap(&s.stepStates[i], NodeState::STEP_IDLE, NodeState::STEP_DUE);
            }
            dueSteps += __atomic_load_n(&s.stepStates[i], __ATOMIC_RELAXED) == NodeState::STEP_DUE;
        }
        if (notifyCount != lastNotifyCount) {
            warning.reset();
        }
        lastNotifyCount = notifyCount;
        // only this thread starts these tasks
        for (size_t i = __sync_fetch_and_add(&s.waitingTasks, 0); i < dueSteps; i++) {
            __sync_fetch_and_add(&s.waitingTasks, 1);
#pragma omp task shared(s)
            {
                __sync_fetch_and_sub(&s.waitingTasks, 1);
                while (runDueSteps(s, true)) {
                }
            }
        }
        sleepInWait(s, notifyCount, 0);
        warning.check("the other nodes");
    }
}

static void writeAccepted(NodeState &s, std::vector<uint64_t> &words, uint64_t doneKey, bool isLast) {
    if (MMseqsNode::nodeCount == 1) {
#pragma omp critical (a2cFetch)
        {
            s.handedWords.insert(s.handedWords.end(), words.begin(), words.end());
            s.handedKey = doneKey;
            s.isHandedLast = isLast;
        }
        __sync_fetch_and_add(&s.notifyCount, 1);
    } else {
        writeSegment(s.acceptedName, s.acceptedSegments, reinterpret_cast<const char *>(words.data()), words.size() * sizeof(uint64_t), doneKey, isLast, __atomic_load_n(&s.assignedReader.count, __ATOMIC_RELAXED));
    }
    words.clear();
    s.acceptedTimer.reset();
}

static bool isAcceptedDue(NodeState &s) {
    return MMseqsNode::nodeCount == 1 || s.acceptedWords.size() >= 512 * 1024 || s.acceptedTimer.getTimediff() >= std::max(0.25, 2.0 * s.alignNodes / 100);
}

static void logAccepted(NodeState &s, const Fetch &fetch, const std::vector<size_t> &batches) {
    size_t batchCount = batches.size() / 4;
    while (s.loggedBatches < batchCount && s.isBatchDone[s.loggedBatches]) {
        s.loggedBatches++;
    }
    bool isFetchDone = s.loggedBatches == batchCount;
    DBKeyType nextRep = fetch.records[fetch.recordOffsets[isFetchDone ? fetch.recordOffsets.size() - 1 : batches[4 * s.loggedBatches]]];
    // sort only the pairs of the logged batches, behind the pairs that wait
    size_t waiting = 0;
    for (size_t i = 0; i < s.donePairs.size() && isFetchDone == false; i++) {
        if (s.donePairs[i].repKey >= nextRep) {
            std::swap(s.donePairs[waiting], s.donePairs[i]);
            waiting++;
        }
    }
    SORT_SERIAL(s.donePairs.begin() + waiting, s.donePairs.end(), ClusterPair::compareByRep);
    for (size_t i = waiting; i < s.donePairs.size(); i++) {
        // keep each target once
        if (i > waiting && s.donePairs[i].repKey == s.donePairs[i - 1].repKey && s.donePairs[i].memberKey == s.donePairs[i - 1].memberKey) {
            continue;
        }
        uint64_t rep = fetch.orderBase + s.donePairs[i].repKey;
        if (s.acceptedWords.empty() || rep != s.lastAcceptedRep) {
            s.acceptedWords.push_back(rep);
            s.acceptedWords.push_back(0);
            s.acceptedCount = s.acceptedWords.size() - 1;
            s.lastAcceptedRep = rep;
        }
        s.acceptedWords.push_back(s.donePairs[i].memberKey);
        s.acceptedWords[s.acceptedCount]++;
    }
    s.donePairs.resize(waiting);
    s.alignedKey = fetch.orderBase + nextRep;
}

static int getDiagonal(uint64_t target, unsigned int targetBits) {
    unsigned int diagonalBits = targetBits - STRAND_BITS;
    return static_cast<int>(static_cast<int64_t>(target << (64 - targetBits)) >> (64 - diagonalBits));
}

static bool alignRecords(NodeState &s, const Fetch &fetch, size_t recordBegin, size_t recordEnd, size_t targetBegin, size_t targetEnd, ThreadAligners &t) {
    const Parameters &par = s.par;
    const size_t maxTargets = SwipeExtender::LANES * SwipeExtender::LANES;
    const bool hasDiagonal = s.scoring.isNucleotide && par.diagonalMode == Parameters::DIAGONAL_MODE_KMER;
    bool hasFlushed = false;
    for (size_t r = recordBegin; r < recordEnd; r++) {
        const uint64_t *record = fetch.records.data() + fetch.recordOffsets[r];
        DBKeyType repKey = record[0];
        size_t targetCount = std::min(static_cast<size_t>(record[1]), targetEnd);
        const uint64_t *targets = record + 2;
        size_t repIdx = fetch.find(repKey);
        if (s.assigned(repKey) || fetch.isEmpty[repIdx]) {
            continue;
        }
        int repLen = fetch.offsets[repIdx + 1] - fetch.offsets[repIdx] - 2;
        bool isRepMapped = false;
        bool isBlockAlignerInitialized = false;
        for (size_t targetIdx = targetBegin; targetIdx < targetCount && s.assigned(repKey) == false; targetIdx++) {
            DBKeyType targetKey = targets[targetIdx] >> s.targetBits;
            size_t idx = fetch.find(targetKey);
            if (s.assigned(targetKey) || fetch.isEmpty[idx]) {
                continue;
            }
            const char *targetData = fetch.data + fetch.offsets[idx];
            int targetLen = fetch.offsets[idx + 1] - fetch.offsets[idx] - 2;
            int diagonal = hasDiagonal ? getDiagonal(targets[targetIdx], s.targetBits) : 0;
            if (Util::canBeCovered(par.covThr, par.covMode, static_cast<float>(repLen), static_cast<float>(targetLen)) == false
                || (hasDiagonal && Util::canBeCoveredOnDiagonal(Parameters::CLUST_LINEAR_DIAG_COV_SCALE * par.covThr, par.covMode, repLen, targetLen, diagonal) == false)) {
                continue;
            }
            if (isRepMapped == false) {
                t.aligners.query.mapSequence(repKey, repKey, fetch.data + fetch.offsets[repIdx], repLen);
                t.aligners.blockAligner.initUngappedQuery(&t.aligners.query);
                startNucleotideRep(t.aligners.nucleotideAligners);
                t.aligners.swipeTargets.startRep(repKey);
                t.ungappedLanes.clear(targetBegin);
                isRepMapped = true;
            }
            if (t.aligners.swipeTargets.targetKeys.size() >= maxTargets) {
                alignTargetsSwipe(par, t.aligners.swipeTargets, s.assigned, t.pairs);
                t.aligners.swipeTargets.clearTargets();
                hasFlushed = true;
            }
            // ungapped align the next targets
            if (s.scoring.isNucleotide == false && targetIdx >= t.ungappedLanes.end) {
                for (t.ungappedLanes.clear(targetIdx); t.ungappedLanes.end < targetCount && t.ungappedLanes.isFull() == false; t.ungappedLanes.end++) {
                    DBKeyType laneKey = targets[t.ungappedLanes.end] >> s.targetBits;
                    size_t laneIdx = fetch.find(laneKey);
                    if (s.assigned(laneKey) || fetch.isEmpty[laneIdx]) {
                        continue;
                    }
                    t.ungappedLanes.add(t.ungappedLanes.end, laneKey, laneKey, fetch.data + fetch.offsets[laneIdx], fetch.offsets[laneIdx + 1] - fetch.offsets[laneIdx] - 2, 0);
                }
                t.ungappedLanes.align();
            }
            const BlockAligner::UngappedAln_res *ungappedResult = NULL;
            Sequence *laneTarget = t.ungappedLanes.find(targetIdx, diagonal, ungappedResult);
            if (laneTarget == NULL) {
                laneTarget = t.ungappedLanes.mapSkipped(t.aligners.target, targetKey, targetKey, targetData, targetLen);
                if (laneTarget == NULL) {
                    continue;
                }
            }
            bool alignForward = s.scoring.isNucleotide == false || (targets[targetIdx] & FORWARD_STRAND);
            bool alignReverse = s.scoring.isNucleotide && (targets[targetIdx] & REVERSE_STRAND);
            if (alignTargetStrands(par, t.aligners.blockAligner, isBlockAlignerInitialized, t.aligners.nucleotideAligners, t.aligners.query, *laneTarget, s.scoring, diagonal,
                                   alignForward, alignReverse, NULL, targetKey, NULL, s.isSwipeEnabled ? &t.aligners.swipeTargets : NULL, NULL, hasDiagonal, ungappedResult)) {
                ClusterPair pair = { repKey, targetKey };
                t.pairs.push_back(pair);
            }
        }
    }
    return hasFlushed;
}

static ThreadAligners &getThreadAligners(NodeState &s) {
    unsigned int thread_idx = 0;
#ifdef OPENMP
    thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
    if (s.threadAligners[thread_idx] == NULL) {
        s.threadAligners[thread_idx] = new ThreadAligners(s.par, s.scoring, s.maxSeqLen, s.isSwipeEnabled, s.par.filterCluDBFile.empty() == false);
    }
    return *s.threadAligners[thread_idx];
}

static void waitForFetch(NodeState &s, Fetch &fetch) {
    MMseqsNode::WaitWarning warning;
    for (;;) {
        size_t notifyCount = __sync_fetch_and_add(&s.notifyCount, 0);
        int state;
#pragma omp critical (a2cFetch)
        state = fetch.state;
        if (state == Fetch::READY) {
            return;
        }
        if (runDueSteps(s, true) == false) {
            sleepInWait(s, notifyCount, 0);
        }
        warning.check("served sequences of other nodes");
    }
}

static void finishBatches(NodeState &s, const Fetch &fetch, const std::vector<size_t> &batches, ThreadAligners &t) {
    std::vector<uint64_t> words;
    uint64_t doneKey = 0;
    bool isWriting = false;
#pragma omp critical (a2cAccepted)
    {
        s.donePairs.insert(s.donePairs.end(), t.pairs.begin(), t.pairs.end());
        for (size_t i = 0; i < t.laneBatches.size(); i++) {
            s.isBatchDone[t.laneBatches[i]] = 1;
        }
        if (s.cluIndexes == NULL && s.isWritingAccepted == false) {
            bool hasLogged = s.isBatchDone[s.loggedBatches];
            if (hasLogged) {
                logAccepted(s, fetch, batches);
            }
            isWriting = (hasLogged || s.acceptedWords.empty() == false) && isAcceptedDue(s);
            if (isWriting) {
                s.isWritingAccepted = true;
                words.swap(s.acceptedWords);
                doneKey = s.alignedKey;
            }
        }
    }
    t.pairs.clear();
    t.laneBatches.clear();
    if (isWriting) {
        writeAccepted(s, words, doneKey, false);
#pragma omp critical (a2cAccepted)
        s.isWritingAccepted = false;
    }
}

static void alignBatches(NodeState &s, const Fetch &fetch, const std::vector<size_t> &batches, size_t &nextBatch) {
    const size_t lanes = SwipeExtender::LANES;
    size_t batchCount = batches.size() / 4;
    ThreadAligners &t = getThreadAligners(s);
    // a continuation run at once on the yielding thread does not yield again
    bool canYield = t.isYielding == false;
    for (size_t i = __sync_fetch_and_add(&nextBatch, 1); i < batchCount; i = __sync_fetch_and_add(&nextBatch, 1)) {
        runDueSteps(s, false);
        const size_t *batch = batches.data() + 4 * i;
        bool hasFlushed = alignRecords(s, fetch, batch[0], batch[1], batch[2], batch[3], t);
        bool isNearEnd = t.laneBatches.size() + 1 >= (batchCount - i) / (2 * static_cast<size_t>(s.par.threads));
        if (t.aligners.swipeTargets.targetKeys.size() >= (isNearEnd ? 4 : lanes) * lanes) {
            alignTargetsSwipe(s.par, t.aligners.swipeTargets, s.assigned, t.pairs);
            t.aligners.swipeTargets.clearTargets();
        }
        if (t.aligners.swipeTargets.targetKeys.empty()) {
            t.laneBatches.push_back(i);
            finishBatches(s, fetch, batches, t);
            // holding no batch, yield to the waiting tasks and go on in a new task
            if (canYield && (__atomic_load_n(&s.waitingFetchTasks, __ATOMIC_RELAXED) > 0 || (s.par.threads >= FETCH_THREADS && __atomic_load_n(&s.waitingTasks, __ATOMIC_RELAXED) > 0))) {
                t.isYielding = true;
#pragma omp task shared(s, fetch, batches, nextBatch)
                alignBatches(s, fetch, batches, nextBatch);
                t.isYielding = false;
                return;
            }
        } else {
            if (hasFlushed) {
                finishBatches(s, fetch, batches, t);
            }
            t.laneBatches.push_back(i);
        }
    }
}

static void alignFetch(NodeState &s, const Fetch &fetch, const std::vector<size_t> &batches) {
    size_t batchCount = batches.size() / 4;
    size_t nextBatch = 0;
    s.isBatchDone.assign(batchCount + 1, 0);
    s.loggedBatches = 0;
#pragma omp taskgroup
    for (int i = 0; i < s.par.threads; i++) {
#pragma omp task shared(s, fetch, batches, nextBatch)
        alignBatches(s, fetch, batches, nextBatch);
    }
#pragma omp taskgroup
    for (int i = 0; i < s.threads; i++) {
        ThreadAligners *t = s.threadAligners[i];
        if (t != NULL && t->aligners.swipeTargets.targetKeys.empty() == false) {
#pragma omp task firstprivate(t) shared(s)
            {
                alignTargetsSwipe(s.par, t->aligners.swipeTargets, s.assigned, t->pairs);
                t->aligners.swipeTargets.clearTargets();
            }
        }
    }
    for (int i = 0; i < s.threads; i++) {
        if (s.threadAligners[i] != NULL) {
            s.donePairs.insert(s.donePairs.end(), s.threadAligners[i]->pairs.begin(), s.threadAligners[i]->pairs.end());
            s.threadAligners[i]->pairs.clear();
            s.threadAligners[i]->laneBatches.clear();
        }
    }
    s.isBatchDone.assign(batchCount + 1, 1);
}

static size_t readClusterMembers(NodeState &s, const std::vector<DBKeyType> &targets, size_t begin, std::vector<size_t> &memberOffsets, std::vector<DBKeyType> &members) {
    const size_t sampleEntries = 256;
    const size_t blockEntries = BatchReader::MAX_READ_REQUEST_SIZE / (2 * sizeof(uint64_t));
    std::vector<size_t> cluFiles;
    std::vector<size_t> entryOffsets;
    std::vector<size_t> entrySizes;
    std::vector<uint64_t> blockPairs;
    std::vector<uint64_t> indexPairs;
    size_t indexCluFile = SIZE_MAX;
    size_t indexFirst = SIZE_MAX;
    size_t pos = 0;
    size_t end = begin;
    for (size_t size = 0; end < targets.size() && (size < s.fetchSize || end == begin); end++) {
        DBKeyType target = targets[end];
        size_t cluFile = std::upper_bound(s.cluKeyOffsets.begin(), s.cluKeyOffsets.end(), static_cast<size_t>(target)) - s.cluKeyOffsets.begin() - 1;
        cluFiles.push_back(cluFile);
        entryOffsets.push_back(0);
        entrySizes.push_back(0);
        ClusterIndex &index = s.cluIndexes[cluFile];
        if (index.reader == NULL) {
            index.reader = new DBReader<DBKeyType>((s.par.filterCluDBFile + "." + SSTR(cluFile)).c_str(), (s.par.filterCluDBFile + ".index." + SSTR(cluFile)).c_str(), 1,
                                                   DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
            index.reader->open(DBReader<DBKeyType>::NOSORT);
            size_t blockCount = index.reader->getSize() / blockEntries + 1;
            index.blockKeys.resize(blockCount);
            index.isBlockKeyRead.assign(blockCount, 0);
            index.sampledKeys.resize(blockCount);
        }
        DBReader<DBKeyType> &reader = *index.reader;
        // binary search the index blocks
        size_t block = 0;
        for (size_t last = index.blockKeys.size(); last - block > 1;) {
            size_t mid = (block + last) / 2;
            if (index.isBlockKeyRead[mid] == 0) {
                uint64_t pair[2];
                reader.readIndexPairs(mid * blockEntries, mid * blockEntries + 1, pair);
                index.blockKeys[mid] = pair[0];
                index.isBlockKeyRead[mid] = 1;
            }
            if (index.blockKeys[mid] <= target) {
                block = mid;
            } else {
                last = mid;
            }
        }
        std::vector<DBKeyType> &sampledKeys = index.sampledKeys[block];
        if (sampledKeys.empty()) {
            size_t entries = std::min(reader.getSize() + 1, (block + 1) * blockEntries) - block * blockEntries;
            blockPairs.resize(2 * entries);
            reader.readIndexPairs(block * blockEntries, block * blockEntries + entries, blockPairs.data());
            for (size_t entry = 0; entry < entries; entry += sampleEntries) {
                sampledKeys.push_back(blockPairs[2 * entry]);
            }
        }
        size_t sample = std::upper_bound(sampledKeys.begin(), sampledKeys.end(), target) - sampledKeys.begin();
        if (sample == 0) {
            continue;
        }
        size_t first = block * blockEntries + (sample - 1) * sampleEntries;
        if (cluFile != indexCluFile || first != indexFirst) {
            size_t last = std::min(reader.getSize() + 1, first + sampleEntries + 1);
            indexPairs.resize(2 * (last - first));
            reader.readIndexPairs(first, last, indexPairs.data());
            indexCluFile = cluFile;
            indexFirst = first;
            pos = 0;
        }
        while (pos + 2 < indexPairs.size() && indexPairs[pos] < target) {
            pos += 2;
        }
        if (pos + 2 < indexPairs.size() && indexPairs[pos] == target) {
            entryOffsets.back() = indexPairs[pos + 1];
            entrySizes.back() = indexPairs[pos + 3] - indexPairs[pos + 1];
            size += entrySizes.back();
        }
    }

    // nearby entries are read as one group
    size_t targetCount = end - begin;
    std::vector<size_t> groupOffsets;
    std::vector<size_t> groupSizes;
    for (size_t i = 0; i < targetCount;) {
        size_t readEnd = entryOffsets[i] + entrySizes[i];
        size_t next = i + 1;
        while (next < targetCount && entrySizes[i] != 0 && entrySizes[next] != 0 && cluFiles[next] == cluFiles[i] && entryOffsets[next] <= readEnd + Util::getPageSize()
               && entryOffsets[next] + entrySizes[next] - entryOffsets[i] <= BatchReader::MAX_READ_REQUEST_SIZE) {
            readEnd = entryOffsets[next] + entrySizes[next];
            next++;
        }
        groupOffsets.push_back(i);
        groupSizes.push_back(readEnd - entryOffsets[i]);
        i = next;
    }
    groupOffsets.push_back(targetCount);

    // read the groups of one request size at once
    std::vector<size_t> bufferOffsets;
    std::vector<char> buffer;
    members.clear();
    memberOffsets.assign(targetCount + 1, 0);
    for (size_t group = 0, groupEnd = 0; group < groupSizes.size(); group = groupEnd) {
        bufferOffsets.assign(1, 0);
        for (groupEnd = group; groupEnd < groupSizes.size() && (groupEnd == group || bufferOffsets.back() + groupSizes[groupEnd] < BatchReader::MAX_READ_REQUEST_SIZE); groupEnd++) {
            bufferOffsets.push_back(bufferOffsets.back() + groupSizes[groupEnd] + 1);
        }
        buffer.resize(bufferOffsets.back());
        size_t nextGroup = group;
        size_t tasks = std::min(static_cast<size_t>(s.par.threads), groupEnd - group);
#pragma omp taskgroup
        for (size_t task = 0; task < tasks; task++) {
#pragma omp task firstprivate(group, groupEnd) shared(s, cluFiles, entryOffsets, entrySizes, groupOffsets, groupSizes, bufferOffsets, buffer, nextGroup)
            for (size_t g = __sync_fetch_and_add(&nextGroup, 1); g < groupEnd; g = __sync_fetch_and_add(&nextGroup, 1)) {
                size_t first = groupOffsets[g];
                char *groupData = buffer.data() + bufferOffsets[g - group];
                groupData[groupSizes[g]] = '\0';
                if (entrySizes[first] != 0) {
                    DBReader<DBKeyType> *reader = s.cluIndexes[cluFiles[first]].reader;
                    FileUtil::preadAll(reader->getBufferedFd(), reader->getDataFileName(), groupData, groupSizes[g], entryOffsets[first]);
                }
            }
        }
        for (size_t g = group; g < groupEnd; g++) {
            for (size_t i = groupOffsets[g]; i < groupOffsets[g + 1]; i++) {
                char *data = buffer.data() + bufferOffsets[g - group] + (entryOffsets[i] - entryOffsets[groupOffsets[g]]);
                char *dataEnd = data + entrySizes[i];
                for (; data < dataEnd && *data != '\0'; data = Util::skipLine(data)) {
                    DBKeyType key = Util::fast_atoi<DBKeyType>(data);
                    if (key != targets[begin + i]) {
                        members.push_back(key);
                    }
                }
                memberOffsets[i + 1] = members.size();
            }
        }
    }
    return end;
}

static void alignMembers(NodeState &s, const Fetch &fetch, std::vector<Candidate> &candidates, const std::vector<size_t> &memberOffsets, const std::vector<DBKeyType> &members,
                         size_t begin, size_t end, ThreadAligners &t) {
    const Parameters &par = s.par;
    unsigned int thread_idx = 0;
#ifdef OPENMP
    thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
    unsigned int swMode = Alignment::initSWMode(par.alignmentMode, par.covThr, par.seqIdThr);
    RepMapper mapRep = { &fetch };
    MemberChecks &memberChecks = t.aligners.memberChecks;
    memberChecks.checkCount = 0;
    t.repMemberCheckOffsets.assign(1, 0);
    t.repKeys.clear();
    t.checkCandidates.clear();
    std::vector<int> lengths;
    std::vector<size_t> order;
    std::vector<unsigned char> isLaneMember;
    for (size_t c = begin; c < end; c++) {
        Candidate &candidate = candidates[c];
        if (candidate.isPassing && candidate.fetchedBegin < candidate.fetchedEnd) {
            // lane members by length difference
            size_t memberOffset = memberOffsets[candidate.targetIdx];
            size_t memberCount = memberOffsets[candidate.targetIdx + 1] - memberOffset;
            lengths.resize(memberCount);
            for (size_t m = 0; m < memberCount; m++) {
                lengths[m] = s.seqDbr.getSeqLen(members[memberOffset + m]);
            }
            rankLaneMembers(lengths, static_cast<int>(s.seqDbr.getSeqLen(candidate.rep)), order, &isLaneMember);
            MemberCheck &check = memberChecks.addCheck(candidate.target, 0);
            for (size_t m = candidate.fetchedBegin; m < candidate.fetchedEnd; m++) {
                size_t idx = s.memberFetch.find(members[m]);
                check.memberKeys.push_back(members[m]);
                check.memberData.push_back(s.memberFetch.data + s.memberFetch.offsets[idx]);
                check.isLaneMember.push_back(isLaneMember[m - memberOffset]);
            }
            if (s.isSwipeEnabled) {
                t.checkCandidates.push_back(c);
            } else {
                bool isMatcherInitialized = false;
                mapRep(t.aligners.query, t.aligners.blockAligner, candidate.rep);
                startNucleotideRep(t.aligners.nucleotideAligners);
                alignClusterMembers(par, t.aligners.blockAligner, t.aligners.matcher, isMatcherInitialized, t.aligners.query, t.aligners.element, &s.seqDbr, swMode, thread_idx, false, memberChecks);
                candidate.isPassing = check.isPassing;
                memberChecks.checkCount = 0;
            }
        }
        if (s.isSwipeEnabled && memberChecks.checkCount > t.repMemberCheckOffsets.back() && (c + 1 == end || candidates[c + 1].rep != candidate.rep)) {
            t.repMemberCheckOffsets.push_back(memberChecks.checkCount);
            t.repKeys.push_back(candidate.rep);
        }
    }
    if (t.repKeys.empty()) {
        return;
    }
    alignMemberChecksSwipe(par, t.aligners.blockAligner, t.aligners.matcher, t.aligners.query, t.aligners.element, &s.seqDbr, swMode, thread_idx, memberChecks, t.repMemberCheckOffsets, t.repKeys, mapRep);
    for (size_t i = 0; i < t.checkCandidates.size(); i++) {
        candidates[t.checkCandidates[i]].isPassing = memberChecks.checks[i].isPassing;
    }
    memberChecks.checkCount = 0;
}

static void checkMembers(NodeState &s, Fetch &fetch, std::vector<ClusterPair> &pairs) {
    std::vector<Candidate> candidates(pairs.size());
    std::vector<DBKeyType> targets;
    std::vector<size_t> memberOffsets;
    std::vector<DBKeyType> members;
    std::vector<size_t> targetFetches;
    std::vector<size_t> batchOffsets;
    for (size_t c = 0; c < pairs.size(); c++) {
        Candidate candidate = { pairs[c].repKey, pairs[c].memberKey, SIZE_MAX, 0, 0, s.assigned(pairs[c].repKey) == false && s.assigned(pairs[c].memberKey) == false };
        candidates[c] = candidate;
        if (candidate.isPassing) {
            targets.push_back(candidate.target);
        }
    }
    SORT_SERIAL(targets.begin(), targets.end());
    targets.erase(std::unique(targets.begin(), targets.end()), targets.end());

    Fetch &memberFetch = s.memberFetch;
    for (size_t targetBegin = 0; targetBegin < targets.size();) {
        size_t targetEnd = readClusterMembers(s, targets, targetBegin, memberOffsets, members);
        for (size_t c = 0; c < candidates.size(); c++) {
            Candidate &candidate = candidates[c];
            size_t target = std::lower_bound(targets.begin() + targetBegin, targets.begin() + targetEnd, candidate.target) - targets.begin();
            candidate.targetIdx = SIZE_MAX;
            if (candidate.isPassing && target < targetEnd && targets[target] == candidate.target) {
                candidate.targetIdx = target - targetBegin;
                int repLen = s.seqDbr.getSeqLen(candidate.rep);
                for (size_t m = memberOffsets[candidate.targetIdx]; m < memberOffsets[candidate.targetIdx + 1] && candidate.isPassing; m++) {
                    candidate.isPassing = canCoverMember(s.par, repLen, s.seqDbr.getSeqLen(members[m]));
                }
            }
        }

        // split the members into fetches
        targetFetches.assign(targetEnd - targetBegin, SIZE_MAX);
        for (size_t first = 0, firstMember = 0, fetchCount = 0; first < candidates.size(); fetchCount++) {
            memberFetch.keys.clear();
            size_t size = 0;
            size_t last = first;
            size_t nextMember = 0;
            for (; last < candidates.size() && nextMember == 0 && (size < s.fetchSize || memberFetch.keys.empty()); last++) {
                Candidate &candidate = candidates[last];
                candidate.fetchedBegin = 0;
                candidate.fetchedEnd = 0;
                if (candidate.isPassing == false || candidate.targetIdx == SIZE_MAX) {
                    continue;
                }
                size_t memberOffset = memberOffsets[candidate.targetIdx];
                candidate.fetchedBegin = memberOffset + ((last == first) ? firstMember : 0);
                candidate.fetchedEnd = memberOffsets[candidate.targetIdx + 1];
                if (targetFetches[candidate.targetIdx] == fetchCount) {
                    continue;
                }
                size_t m = candidate.fetchedBegin;
                for (; m < candidate.fetchedEnd && (size < s.fetchSize || memberFetch.keys.empty()); m++) {
                    size += s.seqDbr.getSeqLen(members[m]) + 2;
                    memberFetch.keys.push_back(members[m]);
                }
                if (m < candidate.fetchedEnd) {
                    candidate.fetchedEnd = m;
                    nextMember = m - memberOffset;
                } else if (candidate.fetchedBegin == memberOffset) {
                    targetFetches[candidate.targetIdx] = fetchCount;
                }
            }
            if (memberFetch.keys.empty()) {
                break;
            }
            requestFetch(s, memberFetch);
            waitForFetch(s, memberFetch);

            // candidates of one rep stay on one thread
            size_t batchSize = std::max(static_cast<size_t>(1), (last - first) / (static_cast<size_t>(s.par.threads) * 8));
            batchOffsets.assign(1, first);
            while (batchOffsets.back() < last) {
                size_t end = std::min(last, batchOffsets.back() + batchSize);
                while (end < last && candidates[end].rep == candidates[end - 1].rep) {
                    end++;
                }
                batchOffsets.push_back(end);
            }
            size_t nextBatch = 0;
            size_t tasks = std::min(static_cast<size_t>(s.par.threads), batchOffsets.size() - 1);
#pragma omp taskgroup
            for (size_t task = 0; task < tasks; task++) {
#pragma omp task shared(s, fetch, candidates, memberOffsets, members, batchOffsets, nextBatch)
                {
                    ThreadAligners &t = getThreadAligners(s);
                    for (size_t batch = __sync_fetch_and_add(&nextBatch, 1); batch + 1 < batchOffsets.size(); batch = __sync_fetch_and_add(&nextBatch, 1)) {
                        alignMembers(s, fetch, candidates, memberOffsets, members, batchOffsets[batch], batchOffsets[batch + 1], t);
                    }
                }
            }
#pragma omp critical (a2cFetch)
            memberFetch.state = Fetch::FREE;
            first = (nextMember != 0) ? last - 1 : last;
            firstMember = nextMember;
        }
        targetBegin = targetEnd;
    }
    size_t kept = 0;
    for (size_t c = 0; c < candidates.size(); c++) {
        if (candidates[c].isPassing) {
            pairs[kept++] = pairs[c];
        }
    }
    pairs.resize(kept);
}

static void alignFetches(NodeState &s) {
    std::vector<size_t> batches;
    std::vector<ClusterPair> pairs;
    std::vector<ClusterPair> checkedPairs;
    for (;;) {
        Fetch *fetch = NULL;
        bool isPrefRead = false;
        MMseqsNode::WaitWarning warning;
        for (unsigned int waits = 0; fetch == NULL; waits++) {
            size_t notifyCount = __sync_fetch_and_add(&s.notifyCount, 0);
#pragma omp critical (a2cFetch)
            {
                isPrefRead = s.isPrefRead && s.builtFetches == s.alignedFetches;
                for (size_t i = 0; i < s.fetches.size(); i++) {
                    if (s.fetches[i].state == Fetch::READY && s.fetches[i].number == s.alignedFetches) {
                        fetch = &s.fetches[i];
                    }
                }
            }
            if (fetch != NULL || isPrefRead) {
                break;
            }
            if (waits == 0 && s.acceptedWords.empty() == false) {
                writeAccepted(s, s.acceptedWords, s.alignedKey, false);
            }
            // the driver waits for the next fetch, from FETCH_THREADS threads on it leaves the steps to the idle threads
            if (runDueSteps(s, s.par.threads < FETCH_THREADS) == false) {
                sleepInWait(s, notifyCount, 0);
            }
            warning.check("served sequences of other nodes");
        }
        if (fetch == NULL) {
            break;
        }
        const size_t batchTargets = 64;
        size_t recordCount = fetch->recordOffsets.size();
        batches.clear();
        size_t firstRecord = 0;
        size_t targets = 0;
        for (size_t r = 0; r < recordCount; r++) {
            size_t targetCount = fetch->records[fetch->recordOffsets[r] + 1];
            targets += targetCount + 1;
            if (targetCount > batchTargets) {
                if (firstRecord < r) {
                    size_t batch[4] = { firstRecord, r, 0, SIZE_MAX };
                    batches.insert(batches.end(), batch, batch + 4);
                }
                for (size_t target = 0; target < targetCount; target += batchTargets) {
                    size_t batch[4] = { r, r + 1, target, target + batchTargets };
                    batches.insert(batches.end(), batch, batch + 4);
                }
            } else if (targets >= batchTargets || r + 1 == recordCount) {
                size_t batch[4] = { firstRecord, r + 1, 0, SIZE_MAX };
                batches.insert(batches.end(), batch, batch + 4);
            } else {
                continue;
            }
            firstRecord = r + 1;
            targets = 0;
        }
        alignFetch(s, *fetch, batches);
        if (s.cluIndexes != NULL) {
            const size_t maxCheckedPairs = 64 * 1024;
            SORT_SERIAL(s.donePairs.begin(), s.donePairs.end(), ClusterPair::compareByRep);
            checkedPairs.clear();
            for (size_t begin = 0; begin < s.donePairs.size();) {
                size_t end = std::min(s.donePairs.size(), begin + maxCheckedPairs);
                while (end < s.donePairs.size() && s.donePairs[end].repKey == s.donePairs[end - 1].repKey) {
                    end++;
                }
                pairs.assign(s.donePairs.begin() + begin, s.donePairs.begin() + end);
                checkMembers(s, *fetch, pairs);
                checkedPairs.insert(checkedPairs.end(), pairs.begin(), pairs.end());
                begin = end;
            }
            s.donePairs.swap(checkedPairs);
        }
        logAccepted(s, *fetch, batches);
#pragma omp critical (a2cFetch)
        {
            fetch->state = Fetch::FREE;
            s.alignedFetches++;
        }
        __sync_fetch_and_add(&s.notifyCount, 1);
        if (isAcceptedDue(s)) {
            writeAccepted(s, s.acceptedWords, s.alignedKey, false);
        }
    }
    writeAccepted(s, s.acceptedWords, s.endKey, true);
    if (MMseqsNode::nodeCount > 1) {
#pragma omp critical (a2cRequest)
        publishRequestProgress(s, true);
    }
#pragma omp critical (a2cFetch)
    s.isAligningDone = true;
    __sync_fetch_and_add(&s.notifyCount, 1);
}

static uint64_t *getSingletonBits(const AssignedKeys &assigned, size_t firstKey, size_t keyCount) {
    uint64_t *singletonBits = new(std::nothrow) uint64_t[keyCount / 64 + 1]();
    Util::checkAllocation(singletonBits, "Cannot allocate singleton memory in align2clust");
#pragma omp parallel for schedule(static)
    for (size_t word = 0; word < keyCount / 64 + 1; word++) {
        for (size_t i = word * 64; i < std::min(keyCount, (word + 1) * 64); i++) {
            singletonBits[word] |= static_cast<uint64_t>(assigned(firstKey + i) == false) << (i % 64);
        }
    }
    return singletonBits;
}

int align2clustLinfinity(Parameters &par) {
    DBReader<DBKeyType> seqDbr(par.db1.c_str(), par.db1Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
    seqDbr.open(DBReader<DBKeyType>::NOSORT);
    if (par.s3Tmp.empty() == false) {
        S3Client::init(par.s3Tmp, par.localTmp, par.threads);
    }
    size_t representatives = 0;
    size_t representativeResidues = 0;
    for (size_t range = 0; range < seqDbr.getIndexSize(); range++) {
        representatives += seqDbr.getRangeRepresentativeCount(range);
        representativeResidues += seqDbr.getRangeRepresentativeCount(range) * (seqDbr.getIndex()[range].length - 2);
    }
    AlignmentScoring scoring(par, representativeResidues, seqDbr.getDbtype());

    NodeState s(par, seqDbr, scoring);
    s.clu = par.db3;
    s.dbSize = seqDbr.getSize();
    s.paddedSize = (s.dbSize + 63) / 64 * 64;
    s.classCount = (par.clusteringMode == Parameters::SET_COVER) ? getBitWidth(s.dbSize | 1) : 1;
    s.endKey = static_cast<uint64_t>(s.classCount - 1) * s.paddedSize + s.dbSize;
    s.setClasses.resize(s.classCount + 1);
    s.setClass = s.classCount;
    s.isSetClassSorted = false;
    s.setSize = 0;
    s.setsName = s.clu + "_clustered_sets";
    if (MMseqsNode::isMaster() && MMseqsNode::nodeCount > 1 && s.classCount > 1 && par.localTmp.empty() == false) {
        std::string reason = MMseqsNode::checkLocalTmp(par.localTmp, par.db1Index);
        if (reason.empty()) {
            s.setsName = par.localTmp + "/" + FileUtil::baseName(s.setsName);
        } else {
            MMseqsNode::reportUnusableLocalTmp("Cannot keep the set cover sets in --local-tmp " + par.localTmp + ": " + reason);
        }
    }
    s.firstAlignNode = MMseqsNode::getFirstAlignNode();
    s.alignNodes = MMseqsNode::nodeCount - s.firstAlignNode;
    s.isAligning = MMseqsNode::rank >= s.firstAlignNode;
    s.isSwipeEnabled = par.align2clustAlignerMode != Parameters::ALIGNER_MODE_FARRAR;
    s.targetBits = scoring.isNucleotide ? STRAND_BITS + ((par.diagonalMode == Parameters::DIAGONAL_MODE_KMER) ? getDiagonalBits(seqDbr.getMaxSeqLen()) : 0) : 0;
    s.maxSeqLen = seqDbr.getMaxSeqLen();
    s.notifyCount = 0;
    s.waitingTasks = 0;
    s.waitingFetchTasks = 0;
    for (int i = 0; i < STEP_COUNT; i++) {
        s.stepStates[i] = NodeState::STEP_IDLE;
        s.stepWaits[i] = 0;
        s.stepTimes[i] = 0;
    }
    s.nextPartition = 0;
    s.nextClass = 0;
    s.nextPrefRecord = 0;
    s.nextFilteredRecord = 0;
    s.nextFilteredTarget = 0;
    s.filterRecordCount = par.threads;
    s.filteredOrderBase = 0;
    s.prefOrderBase = 0;
    s.isPrefRead = s.isAligning == false;
    s.builtFetches = 0;
    s.alignedFetches = 0;
    s.isAligningDone = s.isAligning == false;
    s.requestCount = 0;
    s.receivedCount = 0;
    s.packedFiles = 0;
    s.writtenFiles = 0;
    s.isServedProgressChanged = false;
    s.nextRequestNode = 0;
    s.isServingDone = s.isAligning == false || s.alignNodes == 1;
    s.acceptedSegments = 0;
    s.handedKey = 0;
    s.isHandedLast = false;
    s.lastAcceptedRep = 0;
    s.isWritingAccepted = false;
    s.alignedKey = 0;
    s.assignedSegments = 0;
    s.removedAssignedSegments = 0;
    s.isAssignedRead = false;
    s.clusteredKey = 0;
    s.isClusteringDone = MMseqsNode::isMaster() == false;
    s.clusteredMembers = 0;
    for (size_t i = 0; i < 256; i++) {
        packCodes[i] = RAW_ENTRY;
    }
    for (size_t i = 0; i < sizeof(PACK_ALPHABET) - 1; i++) {
        packCodes[static_cast<unsigned char>(PACK_ALPHABET[i])] = i;
    }

    // create the exchange files
    s.acceptedName = s.clu + "_accepted." + SSTR(MMseqsNode::rank);
    s.assignedName = s.clu + "_assigned_keys";
    std::string requestsName = s.clu + "_sequence_requests";
    std::string servedName = s.clu + "_served_sequences";
    if (s.isAligning) {
        createFile(s.acceptedName);
        FileUtil::makeDir(requestsName.c_str());
        FileUtil::makeDir(servedName.c_str());
        s.requestProgress.file = requestsName + "." + SSTR(MMseqsNode::rank) + ".progress";
        s.ownServedProgress.file = servedName + "." + SSTR(MMseqsNode::rank) + ".progress";
    }
    if (MMseqsNode::isMaster() && MMseqsNode::nodeCount > 1) {
        createFile(s.assignedName);
    }
    size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
    size_t smallestLimit = MMseqsNode::getSmallestMemoryLimit(s.clu + ".memory", memoryLimit);
    bool isSubset = FileUtil::statSharedFile(par.db1 + ".bits." + SSTR(MMseqsNode::rank));
    if (par.filterCluDBFile.empty() == false) {
        s.cluKeyOffsets = MMseqsNode::getClusterKeyOffsets(s.clu + ".cluster_key_offsets", par.filterCluDBFile, s.dbSize);
        s.cluKeyOffsets[0] = 0;
    }
    if (MMseqsNode::isMaster() && par.filterSeqDBFile.empty() == false) {
        std::vector<std::string> dataFiles = FileUtil::findDatafiles(par.db1.c_str());
        std::vector<std::string> memberFiles = FileUtil::findDatafiles(par.filterSeqDBFile.c_str());
        bool isSame = dataFiles.size() == memberFiles.size();
        for (size_t i = 0; i < dataFiles.size() && isSame; i++) {
            struct stat data;
            struct stat member;
            isSame = FileUtil::statSharedFile(dataFiles[i], &data) && FileUtil::statSharedFile(memberFiles[i], &member) && data.st_dev == member.st_dev && data.st_ino == member.st_ino;
        }
        if (isSame == false) {
            Debug(Debug::ERROR) << "Cannot read the cluster members from " << par.filterSeqDBFile << ". It must have the sequence files of " << par.db1 << "\n";
            EXIT(EXIT_FAILURE);
        }
    }

    size_t assignedSize = (s.dbSize / 64 + 1) * sizeof(uint64_t);
    if (assignedSize >= memoryLimit) {
        Debug(Debug::ERROR) << "Cannot fit " << s.dbSize << " sequences in --split-memory-limit\n";
        EXIT(EXIT_FAILURE);
    }
    s.assigned.bits = new(std::nothrow) uint64_t[s.dbSize / 64 + 1]();
    Util::checkAllocation(s.assigned.bits, "Cannot allocate assigned memory in align2clust");
    size_t freeMemory = (memoryLimit - assignedSize) / ((MMseqsNode::nodeCount == 1) ? 2 : 1);
    s.maxSegmentPairs = std::max(static_cast<size_t>(1024), freeMemory / 16 / sizeof(ClusterPair));
    s.setLimit = freeMemory / 4;
    s.fetches.resize(3 + par.threads / FETCH_THREADS);
    s.fetchSize = std::min(freeMemory / 4 / (s.fetches.size() + 2), 16 * BatchReader::MAX_READ_REQUEST_SIZE);
    s.prefBufferSize = freeMemory / 64;
    s.servedFileSize = std::min(std::max(BatchReader::MAX_READ_REQUEST_SIZE, smallestLimit / 512), std::min(freeMemory, smallestLimit) / 32);
    size_t reservedSize = 2 * s.maxSegmentPairs * sizeof(ClusterPair) + (s.fetches.size() + 2) * s.fetchSize + 2 * s.prefBufferSize
                          + ((s.alignNodes > 1) ? 2 * s.servedBufferSize() : 0) + BatchReader::MAX_READ_REQUEST_SIZE;
    if (reservedSize > freeMemory) {
        Debug(Debug::ERROR) << "Not enough memory to align. Memory limit: " << memoryLimit << " bytes, the alignment buffers need: " << assignedSize + reservedSize
                            << " bytes.\nRaise --split-memory-limit.\n";
        EXIT(EXIT_FAILURE);
    }
    size_t blockCacheSize = s.isAligning ? freeMemory - reservedSize : 0;
    seqDbr.setBlockCacheSize(blockCacheSize);

    std::vector<size_t> nodeKeyOffsets = seqDbr.getEvenNodeKeyOffsets(MMseqsNode::nodeCount);
    s.copiedBlocks = 0;
    std::vector<size_t> balancedKeyOffsets;
    std::string pairsName = s.clu + "_cluster_pairs";
    s.pairWriter = new MMseqsNode::ClusterPairWriter(pairsName, s.maxSegmentPairs, ClusterPair::compareByRep, nodeKeyOffsets, &balancedKeyOffsets);
    openPrefPartitions(s);
    if (s.isAligning && par.localTmp.empty() == false) {
        reserveLocalBlocks(s, blockCacheSize);
    }
    s.logs = new AcceptedLog[MMseqsNode::nodeCount];
    s.nodeRequests = new NodeRequests[MMseqsNode::nodeCount];
    s.servedProgress = new MMseqsNode::ProgressFile[MMseqsNode::nodeCount];
    s.waitingKeys.assign(MMseqsNode::nodeCount, 0);
    s.failedSince.assign(MMseqsNode::nodeCount, 0);
    s.failedAttempts.assign(MMseqsNode::nodeCount, 0);
    s.progressSeconds = 2.0 * (s.alignNodes - 1) / 100;
    s.servedReads.assign(MMseqsNode::nodeCount, 0);
    for (unsigned int node = 0; node < MMseqsNode::nodeCount; node++) {
        s.logs[node].reader.index.file = s.clu + "_accepted." + SSTR(node);
        s.nodeRequests[node].progress.file = requestsName + "." + SSTR(node) + ".progress";
        s.servedProgress[node].file = servedName + "." + SSTR(node) + ".progress";
    }
    s.assignedReader.index.file = s.assignedName;
    for (size_t i = 0; i < 2 && s.isAligning && s.alignNodes > 1; i++) {
        s.servedBuffers[i].data = static_cast<char *>(malloc(s.servedBufferSize()));
        Util::checkAllocation(s.servedBuffers[i].data, "Cannot allocate served sequence memory in align2clust");
    }
    s.cluIndexes = (s.isAligning && s.cluKeyOffsets.empty() == false) ? new ClusterIndex[s.cluKeyOffsets.size() - 1] : NULL;

    std::string phaseTimes;
    Timer timer;
    if (MMseqsNode::isMaster()) {
        Debug(Debug::INFO) << "Aligning the candidate pairs of " << representatives << " sequences on " << s.alignNodes << " of " << MMseqsNode::nodeCount << " nodes and clustering the accepted pairs on node 0\n";
    }
    if (s.isAligning && s.classCount > 1) {
        // the threads decode the pref partitions as tasks
#pragma omp parallel
#pragma omp single
        splitPrefBySizeClass(s);
    }

    int steps = (s.isAligning ? STEP_FETCH | STEP_COPY : 0) | (MMseqsNode::isMaster() ? STEP_CLUSTER : 0);
    if (s.isAligning && MMseqsNode::nodeCount > 1) {
        steps |= STEP_READ_ASSIGNED | STEP_RECEIVE;
    }
    if (s.isAligning && s.alignNodes > 1) {
        steps |= STEP_PACK | STEP_WRITE;
    }
    s.threads = par.threads + 1;
    s.threadAligners = new ThreadAligners *[s.threads]();
    if (s.isAligning == false) {
        clusterOnMaster(s);
    } else {
#pragma omp parallel num_threads(s.threads)
        {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = static_cast<unsigned int>(omp_get_thread_num());
            if (omp_get_num_threads() < s.threads) {
                Debug(Debug::ERROR) << "Cannot start " << s.threads << " threads for align2clust\n";
                EXIT(EXIT_FAILURE);
            }
#else
            Debug(Debug::ERROR) << "Cannot align a linfinity database without OpenMP\n";
            EXIT(EXIT_FAILURE);
#endif
            if (thread_idx == 0) {
                scheduleSteps(s, steps);
            } else if (thread_idx == 1) {
                alignFetches(s);
            }
        }
    }
    MMseqsNode::addPhaseTime(phaseTimes, "aligning and clustering", timer);

    if (MMseqsNode::isMaster()) {
        Debug(Debug::INFO) << "Number of clusters: " << representatives - s.clusteredMembers << "\n";
        Debug(Debug::INFO) << "Sending the cluster pairs to the nodes of their representatives\n";
    }
    for (int i = 0; i < s.threads; i++) {
        delete s.threadAligners[i];
    }
    delete[] s.threadAligners;
    for (size_t i = 0; i < s.fetches.size(); i++) {
        free(s.fetches[i].data);
    }
    free(s.memberFetch.data);
    std::vector<Fetch>().swap(s.fetches);
    std::vector<PrefRecord>().swap(s.prefRecords);
    std::vector<uint64_t>().swap(s.prefTargets);
    std::vector<PrefRecord>().swap(s.filteredRecords);
    std::vector<uint64_t>().swap(s.filteredTargets);
    std::vector<unsigned int>().swap(s.filteredSizes);
    for (size_t i = 0; i < s.prefFiles.size(); i++) {
        s.prefFiles[i].reader->close();
        delete s.prefFiles[i].reader;
    }
    for (size_t i = 0; i < 2 && s.isAligning && s.alignNodes > 1; i++) {
        free(s.servedBuffers[i].data);
    }
    seqDbr.close();

    // unassigned keys are singletons
    uint64_t *singletonBits = isSubset ? NULL : getSingletonBits(s.assigned, nodeKeyOffsets[MMseqsNode::rank], nodeKeyOffsets[MMseqsNode::rank + 1] - nodeKeyOffsets[MMseqsNode::rank]);
    std::string pairsIndex = s.pairWriter->close(singletonBits, nodeKeyOffsets[MMseqsNode::rank], nodeKeyOffsets[MMseqsNode::rank + 1] - nodeKeyOffsets[MMseqsNode::rank]);
    delete s.pairWriter;
    delete[] singletonBits;
    size_t firstKey = balancedKeyOffsets[MMseqsNode::rank];
    size_t keyCount = balancedKeyOffsets[MMseqsNode::rank + 1] - firstKey;
    singletonBits = isSubset ? NULL : getSingletonBits(s.assigned, firstKey, keyCount);
    delete[] s.assigned.bits;
    MMseqsNode::addPhaseTime(phaseTimes, "sending cluster pairs", timer);
    if (MMseqsNode::isMaster()) {
        Debug(Debug::INFO) << "Writing the clusters of " << s.dbSize << " sequences on all nodes\n";
    }
    MMseqsNode::writeClustering(pairsIndex, pairsName, s.clu, singletonBits, firstKey, keyCount);
    delete[] singletonBits;
    MMseqsNode::addPhaseTime(phaseTimes, "writing clusters", timer);

    if (s.isAligning) {
        FileUtil::remove(s.acceptedName.c_str());
        if (MMseqsNode::nodeCount > 1) {
            FileUtil::remove(s.requestProgress.file.c_str());
        }
        if (s.alignNodes > 1) {
            FileUtil::remove(s.ownServedProgress.file.c_str());
        }
        for (size_t i = 0; i < s.classFiles.size(); i++) {
            fclose(s.classFiles[i]);
            FileUtil::remove((s.clu + "_size_classes_" + SSTR(MMseqsNode::rank) + "." + SSTR(i)).c_str());
        }
        for (size_t cluFile = 0; s.cluIndexes != NULL && cluFile + 1 < s.cluKeyOffsets.size(); cluFile++) {
            if (s.cluIndexes[cluFile].reader != NULL) {
                s.cluIndexes[cluFile].reader->close();
                delete s.cluIndexes[cluFile].reader;
            }
        }
        delete[] s.cluIndexes;
    }
    delete[] s.logs;
    delete[] s.nodeRequests;
    delete[] s.servedProgress;
    for (size_t i = 0; i < s.copyFds.size(); i++) {
        if (s.copyFds[i] >= 0) {
            close(s.sourceFds[i]);
            close(s.copyFds[i]);
        }
    }
    for (size_t i = 0; i < s.localCopies.size(); i++) {
        FileUtil::remove(s.localCopies[i].c_str());
    }
    if (s.localDir.empty() == false) {
        rmdir(s.localDir.c_str());
    }
    MMseqsNode::removeExchanges(s.clu, pairsName, std::vector<std::string>(1, pairsName), phaseTimes);
    if (MMseqsNode::isMaster()) {
        for (; s.removedAssignedSegments < s.assignedSegments; s.removedAssignedSegments++) {
            FileUtil::remove((s.assignedName + "." + SSTR(s.removedAssignedSegments)).c_str());
        }
        if (MMseqsNode::nodeCount > 1) {
            FileUtil::remove(s.assignedName.c_str());
        }
        FileUtil::remove((s.clu + ".memory").c_str());
        rmdir(requestsName.c_str());
        rmdir(servedName.c_str());
        DBWriter::writeDbtypeFile(s.clu.c_str(), DBReader<DBKeyType>::setExtendedDbtype(Parameters::DBTYPE_CLUSTER_RES, Parameters::DBTYPE_EXTENDED_LINFINITY), false);
    }
    return EXIT_SUCCESS;
}
