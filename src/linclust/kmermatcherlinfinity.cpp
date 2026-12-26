#include "kmermatcher.h"
#include "DBWriter.h"
#include "Debug.h"
#include "FastSort.h"
#include "MMseqsNode.h"
#include "S3Client.h"
#include "Timer.h"

#include <algorithm>
#include <fcntl.h>
#include <functional>
#include <numeric>
#include <queue>
#include <unistd.h>

#ifdef OPENMP
#include <omp.h>
#endif

static const unsigned char GROUP_SHARED = 1;
static const unsigned char GROUP_TWO_IDS = 2;
static const size_t LOCAL_TMP_CHUNK_SIZE = 64 * 1024 * 1024;

static const unsigned int MAX_STEP_BITS = 64 - CHAR_BIT;

struct BitWriter {
    BitWriter() : buffer(NULL), bufferSize(0), bufferPos(0), bitBuffer(0), bitCount(0) {}
    BitWriter(char *buffer, size_t bufferSize) : buffer(buffer), bufferSize(bufferSize), bufferPos(0), bitBuffer(0), bitCount(0) {}

    char *buffer;
    size_t bufferSize;
    size_t bufferPos;
    uint64_t bitBuffer;
    unsigned int bitCount;
};

struct BitReader {
    const char *buffer;
    size_t bufferSize;
    size_t bufferPos;
    uint64_t bitBuffer;
    unsigned int bitCount;
};

// bytes past bufferPos are rewritten later
static inline void putStepBits(BitWriter &writer, uint64_t value, unsigned int bits) {
    uint64_t bitBuffer = writer.bitBuffer | ((value & ((1ULL << bits) - 1)) << writer.bitCount);
    unsigned int bitCount = writer.bitCount + bits;
    size_t bufferPos = writer.bufferPos;
    if (writer.bufferSize - bufferPos >= sizeof(uint64_t)) {
        char *out = writer.buffer + bufferPos;
        for (unsigned int i = 0; i < sizeof(uint64_t); i++) {
            out[i] = static_cast<char>(bitBuffer >> (CHAR_BIT * i));
        }
        unsigned int byteCount = bitCount / CHAR_BIT;
        writer.bufferPos = bufferPos + byteCount;
        writer.bitBuffer = bitBuffer >> (CHAR_BIT * byteCount);
        writer.bitCount = bitCount - CHAR_BIT * byteCount;
        return;
    }
    writer.bitBuffer = bitBuffer;
    writer.bitCount = bitCount;
    for (; writer.bitCount >= CHAR_BIT; writer.bitCount -= CHAR_BIT) {
        if (writer.bufferPos == writer.bufferSize) {
            Debug(Debug::ERROR) << "Cannot write more than " << writer.bufferSize << " bytes to a bit buffer\n";
            EXIT(EXIT_FAILURE);
        }
        writer.buffer[writer.bufferPos++] = static_cast<char>(writer.bitBuffer);
        writer.bitBuffer >>= CHAR_BIT;
    }
}

static inline void putBits(BitWriter &writer, uint64_t value, unsigned int width) {
    for (; width > MAX_STEP_BITS; width -= MAX_STEP_BITS) {
        putStepBits(writer, value, MAX_STEP_BITS);
        value >>= MAX_STEP_BITS;
    }
    putStepBits(writer, value, width);
}

static inline void loadBitBytes(BitReader &reader) {
    uint64_t word = 0;
    for (unsigned int i = 0; i < sizeof(uint64_t); i++) {
        word |= static_cast<uint64_t>(static_cast<unsigned char>(reader.buffer[reader.bufferPos + i])) << (CHAR_BIT * i);
    }
    unsigned int byteCount = (63 - reader.bitCount) / CHAR_BIT;
    reader.bitBuffer |= (word & ((1ULL << (CHAR_BIT * byteCount)) - 1)) << reader.bitCount;
    reader.bufferPos += byteCount;
    reader.bitCount += CHAR_BIT * byteCount;
}

static inline uint64_t getBits(BitReader &reader, unsigned int width) {
    uint64_t value = 0;
    for (unsigned int bitPos = 0; bitPos < width; bitPos += MAX_STEP_BITS) {
        unsigned int bits = std::min(width - bitPos, MAX_STEP_BITS);
        if (reader.bitCount < bits && reader.bufferSize - reader.bufferPos >= sizeof(uint64_t)) {
            loadBitBytes(reader);
        }
        for (; reader.bitCount < bits; reader.bitCount += CHAR_BIT) {
            if (reader.bufferPos == reader.bufferSize) {
                Debug(Debug::ERROR) << "Cannot read more than " << reader.bufferSize << " bytes from a bit buffer\n";
                EXIT(EXIT_FAILURE);
            }
            reader.bitBuffer |= static_cast<uint64_t>(static_cast<unsigned char>(reader.buffer[reader.bufferPos++])) << reader.bitCount;
        }
        value |= (reader.bitBuffer & ((1ULL << bits) - 1)) << bitPos;
        reader.bitBuffer >>= bits;
        reader.bitCount -= bits;
    }
    return value;
}

static inline uint64_t getUnary(BitReader &reader) {
    uint64_t zeros = 0;
    while (reader.bitBuffer == 0) {
        zeros += reader.bitCount;
        if (reader.bufferSize - reader.bufferPos >= sizeof(uint64_t)) {
            reader.bitCount = 0;
            loadBitBytes(reader);
            continue;
        }
        if (reader.bufferPos == reader.bufferSize) {
            Debug(Debug::ERROR) << "Cannot read more than " << reader.bufferSize << " bytes from a bit buffer\n";
            EXIT(EXIT_FAILURE);
        }
        reader.bitBuffer = static_cast<unsigned char>(reader.buffer[reader.bufferPos++]);
        reader.bitCount = CHAR_BIT;
    }
    unsigned int bit = __builtin_ctzll(reader.bitBuffer);
    reader.bitBuffer >>= bit + 1;
    reader.bitCount -= bit + 1;
    return zeros + bit;
}

// value >= 1
static inline void putEliasGamma(BitWriter &writer, size_t value) {
    unsigned int valueBits = getBitWidth(value) - 1;
    if (valueBits < 32) {
        putBits(writer, ((value ^ (1ULL << valueBits)) << (valueBits + 1)) | (1ULL << valueBits), 2 * valueBits + 1);
        return;
    }
    putBits(writer, 0, valueBits);
    putBits(writer, 1, 1);
    putBits(writer, value ^ (1ULL << valueBits), valueBits);
}

static inline size_t getEliasGamma(BitReader &reader) {
    unsigned int valueBits = getUnary(reader);
    return (1ULL << valueBits) | getBits(reader, valueBits);
}

static inline void putRice(BitWriter &writer, uint64_t value, unsigned int bits) {
    uint64_t quotient = value >> bits;
    if (quotient < 64 - bits) {
        putBits(writer, ((value & ((1ULL << bits) - 1)) << quotient << 1) | (1ULL << quotient), quotient + 1 + bits);
        return;
    }
    while (quotient > 0) {
        unsigned int zeros = std::min(quotient, (uint64_t) MAX_STEP_BITS);
        putBits(writer, 0, zeros);
        quotient -= zeros;
    }
    putBits(writer, 1, 1);
    putBits(writer, value, bits);
}

static inline uint64_t getRice(BitReader &reader, unsigned int bits) {
    uint64_t quotient = getUnary(reader);
    return (quotient << bits) | getBits(reader, bits);
}

static inline BitReader getBitReader(const char *data, size_t size) {
    BitReader reader = { data, size, 0, 0, 0 };
    return reader;
}

static inline size_t closeBitWriter(BitWriter &writer) {
    putBits(writer, 0, CHAR_BIT - 1);
    return writer.bufferPos;
}

struct KeySplit {
    size_t firstKey;
    size_t endKey;
    size_t sendSplit;
    // SIZE_MAX if the records are extracted again
    size_t recordOffset;
    size_t recordCount;
    // --local-tmp file offset or SIZE_MAX
    size_t localOffset;
    bool hasSequenceCopy;
    // per hash range, k-mers then whole sequences
    std::vector<size_t> kmerHashCounts;
    // k-mer ranges, then whole sequence ranges
    std::vector<size_t> neededOffsets;
    // GROUP_SHARED, GROUP_TWO_IDS
    std::vector<unsigned char> groupFlags;
    std::vector<size_t> groupOffsets;
};

struct KmerExchange {
    std::string db;
    std::string pref;
    size_t hashRangeCount;
    size_t nodeHashRangeCount;
    size_t passHashRangeCount;
    // k-mers, whole sequences
    unsigned int codeBits[2];
    unsigned int kmerHashBits[2];
    unsigned int idBits;
    // strands and position below the id, 0 for amino acids
    unsigned int strandBits;
    unsigned int posBits;
    // 0 without k-mer diagonals
    unsigned int diagonalBits;
    bool isNucleotide;
    unsigned int adjBits;
    size_t adjAlphabetSize;
    size_t maxRepCount;
    bool hasBits;
    bool hasSeedMembers;
    std::vector<size_t> fileKeyOffsets;
    std::vector<size_t> sendSplitOffsets;
    std::vector<size_t> targetSplitOffsets;
    std::vector<size_t> partitionOffsets;
    // first and end key per range
    std::vector<size_t> coveredKeys;
    // split bounds in node and file order
    std::vector<size_t> keySplitKeys;
    std::vector<size_t> keySplitRepKeys;
    std::vector<size_t> keySplitNodes;
    std::vector<size_t> nodeKeySplitOffsets;
    // writes go to S3Client with --s3-tmp
    BatchWriter *batchWriter;
};

static const size_t EXCHANGE_KIND_COUNT = 5;

struct LocalTmp {
    std::string directory;
    // ranks on the device, 0 if unusable
    size_t nodeCount;
    // sequence copies at original file offsets
    std::vector<int> sequenceFds;
    std::vector<std::string> sequenceNames;
    int neededFd;
    std::string neededName;
    size_t neededSize;
    // own rows kept on --local-tmp, at exchange file offsets
    int rowFds[EXCHANGE_KIND_COUNT];
    size_t rowLineCounts[EXCHANGE_KIND_COUNT];
};

struct ExchangeWriter {
    FILE *file;
    std::string name;
    uint64_t number;
    size_t columnCount;
    size_t size;
    std::vector<size_t> offsets;
    std::vector<size_t> checksums;
    // columns that this node reads itself
    LocalTmp *local;
    size_t ownBegin;
    size_t ownEnd;
};

struct ExchangeSource {
    std::string name;
    uint64_t number;
    size_t size;
    size_t tableOffset;
    size_t lineCount;
    // -1 while closed
    int fd;
    int localFd;
    size_t localLineCount;
};

struct SendSplit {
    size_t split;
    // representatives from firstKey on, NULL for all sequences
    uint64_t *representativeBits;
    size_t firstKey;
    std::vector<SeedMember> members;
    std::vector<char> data;

    static bool compareByRep(const SeedMember &first, const SeedMember &second) {
        return first.repKey < second.repKey;
    }
};

struct RepCandidate {
    unsigned int adjKey;
    DBKeyType key;
    // strands of the key in the group, position of the first record
    size_t strandsAndPos;
    // index before sorting
    size_t source;

    bool operator<(const RepCandidate &other) const {
        return (adjKey != other.adjKey) ? adjKey < other.adjKey : key < other.key;
    }
};

struct CandidateRow {
    BitReader reader;
    size_t counts[2];
    size_t groupsLeft;
    unsigned int riceBits;
    uint64_t code;
    std::vector<char> result;
    BitWriter writer;
};

typedef std::priority_queue<std::pair<uint64_t, size_t>, std::vector<std::pair<uint64_t, size_t> >, std::greater<std::pair<uint64_t, size_t> > > CandidateRowQueue;

struct HashRangeScratch {
    std::vector<CandidateRow> candidateRows;
    // rows that hold the group, their candidates
    std::vector<size_t> groupRows;
    std::vector<size_t> candidateOffsets;
    std::vector<RepCandidate> candidates;
    std::vector<size_t> reps;
};

struct PartitionRep {
    DBKeyType key;
    size_t targetSplit;
    size_t targetCount;

    static bool compareByKeyAndSplit(const PartitionRep &first, const PartitionRep &second) {
        return (first.key != second.key) ? first.key < second.key : first.targetSplit < second.targetSplit;
    }
};

static inline uint64_t getCode(const PackedKmerPosition &record) {
    return static_cast<uint64_t>(record.getKmer());
}

static inline uint64_t getFirstCode(size_t hashRange, size_t hashRangeCount, unsigned int codeBits) {
    uint128 code = ((static_cast<uint128>(hashRange) << 64) + hashRangeCount - 1) / hashRangeCount;
    return static_cast<uint64_t>(code >> (64 - codeBits));
}

static inline unsigned int getRiceBits(unsigned int codeBits, size_t hashRangeCount, size_t count) {
    uint64_t width = ((codeBits == 64) ? ~0ULL : (1ULL << codeBits)) / hashRangeCount;
    return getBitWidth(std::max(static_cast<uint64_t>(1), width / std::max(static_cast<size_t>(1), count))) - 1;
}

static bool isKmerRecord(const PackedKmerPosition &record) {
    return record.isWholeSequence() == false;
}

static bool isCodeBefore(const PackedKmerPosition &record, uint64_t code) {
    return getCode(record) < code;
}

static void findHashRangeOffsets(const PackedKmerPosition *records, size_t count, size_t hashRangeCount, std::vector<size_t> &offsets) {
    const size_t wholeBegin = std::partition_point(records, records + count, isKmerRecord) - records;
    offsets.resize(2 * hashRangeCount + 1);
    for (size_t i = 0; i < 2 * hashRangeCount; i++) {
        uint64_t firstCode = getFirstCode(i % hashRangeCount, hashRangeCount, 64);
        const PackedKmerPosition *begin = records + ((i < hashRangeCount) ? 0 : wholeBegin);
        const PackedKmerPosition *end = records + ((i < hashRangeCount) ? wholeBegin : count);
        offsets[i] = std::lower_bound(begin, end, firstCode, isCodeBefore) - records;
    }
    offsets[2 * hashRangeCount] = count;
}

static FILE *createDataFile(const std::string &name) {
    return S3Client::isEnabled() ? S3Client::createUpload(name) : FileUtil::openAndDelete(name.c_str(), "w");
}

static void writeData(const KmerExchange &kmerExchange, FILE *file, const std::string &name, const char *data, size_t size, size_t offset) {
    kmerExchange.batchWriter->write(fileno(file), name.c_str(), data, size, offset);
}

static void closeDataFile(const KmerExchange &kmerExchange, FILE *file, const std::string &name) {
    kmerExchange.batchWriter->waitForWrites();
    if (S3Client::isEnabled()) {
        S3Client::finishUpload(file);
    } else {
        FileUtil::closeSharedFile(file, name);
    }
}

static int openExchangeSource(const ExchangeSource &source) {
    return S3Client::isEnabled() ? S3Client::OBJECT_FD : MMseqsNode::waitForExchangeFile(source.name, source.size, source.number);
}

static void readExchange(int fd, const std::string &name, char *data, size_t size, size_t offset) {
    if (fd == S3Client::OBJECT_FD) {
        S3Client::read(name, data, offset, size);
    } else {
        FileUtil::preadAll(fd, name.c_str(), data, size, offset);
    }
}

static void closeExchangeSource(int fd, const std::string &name) {
    if (fd != S3Client::OBJECT_FD) {
        FileUtil::closeSharedFd(fd, name);
    }
}

static void closeExchangeSources(std::vector<ExchangeSource> &sources) {
    for (size_t node = 0; node < sources.size(); node++) {
        if (sources[node].fd != -1) {
            closeExchangeSource(sources[node].fd, sources[node].name);
            sources[node].fd = -1;
        }
    }
}

static void removeExchange(const KmerExchange &kmerExchange, const ExchangeSource &source) {
    std::vector<std::string> objectKeys;
    if (S3Client::isEnabled()) {
        S3Client::addSegmentObjectKeys(objectKeys, source.name, 0, source.size, source.size);
    }
    kmerExchange.batchWriter->remove(source.name, objectKeys);
    if (source.localFd >= 0) {
        close(source.localFd);
    }
}

static bool reserveLocalTmp(LocalTmp &local, int &fd, const std::string &name, size_t offset, size_t size, size_t totalSize) {
    if (local.nodeCount == 0) {
        return false;
    }
    size_t freeSize = FileUtil::getAvailableSpace(local.directory.c_str());
    if (fd < 0 && freeSize != SIZE_MAX) {
        fd = open(name.c_str(), O_RDWR | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
        unlink(name.c_str());
    }
    const bool isReserved = fd >= 0 && freeSize != SIZE_MAX && (2 * totalSize + S3Client::getMaxStagingSize()) * local.nodeCount <= freeSize
                            && FileUtil::tryReserve(fd, offset, size) == 0;
    if (isReserved == false) {
        MMseqsNode::reportUnusableLocalTmp("Cannot keep " + MMseqsNode::formatBytes(totalSize) + " more in --local-tmp " + local.directory);
        local.nodeCount = 0;
    }
    return isReserved;
}

static void openExchange(ExchangeWriter &writer, const std::string &name, uint64_t number, size_t columnCount, LocalTmp &local, size_t ownBegin, size_t ownEnd) {
    writer.file = MMseqsNode::createExchangeFile(name, number);
    writer.name = name;
    writer.number = number;
    writer.columnCount = columnCount;
    writer.size = MMseqsNode::EXCHANGE_FILE_HEADER_SIZE;
    writer.local = &local;
    writer.ownBegin = ownBegin;
    writer.ownEnd = ownEnd;
}

static void addExchangeLine(const KmerExchange &kmerExchange, ExchangeWriter &writer, const std::vector<std::vector<char> > &rows) {
    const size_t first = writer.offsets.size();
    for (size_t i = 0; i < rows.size(); i++) {
        writer.offsets.push_back(writer.size);
        writer.size += rows[i].size();
    }
    writer.offsets.push_back(writer.size);
    writer.checksums.resize(writer.offsets.size(), 0);
    LocalTmp &local = *writer.local;
    const size_t kind = writer.number >> 32;
    const size_t ownOffset = writer.offsets[first + writer.ownBegin];
    const size_t ownSize = writer.offsets[first + writer.ownEnd] - ownOffset;
    // keep own rows on --local-tmp while all earlier lines kept theirs
    const bool isLocal = writer.ownEnd > writer.ownBegin && local.rowLineCounts[kind] == first / writer.columnCount
                         && (ownSize == 0 || reserveLocalTmp(local, local.rowFds[kind], local.directory + "/" + FileUtil::baseName(writer.name), ownOffset, ownSize, ownSize));
    if (isLocal) {
        local.rowLineCounts[kind]++;
        S3Client::addHole(fileno(writer.file), ownOffset, ownSize);
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < rows.size(); i++) {
        writer.checksums[first + i] = MMseqsNode::getRecordChecksum(rows[i].data(), rows[i].size());
        if (isLocal && i >= writer.ownBegin && i < writer.ownEnd) {
            FileUtil::pwriteAll(local.rowFds[kind], writer.name.c_str(), rows[i].data(), rows[i].size(), writer.offsets[first + i]);
        } else {
            writeData(kmerExchange, writer.file, writer.name, rows[i].data(), rows[i].size(), writer.offsets[first + i]);
        }
    }
}

static std::string closeExchange(const KmerExchange &kmerExchange, ExchangeWriter &writer) {
    size_t size = MMseqsNode::writeExchangeTable(fileno(writer.file), writer.name, writer.offsets, writer.columnCount, std::vector<size_t>(), writer.size);
    size = MMseqsNode::writeExchangeTable(fileno(writer.file), writer.name, writer.checksums, writer.columnCount, std::vector<size_t>(), size);
    closeDataFile(kmerExchange, writer.file, writer.name);
    if (S3Client::isEnabled() == false) {
        MMseqsNode::checkExchangeFile(writer.name, size, writer.number, "after writing", true);
    }
    return SSTR(size) + "\t" + SSTR(writer.size) + "\t" + SSTR(writer.offsets.size() / writer.columnCount) + "\t1\t" + SSTR(MMseqsNode::EXCHANGE_FILE_HEADER_SIZE) + "\n";
}

static std::string getSeedMemberName(const KmerExchange &kmerExchange, size_t node) {
    return kmerExchange.pref + ".seed_members." + SSTR(node);
}

static std::string getExchangeName(const KmerExchange &kmerExchange, const char *kind, size_t node) {
    return kmerExchange.pref + "." + kind + "." + SSTR(node) + ".0.0";
}

static void readExchangeSources(const KmerExchange &kmerExchange, const std::string &barrierLines, const char *kind, size_t kindNumber, std::vector<ExchangeSource> &sources, std::vector<size_t> *keySplitKeys, const LocalTmp &local) {
    sources.resize(MMseqsNode::nodeCount);
    char *line = const_cast<char *>(barrierLines.c_str());
    for (size_t node = 0; node < sources.size(); node++) {
        const char *columns[3];
        Util::getWordsOfLine(line, columns, 3);
        sources[node].name = getExchangeName(kmerExchange, kind, node);
        sources[node].fd = -1;
        sources[node].number = (static_cast<uint64_t>(kindNumber) << 32) | node;
        sources[node].size = Util::fast_atoi<size_t>(columns[0]);
        sources[node].tableOffset = Util::fast_atoi<size_t>(columns[1]);
        sources[node].lineCount = Util::fast_atoi<size_t>(columns[2]);
        sources[node].localFd = node == MMseqsNode::rank ? local.rowFds[kindNumber] : -1;
        sources[node].localLineCount = node == MMseqsNode::rank ? local.rowLineCounts[kindNumber] : 0;
        line = Util::skipLine(line);
        for (size_t i = 0; keySplitKeys != NULL && i < sources[node].lineCount; i++) {
            Util::getWordsOfLine(line, columns, 2);
            keySplitKeys->push_back(Util::fast_atoi<size_t>(columns[0]));
            keySplitKeys->push_back(Util::fast_atoi<size_t>(columns[1]));
            line = Util::skipLine(line);
        }
    }
}

static void readExchangeColumns(int fd, const ExchangeSource &source, size_t columnCount, size_t columnBegin, size_t columnEnd, std::vector<size_t> &offsets, std::vector<size_t> &checksums) {
    offsets.resize((columnEnd - columnBegin + 1) * source.lineCount);
    checksums.resize(offsets.size());
    size_t size = offsets.size() * sizeof(size_t);
    size_t columnOffset = source.tableOffset + columnBegin * source.lineCount * sizeof(size_t);
    readExchange(fd, source.name, (char *) offsets.data(), size, columnOffset);
    readExchange(fd, source.name, (char *) checksums.data(), size, columnOffset + columnCount * source.lineCount * sizeof(size_t));
    for (size_t i = 0; i < offsets.size(); i++) {
        if (offsets[i] > source.tableOffset || (i >= source.lineCount && offsets[i] < offsets[i - source.lineCount])) {
            Debug(Debug::ERROR) << "Cannot read " << source.name << ": the offset " << offsets[i] << " of its table is not valid\n"
                                << "Run the same command again to redo this step\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

static void readExchangeRows(int fd, const ExchangeSource &source, const size_t *offsets, const size_t *checksums, size_t columns, size_t line, char *data) {
    size_t begin = offsets[line];
    size_t size = offsets[columns * source.lineCount + line] - begin;
    if (size > 0 && line < source.localLineCount) {
        FileUtil::preadAll(source.localFd, source.name.c_str(), data, size, begin);
    } else if (size > 0) {
        readExchange(fd, source.name, data, size, begin);
    }
    for (size_t column = 0; column < columns; column++) {
        size_t rowBegin = offsets[column * source.lineCount + line];
        MMseqsNode::checkRecordChecksum(data + (rowBegin - begin), offsets[(column + 1) * source.lineCount + line] - rowBegin, checksums[column * source.lineCount + line],
                                        source.name.c_str(), rowBegin);
    }
}

static void readKeySplitResults(const KmerExchange &kmerExchange, std::vector<ExchangeSource> &sources, size_t keySplit, std::vector<std::vector<char> > &results) {
    results.resize(sources.size());
    std::vector<std::vector<size_t> > offsets(sources.size());
    std::vector<std::vector<size_t> > checksums(sources.size());
    std::vector<std::vector<size_t> > lineOffsets(sources.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t node = 0; node < sources.size(); node++) {
        results[node].clear();
        if (sources[node].lineCount == 0) {
            continue;
        }
        // files stay open for the next key split
        if (sources[node].fd == -1) {
            sources[node].fd = openExchangeSource(sources[node]);
        }
        readExchangeColumns(sources[node].fd, sources[node], kmerExchange.keySplitNodes.size() + 1, keySplit, keySplit + 1, offsets[node], checksums[node]);
        size_t size = 0;
        for (size_t line = 0; line < sources[node].lineCount; line++) {
            lineOffsets[node].push_back(size);
            size += offsets[node][sources[node].lineCount + line] - offsets[node][line];
        }
        results[node].resize(size);
    }
    std::vector<std::pair<size_t, size_t> > lines;
    for (size_t node = 0; node < sources.size(); node++) {
        for (size_t line = 0; line < sources[node].lineCount; line++) {
            lines.push_back(std::make_pair(node, line));
        }
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < lines.size(); i++) {
        const size_t node = lines[i].first;
        const size_t line = lines[i].second;
        readExchangeRows(sources[node].fd, sources[node], offsets[node].data(), checksums[node].data(), 1, line, results[node].data() + lineOffsets[node][line]);
    }
}

struct RepCandidateList {
    const std::vector<RepCandidate> &candidates;

    template <typename Visit>
    void operator()(const Visit &visit) const {
        for (size_t i = 0; i < candidates.size(); i++) {
            visit(candidates[i].adjKey, i);
        }
    }
};

struct CompareRepCandidateKey {
    const std::vector<RepCandidate> &candidates;

    bool operator()(size_t first, size_t second) const {
        return candidates[first].key < candidates[second].key;
    }
};

static void selectReps(const std::vector<RepCandidate> &candidates, size_t maxRepCount, std::vector<size_t> &reps) {
    RepCandidateList forEachCandidate = { candidates };
    CompareRepCandidateKey isBefore = { candidates };
    selectGroupRepSeqs(reps, maxRepCount, forEachCandidate, isBefore);
}

static void loadSendSplit(const KmerExchange &kmerExchange, DBReader<DBKeyType> &seqDbr, size_t split, SendSplit &sendSplit) {
    sendSplit.split = split;
    sendSplit.members.clear();
    delete[] sendSplit.representativeBits;
    sendSplit.representativeBits = NULL;
    sendSplit.firstKey = kmerExchange.sendSplitOffsets[split];
    if (kmerExchange.hasBits) {
        sendSplit.representativeBits = MMseqsNode::readRepresentativeBits(kmerExchange.db, kmerExchange.fileKeyOffsets, sendSplit.firstKey, kmerExchange.sendSplitOffsets[split + 1] - sendSplit.firstKey);
    }
    std::vector<std::string> names(MMseqsNode::nodeCount);
    std::vector<int> fds;
    std::vector<size_t> readNodes;
    std::vector<size_t> readOffsets;
    std::vector<size_t> dataOffsets(1, 0);
    for (size_t node = 0; kmerExchange.hasSeedMembers && node < MMseqsNode::nodeCount; node++) {
        std::string &name = names[node];
        name = getSeedMemberName(kmerExchange, node);
        size_t tableOffset;
        size_t flushCount;
        int fd = MMseqsNode::openExchangeTableFile(name, tableOffset, flushCount);
        fds.push_back(fd);
        std::vector<size_t> offsets;
        MMseqsNode::readExchangeTableColumns(fd, name, tableOffset, flushCount, split, offsets);
        std::vector<uint64_t> seedEntries;
        for (size_t flush = 0; flush < flushCount; flush++) {
            size_t seedCount = (offsets[flushCount + flush] - offsets[flush]) / (2 * sizeof(uint64_t));
            if (seedCount == 0) {
                continue;
            }
            // the next data offset ends the last member
            seedEntries.resize(2 * (seedCount + 1));
            FileUtil::preadAll(fd, name.c_str(), (char *) seedEntries.data(), seedEntries.size() * sizeof(uint64_t), offsets[flush]);
            size_t dataOffset = dataOffsets.back();
            // read the sequences of all nodes in parallel below
            for (size_t pos = seedEntries[1]; pos < seedEntries[2 * seedCount + 1]; pos += BatchReader::MAX_READ_REQUEST_SIZE) {
                readNodes.push_back(node);
                readOffsets.push_back(pos);
                dataOffsets.push_back(dataOffset + std::min<size_t>(seedEntries[2 * seedCount + 1], pos + BatchReader::MAX_READ_REQUEST_SIZE) - seedEntries[1]);
            }
            size_t range = SIZE_MAX;
            for (size_t i = 0; i < seedCount; i++) {
                SeedMember member;
                member.memberId = dataOffset + seedEntries[2 * i + 1] - seedEntries[1];
                member.repKey = seedEntries[2 * i];
                member.repLen = seqDbr.getSeqLenFromRange(range, member.repKey);
                member.seqData = NULL;
                member.seqLen = seedEntries[2 * i + 3] - seedEntries[2 * i + 1];
                sendSplit.members.push_back(member);
            }
        }
    }
    sendSplit.data.resize(dataOffsets.back());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < readOffsets.size(); i++) {
        FileUtil::preadAll(fds[readNodes[i]], names[readNodes[i]].c_str(), sendSplit.data.data() + dataOffsets[i], dataOffsets[i + 1] - dataOffsets[i], readOffsets[i]);
    }
    for (size_t node = 0; node < fds.size(); node++) {
        FileUtil::closeSharedFd(fds[node], names[node]);
    }
    for (size_t i = 0; i < sendSplit.members.size(); i++) {
        sendSplit.members[i].seqData = sendSplit.data.data() + sendSplit.members[i].memberId;
    }
    SORT_SERIAL(sendSplit.members.begin(), sendSplit.members.end(), SendSplit::compareByRep);
}

static size_t getRecordCount(const Parameters &par, DBReader<DBKeyType> &seqDbr, const SendSplit &sendSplit, size_t firstKey, size_t endKey, float kmersPerSequenceScale) {
    const DBReader<DBKeyType>::Index *index = seqDbr.getIndex();
    size_t count = 0;
    for (size_t range = seqDbr.findIdRange(firstKey); range < seqDbr.getIndexSize() && index[range].id < endKey; range++) {
        size_t from = std::max(firstKey, static_cast<size_t>(index[range].id));
        size_t to = std::min(endKey, seqDbr.getRangeEndId(range));
        size_t repCount = (sendSplit.representativeBits == NULL) ? to - from : Util::countSetBits(sendSplit.representativeBits, from - sendSplit.firstKey, to - sendSplit.firstKey);
        count += repCount * computeSeqKmerCount(static_cast<int>(index[range].length - 2), par.kmerSize, par.kmersPerSequence, kmersPerSequenceScale);
    }
    SeedMember key;
    key.repKey = firstKey;
    std::vector<SeedMember>::const_iterator member = std::lower_bound(sendSplit.members.begin(), sendSplit.members.end(), key, SendSplit::compareByRep);
    for (; member != sendSplit.members.end() && member->repKey < endKey; ++member) {
        count += computeSeqKmerCount(static_cast<int>(member->seqLen), par.kmerSize, par.kmersPerSequence, kmersPerSequenceScale);
    }
    return count;
}

static bool reserveSequenceCopy(LocalTmp &local, DBReader<DBKeyType> &seqDbr, const KeySplit &keySplit) {
    const DBReader<DBKeyType>::Index *index = seqDbr.getIndex();
    const size_t firstRange = seqDbr.findIdRange(keySplit.firstKey);
    size_t totalSize = 0;
    for (size_t range = firstRange; range < seqDbr.getIndexSize() && index[range].id < keySplit.endKey; range++) {
        totalSize += (std::min(keySplit.endKey, static_cast<size_t>(seqDbr.getRangeEndId(range))) - std::max(keySplit.firstKey, static_cast<size_t>(index[range].id))) * index[range].length;
    }
    for (size_t range = firstRange; range < seqDbr.getIndexSize() && index[range].id < keySplit.endKey; range++) {
        size_t from = std::max(keySplit.firstKey, static_cast<size_t>(index[range].id));
        size_t to = std::min(keySplit.endKey, static_cast<size_t>(seqDbr.getRangeEndId(range)));
        size_t file = seqDbr.getRangeDataFile(range);
        if (reserveLocalTmp(local, local.sequenceFds[file], local.sequenceNames[file], index[range].offset + (from - index[range].id) * index[range].length, (to - from) * index[range].length, totalSize) == false) {
            return false;
        }
    }
    return true;
}

static void transferLocalTmp(int fd, const std::string &name, char *data, size_t size, size_t offset, bool isWrite) {
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t pos = 0; pos < size; pos += LOCAL_TMP_CHUNK_SIZE) {
        if (isWrite) {
            FileUtil::pwriteAll(fd, name.c_str(), data + pos, std::min(LOCAL_TMP_CHUNK_SIZE, size - pos), offset + pos);
        } else {
            FileUtil::preadAll(fd, name.c_str(), data + pos, std::min(LOCAL_TMP_CHUNK_SIZE, size - pos), offset + pos);
        }
    }
}

template <typename T, bool includeAdjacency, typename L>
static size_t extractKeySplit(Parameters &par, DBReader<DBKeyType> &seqDbr, BaseMatrix *subMat, const KmerExchange &kmerExchange, const LocalTmp &local, const KeySplit &keySplit, SendSplit &sendSplit,
                              PackedKmerPosition *records, size_t capacity, size_t readBatchSize, const std::vector<int> *copyFds, int *copyError) {
    if (sendSplit.split != keySplit.sendSplit) {
        loadSendSplit(kmerExchange, seqDbr, keySplit.sendSplit, sendSplit);
    }
    SeedMember key;
    key.repKey = keySplit.firstKey;
    std::vector<SeedMember>::const_iterator first = std::lower_bound(sendSplit.members.begin(), sendSplit.members.end(), key, SendSplit::compareByRep);
    key.repKey = keySplit.endKey;
    std::vector<SeedMember>::const_iterator end = std::lower_bound(sendSplit.members.begin(), sendSplit.members.end(), key, SendSplit::compareByRep);
    std::vector<SeedMember> seedMembers(first, end);
    std::vector<size_t> readBatchOffsets = seqDbr.getSplitKeyOffsets(keySplit.firstKey, keySplit.endKey, readBatchSize, 0);
    // later extractions read the copy
    if (keySplit.hasSequenceCopy && copyFds == NULL) {
        seqDbr.setLocalCopyFiles(local.sequenceFds, &local.sequenceNames);
    }
    KmerSource source = { sendSplit.representativeBits, sendSplit.firstKey, seedMembers, copyFds, copyError };
    size_t count;
    if (kmerExchange.isNucleotide) {
        count = fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, T, includeAdjacency, L, PackedKmerPosition>(records, capacity, seqDbr, par, subMat, true, 0, SIZE_MAX, NULL,
                                                                                                                 readBatchOffsets, source, false).first;
    } else {
        count = fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, T, includeAdjacency, L, PackedKmerPosition>(records, capacity, seqDbr, par, subMat, true, 0, SIZE_MAX, NULL,
                                                                                                                 readBatchOffsets, source, false).first;
    }
    seqDbr.setLocalCopyFiles(std::vector<int>(), NULL);
    SORT_PARALLEL(records, records + count);
    return count;
}

static void writeKmerHashRows(const KmerExchange &kmerExchange, const PackedKmerPosition *records, const std::vector<size_t> &offsets, KeySplit &keySplit, std::vector<std::vector<char> > &rows) {
    keySplit.kmerHashCounts.resize(2 * kmerExchange.hashRangeCount);
#pragma omp parallel
    {
        std::vector<uint64_t> kmerHashes;
#pragma omp for schedule(dynamic, 1)
        for (size_t hashRange = 0; hashRange < kmerExchange.hashRangeCount; hashRange++) {
            kmerHashes.clear();
            size_t counts[2];
            for (int kind = 0; kind < 2; kind++) {
                size_t before = kmerHashes.size();
                for (size_t i = offsets[kind * kmerExchange.hashRangeCount + hashRange]; i < offsets[kind * kmerExchange.hashRangeCount + hashRange + 1]; i++) {
                    uint64_t kmerHash = getCode(records[i]) >> (64 - kmerExchange.kmerHashBits[kind]);
                    if (kmerHashes.size() == before || kmerHashes.back() != kmerHash) {
                        kmerHashes.push_back(kmerHash);
                    }
                }
                counts[kind] = kmerHashes.size() - before;
                keySplit.kmerHashCounts[2 * hashRange + kind] = counts[kind];
            }
            std::vector<char> &row = rows[hashRange];
            row.clear();
            if (kmerHashes.empty()) {
                continue;
            }
            unsigned int riceBits[2];
            size_t size = 64;
            for (int kind = 0; kind < 2; kind++) {
                riceBits[kind] = getRiceBits(kmerExchange.kmerHashBits[kind], kmerExchange.hashRangeCount, counts[kind]);
                size += counts[kind] * (riceBits[kind] + 8) / CHAR_BIT + 1;
            }
            row.resize(size);
            BitWriter writer(row.data(), row.size());
            putEliasGamma(writer, counts[0] + 1);
            putEliasGamma(writer, counts[1] + 1);
            size_t pos = 0;
            for (int kind = 0; kind < 2; kind++) {
                uint64_t previous = getFirstCode(hashRange, kmerExchange.hashRangeCount, kmerExchange.kmerHashBits[kind]);
                for (size_t i = 0; i < counts[kind]; i++, pos++) {
                    putRice(writer, kmerHashes[pos] - previous - (i > 0), riceBits[kind]);
                    previous = kmerHashes[pos];
                }
            }
            row.resize(closeBitWriter(writer));
        }
    }
}

// false for an empty row
static inline bool openCandidateRow(CandidateRow &candidateRow, const std::pair<const char *, size_t> &row) {
    candidateRow.counts[0] = 0;
    candidateRow.counts[1] = 0;
    if (row.second == 0) {
        return false;
    }
    candidateRow.reader = getBitReader(row.first, row.second);
    candidateRow.counts[0] = getEliasGamma(candidateRow.reader) - 1;
    candidateRow.counts[1] = getEliasGamma(candidateRow.reader) - 1;
    return true;
}

static inline void queueFirstCodes(std::vector<CandidateRow> &candidateRows, int kind, size_t hashRange, size_t hashRangeCount, unsigned int codeBits, CandidateRowQueue &queue) {
    for (size_t row = 0; row < candidateRows.size(); row++) {
        CandidateRow &candidateRow = candidateRows[row];
        candidateRow.groupsLeft = candidateRow.counts[kind];
        if (candidateRow.groupsLeft > 0) {
            candidateRow.riceBits = getRiceBits(codeBits, hashRangeCount, candidateRow.groupsLeft);
            candidateRow.code = getFirstCode(hashRange, hashRangeCount, codeBits) + getRice(candidateRow.reader, candidateRow.riceBits);
            queue.push(std::make_pair(candidateRow.code, row));
        }
    }
}

static void markHashRange(const KmerExchange &kmerExchange, size_t hashRange, const std::vector<std::pair<const char *, size_t> > &rows, HashRangeScratch &scratch, std::vector<char> &out,
                          std::vector<size_t> &outOffsets) {
    std::vector<CandidateRow> &candidateRows = scratch.candidateRows;
    std::vector<size_t> &groupRows = scratch.groupRows;
    candidateRows.resize(rows.size());
    out.clear();
    outOffsets.clear();
    for (size_t row = 0; row < rows.size(); row++) {
        CandidateRow &candidateRow = candidateRows[row];
        outOffsets.push_back(out.size());
        if (openCandidateRow(candidateRow, rows[row])) {
            out.resize(out.size() + (candidateRow.counts[0] + candidateRow.counts[1] + CHAR_BIT - 1) / CHAR_BIT, 0);
        }
    }
    outOffsets.push_back(out.size());

    for (int kind = 0; kind < 2; kind++) {
        CandidateRowQueue queue;
        queueFirstCodes(candidateRows, kind, hashRange, kmerExchange.hashRangeCount, kmerExchange.kmerHashBits[kind], queue);
        while (queue.empty() == false) {
            const uint64_t code = queue.top().first;
            groupRows.clear();
            while (queue.empty() == false && queue.top().first == code) {
                groupRows.push_back(queue.top().second);
                queue.pop();
            }
            for (size_t i = 0; i < groupRows.size(); i++) {
                const size_t row = groupRows[i];
                CandidateRow &candidateRow = candidateRows[row];
                if (groupRows.size() > 1) {
                    const size_t bit = candidateRow.counts[0] + ((kind == 0) ? 0 : candidateRow.counts[1]) - candidateRow.groupsLeft;
                    out[outOffsets[row] + bit / CHAR_BIT] |= static_cast<char>(1 << (bit % CHAR_BIT));
                }
                if (--candidateRow.groupsLeft > 0) {
                    candidateRow.code += getRice(candidateRow.reader, candidateRow.riceBits) + 1;
                    queue.push(std::make_pair(candidateRow.code, row));
                }
            }
        }
    }
}

static void pickHashRangeReps(const KmerExchange &kmerExchange, size_t hashRange, const std::vector<std::pair<const char *, size_t> > &rows, HashRangeScratch &scratch, std::vector<char> &out,
                              std::vector<size_t> &outOffsets) {
    std::vector<CandidateRow> &candidateRows = scratch.candidateRows;
    std::vector<size_t> &groupRows = scratch.groupRows;
    std::vector<size_t> &candidateOffsets = scratch.candidateOffsets;
    std::vector<RepCandidate> &candidates = scratch.candidates;
    std::vector<size_t> &reps = scratch.reps;
    candidateRows.resize(rows.size());
    for (size_t row = 0; row < rows.size(); row++) {
        CandidateRow &candidateRow = candidateRows[row];
        if (openCandidateRow(candidateRow, rows[row]) == false) {
            continue;
        }
        // candidate index or rep range key
        size_t repBits = 1 + std::max(kmerExchange.adjBits, getBitWidth(kmerExchange.keySplitRepKeys[2 * row + 1] - kmerExchange.keySplitRepKeys[2 * row] - 1) + kmerExchange.strandBits + kmerExchange.posBits);
        size_t size = (candidateRow.counts[0] * (2 * getBitWidth(kmerExchange.maxRepCount + 1) + kmerExchange.maxRepCount * repBits) + candidateRow.counts[1] * (3 + repBits)) / CHAR_BIT + 2 * sizeof(uint64_t);
        if (candidateRow.result.size() < size) {
            candidateRow.result.resize(size);
        }
        candidateRow.writer = BitWriter(candidateRow.result.data(), candidateRow.result.size());
    }

    // k-mer groups, then whole sequence groups
    for (int kind = 0; kind < 2; kind++) {
        CandidateRowQueue queue;
        queueFirstCodes(candidateRows, kind, hashRange, kmerExchange.hashRangeCount, kmerExchange.codeBits[kind], queue);
        while (queue.empty() == false) {
            const uint64_t code = queue.top().first;
            bool hasTwoIds = false;
            groupRows.clear();
            candidates.clear();
            candidateOffsets.assign(1, 0);
            while (queue.empty() == false && queue.top().first == code) {
                const size_t row = queue.top().second;
                queue.pop();
                BitReader &reader = candidateRows[row].reader;
                hasTwoIds = (getBits(reader, 1) != 0) || hasTwoIds;
                size_t candidateCount = (kind == 0) ? getEliasGamma(reader) : 1;
                for (size_t i = 0; i < candidateCount; i++) {
                    RepCandidate candidate;
                    candidate.adjKey = 0;
                    size_t adjCode = (kind == 0) ? getBits(reader, kmerExchange.adjBits) : 0;
                    for (unsigned int residue = 0; residue < 6; residue++) {
                        candidate.adjKey |= static_cast<unsigned int>(adjCode % kmerExchange.adjAlphabetSize) << (PackedKmerPosition::RESIDUE_BITS * residue);
                        adjCode /= kmerExchange.adjAlphabetSize;
                    }
                    candidate.key = kmerExchange.keySplitKeys[2 * row] + getBits(reader, kmerExchange.idBits);
                    candidate.strandsAndPos = getBits(reader, kmerExchange.strandBits + kmerExchange.posBits);
                    candidate.source = candidates.size();
                    candidates.push_back(candidate);
                }
                groupRows.push_back(row);
                candidateOffsets.push_back(candidates.size());
            }
            reps.clear();
            if (groupRows.size() > 1 || hasTwoIds) {
                SORT_SERIAL(candidates.begin(), candidates.end());
                selectReps(candidates, (kind == 0) ? kmerExchange.maxRepCount : 1, reps);
            }
            for (size_t i = 0; i < groupRows.size(); i++) {
                const size_t row = groupRows[i];
                CandidateRow &candidateRow = candidateRows[row];
                const size_t firstRep = kmerExchange.keySplitRepKeys[2 * row];
                const size_t endRep = kmerExchange.keySplitRepKeys[2 * row + 1];
                size_t resultCount = 0;
                for (size_t rep = 0; rep < reps.size(); rep++) {
                    DBKeyType key = candidates[reps[rep]].key;
                    resultCount += key >= firstRep && key < endRep;
                }
                putEliasGamma(candidateRow.writer, resultCount + 1);
                for (size_t rep = 0; rep < reps.size(); rep++) {
                    const RepCandidate &candidate = candidates[reps[rep]];
                    if (candidate.key < firstRep || candidate.key >= endRep) {
                        continue;
                    }
                    if (candidate.source >= candidateOffsets[i] && candidate.source < candidateOffsets[i + 1]) {
                        putBits(candidateRow.writer, 1, 1);
                        putBits(candidateRow.writer, candidate.source - candidateOffsets[i], getBitWidth(candidateOffsets[i + 1] - candidateOffsets[i] - 1));
                    } else {
                        putBits(candidateRow.writer, 0, 1);
                        putBits(candidateRow.writer, candidate.key - firstRep, getBitWidth(endRep - firstRep - 1));
                        putBits(candidateRow.writer, candidate.strandsAndPos, kmerExchange.strandBits + kmerExchange.posBits);
                    }
                }
                if (--candidateRow.groupsLeft > 0) {
                    candidateRow.code += getRice(candidateRow.reader, candidateRow.riceBits) + 1;
                    queue.push(std::make_pair(candidateRow.code, row));
                }
            }
        }
    }

    out.clear();
    outOffsets.clear();
    for (size_t row = 0; row < rows.size(); row++) {
        CandidateRow &candidateRow = candidateRows[row];
        outOffsets.push_back(out.size());
        if (candidateRow.counts[0] + candidateRow.counts[1] == 0) {
            continue;
        }
        uint64_t rowSize = closeBitWriter(candidateRow.writer);
        out.insert(out.end(), (const char *) &rowSize, (const char *) &rowSize + sizeof(rowSize));
        out.insert(out.end(), candidateRow.result.begin(), candidateRow.result.begin() + rowSize);
    }
    outOffsets.push_back(out.size());
}

static std::string writeHashRangeResults(const KmerExchange &kmerExchange, LocalTmp &local, bool isMarking, const std::vector<ExchangeSource> &sources, const std::string &name, uint64_t number, size_t passSize) {
    const size_t keySplitCount = kmerExchange.keySplitNodes.size();
    const size_t firstHashRange = MMseqsNode::rank * kmerExchange.nodeHashRangeCount;
    std::vector<int> fds(sources.size(), -1);
    std::vector<std::vector<size_t> > offsets(sources.size());
    std::vector<std::vector<size_t> > checksums(sources.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t node = 0; node < sources.size(); node++) {
        if (sources[node].lineCount > 0) {
            fds[node] = openExchangeSource(sources[node]);
            readExchangeColumns(fds[node], sources[node], kmerExchange.hashRangeCount + 1, firstHashRange, firstHashRange + kmerExchange.nodeHashRangeCount, offsets[node], checksums[node]);
        }
    }
    ExchangeWriter writer;
    openExchange(writer, name, number, keySplitCount + 1, local, kmerExchange.nodeKeySplitOffsets[MMseqsNode::rank], kmerExchange.nodeKeySplitOffsets[MMseqsNode::rank + 1]);
    char *data = NULL;
    size_t dataCapacity = 0;
    std::vector<size_t> rowOffsets(keySplitCount + 1);
    std::vector<std::vector<char> > results;
    std::vector<std::vector<size_t> > resultOffsets;
    std::vector<std::vector<char> > columns(keySplitCount);
    MMseqsNode::PrintedProgress progress;
    for (size_t passBegin = 0; passBegin < kmerExchange.nodeHashRangeCount;) {
        size_t passEnd = passBegin;
        do {
            passEnd++;
            for (size_t keySplit = 0; keySplit < keySplitCount; keySplit++) {
                size_t node = kmerExchange.keySplitNodes[keySplit];
                size_t line = keySplit - kmerExchange.nodeKeySplitOffsets[node];
                rowOffsets[keySplit + 1] = offsets[node][passEnd * sources[node].lineCount + line] - offsets[node][passBegin * sources[node].lineCount + line];
            }
        } while (passEnd < kmerExchange.nodeHashRangeCount && passEnd - passBegin < kmerExchange.passHashRangeCount
                 && std::accumulate(rowOffsets.begin(), rowOffsets.end(), static_cast<size_t>(0)) < passSize);
        for (size_t keySplit = 0; keySplit < keySplitCount; keySplit++) {
            rowOffsets[keySplit + 1] += rowOffsets[keySplit];
        }
        // the reads below write every byte and touch new pages in parallel
        if (rowOffsets[keySplitCount] > dataCapacity) {
            Util::releasePages(data, dataCapacity);
            delete[] data;
            dataCapacity = rowOffsets[keySplitCount];
            data = new(std::nothrow) char[dataCapacity];
            Util::checkAllocation(data, "Can not allocate data memory in writeHashRangeResults");
            Util::adviseHugePages(data, dataCapacity);
        }
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t keySplit = 0; keySplit < keySplitCount; keySplit++) {
            size_t node = kmerExchange.keySplitNodes[keySplit];
            size_t lineCount = sources[node].lineCount;
            readExchangeRows(fds[node], sources[node], offsets[node].data() + passBegin * lineCount, checksums[node].data() + passBegin * lineCount, passEnd - passBegin,
                             keySplit - kmerExchange.nodeKeySplitOffsets[node], data + rowOffsets[keySplit]);
        }
        results.resize(passEnd - passBegin);
        resultOffsets.resize(passEnd - passBegin);
#pragma omp parallel
        {
            std::vector<std::pair<const char *, size_t> > rows(keySplitCount);
            HashRangeScratch scratch;
#pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < passEnd - passBegin; i++) {
                for (size_t keySplit = 0; keySplit < keySplitCount; keySplit++) {
                    size_t node = kmerExchange.keySplitNodes[keySplit];
                    size_t lineCount = sources[node].lineCount;
                    size_t line = keySplit - kmerExchange.nodeKeySplitOffsets[node];
                    size_t rowBegin = offsets[node][(passBegin + i) * lineCount + line];
                    rows[keySplit].first = data + (rowOffsets[keySplit] + rowBegin - offsets[node][passBegin * lineCount + line]);
                    rows[keySplit].second = offsets[node][(passBegin + i + 1) * lineCount + line] - rowBegin;
                }
                if (isMarking) {
                    markHashRange(kmerExchange, firstHashRange + passBegin + i, rows, scratch, results[i], resultOffsets[i]);
                } else {
                    pickHashRangeReps(kmerExchange, firstHashRange + passBegin + i, rows, scratch, results[i], resultOffsets[i]);
                }
            }
        }
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t keySplit = 0; keySplit < keySplitCount; keySplit++) {
            std::vector<char> &column = columns[keySplit];
            column.clear();
            for (size_t i = 0; i < passEnd - passBegin; i++) {
                column.insert(column.end(), results[i].begin() + resultOffsets[i][keySplit], results[i].begin() + resultOffsets[i][keySplit + 1]);
            }
        }
        addExchangeLine(kmerExchange, writer, columns);
        MMseqsNode::printProgress(progress, passBegin, passEnd, kmerExchange.nodeHashRangeCount);
        passBegin = passEnd;
    }
    Util::releasePages(data, dataCapacity);
    delete[] data;
    for (size_t node = 0; node < sources.size(); node++) {
        if (sources[node].lineCount > 0) {
            closeExchangeSource(fds[node], sources[node].name);
        }
    }
    return closeExchange(kmerExchange, writer);
}

// strands of all group records of the ids that start an adjKey run, a k-mer diagonal belongs to one record
static void findCandidateStrands(const PackedKmerPosition *records, size_t begin, size_t end, bool hasAdjKey, std::vector<std::pair<DBKeyType, unsigned int> > &candidateStrands) {
    candidateStrands.clear();
    for (size_t i = begin; i < end; i++) {
        if (i == begin || (hasAdjKey && records[i].getAdjKey() != records[i - 1].getAdjKey())) {
            candidateStrands.push_back(std::make_pair(records[i].getId(), 0u));
        }
    }
    SORT_SERIAL(candidateStrands.begin(), candidateStrands.end());
    candidateStrands.erase(std::unique(candidateStrands.begin(), candidateStrands.end()), candidateStrands.end());
    for (size_t i = begin; i < end; i++) {
        std::vector<std::pair<DBKeyType, unsigned int> >::iterator it = std::lower_bound(candidateStrands.begin(), candidateStrands.end(), std::make_pair(records[i].getId(), 0u));
        if (it != candidateStrands.end() && it->first == records[i].getId()) {
            it->second |= records[i].getStrands();
        }
    }
}

static inline size_t getCandidateStrands(const std::vector<std::pair<DBKeyType, unsigned int> > &candidateStrands, DBKeyType id) {
    return std::lower_bound(candidateStrands.begin(), candidateStrands.end(), std::make_pair(id, 0u))->second;
}

static size_t selectNeededGroups(const KmerExchange &kmerExchange, KeySplit &keySplit, PackedKmerPosition *records, const std::vector<size_t> &offsets,
                                 const std::vector<std::vector<char> > &marks, std::vector<std::vector<char> > *rows) {
    const size_t hashRangeCount = kmerExchange.hashRangeCount;
    std::vector<size_t> markOffsets(hashRangeCount, 0);
    for (size_t hashRange = 1; hashRange < hashRangeCount; hashRange++) {
        if (hashRange % kmerExchange.nodeHashRangeCount != 0) {
            markOffsets[hashRange] = markOffsets[hashRange - 1]
                                     + (keySplit.kmerHashCounts[2 * hashRange - 2] + keySplit.kmerHashCounts[2 * hashRange - 1] + CHAR_BIT - 1) / CHAR_BIT;
        }
    }
    std::vector<size_t> neededCounts(2 * hashRangeCount);
    std::vector<std::vector<unsigned char> > flags(hashRangeCount);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t hashRange = 0; hashRange < hashRangeCount; hashRange++) {
        const char *markRow = marks[hashRange / kmerExchange.nodeHashRangeCount].data() + markOffsets[hashRange];
        size_t kmerHashIdx = 0;
        size_t sharedCounts[2] = { 0, 0 };
        for (int kind = 0; kind < 2; kind++) {
            const size_t begin = offsets[kind * hashRangeCount + hashRange];
            const size_t end = offsets[kind * hashRangeCount + hashRange + 1];
            size_t writePos = begin;
            for (size_t i = begin; i < end;) {
                uint64_t code = getCode(records[i]);
                if (i > begin && (code >> (64 - kmerExchange.kmerHashBits[kind])) != (getCode(records[i - 1]) >> (64 - kmerExchange.kmerHashBits[kind]))) {
                    kmerHashIdx++;
                }
                DBKeyType id = records[i].getId();
                bool hasTwoIds = false;
                size_t groupEnd = i + 1;
                for (; groupEnd < end && getCode(records[groupEnd]) == code; groupEnd++) {
                    hasTwoIds = hasTwoIds || records[groupEnd].getId() != id;
                }
                bool isShared = (markRow[kmerHashIdx / CHAR_BIT] >> (kmerHashIdx % CHAR_BIT)) & 1;
                if (isShared || hasTwoIds) {
                    flags[hashRange].push_back((isShared ? GROUP_SHARED : 0) | (hasTwoIds ? GROUP_TWO_IDS : 0));
                    sharedCounts[kind] += isShared;
                    memmove(records + writePos, records + i, (groupEnd - i) * sizeof(PackedKmerPosition));
                    writePos += groupEnd - i;
                }
                i = groupEnd;
            }
            kmerHashIdx += (end > begin);
            neededCounts[kind * hashRangeCount + hashRange] = writePos - begin;
        }
        if (rows == NULL) {
            continue;
        }
        std::vector<char> &row = (*rows)[hashRange];
        row.clear();
        if (sharedCounts[0] + sharedCounts[1] == 0) {
            continue;
        }
        unsigned int riceBits[2];
        size_t size = 64;
        for (int kind = 0; kind < 2; kind++) {
            riceBits[kind] = getRiceBits(kmerExchange.codeBits[kind], hashRangeCount, sharedCounts[kind]);
            size += neededCounts[kind * hashRangeCount + hashRange] * (riceBits[kind] + 12 + kmerExchange.adjBits + kmerExchange.idBits + kmerExchange.strandBits + kmerExchange.posBits) / CHAR_BIT + 1;
        }
        row.resize(size);
        BitWriter writer(row.data(), row.size());
        putEliasGamma(writer, sharedCounts[0] + 1);
        putEliasGamma(writer, sharedCounts[1] + 1);
        std::vector<std::pair<DBKeyType, unsigned int> > candidateStrands;
        size_t group = 0;
        for (int kind = 0; kind < 2; kind++) {
            const size_t begin = offsets[kind * hashRangeCount + hashRange];
            const size_t end = begin + neededCounts[kind * hashRangeCount + hashRange];
            uint64_t previous = getFirstCode(hashRange, hashRangeCount, kmerExchange.codeBits[kind]);
            bool isFirst = true;
            for (size_t i = begin; i < end; group++) {
                uint64_t code = getCode(records[i]);
                size_t groupEnd = i + 1;
                // one candidate per adjKey
                size_t candidateCount = 1;
                for (; groupEnd < end && getCode(records[groupEnd]) == code; groupEnd++) {
                    candidateCount += kind == 0 && records[groupEnd].getAdjKey() != records[groupEnd - 1].getAdjKey();
                }
                if ((flags[hashRange][group] & GROUP_SHARED) == 0) {
                    i = groupEnd;
                    continue;
                }
                uint64_t value = code >> (64 - kmerExchange.codeBits[kind]);
                putRice(writer, value - previous - (isFirst ? 0 : 1), riceBits[kind]);
                previous = value;
                isFirst = false;
                putBits(writer, flags[hashRange][group] >> 1, 1);
                if (kind == 0) {
                    putEliasGamma(writer, candidateCount);
                }
                if (kmerExchange.isNucleotide && kmerExchange.diagonalBits == 0) {
                    findCandidateStrands(records, i, groupEnd, kind == 0, candidateStrands);
                }
                for (size_t j = i; j < groupEnd; j++) {
                    if (j > i && (kind == 1 || records[j].getAdjKey() == records[j - 1].getAdjKey())) {
                        continue;
                    }
                    if (kind == 0) {
                        size_t adjCode = 0;
                        for (int residue = 5; residue >= 0; residue--) {
                            adjCode = adjCode * kmerExchange.adjAlphabetSize + PackedKmerPosition::getAdjacentSeq(records[j].getAdjKey(), residue);
                        }
                        putBits(writer, adjCode, kmerExchange.adjBits);
                    }
                    putBits(writer, records[j].getId(), kmerExchange.idBits);
                    size_t strandsAndPos = records[j].getIdStrandsAndPos();
                    if (kmerExchange.isNucleotide && kmerExchange.diagonalBits == 0) {
                        strandsAndPos |= getCandidateStrands(candidateStrands, records[j].getId()) << kmerExchange.posBits;
                    }
                    putBits(writer, strandsAndPos, kmerExchange.strandBits + kmerExchange.posBits);
                }
                i = groupEnd;
            }
        }
        row.resize(closeBitWriter(writer));
    }

    keySplit.neededOffsets.resize(2 * hashRangeCount + 1);
    keySplit.neededOffsets[0] = 0;
    for (size_t i = 0; i < 2 * hashRangeCount; i++) {
        keySplit.neededOffsets[i + 1] = keySplit.neededOffsets[i] + neededCounts[i];
    }
    // move the ranges left in rounds, a round takes the ranges whose targets end before its first source
    for (size_t first = 0; first < 2 * hashRangeCount;) {
        size_t end = first + 1;
        while (end < 2 * hashRangeCount && keySplit.neededOffsets[end + 1] <= offsets[first]) {
            end++;
        }
#pragma omp parallel for schedule(dynamic, 1) if (end - first > 1)
        for (size_t i = first; i < end; i++) {
            memmove(records + keySplit.neededOffsets[i], records + offsets[i], neededCounts[i] * sizeof(PackedKmerPosition));
        }
        first = end;
    }
    const size_t neededCount = keySplit.neededOffsets[2 * hashRangeCount];
    keySplit.groupFlags.clear();
    keySplit.groupOffsets.resize(hashRangeCount + 1);
    for (size_t hashRange = 0; hashRange < hashRangeCount; hashRange++) {
        keySplit.groupOffsets[hashRange] = keySplit.groupFlags.size();
        keySplit.groupFlags.insert(keySplit.groupFlags.end(), flags[hashRange].begin(), flags[hashRange].end());
    }
    keySplit.groupOffsets[hashRangeCount] = keySplit.groupFlags.size();
    return neededCount;
}

struct EntryBatch {
    size_t partition;
    size_t pairOffset;
    size_t dataOffset;
    size_t repCount;
    size_t cost;
    std::vector<char> entry;
    // rep steps and member counts
    std::vector<char> reps;
};

struct PairKeys {
    size_t firstRep;
    size_t firstMember;
    unsigned int memberBits;
};

static inline void setPair(ClusterPair &pair, size_t rep, size_t member, const PairKeys &) {
    pair.repKey = rep;
    pair.memberKey = member;
}

static inline void setPair(uint64_t &pair, size_t rep, size_t member, const PairKeys &keys) {
    pair = ((rep - keys.firstRep) << keys.memberBits) | (member - keys.firstMember);
}

static inline size_t getRep(const ClusterPair &pair, const PairKeys &) {
    return pair.repKey;
}

static inline size_t getRep(uint64_t pair, const PairKeys &keys) {
    return keys.firstRep + (pair >> keys.memberBits);
}

static inline size_t getMember(const ClusterPair &pair, const PairKeys &) {
    return pair.memberKey;
}

static inline size_t getMember(uint64_t pair, const PairKeys &keys) {
    return keys.firstMember + (pair & ((1ULL << keys.memberBits) - 1));
}

struct ComparePairs {
    bool operator()(const ClusterPair &first, const ClusterPair &second) const {
        return (first.repKey != second.repKey) ? first.repKey < second.repKey : first.memberKey < second.memberKey;
    }
    bool operator()(uint64_t first, uint64_t second) const {
        return first < second;
    }
};

struct CompareRepToKey {
    const PairKeys &keys;

    template <typename Pair>
    bool operator()(const Pair &pair, size_t key) const {
        return getRep(pair, keys) < key;
    }
};

template <typename Pair>
static void addPairs(std::vector<Pair> &buffer, Pair *pairs, size_t pairCapacity, size_t &pairCount) {
    size_t pos = __sync_fetch_and_add(&pairCount, buffer.size());
    if (pos + buffer.size() <= pairCapacity) {
        memcpy(pairs + pos, buffer.data(), buffer.size() * sizeof(Pair));
    }
    buffer.clear();
}

static void checkPairMemory(size_t pairMemorySize, size_t maxPairMemorySize, size_t keySplit) {
    if (pairMemorySize > maxPairMemorySize) {
        Debug(Debug::ERROR) << "Not enough memory to write the pairs of key split " << keySplit << ". Use more nodes or a higher --split-memory-limit\n";
        EXIT(EXIT_FAILURE);
    }
}

static void resizePairMemory(char *&pairMemory, size_t &pairMemorySize, size_t size) {
    Util::releasePages(pairMemory, pairMemorySize);
    delete[] pairMemory;
    pairMemorySize = size;
    pairMemory = new(std::nothrow) char[pairMemorySize];
    Util::checkAllocation(pairMemory, "Can not allocate pairs memory in resizePairMemory");
    Util::adviseHugePages(pairMemory, pairMemorySize);
}

template <typename Pair>
static void writeKeySplitPairs(const KmerExchange &kmerExchange, DBReader<DBKeyType> &seqDbr, const KeySplit &keySplit, size_t keySplitIdx, size_t fileNumber, const PackedKmerPosition *needed,
                               const std::vector<std::vector<char> > &results, char *&pairMemory, size_t &pairMemorySize, size_t maxPairMemorySize,
                               std::vector<std::vector<char> > &partitionRows,
                               std::vector<EntryBatch> &batches) {
    const size_t minPairMemorySize = pairMemorySize;
    Pair *pairs = (Pair *) pairMemory;
    size_t pairCapacity = pairMemorySize / sizeof(Pair);
    const size_t hashRangeCount = kmerExchange.hashRangeCount;
    const size_t partitionCount = kmerExchange.partitionOffsets.size() - 1;
    const size_t firstRep = kmerExchange.keySplitRepKeys[2 * keySplitIdx];
    const size_t endRep = kmerExchange.keySplitRepKeys[2 * keySplitIdx + 1];
    const unsigned int repBits = getBitWidth(endRep - firstRep - 1);
    const size_t targetSplit = std::upper_bound(kmerExchange.targetSplitOffsets.begin(), kmerExchange.targetSplitOffsets.end(), keySplit.firstKey) - kmerExchange.targetSplitOffsets.begin() - 1;
    const DBReader<DBKeyType>::Index *index = seqDbr.getIndex();
    const unsigned int targetShift = kmerExchange.strandBits + kmerExchange.diagonalBits;
    const size_t strandsAndPosMask = (static_cast<size_t>(1) << (kmerExchange.strandBits + kmerExchange.posBits)) - 1;
    const size_t posMask = (static_cast<size_t>(1) << kmerExchange.posBits) - 1;
    const size_t diagonalMask = (static_cast<size_t>(1) << kmerExchange.diagonalBits) - 1;
    const PairKeys keys = { firstRep, keySplit.firstKey << targetShift, kmerExchange.idBits + targetShift };
    const CompareRepToKey compareRepToKey = { keys };

    // a row starts with its size
    std::vector<size_t> resultOffsets(hashRangeCount, SIZE_MAX);
    size_t resultOffset = 0;
    for (size_t hashRange = 0; hashRange < hashRangeCount; hashRange++) {
        if (hashRange % kmerExchange.nodeHashRangeCount == 0) {
            resultOffset = 0;
        }
        bool hasSharedGroup = false;
        for (size_t group = keySplit.groupOffsets[hashRange]; group < keySplit.groupOffsets[hashRange + 1] && hasSharedGroup == false; group++) {
            hasSharedGroup = keySplit.groupFlags[group] & GROUP_SHARED;
        }
        if (hasSharedGroup) {
            uint64_t rowSize;
            memcpy(&rowSize, results[hashRange / kmerExchange.nodeHashRangeCount].data() + resultOffset, sizeof(rowSize));
            resultOffsets[hashRange] = resultOffset + sizeof(rowSize);
            resultOffset += sizeof(rowSize) + rowSize;
        }
    }

    std::string dataName = kmerExchange.pref + "." + SSTR(fileNumber);
    std::string indexName = kmerExchange.pref + ".index." + SSTR(fileNumber);
    FILE *dataFile = createDataFile(dataName);
    FILE *indexFile = FileUtil::openAndDelete(indexName.c_str(), "w");
    // a partition ends with a zero
    const std::vector<char> partitionEnds(partitionCount, '\0');
    size_t dataSize = 0;
    size_t partition = 0;
    std::vector<uint64_t> indexEntries;
    indexEntries.push_back(kmerExchange.partitionOffsets[0]);
    indexEntries.push_back(0);
    // last rep of the open partition
    size_t previousRep = kmerExchange.partitionOffsets[0];
    for (size_t i = 0; i < partitionCount; i++) {
        partitionRows[i].clear();
    }
    size_t repStep = endRep - firstRep;
    for (size_t repBegin = firstRep; repBegin < endRep;) {
        const size_t repEnd = std::min(endRep, repBegin + repStep);
        size_t pairCount = 0;
#pragma omp parallel
        {
            std::vector<Pair> buffer;
            std::vector<RepCandidate> candidates;
            std::vector<RepCandidate> reps;
            std::vector<size_t> selectedReps;
            std::vector<std::pair<DBKeyType, unsigned int> > candidateStrands;
#pragma omp for schedule(dynamic, 1) nowait
            for (size_t hashRange = 0; hashRange < hashRangeCount; hashRange++) {
                BitReader reader = getBitReader(NULL, 0);
                if (resultOffsets[hashRange] != SIZE_MAX) {
                    const std::vector<char> &result = results[hashRange / kmerExchange.nodeHashRangeCount];
                    reader = getBitReader(result.data() + resultOffsets[hashRange], result.size() - resultOffsets[hashRange]);
                }
                size_t group = keySplit.groupOffsets[hashRange];
                for (int kind = 0; kind < 2; kind++) {
                    const size_t end = keySplit.neededOffsets[kind * hashRangeCount + hashRange + 1];
                    for (size_t i = keySplit.neededOffsets[kind * hashRangeCount + hashRange]; i < end; group++) {
                        uint64_t code = getCode(needed[i]);
                        candidates.clear();
                        size_t groupEnd = i;
                        for (; groupEnd < end && getCode(needed[groupEnd]) == code; groupEnd++) {
                            if (groupEnd == i || (kind == 0 && needed[groupEnd].getAdjKey() != needed[groupEnd - 1].getAdjKey())) {
                                RepCandidate candidate;
                                candidate.adjKey = (kind == 0) ? needed[groupEnd].getAdjKey() : 0;
                                candidate.key = keySplit.firstKey + needed[groupEnd].getId();
                                candidate.strandsAndPos = needed[groupEnd].getIdStrandsAndPos() & strandsAndPosMask;
                                candidates.push_back(candidate);
                            }
                        }
                        if (kmerExchange.isNucleotide && kmerExchange.diagonalBits == 0) {
                            findCandidateStrands(needed, i, groupEnd, kind == 0, candidateStrands);
                            for (size_t candidate = 0; candidate < candidates.size(); candidate++) {
                                candidates[candidate].strandsAndPos |= getCandidateStrands(candidateStrands, candidates[candidate].key - keySplit.firstKey) << kmerExchange.posBits;
                            }
                        }
                        reps.clear();
                        if (keySplit.groupFlags[group] & GROUP_SHARED) {
                            size_t resultCount = getEliasGamma(reader) - 1;
                            for (size_t result = 0; result < resultCount; result++) {
                                if (getBits(reader, 1)) {
                                    reps.push_back(candidates[getBits(reader, getBitWidth(candidates.size() - 1))]);
                                } else {
                                    RepCandidate rep;
                                    rep.key = firstRep + getBits(reader, repBits);
                                    rep.strandsAndPos = getBits(reader, kmerExchange.strandBits + kmerExchange.posBits);
                                    reps.push_back(rep);
                                }
                            }
                        } else {
                            selectedReps.clear();
                            selectReps(candidates, (kind == 0) ? kmerExchange.maxRepCount : 1, selectedReps);
                            for (size_t rep = 0; rep < selectedReps.size(); rep++) {
                                reps.push_back(candidates[selectedReps[rep]]);
                            }
                        }
                        for (size_t rep = 0; rep < reps.size(); rep++) {
                            const DBKeyType repKey = reps[rep].key;
                            if (repKey < repBegin || repKey >= repEnd) {
                                continue;
                            }
                            size_t range = seqDbr.findIdRange(repKey);
                            const int repLen = static_cast<int>(index[range].length - 2);
                            const unsigned int repStrands = static_cast<unsigned int>(reps[rep].strandsAndPos >> kmerExchange.posBits);
                            const int repPos = static_cast<int>(reps[rep].strandsAndPos & posMask);
                            size_t memberRange = SIZE_MAX;
                            for (size_t j = i; j < groupEnd; j++) {
                                DBKeyType key = keySplit.firstKey + needed[j].getId();
                                if (key == repKey || key < kmerExchange.coveredKeys[2 * range] || key >= kmerExchange.coveredKeys[2 * range + 1]) {
                                    continue;
                                }
                                size_t member = key;
                                if (kmerExchange.isNucleotide) {
                                    unsigned int strands = getStrandMask(repStrands, needed[j].getStrands());
                                    member = (static_cast<size_t>(key) << targetShift) | strands;
                                    if (kmerExchange.diagonalBits > 0) {
                                        int memberLen = static_cast<int>(seqDbr.getSeqLenFromRange(memberRange, key));
                                        int memberPos = static_cast<int>(needed[j].getPos());
                                        int diagonal = (needed[j].getStrands() == REVERSE_STRAND) ? (repLen - 1 - repPos) - (memberLen - 1 - memberPos) : repPos - memberPos;
                                        member |= (static_cast<size_t>(diagonal) & diagonalMask) << STRAND_BITS;
                                    }
                                }
                                Pair pair;
                                setPair(pair, repKey, member, keys);
                                buffer.push_back(pair);
                            }
                        }
                        i = groupEnd;
                    }
                }
                if (buffer.size() >= 65536) {
                    addPairs(buffer, pairs, pairCapacity, pairCount);
                }
            }
            addPairs(buffer, pairs, pairCapacity, pairCount);
        }
        // pairs past the capacity were not copied
        if (pairCount > pairCapacity) {
            if (repStep > 1) {
                repStep = (repStep + 1) / 2;
            } else {
                // one rep is kept whole
                checkPairMemory(2 * pairMemorySize, maxPairMemorySize, keySplitIdx);
                resizePairMemory(pairMemory, pairMemorySize, 2 * pairMemorySize);
                pairs = (Pair *) pairMemory;
                pairCapacity = pairMemorySize / sizeof(Pair);
            }
            continue;
        }
        if (pairCount <= pairCapacity / 4) {
            repStep = std::min(endRep - firstRep, 2 * repStep);
        }
        SORT_PARALLEL(pairs, pairs + pairCount, ComparePairs());
        if (kmerExchange.isNucleotide) {
            // one target code per member
            size_t writePos = 0;
            for (size_t begin = 0; begin < pairCount;) {
                size_t end = begin;
                size_t code = getMember(pairs[begin], keys);
                size_t bestCount = 0;
                long bestDiagonal = 0;
                while (end < pairCount && getRep(pairs[end], keys) == getRep(pairs[begin], keys) && (getMember(pairs[end], keys) >> targetShift) == (getMember(pairs[begin], keys) >> targetShift)) {
                    if (kmerExchange.diagonalBits == 0) {
                        code |= getMember(pairs[end], keys);
                        end++;
                        continue;
                    }
                    // copies of one diagonal
                    size_t diagonalEnd = end;
                    size_t reverseCount = 0;
                    while (diagonalEnd < pairCount && getRep(pairs[diagonalEnd], keys) == getRep(pairs[end], keys) && (getMember(pairs[diagonalEnd], keys) >> STRAND_BITS) == (getMember(pairs[end], keys) >> STRAND_BITS)) {
                        reverseCount += (getMember(pairs[diagonalEnd], keys) & REVERSE_STRAND) != 0;
                        diagonalEnd++;
                    }
                    long diagonal = static_cast<long>((getMember(pairs[end], keys) >> STRAND_BITS) << (64 - kmerExchange.diagonalBits)) >> (64 - kmerExchange.diagonalBits);
                    if (diagonalEnd - end > bestCount || (diagonalEnd - end == bestCount && diagonal > bestDiagonal)) {
                        bestCount = diagonalEnd - end;
                        bestDiagonal = diagonal;
                        code = ((getMember(pairs[end], keys) >> STRAND_BITS) << STRAND_BITS) | ((2 * reverseCount > bestCount) ? REVERSE_STRAND : FORWARD_STRAND);
                    }
                    end = diagonalEnd;
                }
                setPair(pairs[writePos], getRep(pairs[begin], keys), code, keys);
                writePos++;
                begin = end;
            }
            pairCount = writePos;
        }

        const size_t firstPartition = std::upper_bound(kmerExchange.partitionOffsets.begin(), kmerExchange.partitionOffsets.end(), repBegin) - kmerExchange.partitionOffsets.begin() - 1;
        const size_t endPartition = std::lower_bound(kmerExchange.partitionOffsets.begin(), kmerExchange.partitionOffsets.end(), repEnd) - kmerExchange.partitionOffsets.begin();
        // batches end with a rep and stay in one partition
        size_t batchCount = 0;
        size_t pairEnd = 0;
        for (size_t i = firstPartition; i < endPartition; i++) {
            size_t pos = pairEnd;
            pairEnd = std::lower_bound(pairs + pairEnd, pairs + pairCount, kmerExchange.partitionOffsets[i + 1], compareRepToKey) - pairs;
            while (pos < pairEnd) {
                if (batchCount == batches.size()) {
                    batches.resize(batchCount + 1);
                }
                batches[batchCount].partition = i;
                batches[batchCount].pairOffset = pos;
                batchCount++;
                pos = std::min(pairEnd, pos + 1024 * 1024);
                while (pos < pairEnd && getRep(pairs[pos], keys) == getRep(pairs[pos - 1], keys)) {
                    pos++;
                }
            }
        }
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < batchCount; i++) {
            EntryBatch &batch = batches[i];
            const size_t batchEnd = (i + 1 < batchCount) ? batches[i + 1].pairOffset : pairCount;
            size_t partitionRep = kmerExchange.partitionOffsets[batch.partition];
            size_t entryRep = (batch.partition == partition) ? previousRep : partitionRep;
            if (i > 0 && batches[i - 1].partition == batch.partition) {
                partitionRep = getRep(pairs[batch.pairOffset - 1], keys);
                entryRep = partitionRep;
            }
            batch.entry.clear();
            batch.reps.clear();
            batch.repCount = 0;
            batch.cost = 0;
            size_t repRange = SIZE_MAX;
            size_t targetRange = SIZE_MAX;
            for (size_t pair = batch.pairOffset; pair < batchEnd;) {
                const size_t rep = getRep(pairs[pair], keys);
                putVarint(batch.entry, rep - entryRep);
                putVarint(batch.entry, 0);
                size_t previousTarget = keySplit.firstKey - 1;
                size_t targetLen = 0;
                size_t memberCount = 0;
                for (; pair < batchEnd && getRep(pairs[pair], keys) == rep; pair++) {
                    // two groups can hold the same pair
                    if (memberCount > 0 && getMember(pairs[pair], keys) == getMember(pairs[pair - 1], keys)) {
                        continue;
                    }
                    memberCount++;
                    size_t target = getMember(pairs[pair], keys) >> targetShift;
                    putVarint(batch.entry, getMember(pairs[pair], keys) - (previousTarget << targetShift));
                    previousTarget = target;
                    targetLen += seqDbr.getSeqLenFromRange(targetRange, target);
                }
                batch.entry.push_back('\0');
                batch.cost += seqDbr.getSeqLenFromRange(repRange, rep) * targetLen;
                putVarint(batch.reps, rep - partitionRep);
                putVarint(batch.reps, memberCount);
                entryRep = rep;
                partitionRep = rep;
                batch.repCount++;
            }
        }
        for (size_t i = 0; i < batchCount;) {
            writeData(kmerExchange, dataFile, dataName, partitionEnds.data(), batches[i].partition - partition, dataSize);
            for (; partition < batches[i].partition; partition++) {
                dataSize++;
                indexEntries.push_back(kmerExchange.partitionOffsets[partition + 1]);
                indexEntries.push_back(dataSize);
            }
            size_t entrySize = 0;
            size_t cost = 0;
            size_t repCount = 0;
            size_t end = i;
            for (; end < batchCount && batches[end].partition == partition; end++) {
                entrySize += batches[end].entry.size();
                cost += batches[end].cost;
                repCount += batches[end].repCount;
            }
            std::vector<char> &partitionRow = partitionRows[partition];
            putVarint(partitionRow, entrySize);
            putVarint(partitionRow, cost);
            putVarint(partitionRow, targetSplit);
            putVarint(partitionRow, repCount);
            for (; i < end; i++) {
                partitionRow.insert(partitionRow.end(), batches[i].reps.begin(), batches[i].reps.end());
                batches[i].dataOffset = dataSize;
                dataSize += batches[i].entry.size();
                // write in file order for S3 staging
                if (S3Client::isEnabled()) {
                    writeData(kmerExchange, dataFile, dataName, batches[i].entry.data(), batches[i].entry.size(), batches[i].dataOffset);
                }
            }
        }
        if (S3Client::isEnabled() == false) {
#pragma omp parallel for schedule(dynamic, 1)
            for (size_t i = 0; i < batchCount; i++) {
                writeData(kmerExchange, dataFile, dataName, batches[i].entry.data(), batches[i].entry.size(), batches[i].dataOffset);
            }
        }
        if (pairCount > 0 && getRep(pairs[pairCount - 1], keys) >= kmerExchange.partitionOffsets[partition]) {
            previousRep = getRep(pairs[pairCount - 1], keys);
        }
        if (pairMemorySize > minPairMemorySize) {
            resizePairMemory(pairMemory, pairMemorySize, minPairMemorySize);
            pairs = (Pair *) pairMemory;
            pairCapacity = pairMemorySize / sizeof(Pair);
        }
        repBegin = repEnd;
    }
    writeData(kmerExchange, dataFile, dataName, partitionEnds.data(), partitionCount - partition, dataSize);
    for (; partition < partitionCount; partition++) {
        dataSize++;
        if (partition + 1 < partitionCount) {
            indexEntries.push_back(kmerExchange.partitionOffsets[partition + 1]);
            indexEntries.push_back(dataSize);
        }
    }
    FileUtil::pwriteAll(fileno(indexFile), indexName.c_str(), (const char *) indexEntries.data(), indexEntries.size() * sizeof(uint64_t), 0);
    closeDataFile(kmerExchange, dataFile, dataName);
    MMseqsNode::closeClusterFiles(NULL, dataName, indexFile, indexName, dataSize, indexEntries.size() * sizeof(uint64_t));
}

static void sendSeedMembers(const KmerExchange &kmerExchange, DBReader<DBKeyType> &seqDbr, size_t batchSize) {
    std::vector<ClusterPair> requests;
    for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
        std::string name = MMseqsNode::getSeedMemberRequestsFile(kmerExchange.db, node);
        size_t tableOffset;
        size_t flushCount;
        int fd = MMseqsNode::openExchangeTableFile(name, tableOffset, flushCount);
        std::vector<size_t> offsets;
        MMseqsNode::readExchangeTableColumns(fd, name, tableOffset, flushCount, MMseqsNode::rank, offsets);
        for (size_t flush = 0; flush < flushCount; flush++) {
            size_t size = offsets[flushCount + flush] - offsets[flush];
            size_t requestCount = requests.size();
            requests.resize(requestCount + size / sizeof(ClusterPair));
            FileUtil::preadAll(fd, name.c_str(), (char *) (requests.data() + requestCount), size, offsets[flush]);
        }
        FileUtil::closeSharedFd(fd, name);
    }
    SORT_PARALLEL(requests.begin(), requests.end(), ClusterPair::compareByMember);

    std::string name = getSeedMemberName(kmerExchange, MMseqsNode::rank);
    FILE *file = FileUtil::openAndDelete(name.c_str(), "w");
    const size_t columnCount = kmerExchange.sendSplitOffsets.size();
    std::vector<size_t> flushOffsets;
    size_t fileSize = 0;
    std::vector<DBKeyType> keys;
    std::vector<ClusterPair> batch;
    std::vector<char> data;
    std::vector<uint64_t> seedEntries;
    size_t range = SIZE_MAX;
    for (size_t begin = 0; begin < requests.size();) {
        size_t end = begin;
        size_t size = 0;
        size_t loadSize = 0;
        keys.clear();
        // entries far apart are read as whole pages
        for (; end < requests.size() && (end == begin || loadSize < batchSize); end++) {
            size += seqDbr.getSeqLenFromRange(range, requests[end].memberKey);
            loadSize += seqDbr.getSeqLenFromRange(range, requests[end].memberKey) + 2 + 2 * Util::getPageSize();
            keys.push_back(requests[end].memberKey);
        }
        seqDbr.loadData(keys);
        batch.assign(requests.begin() + begin, requests.begin() + end);
        SORT_PARALLEL(batch.begin(), batch.end(), ClusterPair::compareByRep);
        data.resize(size);
        seedEntries.resize(2 * (batch.size() + 1));
        size = 0;
        for (size_t i = 0; i < batch.size(); i++) {
            seedEntries[2 * i] = batch[i].repKey;
            seedEntries[2 * i + 1] = fileSize + size;
            size += seqDbr.getSeqLenFromRange(range, batch[i].memberKey);
        }
        seedEntries[2 * batch.size()] = UINT64_MAX;
        seedEntries[2 * batch.size() + 1] = fileSize + size;
#pragma omp parallel for schedule(dynamic, 1000)
        for (size_t i = 0; i < batch.size(); i++) {
            memcpy(data.data() + (seedEntries[2 * i + 1] - fileSize), seqDbr.getDataFromLoadedBuffer(batch[i].memberKey), seedEntries[2 * i + 3] - seedEntries[2 * i + 1]);
        }
        if (fwrite(data.data(), 1, size, file) != size || fwrite(seedEntries.data(), sizeof(uint64_t), seedEntries.size(), file) != seedEntries.size()) {
            Debug(Debug::ERROR) << "Cannot write " << name << "\n";
            EXIT(EXIT_FAILURE);
        }
        for (size_t split = 0, pos = 0; split < columnCount; split++) {
            while (pos < batch.size() && batch[pos].repKey < kmerExchange.sendSplitOffsets[split]) {
                pos++;
            }
            flushOffsets.push_back(fileSize + size + pos * 2 * sizeof(uint64_t));
        }
        fileSize += size + seedEntries.size() * sizeof(uint64_t);
        begin = end;
    }
    seqDbr.releaseDataPages();
    if (fflush(file) != 0) {
        Debug(Debug::ERROR) << "Cannot write " << name << "\n";
        EXIT(EXIT_FAILURE);
    }
    MMseqsNode::closeExchangeTableFile(file, name, flushOffsets, columnCount, fileSize);
}

static std::string writeSizeClasses(const KmerExchange &kmerExchange, const std::vector<ExchangeSource> &sources, size_t firstPartition, size_t endPartition, const std::vector<size_t> &partitionSizes,
                                    size_t passSize) {
    const size_t targetSplitCount = kmerExchange.targetSplitOffsets.size() - 1;
    std::vector<int> fds(sources.size(), -1);
    std::vector<std::vector<char> > data(sources.size());
    std::vector<std::vector<size_t> > offsets(sources.size());
    std::vector<std::vector<size_t> > checksums(sources.size());
    std::vector<std::vector<size_t> > lineOffsets(sources.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t node = 0; node < sources.size(); node++) {
        if (sources[node].lineCount == 0 || firstPartition == endPartition) {
            continue;
        }
        fds[node] = openExchangeSource(sources[node]);
        readExchangeColumns(fds[node], sources[node], kmerExchange.partitionOffsets.size(), firstPartition, endPartition, offsets[node], checksums[node]);
    }
    std::vector<std::string> dataNames(targetSplitCount);
    std::vector<FILE *> dataFiles(targetSplitCount);
    std::vector<size_t> dataSizes(targetSplitCount, 0);
    std::vector<std::vector<uint64_t> > indexEntries(targetSplitCount);
    for (size_t split = 0; split < targetSplitCount; split++) {
        dataNames[split] = kmerExchange.pref + "." + SSTR(kmerExchange.keySplitNodes.size() + MMseqsNode::rank * targetSplitCount + split);
        dataFiles[split] = createDataFile(dataNames[split]);
    }

    std::string allLines;
    std::vector<char> splitData;
    for (size_t passBegin = firstPartition, passEnd = firstPartition; passBegin < endPartition; passBegin = passEnd) {
        for (size_t size = 0; passEnd < endPartition && (passEnd == passBegin || size + partitionSizes[passEnd] <= passSize); passEnd++) {
            size += partitionSizes[passEnd];
        }
        const size_t partitionCount = passEnd - passBegin;
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t node = 0; node < sources.size(); node++) {
            const size_t lineCount = sources[node].lineCount;
            const size_t *passOffsets = offsets[node].data() + (passBegin - firstPartition) * lineCount;
            lineOffsets[node].clear();
            size_t size = 0;
            for (size_t line = 0; line < lineCount; line++) {
                lineOffsets[node].push_back(size);
                size += passOffsets[partitionCount * lineCount + line] - passOffsets[line];
            }
            data[node].resize(size);
            for (size_t line = 0; line < lineCount; line++) {
                readExchangeRows(fds[node], sources[node], passOffsets, checksums[node].data() + (passBegin - firstPartition) * lineCount, partitionCount, line,
                                 data[node].data() + lineOffsets[node][line]);
            }
        }

        std::vector<std::vector<char> > entries(partitionCount * targetSplitCount);
        std::vector<std::string> lines(partitionCount);
#pragma omp parallel
        {
            std::vector<PartitionRep> reps;
            std::vector<size_t> previousReps;
#pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < partitionCount; i++) {
                const size_t firstKey = kmerExchange.partitionOffsets[passBegin + i];
                reps.clear();
                size_t bytes = 0;
                size_t cost = 0;
                for (size_t node = 0; node < sources.size(); node++) {
                    const size_t lineCount = sources[node].lineCount;
                    const size_t *passOffsets = offsets[node].data() + (passBegin - firstPartition) * lineCount;
                    for (size_t line = 0; line < lineCount; line++) {
                        const char *pos = data[node].data() + lineOffsets[node][line] + (passOffsets[i * lineCount + line] - passOffsets[line]);
                        const char *end = pos + (passOffsets[(i + 1) * lineCount + line] - passOffsets[i * lineCount + line]);
                        while (pos < end) {
                            bytes += Util::getVarint(pos);
                            cost += Util::getVarint(pos);
                            PartitionRep rep;
                            rep.targetSplit = Util::getVarint(pos);
                            rep.key = firstKey;
                            for (size_t repCount = Util::getVarint(pos); repCount > 0; repCount--) {
                                rep.key += Util::getVarint(pos);
                                rep.targetCount = Util::getVarint(pos);
                                reps.push_back(rep);
                            }
                        }
                    }
                }
                SORT_SERIAL(reps.begin(), reps.end(), PartitionRep::compareByKeyAndSplit);
                previousReps.assign(targetSplitCount, firstKey);
                for (size_t begin = 0; begin < reps.size();) {
                    size_t end = begin;
                    size_t targetCount = 0;
                    for (; end < reps.size() && reps[end].key == reps[begin].key; end++) {
                        targetCount += reps[end].targetCount;
                    }
                    for (size_t rep = begin; rep < end; rep++) {
                        if (rep > begin && reps[rep].targetSplit == reps[rep - 1].targetSplit) {
                            continue;
                        }
                        std::vector<char> &entry = entries[i * targetSplitCount + reps[rep].targetSplit];
                        putVarint(entry, reps[rep].key - previousReps[reps[rep].targetSplit]);
                        putVarint(entry, getBitWidth(targetCount) - 1);
                        entry.push_back('\0');
                        previousReps[reps[rep].targetSplit] = reps[rep].key;
                    }
                    begin = end;
                }
                for (size_t split = 0; split < targetSplitCount; split++) {
                    entries[i * targetSplitCount + split].push_back('\0');
                    bytes += entries[i * targetSplitCount + split].size();
                }
                lines[i] = SSTR(firstKey) + "\t" + SSTR(passBegin + i) + "\t" + SSTR(bytes) + "\t" + SSTR(cost) + "\t" + SSTR(MMseqsNode::rank) + "\n";
            }
        }

        for (size_t split = 0; split < targetSplitCount; split++) {
            splitData.clear();
            for (size_t i = 0; i < partitionCount; i++) {
                const std::vector<char> &entry = entries[i * targetSplitCount + split];
                indexEntries[split].push_back(kmerExchange.partitionOffsets[passBegin + i]);
                indexEntries[split].push_back(dataSizes[split] + splitData.size());
                splitData.insert(splitData.end(), entry.begin(), entry.end());
            }
            writeData(kmerExchange, dataFiles[split], dataNames[split], splitData.data(), splitData.size(), dataSizes[split]);
            dataSizes[split] += splitData.size();
        }
        for (size_t i = 0; i < partitionCount; i++) {
            allLines += lines[i];
        }
    }

    for (size_t node = 0; node < sources.size(); node++) {
        if (fds[node] >= 0) {
            closeExchangeSource(fds[node], sources[node].name);
        }
    }
    for (size_t split = 0; split < targetSplitCount; split++) {
        std::string indexName = kmerExchange.pref + ".index." + SSTR(kmerExchange.keySplitNodes.size() + MMseqsNode::rank * targetSplitCount + split);
        FILE *indexFile = FileUtil::openAndDelete(indexName.c_str(), "w");
        FileUtil::pwriteAll(fileno(indexFile), indexName.c_str(), (const char *) indexEntries[split].data(), indexEntries[split].size() * sizeof(uint64_t), 0);
        closeDataFile(kmerExchange, dataFiles[split], dataNames[split]);
        MMseqsNode::closeClusterFiles(NULL, dataNames[split], indexFile, indexName, dataSizes[split], indexEntries[split].size() * sizeof(uint64_t));
    }
    return allLines;
}

static void printStep(const KmerExchange &kmerExchange, size_t step, const char *description) {
    Debug(Debug::INFO) << "K-mer matching step " << step + kmerExchange.hasSeedMembers << " of " << 6 + kmerExchange.hasSeedMembers << ": " << description << "\n";
}

template <typename T, bool includeAdjacency, typename L>
void kmermatcherLinfinity(Parameters &par, DBReader<DBKeyType> &seqDbr, BaseMatrix *subMat, size_t memoryLimit, float kmersPerSequenceScale) {
    Timer timer;
    std::string phaseTimes;
    const size_t nodeCount = MMseqsNode::nodeCount;
    const size_t rank = MMseqsNode::rank;
    const size_t threads = par.threads;
    const DBReader<DBKeyType>::Index *index = seqDbr.getIndex();
    const size_t rangeCount = seqDbr.getIndexSize();
    const size_t firstKey = index[0].id;
    const size_t endKey = seqDbr.getRangeEndId(rangeCount - 1);

    // creates the folder
    const std::string localTmpReason = par.localTmp.empty() ? "" : MMseqsNode::checkLocalTmp(par.localTmp, par.db1Index);
    if (par.s3Tmp.empty() == false) {
        if (par.localTmp.empty()) {
            Debug(Debug::ERROR) << "Cannot use --s3-tmp without --local-tmp\n";
            EXIT(EXIT_FAILURE);
        }
        S3Client::init(par.s3Tmp, par.localTmp, par.threads);
    }

    KmerExchange kmerExchange;
    kmerExchange.db = par.db1;
    kmerExchange.pref = par.db2;
    kmerExchange.fileKeyOffsets = seqDbr.getFileKeyOffsets(nodeCount);
    kmerExchange.hasSeedMembers = false;
    size_t representativeCount = 0;
    size_t totalKmers = 0;
    std::vector<size_t> costOffsets(rangeCount + 1, 0);
    for (size_t range = 0; range < rangeCount; range++) {
        size_t seedMemberCount = seqDbr.getRangeSeedMemberCount(range);
        kmerExchange.hasSeedMembers = kmerExchange.hasSeedMembers || seedMemberCount > 0;
        size_t kmers = computeSeqKmerCount(static_cast<int>(index[range].length - 2), par.kmerSize, par.kmersPerSequence, kmersPerSequenceScale)
                       * (seqDbr.getRangeRepresentativeCount(range) + seedMemberCount);
        representativeCount += seqDbr.getRangeRepresentativeCount(range);
        totalKmers += kmers;
        costOffsets[range + 1] = costOffsets[range] + 12 * kmers + (seqDbr.getRangeEndId(range) - index[range].id + seedMemberCount) * index[range].length;
    }
    kmerExchange.hasBits = representativeCount < endKey - firstKey;

    // send splits of equal cost
    const size_t sendSplitCount = (nodeCount == 1) ? 1 : 8 * nodeCount;
    kmerExchange.sendSplitOffsets.assign(sendSplitCount + 1, endKey);
    kmerExchange.sendSplitOffsets[0] = firstKey;
    for (size_t split = 1, range = 0; split < sendSplitCount; split++) {
        size_t cost = static_cast<size_t>(static_cast<uint128>(costOffsets[rangeCount]) * split / sendSplitCount);
        while (range + 1 < rangeCount && costOffsets[range + 1] <= cost) {
            range++;
        }
        size_t rangeCost = costOffsets[range + 1] - costOffsets[range];
        size_t rangeKeys = seqDbr.getRangeEndId(range) - index[range].id;
        kmerExchange.sendSplitOffsets[split] = index[range].id + ((rangeCost == 0) ? 0 : static_cast<size_t>((static_cast<uint128>(cost - costOffsets[range]) * rangeKeys + rangeCost - 1) / rangeCost));
    }

    seqDbr.setBlockCacheSize(0);
    const std::vector<size_t> &blockIdOffsets = seqDbr.getBlockIdOffsets();
    const size_t blockCount = blockIdOffsets.size() - 1;
    const size_t targetSplitCount = std::min(blockCount, static_cast<size_t>(8) * (nodeCount - MMseqsNode::getFirstAlignNode()));
    std::vector<size_t> targetSplitBlocks;
    for (size_t split = 0; split <= targetSplitCount; split++) {
        targetSplitBlocks.push_back(split * blockCount / targetSplitCount);
        kmerExchange.targetSplitOffsets.push_back(blockIdOffsets[targetSplitBlocks.back()]);
    }

    // keys a rep of a range can cover
    kmerExchange.coveredKeys.resize(2 * rangeCount);
    for (size_t range = 0, first = 0, last = 0; range < rangeCount; range++) {
        float repLen = static_cast<float>(index[range].length - 2);
        while (first < range && Util::canBeCovered(par.covThr, par.covMode, repLen, static_cast<float>(index[first].length - 2)) == false) {
            first++;
        }
        last = std::max(last, range);
        while (last + 1 < rangeCount && Util::canBeCovered(par.covThr, par.covMode, repLen, static_cast<float>(index[last + 1].length - 2))) {
            last++;
        }
        kmerExchange.coveredKeys[2 * range] = index[first].id;
        kmerExchange.coveredKeys[2 * range + 1] = seqDbr.getRangeEndId(last);
    }

    // seed members have no k-mer positions
    kmerExchange.hasSeedMembers = kmerExchange.hasSeedMembers && (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES) == false || par.diagonalMode != Parameters::DIAGONAL_MODE_KMER);
    if (kmerExchange.hasSeedMembers) {
        printStep(kmerExchange, 0, "send seed members");
        sendSeedMembers(kmerExchange, seqDbr, memoryLimit / 8);
        MMseqsNode::addPhaseTime(phaseTimes, "sending seed members", timer);
    }
    LocalTmp local;
    local.directory = par.localTmp;
    local.nodeCount = 0;
    // no node takes a send split before the barrier
    MMseqsNode::SplitQueue sendSplitQueue(kmerExchange.pref + ".send_splits", sendSplitCount);
    sendSplitQueue.removeTakenSplitFiles();
    const size_t minMemoryLimit = MMseqsNode::getSmallestMemoryLimit(kmerExchange.pref + ".memory", memoryLimit, par.threads, par.localTmp, &local.nodeCount);
    if (localTmpReason.empty() == false) {
        MMseqsNode::reportUnusableLocalTmp("Cannot keep k-mer data in --local-tmp " + par.localTmp + ": " + localTmpReason);
        local.nodeCount = 0;
    }
    local.sequenceFds.assign(seqDbr.getDataFileCnt(), -1);
    for (size_t file = 0; file < seqDbr.getDataFileCnt(); file++) {
        local.sequenceNames.push_back(par.localTmp + "/" + FileUtil::baseName(kmerExchange.pref) + ".sequences." + SSTR(rank) + "." + SSTR(file));
    }
    local.neededFd = -1;
    local.neededName = par.localTmp + "/" + FileUtil::baseName(kmerExchange.pref) + ".needed." + SSTR(rank);
    local.neededSize = 0;
    std::fill(local.rowFds, local.rowFds + EXCHANGE_KIND_COUNT, -1);
    std::fill(local.rowLineCounts, local.rowLineCounts + EXCHANGE_KIND_COUNT, 0);
    int sequenceCopyError = 0;

    const size_t passCount = std::max(static_cast<size_t>(1), (totalKmers * sizeof(PackedKmerPosition) / nodeCount + minMemoryLimit / 3 - 1) / (minMemoryLimit / 3));
    kmerExchange.passHashRangeCount = 2 * threads;
    kmerExchange.nodeHashRangeCount = std::max(passCount, static_cast<size_t>(4)) * kmerExchange.passHashRangeCount;
    kmerExchange.hashRangeCount = nodeCount * kmerExchange.nodeHashRangeCount;
    const size_t hashRangeCount = kmerExchange.hashRangeCount;
    const size_t splitPartitionCount = std::max(4 * threads, 2 * passCount);
    for (size_t split = 0; split < sendSplitCount; split++) {
        size_t splitKeys = kmerExchange.sendSplitOffsets[split + 1] - kmerExchange.sendSplitOffsets[split];
        for (size_t i = 0; i < splitPartitionCount; i++) {
            kmerExchange.partitionOffsets.push_back(kmerExchange.sendSplitOffsets[split] + (i * splitKeys + splitPartitionCount - 1) / splitPartitionCount);
        }
    }
    kmerExchange.partitionOffsets.push_back(endKey);
    const size_t partitionCount = kmerExchange.partitionOffsets.size() - 1;

    kmerExchange.isNucleotide = Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES);
    const bool hasDiagonal = kmerExchange.isNucleotide && par.diagonalMode == Parameters::DIAGONAL_MODE_KMER;
    kmerExchange.strandBits = kmerExchange.isNucleotide ? STRAND_BITS : 0;
    kmerExchange.posBits = hasDiagonal ? getBitWidth(seqDbr.getMaxSeqLen()) : 0;
    kmerExchange.diagonalBits = hasDiagonal ? getDiagonalBits(seqDbr.getMaxSeqLen()) : 0;
    if (hasDiagonal && getBitWidth(endKey) + kmerExchange.diagonalBits + kmerExchange.strandBits >= 64) {
        Debug(Debug::ERROR) << "Cannot store the k-mer diagonals of " << endKey << " sequences. Use --diagonal-mode " << Parameters::DIAGONAL_MODE_UNGAPPED << "\n";
        EXIT(EXIT_FAILURE);
    }
    const unsigned int kmerBits = getKmerBits(subMat, getAdjustedKmerSize(par, seqDbr.getDbtype()));
    const unsigned int adjKeyBits = (includeAdjacency ? 6 : 0) * PackedKmerPosition::RESIDUE_BITS;
    kmerExchange.codeBits[0] = kmerBits;
    kmerExchange.codeBits[1] = 64;
    kmerExchange.kmerHashBits[0] = std::min(kmerBits, getBitWidth(totalKmers) + CHAR_BIT);
    kmerExchange.kmerHashBits[1] = std::min(64u, getBitWidth(totalKmers) + CHAR_BIT);
    kmerExchange.idBits = std::min(getBitWidth(endKey), 127 - std::max(kmerBits + adjKeyBits, 64u) - kmerExchange.strandBits - kmerExchange.posBits);
    kmerExchange.adjAlphabetSize = adjSubMat->alphabetSize;
    kmerExchange.adjBits = includeAdjacency ? getBitWidth(MathUtil::ipow<size_t>(kmerExchange.adjAlphabetSize, 6) - 1) : 0;
    kmerExchange.maxRepCount = 1 + (includeAdjacency ? par.adjIteration : 0);
    PackedKmerPosition::setFieldBits(kmerExchange.posBits, kmerExchange.strandBits, kmerExchange.idBits, 0, adjKeyBits, 64 - kmerBits, seqDbr.getMaxSeqLen());

    // kept records first, then one key split
    const size_t recordMemory = memoryLimit / 2 / sizeof(PackedKmerPosition);
    const size_t maxRecordCount = std::max(static_cast<size_t>(1), std::min(recordMemory / 3 * 2, totalKmers));
    const size_t recordCapacity = std::min(recordMemory, totalKmers + maxRecordCount);
    const size_t maxKeyCount = (static_cast<size_t>(1) << kmerExchange.idBits) - 1;
    const size_t readBatchSize = std::min(BatchReader::MAX_INFLIGHT_READ_SIZE, memoryLimit / 12);
    PackedKmerPosition *records = new(std::nothrow) PackedKmerPosition[recordCapacity];
    Util::checkAllocation(records, "Can not allocate records memory in kmermatcherLinfinity");
    Util::adviseHugePages(records, recordCapacity * sizeof(PackedKmerPosition));
    size_t keptEnd = 0;

    printStep(kmerExchange, 1, ("send k-mer hashes of " + SSTR(representativeCount) + " representatives").c_str());
    MMseqsNode::PrintedProgress progress;
    std::vector<KeySplit> keySplits;
    SendSplit sendSplit;
    sendSplit.split = SIZE_MAX;
    sendSplit.representativeBits = NULL;
    std::vector<std::vector<char> > rows(hashRangeCount);
    std::vector<size_t> offsets;
    std::string keySplitLines;
    ExchangeWriter kmerHashWriter;
    openExchange(kmerHashWriter, getExchangeName(kmerExchange, "kmer_hashes", rank), rank, hashRangeCount + 1, local, rank * kmerExchange.nodeHashRangeCount, (rank + 1) * kmerExchange.nodeHashRangeCount);
    kmerExchange.batchWriter = new BatchWriter(memoryLimit / 16, par.threads, fileno(kmerHashWriter.file));
    size_t sentSplitCount = 0;
    for (size_t split = sendSplitQueue.takeNextSplit(); split < sendSplitCount; split = sendSplitQueue.takeNextSplit()) {
        loadSendSplit(kmerExchange, seqDbr, split, sendSplit);
        size_t targetSplit = 0;
        for (size_t key = kmerExchange.sendSplitOffsets[split]; key < kmerExchange.sendSplitOffsets[split + 1];) {
            while (kmerExchange.targetSplitOffsets[targetSplit + 1] <= key) {
                targetSplit++;
            }
            size_t end = std::min(std::min(kmerExchange.sendSplitOffsets[split + 1], kmerExchange.targetSplitOffsets[targetSplit + 1]), key + maxKeyCount);
            size_t recordCount = getRecordCount(par, seqDbr, sendSplit, key, end, kmersPerSequenceScale);
            if (recordCount > maxRecordCount) {
                size_t fitting = key;
                while (end - fitting > 1) {
                    size_t middle = fitting + (end - fitting) / 2;
                    if (getRecordCount(par, seqDbr, sendSplit, key, middle, kmersPerSequenceScale) <= maxRecordCount) {
                        fitting = middle;
                    } else {
                        end = middle;
                    }
                }
                if (fitting == key) {
                    Debug(Debug::ERROR) << "Cannot hold the k-mers of sequence " << key << " in memory. Raise --split-memory-limit\n";
                    EXIT(EXIT_FAILURE);
                }
                end = fitting;
                recordCount = getRecordCount(par, seqDbr, sendSplit, key, end, kmersPerSequenceScale);
            }
            if (recordCount > 0) {
                KeySplit keySplit;
                keySplit.firstKey = key;
                keySplit.endKey = end;
                keySplit.sendSplit = split;
                keySplit.recordOffset = SIZE_MAX;
                keySplit.localOffset = SIZE_MAX;
                // copy sequences if extracted again
                keySplit.hasSequenceCopy = keptEnd + recordCount + maxRecordCount > recordCapacity && reserveSequenceCopy(local, seqDbr, keySplit);
                keySplit.recordCount = extractKeySplit<T, includeAdjacency, L>(par, seqDbr, subMat, kmerExchange, local, keySplit, sendSplit, records + keptEnd, recordCapacity - keptEnd, readBatchSize,
                                                                               keySplit.hasSequenceCopy ? &local.sequenceFds : NULL, &sequenceCopyError);
                if (keySplit.hasSequenceCopy && sequenceCopyError != 0) {
                    MMseqsNode::reportUnusableLocalTmp("Cannot keep the sequences in --local-tmp " + par.localTmp + ": " + strerror(sequenceCopyError));
                    keySplit.hasSequenceCopy = false;
                    local.nodeCount = 0;
                }
                findHashRangeOffsets(records + keptEnd, keySplit.recordCount, hashRangeCount, offsets);
                writeKmerHashRows(kmerExchange, records + keptEnd, offsets, keySplit, rows);
                addExchangeLine(kmerExchange, kmerHashWriter, rows);
                if (keptEnd + keySplit.recordCount + maxRecordCount <= recordCapacity) {
                    keySplit.recordOffset = keptEnd;
                    keptEnd += keySplit.recordCount;
                }
                keySplitLines += SSTR(key) + "\t" + SSTR(end) + "\n";
                keySplits.push_back(keySplit);
            }
            key = end;
        }
        sentSplitCount++;
        MMseqsNode::printProgress(progress, sentSplitCount - 1, sentSplitCount, sendSplitQueue.getSplitCount(rank));
    }
    std::string barrierLines = MMseqsNode::barrier(kmerExchange.pref + ".kmer_hashes.done", closeExchange(kmerExchange, kmerHashWriter) + keySplitLines);
    std::vector<ExchangeSource> kmerHashSources;
    readExchangeSources(kmerExchange, barrierLines, "kmer_hashes", 0, kmerHashSources, &kmerExchange.keySplitKeys, local);
    MMseqsNode::addPhaseTime(phaseTimes, "sending k-mer hashes", timer);

    for (size_t node = 0; node < nodeCount; node++) {
        kmerExchange.nodeKeySplitOffsets.push_back(kmerExchange.keySplitNodes.size());
        kmerExchange.keySplitNodes.insert(kmerExchange.keySplitNodes.end(), kmerHashSources[node].lineCount, node);
    }
    kmerExchange.nodeKeySplitOffsets.push_back(kmerExchange.keySplitNodes.size());
    const size_t keySplitCount = kmerExchange.keySplitNodes.size();
    const size_t firstKeySplit = kmerExchange.nodeKeySplitOffsets[rank];
    // pref files in first key order
    std::vector<std::pair<size_t, size_t> > keySplitOrder;
    for (size_t keySplit = 0; keySplit < keySplitCount; keySplit++) {
        keySplitOrder.push_back(std::make_pair(kmerExchange.keySplitKeys[2 * keySplit], keySplit));
        size_t firstRange = 0;
        while (kmerExchange.coveredKeys[2 * firstRange + 1] <= kmerExchange.keySplitKeys[2 * keySplit]) {
            firstRange++;
        }
        size_t lastRange = rangeCount - 1;
        while (kmerExchange.coveredKeys[2 * lastRange] >= kmerExchange.keySplitKeys[2 * keySplit + 1]) {
            lastRange--;
        }
        kmerExchange.keySplitRepKeys.push_back(index[firstRange].id);
        kmerExchange.keySplitRepKeys.push_back(seqDbr.getRangeEndId(lastRange));
    }
    SORT_SERIAL(keySplitOrder.begin(), keySplitOrder.end());
    std::vector<size_t> fileNumbers(keySplitCount);
    for (size_t i = 0; i < keySplitCount; i++) {
        fileNumbers[keySplitOrder[i].second] = i;
    }

    printStep(kmerExchange, 2, "mark shared k-mer hashes");
    barrierLines = MMseqsNode::barrier(kmerExchange.pref + ".marks.done", writeHashRangeResults(kmerExchange, local, true, kmerHashSources, getExchangeName(kmerExchange, "marks", rank), (1ULL << 32) | rank, memoryLimit / 8));
    std::vector<ExchangeSource> markSources;
    readExchangeSources(kmerExchange, barrierLines, "marks", 1, markSources, NULL, local);
    removeExchange(kmerExchange, kmerHashSources[rank]);
    MMseqsNode::addPhaseTime(phaseTimes, "marking k-mer hashes", timer);

    printStep(kmerExchange, 3, ("send rep candidates of " + SSTR(keySplitCount) + " splits").c_str());
    progress = MMseqsNode::PrintedProgress();
    std::vector<std::vector<char> > marks;
    ExchangeWriter candidateWriter;
    openExchange(candidateWriter, getExchangeName(kmerExchange, "candidates", rank), (2ULL << 32) | rank, hashRangeCount + 1, local, rank * kmerExchange.nodeHashRangeCount, (rank + 1) * kmerExchange.nodeHashRangeCount);
    for (size_t i = 0; i < keySplits.size(); i++) {
        KeySplit &keySplit = keySplits[i];
        readKeySplitResults(kmerExchange, markSources, firstKeySplit + i, marks);
        const bool isKept = keySplit.recordOffset != SIZE_MAX;
        PackedKmerPosition *keySplitRecords = records + (isKept ? keySplit.recordOffset : keptEnd);
        if (isKept == false) {
            keySplit.recordCount = extractKeySplit<T, includeAdjacency, L>(par, seqDbr, subMat, kmerExchange, local, keySplit, sendSplit, keySplitRecords, recordCapacity - keptEnd, readBatchSize, NULL, NULL);
        }
        findHashRangeOffsets(keySplitRecords, keySplit.recordCount, hashRangeCount, offsets);
        size_t neededCount = selectNeededGroups(kmerExchange, keySplit, keySplitRecords, offsets, marks, &rows);
        if (isKept) {
            Util::releasePages(keySplitRecords + neededCount, (keySplit.recordCount - neededCount) * sizeof(PackedKmerPosition));
        } else if (keptEnd + neededCount + maxRecordCount <= recordCapacity) {
            keySplit.recordOffset = keptEnd;
            keptEnd += neededCount;
        } else {
            // spill records and flags if possible
            const size_t recordSize = neededCount * sizeof(PackedKmerPosition);
            const size_t localSize = recordSize + keySplit.groupFlags.size();
            if (reserveLocalTmp(local, local.neededFd, local.neededName, local.neededSize, localSize, localSize)) {
                keySplit.localOffset = local.neededSize;
                transferLocalTmp(local.neededFd, local.neededName, (char *) keySplitRecords, recordSize, local.neededSize, true);
                transferLocalTmp(local.neededFd, local.neededName, (char *) keySplit.groupFlags.data(), keySplit.groupFlags.size(), local.neededSize + recordSize, true);
                local.neededSize += localSize;
            }
            std::vector<unsigned char>().swap(keySplit.groupFlags);
        }
        addExchangeLine(kmerExchange, candidateWriter, rows);
        MMseqsNode::printProgress(progress, i, i + 1, keySplits.size());
    }
    barrierLines = MMseqsNode::barrier(kmerExchange.pref + ".candidates.done", closeExchange(kmerExchange, candidateWriter));
    std::vector<ExchangeSource> candidateSources;
    readExchangeSources(kmerExchange, barrierLines, "candidates", 2, candidateSources, NULL, local);
    MMseqsNode::addPhaseTime(phaseTimes, "sending candidates", timer);

    printStep(kmerExchange, 4, "pick reps of shared k-mers");
    barrierLines = MMseqsNode::barrier(kmerExchange.pref + ".reps.done", writeHashRangeResults(kmerExchange, local, false, candidateSources, getExchangeName(kmerExchange, "reps", rank), (3ULL << 32) | rank, memoryLimit / 8));
    std::vector<ExchangeSource> repSources;
    readExchangeSources(kmerExchange, barrierLines, "reps", 3, repSources, NULL, local);
    removeExchange(kmerExchange, candidateSources[rank]);
    MMseqsNode::addPhaseTime(phaseTimes, "picking reps", timer);

    printStep(kmerExchange, 5, "write rep and member pairs");
    progress = MMseqsNode::PrintedProgress();
    size_t pairMemorySize = std::max(static_cast<size_t>(1), std::min(maxRecordCount * kmerExchange.maxRepCount, memoryLimit / 4 / sizeof(ClusterPair))) * sizeof(ClusterPair);
    char *pairMemory = new(std::nothrow) char[pairMemorySize];
    Util::checkAllocation(pairMemory, "Can not allocate pairs memory in kmermatcherLinfinity");
    Util::adviseHugePages(pairMemory, pairMemorySize);
    std::vector<std::vector<char> > results;
    std::vector<std::vector<char> > partitionRows(partitionCount);
    std::vector<EntryBatch> batches;
    ExchangeWriter partitionWriter;
    openExchange(partitionWriter, getExchangeName(kmerExchange, "partition_counts", rank), (4ULL << 32) | rank, partitionCount + 1, local, 0, 0);
    for (size_t i = 0; i < keySplits.size(); i++) {
        KeySplit &keySplit = keySplits[i];
        readKeySplitResults(kmerExchange, repSources, firstKeySplit + i, results);
        size_t resultSize = 0;
        for (size_t node = 0; node < nodeCount; node++) {
            resultSize += results[node].size();
        }
        const size_t maxPairMemorySize = memoryLimit - std::min(memoryLimit, recordCapacity * sizeof(PackedKmerPosition) + memoryLimit / 16 + resultSize);
        checkPairMemory(pairMemorySize, maxPairMemorySize, firstKeySplit + i);
        PackedKmerPosition *needed = records + ((keySplit.recordOffset == SIZE_MAX) ? keptEnd : keySplit.recordOffset);
        if (keySplit.recordOffset == SIZE_MAX && keySplit.localOffset != SIZE_MAX) {
            const size_t recordSize = keySplit.neededOffsets.back() * sizeof(PackedKmerPosition);
            keySplit.groupFlags.resize(keySplit.groupOffsets.back());
            transferLocalTmp(local.neededFd, local.neededName, (char *) needed, recordSize, keySplit.localOffset, false);
            transferLocalTmp(local.neededFd, local.neededName, (char *) keySplit.groupFlags.data(), keySplit.groupFlags.size(), keySplit.localOffset + recordSize, false);
        } else if (keySplit.recordOffset == SIZE_MAX) {
            readKeySplitResults(kmerExchange, markSources, firstKeySplit + i, marks);
            keySplit.recordCount = extractKeySplit<T, includeAdjacency, L>(par, seqDbr, subMat, kmerExchange, local, keySplit, sendSplit, needed, recordCapacity - keptEnd, readBatchSize, NULL, NULL);
            findHashRangeOffsets(needed, keySplit.recordCount, hashRangeCount, offsets);
            selectNeededGroups(kmerExchange, keySplit, needed, offsets, marks, NULL);
        }
        if (getBitWidth(kmerExchange.keySplitRepKeys[2 * (firstKeySplit + i) + 1] - kmerExchange.keySplitRepKeys[2 * (firstKeySplit + i)] - 1) + kmerExchange.idBits + kmerExchange.strandBits + kmerExchange.diagonalBits <= 64) {
            writeKeySplitPairs<uint64_t>(kmerExchange, seqDbr, keySplit, firstKeySplit + i, fileNumbers[firstKeySplit + i], needed, results, pairMemory, pairMemorySize, maxPairMemorySize, partitionRows, batches);
        } else {
            writeKeySplitPairs<ClusterPair>(kmerExchange, seqDbr, keySplit, firstKeySplit + i, fileNumbers[firstKeySplit + i], needed, results, pairMemory, pairMemorySize, maxPairMemorySize, partitionRows, batches);
        }
        if (keySplit.recordOffset != SIZE_MAX) {
            Util::releasePages(needed, keySplit.neededOffsets.back() * sizeof(PackedKmerPosition));
        }
        addExchangeLine(kmerExchange, partitionWriter, partitionRows);
        MMseqsNode::printProgress(progress, i, i + 1, keySplits.size());
    }
    Util::releasePages(pairMemory, pairMemorySize);
    delete[] pairMemory;
    Util::releasePages(records, recordCapacity * sizeof(PackedKmerPosition));
    delete[] records;
    delete[] sendSplit.representativeBits;
    seqDbr.releaseDataPages();
    closeExchangeSources(markSources);
    closeExchangeSources(repSources);
    barrierLines = MMseqsNode::barrier(kmerExchange.pref + ".partition_counts.done", closeExchange(kmerExchange, partitionWriter));
    std::vector<ExchangeSource> partitionSources;
    readExchangeSources(kmerExchange, barrierLines, "partition_counts", 4, partitionSources, NULL, local);
    removeExchange(kmerExchange, markSources[rank]);
    removeExchange(kmerExchange, repSources[rank]);
    MMseqsNode::addPhaseTime(phaseTimes, "writing pairs", timer);
    printStep(kmerExchange, 6, "write rep size classes");

    // sum partition sizes by rank
    const size_t firstSizePartition = rank * partitionCount / nodeCount;
    const size_t endSizePartition = (rank + 1) * partitionCount / nodeCount;
    std::vector<size_t> partitionSizes(partitionCount, 0);
    for (size_t node = 0; node < nodeCount; node++) {
        const size_t lineCount = partitionSources[node].lineCount;
        if (lineCount == 0) {
            continue;
        }
        int fd = openExchangeSource(partitionSources[node]);
        std::vector<size_t> checksums;
        readExchangeColumns(fd, partitionSources[node], partitionCount + 1, firstSizePartition, endSizePartition, offsets, checksums);
        closeExchangeSource(fd, partitionSources[node].name);
        for (size_t i = 0; i < (endSizePartition - firstSizePartition) * lineCount; i++) {
            partitionSizes[firstSizePartition + i / lineCount] += offsets[i + lineCount] - offsets[i];
        }
    }
    std::string sizes;
    for (size_t partition = firstSizePartition; partition < endSizePartition; partition++) {
        sizes += SSTR(partitionSizes[partition]) + "\n";
    }
    sizes = MMseqsNode::barrier(kmerExchange.pref + ".partition_sizes", sizes);
    size_t totalSize = 0;
    char *line = const_cast<char *>(sizes.c_str());
    for (size_t partition = 0; partition < partitionCount; partition++) {
        partitionSizes[partition] = Util::fast_atoi<size_t>(line);
        totalSize += partitionSizes[partition];
        line = Util::skipLine(line);
    }
    std::vector<size_t> nodePartitionOffsets(nodeCount + 1, partitionCount);
    for (size_t node = 0, partition = 0, sizeBefore = 0; node < nodeCount; node++) {
        while (partition < partitionCount && sizeBefore + partitionSizes[partition] / 2 < node * ((totalSize + nodeCount - 1) / nodeCount)) {
            sizeBefore += partitionSizes[partition];
            partition++;
        }
        nodePartitionOffsets[node] = partition;
    }
    std::string partitionLines = MMseqsNode::barrier(kmerExchange.pref + ".partition_lines", writeSizeClasses(kmerExchange, partitionSources, nodePartitionOffsets[rank], nodePartitionOffsets[rank + 1], partitionSizes, memoryLimit / 8));
    removeExchange(kmerExchange, partitionSources[rank]);
    if (kmerExchange.hasSeedMembers) {
        kmerExchange.batchWriter->remove(getSeedMemberName(kmerExchange, rank), std::vector<std::string>());
    }
    sendSplitQueue.removeTakenSplitFiles();
    delete kmerExchange.batchWriter;
    local.sequenceFds.push_back(local.neededFd);
    for (size_t i = 0; i < local.sequenceFds.size(); i++) {
        if (local.sequenceFds[i] >= 0) {
            close(local.sequenceFds[i]);
        }
    }
    MMseqsNode::addPhaseTime(phaseTimes, "writing size classes", timer);

    // every node has read all barriers
    MMseqsNode::printPhaseTimes(MMseqsNode::removeOnceRead(kmerExchange.pref + ".merged", phaseTimes));
    if (MMseqsNode::isMaster()) {
        const char *barriers[] = { ".memory", ".kmer_hashes.done", ".marks.done", ".candidates.done", ".reps.done", ".partition_counts.done", ".partition_sizes", ".partition_lines" };
        for (size_t i = 0; i < sizeof(barriers) / sizeof(barriers[0]); i++) {
            FileUtil::remove((kmerExchange.pref + barriers[i]).c_str());
        }
        std::string partitions = "key_splits\t" + SSTR(keySplitCount) + "\n";
        for (size_t split = 0; split <= targetSplitCount; split++) {
            partitions += SSTR(targetSplitBlocks[split]) + ((split < targetSplitCount) ? "\t" : "\n");
        }
        for (size_t i = 0; i < keySplitCount; i++) {
            partitions += SSTR(keySplitOrder[i].first) + "\t";
        }
        partitions += SSTR(endKey) + "\n";
        for (size_t node = 0; node <= nodeCount; node++) {
            partitions += SSTR(nodePartitionOffsets[node]) + ((node < nodeCount) ? "\t" : "\n");
        }
        FileUtil::publishFile(kmerExchange.pref + ".partitions", partitions + partitionLines);
        DBWriter::writeDbtypeFile(kmerExchange.pref.c_str(), DBReader<DBKeyType>::setExtendedDbtype(Parameters::DBTYPE_PREFILTER_RES, Parameters::DBTYPE_EXTENDED_LINFINITY), false);
    }
}

template void kmermatcherLinfinity<short, true, unsigned short>(Parameters &, DBReader<DBKeyType> &, BaseMatrix *, size_t, float);
template void kmermatcherLinfinity<short, false, unsigned short>(Parameters &, DBReader<DBKeyType> &, BaseMatrix *, size_t, float);
template void kmermatcherLinfinity<int, true, unsigned short>(Parameters &, DBReader<DBKeyType> &, BaseMatrix *, size_t, float);
template void kmermatcherLinfinity<int, false, unsigned short>(Parameters &, DBReader<DBKeyType> &, BaseMatrix *, size_t, float);
template void kmermatcherLinfinity<int, true, int>(Parameters &, DBReader<DBKeyType> &, BaseMatrix *, size_t, float);
template void kmermatcherLinfinity<int, false, int>(Parameters &, DBReader<DBKeyType> &, BaseMatrix *, size_t, float);
