// include xxhash early to avoid incompatibilites with SIMDe
#define XXH_INLINE_ALL
#include "xxhash.h"

#include "MMseqsNode.h"
#include "Debug.h"
#include "FileUtil.h"
#include "Parameters.h"
#include "Util.h"
#include "FastSort.h"
#include "DBReader.h"
#include "itoa.h"
#include "Timer.h"
#include "BatchReader.h"
#include "S3Client.h"

#include <cerrno>
#include <cstdio>
#include <ctime>
#include <cstring>
#include <algorithm>
#include <cstdlib>
#include <map>
#include <mutex>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>

#ifdef OPENMP
#include <omp.h>
#endif

unsigned int MMseqsNode::rank = 0;
unsigned int MMseqsNode::nodeCount = 1;
static std::string runId;
static bool isRunIdMissing = false;
static std::mutex progressMutex;

void MMseqsNode::init() {
    setvbuf(stdout, NULL, _IOLBF, 0);
    // Open MPI, MPICH/Intel MPI, then SLURM
    const char *rankVariables[][2] = { { "OMPI_COMM_WORLD_RANK", "OMPI_COMM_WORLD_SIZE" }, { "PMI_RANK", "PMI_SIZE" }, { "SLURM_PROCID", "SLURM_STEP_NUM_TASKS" } };
    for (size_t i = 0; i < ARRAY_SIZE(rankVariables); i++) {
        const char *procId = getenv(rankVariables[i][0]);
        const char *taskCount = getenv(rankVariables[i][1]);
        if (procId != NULL && taskCount != NULL) {
            rank = strtoul(procId, NULL, 10);
            nodeCount = strtoul(taskCount, NULL, 10);
            break;
        }
    }

    const char *runVariables[] = { "SLURM_JOB_ID", "SLURM_STEP_ID", "SLURM_RESTART_COUNT", "OMPI_MCA_ess_base_jobid", "PMIX_NAMESPACE", "MMSEQS_RUN_ID" };
    runId.clear();
    for (size_t i = 0; i < ARRAY_SIZE(runVariables); i++) {
        const char *value = getenv(runVariables[i]);
        runId += std::string(value != NULL ? value : "") + "\t";
    }
    runId += "\n";

    isRunIdMissing = nodeCount > 1 && runId.find_first_not_of("\t\n") == std::string::npos;
    if (nodeCount == 0 || rank >= nodeCount) {
        Debug(Debug::ERROR) << "Invalid node rank " << rank << " for " << nodeCount << " nodes\n";
        EXIT(EXIT_FAILURE);
    }
    // errors only until parseParameters
    if (isMaster() == false) {
        Debug::setDebugLevel(Debug::ERROR);
    }
    FileUtil::fixRlimitNoFile(true);
}

// wait on an empty file, NFS caches missing names
static std::string readPublishedFile(const std::string &file) {
    int flags = FileUtil::needsDirectoryRefresh(file) ? (O_RDONLY | O_CREAT) : O_RDONLY;
    time_t failedSince = 0;
    unsigned int attempts = 0;
    for (;;) {
        int fd = FileUtil::openFd(file, flags);
        int error = (fd < 0) ? errno : 0;
        time_t start = time(NULL);
        for (unsigned int waits = 0; error == ENOENT && (flags & O_CREAT) != 0; waits++) {
            if (time(NULL) - start >= 60) {
                Debug(Debug::ERROR) << "Cannot open " << file << ": " << strerror(error) << ". Its directory must be shared by all nodes\n";
                EXIT(EXIT_FAILURE);
            }
            FileUtil::sleepInWait(waits);
            FileUtil::refreshDirectory(file);
            fd = FileUtil::openFd(file, flags);
            error = (fd < 0) ? errno : 0;
        }
        if (error == ENOENT) {
            return std::string();
        }

        std::string content;
        if (fd >= 0) {
            struct stat sb;
            if (fstat(fd, &sb) == 0) {
                content.resize(sb.st_size);
                if (FileUtil::tryPreadAll(fd, &content[0], content.size(), 0, error) < content.size()) {
                    content.clear();
                }
            } else {
                error = errno;
            }
            close(fd);
        }
        if (error == 0) {
            return content;
        }
        // ESTALE or EIO right after a rename
        if (FileUtil::waitBeforeReadRetry(file, error, failedSince, attempts) == false) {
            Debug(Debug::ERROR) << "Cannot " << ((fd < 0) ? "open " : "read ") << file << ": " << strerror(error) << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

static const size_t WAIT_WARNING_SECONDS = 600;

MMseqsNode::WaitWarning::WaitWarning() : start(time(NULL)), nextSeconds(WAIT_WARNING_SECONDS) {}

void MMseqsNode::WaitWarning::reset() {
    start = time(NULL);
    nextSeconds = WAIT_WARNING_SECONDS;
}

void MMseqsNode::WaitWarning::check(const std::string &what) {
    if (static_cast<size_t>(time(NULL) - start) >= nextSeconds) {
        Debug(Debug::WARNING) << "Node " << rank << " has waited " << nextSeconds << " s for " << what << ". Check that all nodes are running and use the same temporary folder\n";
        nextSeconds *= 2;
    }
}

static void sleepSpreadByRank(Timer &waited) {
    double seconds = std::min(2.56, std::max(0.001 * std::max(MMseqsNode::nodeCount, 10u), waited.getTimediff() / 64));
    // spread the waits by rank
    usleep(static_cast<useconds_t>(seconds * (0.8 + 0.4 * (MMseqsNode::rank % 16) / 15.0) * 1e6));
}

static bool readRunFile(const std::string &file, std::string &content) {
    if (isRunIdMissing) {
        Debug(Debug::ERROR) << "The nodes have no job id. Set MMSEQS_RUN_ID to an id unique to this run\n";
        EXIT(EXIT_FAILURE);
    }
    content = readPublishedFile(file);
    if (content.compare(0, runId.size(), runId) != 0) {
        return false;
    }
    content.erase(0, runId.size());
    return true;
}

std::string MMseqsNode::waitForRunFile(const std::string &file) {
    std::string content;
    WaitWarning warning;
    Timer waited;
    while (readRunFile(file, content) == false) {
        sleepSpreadByRank(waited);
        warning.check(file);
    }
    return content;
}

void MMseqsNode::publishRunFile(const std::string &file, const std::string &content) {
    FileUtil::publishFile(file, runId + content);
}

static std::string gatherRunFiles(const std::string &prefix) {
    std::vector<std::string> nodeContents(MMseqsNode::nodeCount);
#pragma omp parallel for schedule(dynamic, 1)
    for (unsigned int node = 0; node < MMseqsNode::nodeCount; node++) {
        std::string file = prefix + SSTR(node);
        nodeContents[node] = MMseqsNode::waitForRunFile(file);
        FileUtil::remove(file.c_str());
    }
    std::string content;
    for (unsigned int node = 0; node < MMseqsNode::nodeCount; node++) {
        content += nodeContents[node];
    }
    return content;
}

std::string MMseqsNode::removeOnceRead(const std::string &file, const std::string &content) {
    publishRunFile(file + ".read." + SSTR(rank), content);
    if (isMaster() == false) {
        return "";
    }
    std::string nodeContents = gatherRunFiles(file + ".read.");
    FileUtil::remove(file.c_str());
    return nodeContents;
}

std::string MMseqsNode::barrier(const std::string &file, const std::string &content) {
    publishRunFile(file + "." + SSTR(rank), content);
    if (isMaster()) {
        publishRunFile(file, gatherRunFiles(file + "."));
    }
    return waitForRunFile(file);
}

void MMseqsNode::addPhaseTime(std::string &phaseTimes, const std::string &phase, Timer &timer) {
    double seconds = timer.getTimediff();
    Debug(Debug::INFO) << "Time for " << phase << ": " << Timer::format(seconds) << "\n";
    char buffer[32];
    snprintf(buffer, sizeof(buffer), "%.3f", seconds);
    phaseTimes += phase + "\t" + SSTR(rank) + "\t" + buffer + "\n";
    timer.reset();
}

struct PhaseTime {
    std::string phase;
    size_t nodeCount;
    unsigned int longestNode;
    double longestSeconds;
    double totalSeconds;
};

void MMseqsNode::printPhaseTimes(const std::string &phaseTimes) {
    std::vector<PhaseTime> phases;
    unsigned int previousNode = nodeCount;
    size_t nextPhase = 0;
    for (char *line = (char *) phaseTimes.c_str(); *line != '\0'; line = Util::skipLine(line)) {
        const char *columns[3];
        Util::getFieldsOfLine(line, columns, 3);
        std::string phase(columns[0], columns[1] - 1);
        unsigned int node = Util::fast_atoi<unsigned int>(columns[1]);
        double seconds = strtod(columns[2], NULL);
        if (node != previousNode) {
            previousNode = node;
            nextPhase = 0;
        }
        size_t i = 0;
        while (i < phases.size() && phases[i].phase != phase) {
            i++;
        }
        // insert after the preceding phase
        if (i == phases.size()) {
            i = nextPhase;
            PhaseTime phaseTime = { phase, 0, node, seconds, 0 };
            phases.insert(phases.begin() + i, phaseTime);
        }
        nextPhase = i + 1;
        if (seconds > phases[i].longestSeconds) {
            phases[i].longestNode = node;
            phases[i].longestSeconds = seconds;
        }
        phases[i].nodeCount++;
        phases[i].totalSeconds += seconds;
    }
    for (size_t i = 0; i < phases.size(); i++) {
        if (phases[i].nodeCount > 1) {
            Debug(Debug::INFO) << "Time for " << phases[i].phase << " on " << phases[i].nodeCount << " nodes: longest " << Timer::format(phases[i].longestSeconds)
                               << " on node " << phases[i].longestNode << ", average " << Timer::format(phases[i].totalSeconds / phases[i].nodeCount) << "\n";
        }
    }
}

void MMseqsNode::printProgress(PrintedProgress &progress, size_t before, size_t after, size_t total) {
    size_t from = std::min(before, total) * 1000 / std::max(total, (size_t) 1);
    size_t to = std::min(after, total) * 1000 / std::max(total, (size_t) 1);
    if (from >= to) {
        return;
    }
    std::lock_guard<std::mutex> lock(progressMutex);
    double seconds = progress.timer.getTimediff();
    double lineSeconds = (to / 10 > progress.printedPermille / 10) ? 60 : 600;
    if (to <= progress.printedPermille || (to < 1000 && seconds < progress.printedSeconds + lineSeconds)) {
        return;
    }
    progress.printedPermille = to;
    progress.printedSeconds = seconds;
    const size_t barWidth = 65;
    std::string bar(to * barWidth / 1000, '=');
    bar.append(barWidth - bar.size(), ' ');
    Debug(Debug::INFO) << "[" << bar << "] " << to / 10 << "." << to % 10 << "% " << progress.timer.lapProgress() << "\n";
}

std::string MMseqsNode::formatBytes(size_t bytes) {
    if (bytes < 1024) {
        return SSTR(bytes) + "B";
    }
    const char units[] = "KMGTPE";
    double value = bytes / 1024.0;
    size_t unit = 0;
    // %.1f prints 1023.95 and up as 1024.0
    for (; value >= 1023.95 && unit + 1 < sizeof(units) - 1; unit++) {
        value /= 1024;
    }
    char buffer[32];
    snprintf(buffer, sizeof(buffer), "%.1f%c", value, units[unit]);
    return buffer;
}

MMseqsNode::SplitQueue::SplitQueue(const std::string &name, size_t splitCount) : name(name), splitCount(splitCount), nextRound(0), splitsLeft(nodeCount, 0), nextNode((rank + 1) % nodeCount) {
    for (size_t node = 0; node < nodeCount; node++) {
        if (node != rank) {
            splitsLeft[node] = getSplitCount(node);
        }
    }
}

size_t MMseqsNode::SplitQueue::getSplitCount(size_t node) const {
    return splitCount / nodeCount + (getSplit(node, splitCount / nodeCount) < splitCount);
}

// reverse the node order in odd rounds
size_t MMseqsNode::SplitQueue::getSplit(size_t node, size_t round) const {
    return round * nodeCount + ((round % 2 == 0) ? node : nodeCount - 1 - node);
}

bool MMseqsNode::SplitQueue::takeSplit(size_t item) {
    std::string file = name + "." + SSTR(item);
    int fd = open(file.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0666);
    if (fd < 0 && errno == EEXIST) {
        return false;
    }
    if (fd < 0 || write(fd, &rank, sizeof(rank)) != static_cast<ssize_t>(sizeof(rank)) || close(fd) != 0) {
        Debug(Debug::ERROR) << "Cannot create " << file << "\n";
        EXIT(EXIT_FAILURE);
    }
    return true;
}

size_t MMseqsNode::SplitQueue::takeNextSplit() {
    for (; getSplit(rank, nextRound) < splitCount; nextRound++) {
        if (takeSplit(getSplit(rank, nextRound))) {
            return getSplit(rank, nextRound++);
        }
    }
    for (size_t emptyNodes = 0; emptyNodes < nodeCount;) {
        size_t node = nextNode;
        nextNode = (nextNode + 1) % nodeCount;
        if (splitsLeft[node] == 0) {
            emptyNodes++;
            continue;
        }
        emptyNodes = 0;
        splitsLeft[node]--;
        if (takeSplit(getSplit(node, splitsLeft[node]))) {
            return getSplit(node, splitsLeft[node]);
        }
    }
    return splitCount;
}

void MMseqsNode::SplitQueue::removeTakenSplitFiles() {
    for (size_t round = 0; getSplit(rank, round) < splitCount; round++) {
        FileUtil::remove((name + "." + SSTR(getSplit(rank, round))).c_str());
    }
}

void MMseqsNode::reportUnusableLocalTmp(const std::string &reason) {
    Debug(Debug::WARNING) << reason << ". Continuing without --local-tmp\n";
}

std::string MMseqsNode::checkLocalTmp(const std::string &localTmp, const std::string &dbFile) {
    if (FileUtil::makeDir(localTmp.c_str()) == false && FileUtil::directoryExists(localTmp.c_str()) == false) {
        Debug(Debug::ERROR) << "Cannot create local tmp dir " << localTmp << "\n";
        EXIT(EXIT_FAILURE);
    }
    int fd = open(localTmp.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) {
        return std::string("it cannot be opened: ") + strerror(errno);
    }
    StorageType storage = getStorageType(fd);
    struct stat localStat, dbStat;
    bool isDbDevice = fstat(fd, &localStat) == 0 && stat(dbFile.c_str(), &dbStat) == 0 && localStat.st_dev == dbStat.st_dev;
    close(fd);
    if (storage != STORAGE_LOCAL_FLASH) {
        return std::string("it is on ") + getStorageName(storage) + ", not local flash";
    }
    return isDbDevice ? "it is on the device of the database" : "";
}

std::string MMseqsNode::getLocalDevice(const std::string &dir) {
    std::string device;
    int fd = open(dir.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    struct stat sb;
    if (fd >= 0 && getStorageType(fd) == STORAGE_LOCAL_FLASH && fstat(fd, &sb) == 0) {
        char host[256] = "";
        gethostname(host, sizeof(host) - 1);
        device = std::string(host) + ":" + SSTR((size_t) sb.st_dev);
    }
    if (fd >= 0) {
        close(fd);
    }
    return device;
}

size_t MMseqsNode::getSmallestMemoryLimit(const std::string &file, size_t memoryLimit, int threads, const std::string &localDirectory, size_t *localNodeCount) {
    std::string localDevice = localDirectory.empty() ? "" : getLocalDevice(localDirectory);
    std::string lineEnd = localDevice.empty() ? "\n" : "\t" + localDevice + "\n";
    std::string nodeLimits = barrier(file, SSTR(memoryLimit) + ((threads > 0) ? "\t" + SSTR(threads) : "") + lineEnd);
    size_t smallestLimit = memoryLimit;
    size_t sameDevice = 0;
    for (char *line = (char *) nodeLimits.c_str(); *line != '\0'; line = Util::skipLine(line)) {
        const char *columns[2];
        Util::getWordsOfLine(line, columns, 2);
        if (threads > 0 && Util::fast_atoi<int>(columns[1]) != threads) {
            Debug(Debug::ERROR) << "Run all nodes with the same --threads\n";
            EXIT(EXIT_FAILURE);
        }
        smallestLimit = std::min(smallestLimit, Util::fast_atoi<size_t>(columns[0]));
        char *end = Util::skipLine(line);
        sameDevice += localDevice.empty() == false && static_cast<size_t>(end - line) >= lineEnd.size() && lineEnd.compare(0, std::string::npos, end - lineEnd.size(), lineEnd.size()) == 0;
    }
    if (localNodeCount != NULL) {
        *localNodeCount = sameDevice;
    }
    return smallestLimit;
}

static void writeKeyBits(const std::string &bitsFile, const uint64_t *bits, size_t firstKey, size_t keyCount) {
    FILE *file = FileUtil::openAndDelete(bitsFile.c_str(), "w");
    uint64_t header[2] = { firstKey, keyCount };
    size_t words = (keyCount + 63) / 64;
    if (fwrite(header, sizeof(uint64_t), 2, file) != 2 || fwrite(bits, sizeof(uint64_t), words, file) != words) {
        Debug(Debug::ERROR) << "Cannot write " << bitsFile << ". Please check the free disk space\n";
        EXIT(EXIT_FAILURE);
    }
    FileUtil::closeSharedFile(file, bitsFile);
}

void MMseqsNode::writeRepresentativeBits(const std::string &db, DBReader<DBKeyType> &seqDbr, const uint64_t *bits, size_t firstKey, size_t keyCount,
                                         const std::vector<size_t> &rangeSeedMemberCounts) {
    writeKeyBits(db + ".bits." + SSTR(rank), bits, firstKey, keyCount);
    // sixth column rep count, seventh seed member count
    const DBReader<DBKeyType>::Index *index = seqDbr.getIndex();
    std::string repIndex;
    for (size_t range = 0; range < seqDbr.getIndexSize(); range++) {
        if (seqDbr.getRangeDataFile(range) != rank) {
            continue;
        }
        size_t rangeEndKey = seqDbr.getRangeEndId(range);
        size_t repCount = Util::countSetBits(bits, index[range].id - firstKey, rangeEndKey - firstKey);
        repIndex += SSTR(index[range].id) + "\t" + SSTR(index[range].offset) + "\t" + SSTR(index[range].length) + "\t"
                  + SSTR(rangeEndKey - index[range].id) + "\t" + SSTR(rank) + "\t" + SSTR(repCount)
                  + (rangeSeedMemberCounts.empty() ? "" : "\t" + SSTR(rangeSeedMemberCounts[range])) + "\n";
    }
    publishRunFile(db + ".index." + SSTR(rank), repIndex);
}

void MMseqsNode::gatherRepresentativeIndex(const std::string &db) {
    if (isMaster()) {
        FileUtil::publishFile(db + ".index", gatherRunFiles(db + ".index."));
    }
}

void MMseqsNode::writeClusterThreadEntries(BatchWriter &batchWriter, FILE *dataFile, const std::string &dataFileName, FILE *indexFile, const std::string &indexFileName,
                                           std::vector<std::string> &threadBuffers, std::vector<std::vector<uint64_t> > &threadEntries, size_t &dataSize, size_t &indexSize) {
    int threads = static_cast<int>(threadBuffers.size());
    std::vector<size_t> threadBufferOffsets(threads + 1);
    std::vector<size_t> threadEntryOffsets(threads + 1);
    threadBufferOffsets[0] = dataSize;
    threadEntryOffsets[0] = indexSize;
    for (int thread = 0; thread < threads; thread++) {
        threadBufferOffsets[thread + 1] = threadBufferOffsets[thread] + threadBuffers[thread].size();
        threadEntryOffsets[thread + 1] = threadEntryOffsets[thread] + threadEntries[thread].size() * sizeof(uint64_t);
    }
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int thread = 0; thread < threads; thread++) {
        std::vector<uint64_t> &entries = threadEntries[thread];
        for (size_t i = 1; i < entries.size(); i += 2) {
            entries[i] += threadBufferOffsets[thread];
        }
        batchWriter.write(fileno(dataFile), dataFileName.c_str(), threadBuffers[thread].data(), threadBuffers[thread].size(), threadBufferOffsets[thread]);
        batchWriter.write(fileno(indexFile), indexFileName.c_str(), (const char *) entries.data(), entries.size() * sizeof(uint64_t), threadEntryOffsets[thread]);
    }
    dataSize = threadBufferOffsets[threads];
    indexSize = threadEntryOffsets[threads];
}

void MMseqsNode::closeClusterFiles(FILE *dataFile, const std::string &dataFileName, FILE *indexFile, const std::string &indexFileName, size_t dataSize, size_t indexSize) {
    uint64_t endEntry[2] = { static_cast<uint64_t>(DB_KEY_INVALID), static_cast<uint64_t>(dataSize) };
    FileUtil::pwriteAll(fileno(indexFile), indexFileName.c_str(), (const char *) endEntry, sizeof(endEntry), indexSize);
    if (dataFile != NULL) {
        FileUtil::closeSharedFile(dataFile, dataFileName);
    }
    FileUtil::closeSharedFile(indexFile, indexFileName);
}
