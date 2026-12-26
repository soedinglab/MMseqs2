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
const size_t MMseqsNode::EXCHANGE_FILE_HEADER_SIZE;
static std::string runId;
static bool isRunIdMissing = false;
static std::map<std::string, std::vector<std::pair<char *, size_t> > > ownExchangeRecords;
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

static std::string toHex(uint64_t value) {
    char buffer[17];
    snprintf(buffer, sizeof(buffer), "%016llx", static_cast<unsigned long long>(value));
    return buffer;
}

struct ExchangeFileHeader {
    uint64_t magic;
    uint64_t exchangeFileNumber;
};
static_assert(sizeof(ExchangeFileHeader) == MMseqsNode::EXCHANGE_FILE_HEADER_SIZE, "Unexpected exchange file header layout");

static uint64_t getExchangeFileMagic() {
    uint64_t magic = 0x4d4d533258434831ULL;
    for (size_t i = 0; i < runId.size(); i++) {
        magic = (magic ^ static_cast<unsigned char>(runId[i])) * 1099511628211ULL;
    }
    return magic;
}

uint64_t MMseqsNode::getRecordChecksum(const char *data, size_t size) {
    return XXH64(data, size, getExchangeFileMagic());
}

void MMseqsNode::checkRecordChecksum(const char *data, size_t size, uint64_t checksum, const char *fileName, size_t fileOffset) {
    uint64_t found = getRecordChecksum(data, size);
    if (found != checksum) {
        Debug(Debug::ERROR) << "Cannot read " << fileName << ": checksum " << toHex(found) << " of the " << size << " bytes at offset " << fileOffset << " expected " << toHex(checksum) << "\n"
                            << "Run the same command again to redo this step\n";
        EXIT(EXIT_FAILURE);
    }
}

std::string MMseqsNode::describeExchangeFile(size_t size, size_t observedSize, uint64_t fileNumber, uint64_t observedFileNumber, int error) {
    return " (expected " + SSTR(size) + " bytes, observed " + (observedSize == SIZE_MAX ? std::string("unavailable") : SSTR(observedSize))
           + " bytes; expected file number " + SSTR(fileNumber) + ", observed " + (observedFileNumber == UINT64_MAX ? std::string("unavailable") : SSTR(observedFileNumber))
           + "; error " + SSTR(error) + ")\n";
}

MMseqsNode::ProgressFile::~ProgressFile() {
    if (fd >= 0) {
        close(fd);
    }
}

void MMseqsNode::ProgressFile::checkDirectoryRefresh() {
    if (isDirectoryRefreshChecked == false) {
        isOpenedPerRead = FileUtil::needsDirectoryRefresh(file);
        isDirectoryRefreshChecked = true;
    }
}

// size, checksum, content
void MMseqsNode::ProgressFile::publish(const std::string &content) {
    const uint64_t header[2] = { content.size(), getRecordChecksum(content.data(), content.size()) };
    std::string record((const char *) header, sizeof(header));
    record += content;
    checkDirectoryRefresh();
    if (isOpenedPerRead) {
        FileUtil::publishFile(file, record);
        return;
    }
    FileUtil::pwriteSynced(fd, file, O_WRONLY | O_CREAT, record.data(), record.size(), 0);
}

bool MMseqsNode::ProgressFile::read(std::string &content) {
    uint64_t header[2];
    size_t readSize;
    for (size_t size = std::max(buffer.size(), Util::getPageSize());; size *= 2) {
        buffer.resize(size);
        readSize = read(buffer.data(), size, 0);
        if (readSize < sizeof(header)) {
            return false;
        }
        memcpy(header, buffer.data(), sizeof(header));
        if (readSize < size || header[0] <= readSize - sizeof(header)) {
            break;
        }
    }
    if (header[0] > readSize - sizeof(header) || getRecordChecksum(buffer.data() + sizeof(header), header[0]) != header[1]) {
        if (FileUtil::hasFailedTooLong(invalidLineSince, invalidLineAttempts, 3600)) {
            Debug(Debug::ERROR) << "Cannot read " << file << ": it is still incomplete after " << invalidLineAttempts << " reads\n"
                                << "Run the same command again to redo this step\n";
            EXIT(EXIT_FAILURE);
        }
        return false;
    }
    invalidLineAttempts = 0;
    content.assign(buffer.data() + sizeof(header), header[0]);
    return true;
}

size_t MMseqsNode::ProgressFile::read(char *data, size_t size, size_t offset) {
    time_t failedSince = 0;
    unsigned int attempts = 0;
    for (;;) {
        if (fd < 0) {
            checkDirectoryRefresh();
            fd = FileUtil::openListedFd(file, O_RDONLY | O_CLOEXEC);
            int openError = (fd < 0) ? errno : 0;
            if (openError == ENOENT) {
                return 0;
            }
            if (fd < 0) {
                if (FileUtil::waitBeforeReadRetry(file, openError, failedSince, attempts)) {
                    continue;
                }
                Debug(Debug::ERROR) << "Cannot open " << file << ": " << strerror(openError) << "\n";
                EXIT(EXIT_FAILURE);
            }
        }
        ssize_t readSize;
        do {
            readSize = pread(fd, data, size, offset);
        } while (readSize < 0 && errno == EINTR);
        int readError = (readSize < 0) ? errno : 0;
        int closeError = 0;
        if (isOpenedPerRead || readError != 0) {
            closeError = (close(fd) != 0) ? errno : 0;
            fd = -1;
        }
        if (closeError == EINTR) {
            return 0;
        }
        int error = (readError != 0) ? readError : closeError;
        if (error == 0) {
            return static_cast<size_t>(readSize);
        }
        if (FileUtil::waitBeforeReadRetry(file, error, failedSince, attempts) == false) {
            Debug(Debug::ERROR) << "Cannot read " << file << ": " << strerror(error) << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

void MMseqsNode::checkExchangeFile(const std::string &fileName, size_t size, uint64_t exchangeFileNumber, const char *stage, bool mayRewrite) {
    ExchangeFileHeader expected = { getExchangeFileMagic(), exchangeFileNumber };
    for (int attempt = 0;; attempt++) {
        size_t fileSize;
        int fd = FileUtil::openSharedFd(fileName, O_RDONLY, &fileSize);
        ExchangeFileHeader found = { 0, 0 };
        int readError = 0;
        size_t readSize = FileUtil::tryPreadAll(fd, (char *) &found, sizeof(found), 0, readError);
        if (readSize == sizeof(found) && (size == SIZE_MAX || fileSize == size) && found.magic == expected.magic
            && found.exchangeFileNumber == expected.exchangeFileNumber) {
            close(fd);
            return;
        }
        std::string state = "found " + SSTR(fileSize) + " bytes, magic " + toHex(found.magic) + ", number " + SSTR(found.exchangeFileNumber) + " expected "
                            + ((size == SIZE_MAX) ? std::string() : SSTR(size) + " bytes, ") + "magic " + toHex(expected.magic) + ", number " + SSTR(expected.exchangeFileNumber);
        if (attempt > 0 || mayRewrite == false) {
            Debug(Debug::ERROR) << "File " << fileName << " is not complete " << stage << ": " << state << ". Run the same command again to redo this step\n";
            EXIT(EXIT_FAILURE);
        }
        Debug(Debug::WARNING) << "Cannot verify " << fileName << " " << stage << ": " << state << ". Writing its header again\n";
        // rewrite the whole first page
        std::vector<char> page(std::max(sizeof(expected), std::min(Util::getPageSize(), fileSize)), 0);
        FileUtil::preadAll(fd, fileName.c_str(), page.data(), std::min(page.size(), fileSize), 0);
        close(fd);
        memcpy(page.data(), &expected, sizeof(expected));
        fd = FileUtil::openSharedFd(fileName, O_WRONLY);
        FileUtil::pwriteAll(fd, fileName.c_str(), page.data(), page.size(), 0);
        if (fsync(fd) != 0 || close(fd) != 0) {
            int error = errno;
            Debug(Debug::ERROR) << "Cannot flush " << fileName << ": " << strerror(error) << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

size_t MMseqsNode::readExchangeIndexLines(ProgressFile &index, size_t firstLine, size_t wordsPerLine, std::vector<uint64_t> &lines) {
    size_t lineSize = wordsPerLine * sizeof(uint64_t);
    size_t readSize = index.read((char *) lines.data(), lines.size() * sizeof(uint64_t), firstLine * lineSize);
    size_t lineCount = 0;
    while ((lineCount + 1) * lineSize <= readSize && lines[lineCount * wordsPerLine] == firstLine + lineCount
           && lines[(lineCount + 1) * wordsPerLine - 1] == getExchangeFileMagic()) {
        lineCount++;
    }
    if (lineCount > 0 || (lineCount + 1) * lineSize > readSize) {
        index.invalidLineAttempts = 0;
    } else if (FileUtil::hasFailedTooLong(index.invalidLineSince, index.invalidLineAttempts)) {
        Debug(Debug::ERROR) << "Cannot read " << index.file << ": line " << firstLine << " has number " << lines[0] << " and magic " << toHex(lines[wordsPerLine - 1]) << " expected " << firstLine
                            << " and " << toHex(getExchangeFileMagic()) << "\n"
                            << "Run the same command again to redo this step\n";
        EXIT(EXIT_FAILURE);
    }
    return lineCount;
}

FILE *MMseqsNode::createExchangeFile(const std::string &fileName, uint64_t exchangeFileNumber) {
    FILE *file = S3Client::isEnabled() ? S3Client::createUpload(fileName) : FileUtil::openAndDelete(fileName.c_str(), "w");
    ExchangeFileHeader header = { getExchangeFileMagic(), exchangeFileNumber };
    if (fwrite(&header, sizeof(header), 1, file) != 1 || fflush(file) != 0) {
        Debug(Debug::ERROR) << "Cannot write " << fileName << ". Please check the free disk space\n";
        EXIT(EXIT_FAILURE);
    }
    return file;
}

static size_t getExchangeFirstPageDataSize(size_t size) {
    return std::min(size, Util::getPageSize() - MMseqsNode::EXCHANGE_FILE_HEADER_SIZE);
}

static void finishExchangeFile(FILE *file, const std::string &fileName, uint64_t exchangeFileNumber, const char *data, size_t size, const std::string &indexFile,
                               const std::vector<uint64_t> &line, int writeError) {
    // write the first page last
    ExchangeFileHeader header = { getExchangeFileMagic(), exchangeFileNumber };
    std::vector<char> page((const char *) &header, (const char *) &header + sizeof(header));
    size_t firstPageDataSize = getExchangeFirstPageDataSize(size);
    page.insert(page.end(), data, data + firstPageDataSize);
    if (writeError == 0) {
        FileUtil::tryPwriteAll(fileno(file), page.data(), page.size(), 0, writeError);
    }
    int closeError = FileUtil::tryCloseSharedFile(file, fileName);
    writeError = (writeError != 0) ? writeError : closeError;
    if (writeError != 0) {
        time_t failedSince = 0;
        unsigned int attempts = 0;
        if (FileUtil::waitBeforeWriteRetry(fileName, writeError, failedSince, attempts) == false) {
            Debug(Debug::ERROR) << "Cannot write " << fileName << ": " << strerror(writeError) << "\n";
            EXIT(EXIT_FAILURE);
        }
        int fd = -1;
        FileUtil::pwriteSynced(fd, fileName, O_WRONLY | O_CREAT | O_TRUNC, data + firstPageDataSize, size - firstPageDataSize, MMseqsNode::EXCHANGE_FILE_HEADER_SIZE + firstPageDataSize);
        FileUtil::pwriteSynced(fd, fileName, O_WRONLY, page.data(), page.size(), 0);
        close(fd);
    }
    MMseqsNode::checkExchangeFile(fileName, MMseqsNode::EXCHANGE_FILE_HEADER_SIZE + size, exchangeFileNumber, "after closing it", false);
    if (indexFile.empty()) {
        return;
    }
    std::vector<uint64_t> words(line);
    words.back() = getExchangeFileMagic();
    size_t lineSize = words.size() * sizeof(uint64_t);
    time_t failedSince = 0;
    unsigned int attempts = 0;
    for (;;) {
        int fd = FileUtil::openSharedFd(indexFile, O_WRONLY);
        int error;
        FileUtil::tryPwriteAll(fd, (const char *) words.data(), lineSize, words[0] * lineSize, error);
        int closeError = FileUtil::tryCloseSharedFd(fd, indexFile);
        error = (error != 0) ? error : closeError;
        if (error == 0) {
            return;
        }
        if (FileUtil::waitBeforeWriteRetry(indexFile, error, failedSince, attempts) == false) {
            Debug(Debug::ERROR) << "Cannot write " << indexFile << ": " << strerror(error) << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

void MMseqsNode::writeExchangeFile(const std::string &fileName, uint64_t exchangeFileNumber, const char *data, size_t size, const std::string &indexFile,
                                   const std::vector<uint64_t> &line) {
    FILE *file = FileUtil::openAndDelete(fileName.c_str(), "w");
    int writeError = 0;
    for (size_t offset = getExchangeFirstPageDataSize(size); offset < size; offset += BatchReader::MAX_READ_REQUEST_SIZE) {
        size_t bytes = std::min(BatchReader::MAX_READ_REQUEST_SIZE, size - offset);
        int chunkError;
        if (FileUtil::tryPwriteAll(fileno(file), data + offset, bytes, EXCHANGE_FILE_HEADER_SIZE + offset, chunkError) < bytes) {
            writeError = chunkError;
        }
    }
    finishExchangeFile(file, fileName, exchangeFileNumber, data, size, indexFile, line, writeError);
}

int MMseqsNode::tryOpenExchangeFile(const std::string &file, size_t expectedSize, uint64_t expectedNumber,
                                    size_t &observedSize, uint64_t &observedNumber, int &lastError, int openFlags) {
    observedSize = SIZE_MAX;
    observedNumber = UINT64_MAX;
    lastError = 0;
    int fd = FileUtil::openListedFd(file, O_RDONLY | O_CLOEXEC | openFlags);
    if (fd < 0) {
        lastError = errno;
        return -1;
    }
    struct stat fileStat;
    if (fstat(fd, &fileStat) == 0) {
        observedSize = static_cast<size_t>(fileStat.st_size);
        if (observedSize == expectedSize) {
            ExchangeFileHeader header;
            bool isRead = FileUtil::tryPreadAll(fd, (char *) &header, sizeof(header), 0, lastError) == sizeof(header);
            if (isRead && header.magic == getExchangeFileMagic()) {
                observedNumber = header.exchangeFileNumber;
                if (observedNumber == expectedNumber) {
                    return fd;
                }
            }
        }
    } else {
        lastError = errno;
    }
    close(fd);
    return -1;
}

int MMseqsNode::waitForExchangeFile(const std::string &file, size_t size, uint64_t exchangeFileNumber) {
    Timer waited;
    time_t failedSince = 0;
    unsigned int attempts = 0;
    for (;;) {
        size_t observedSize;
        uint64_t observedNumber;
        int lastError;
        int fd = tryOpenExchangeFile(file, size, exchangeFileNumber, observedSize, observedNumber, lastError, O_RDWR);
        if (fd >= 0) {
            return fd;
        }
        if (lastError != 0 && lastError != ENOENT) {
            if (FileUtil::waitBeforeReadRetry(file, lastError, failedSince, attempts)) {
                continue;
            }
            Debug(Debug::ERROR) << "Cannot open " << file << ": " << strerror(lastError) << "\n";
            EXIT(EXIT_FAILURE);
        }
        if (FileUtil::hasFailedTooLong(failedSince, attempts)) {
            Debug(Debug::ERROR) << "Cannot open " << file << " after " << static_cast<size_t>(waited.getTimediff()) << " s"
                                << describeExchangeFile(size, observedSize, exchangeFileNumber, observedNumber, lastError) << "Run the same command again to redo this step\n";
            EXIT(EXIT_FAILURE);
        }
        sleepSpreadByRank(waited);
    }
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

// column-major
size_t MMseqsNode::writeExchangeTable(int fd, const std::string &fileName, const std::vector<size_t> &flushOffsets, size_t columnCount, const std::vector<size_t> &tail, size_t tableOffset) {
    size_t flushCount = flushOffsets.size() / columnCount;
    std::vector<size_t> table(flushOffsets.size());
    for (size_t flush = 0; flush < flushCount; flush++) {
        for (size_t column = 0; column < columnCount; column++) {
            table[column * flushCount + flush] = flushOffsets[flush * columnCount + column];
        }
    }
    table.insert(table.end(), tail.begin(), tail.end());
    S3Client::write(fd, fileName.c_str(), (const char *) table.data(), table.size() * sizeof(size_t), tableOffset);
    return tableOffset + table.size() * sizeof(size_t);
}

void MMseqsNode::readExchangeTableColumns(int fd, const std::string &fileName, size_t tableOffset, size_t flushCount, size_t column, std::vector<size_t> &offsets) {
    offsets.resize(2 * flushCount);
    FileUtil::preadAll(fd, fileName.c_str(), (char *) offsets.data(), offsets.size() * sizeof(size_t), tableOffset + column * flushCount * sizeof(size_t));
    for (size_t flush = 0; flush < flushCount; flush++) {
        if (offsets[flushCount + flush] > tableOffset || offsets[flush] > offsets[flushCount + flush]) {
            Debug(Debug::ERROR) << "Cannot read " << fileName << ": the offset " << offsets[flush] << " of its table is not valid\n"
                                << "Run the same command again to redo this step\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

void MMseqsNode::closeExchangeTableFile(FILE *file, const std::string &fileName, const std::vector<size_t> &flushOffsets, size_t columnCount, size_t tableOffset) {
    if (fflush(file) != 0) {
        Debug(Debug::ERROR) << "Cannot write " << fileName << "\n";
        EXIT(EXIT_FAILURE);
    }
    std::vector<size_t> tail(2);
    tail[0] = tableOffset;
    tail[1] = flushOffsets.size() / columnCount;
    writeExchangeTable(fileno(file), fileName, flushOffsets, columnCount, tail, tableOffset);
    FileUtil::closeSharedFile(file, fileName);
}

int MMseqsNode::openExchangeTableFile(const std::string &fileName, size_t &tableOffset, size_t &flushCount) {
    size_t size;
    int fd = FileUtil::openSharedFd(fileName, O_RDONLY, &size);
    uint64_t tail[2];
    FileUtil::preadAll(fd, fileName.c_str(), (char *) tail, sizeof(tail), size - sizeof(tail));
    tableOffset = tail[0];
    flushCount = tail[1];
    return fd;
}

std::string MMseqsNode::getSeedMemberRequestsFile(const std::string &db, size_t node) {
    return db + ".seed_member_requests." + SSTR(node);
}

void MMseqsNode::addExchangeFlush(std::vector<size_t> &indexData, size_t &writtenSize, const std::vector<size_t> &nodeOffsets, size_t lineBegin, size_t lineEnd) {
    for (size_t node = 0; node <= nodeCount; node++) {
        indexData.push_back(writtenSize + (std::min(std::max(nodeOffsets[node], lineBegin), lineEnd) - lineBegin));
    }
    writtenSize = indexData.back();
}

void MMseqsNode::keepOwnExchangeRecords(const std::string &exchange, char *records, size_t size) {
    ownExchangeRecords[exchange].push_back(std::make_pair(records, size));
}

std::string MMseqsNode::closeExchange(FILE *file, const std::string &fileName, const std::string &indexFile, const std::vector<size_t> &indexData) {
    size_t flushCount = indexData.size() / (nodeCount + 1);
    size_t writtenSize = (flushCount > 0) ? indexData.back() : 0;
    writeExchangeTable(fileno(file), fileName, indexData, nodeCount + 1, std::vector<size_t>(), writtenSize);
    FileUtil::closeSharedFile(file, fileName);
    return barrier(indexFile, SSTR(writtenSize) + "\t" + SSTR(flushCount) + "\n");
}

void MMseqsNode::openExchange(const std::string &index, const std::string &prefix, std::vector<ExchangeReader> &readers, std::vector<FILE *> &files) {
    files.assign(nodeCount, NULL);
    std::vector<size_t> writtenSizes(nodeCount);
    std::vector<size_t> flushCounts(nodeCount);
    char *line = (char *) index.c_str();
    for (size_t node = 0; node < nodeCount; node++, line = Util::skipLine(line)) {
        const char *columns[2];
        Util::getWordsOfLine(line, columns, 2);
        writtenSizes[node] = Util::fast_atoi<size_t>(columns[0]);
        flushCounts[node] = Util::fast_atoi<size_t>(columns[1]);
    }

    std::vector<std::vector<size_t> > flushOffsets(nodeCount);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t node = 0; node < nodeCount; node++) {
        if (flushCounts[node] == 0) {
            continue;
        }
        std::string file = prefix + "." + SSTR(node);
        // writable to punch holes
        files[node] = FileUtil::openSharedFile(file, "r+");
        readExchangeTableColumns(fileno(files[node]), file, writtenSizes[node], flushCounts[node], rank, flushOffsets[node]);
    }
    for (size_t node = 0; node < nodeCount; node++) {
        size_t nodeReaders = readers.size();
        for (size_t flush = 0; flush < flushCounts[node]; flush++) {
            size_t pos = flushOffsets[node][flush];
            size_t end = flushOffsets[node][flushCounts[node] + flush];
            if (pos < end) {
                ExchangeReader reader = { files[node], prefix + "." + SSTR(node), pos, end, std::vector<char>(), 0, 0, 0, 0, NULL, pos, std::vector<char>(), 0, 0, { 0, 0 } };
                readers.push_back(reader);
            }
        }
        if (files[node] != NULL && readers.size() == nodeReaders) {
            if (fclose(files[node]) != 0) {
                Debug(Debug::ERROR) << "Cannot close " << prefix << "." << node << "\n";
                EXIT(EXIT_FAILURE);
            }
            files[node] = NULL;
        }
    }

    std::map<std::string, std::vector<std::pair<char *, size_t> > >::iterator own = ownExchangeRecords.find(prefix);
    if (own != ownExchangeRecords.end()) {
        for (size_t i = 0; i < own->second.size(); i++) {
            ExchangeReader reader = { NULL, std::string(), 0, own->second[i].second, std::vector<char>(), 0, 0, 0, 0, own->second[i].first, 0, std::vector<char>(), 0, 0, { 0, 0 } };
            readers.push_back(reader);
        }
        ownExchangeRecords.erase(own);
    }
}

static size_t getUnreadSize(const MMseqsNode::ExchangeReader &reader) {
    return reader.end - reader.pos + reader.encodedEnd - reader.encodedPos;
}

static const char *getReaderData(const MMseqsNode::ExchangeReader &reader) {
    return (reader.ownRecords != NULL) ? reader.ownRecords : reader.buffer.data();
}

static const size_t EXCHANGE_BUFFER_SIZE = 1024 * 1024;

static void fillExchangeReader(MMseqsNode::ExchangeReader &reader, size_t size, size_t bufferSize, bool isEncoded = false) {
    if (reader.ownRecords != NULL) {
        reader.bufferEnd = std::max(reader.bufferEnd, std::min(reader.end, reader.bufferPos + std::max(size, bufferSize)));
        reader.pos = reader.bufferEnd;
        return;
    }
    if (reader.bufferEnd - reader.bufferPos >= size || getUnreadSize(reader) == 0) {
        return;
    }
    size_t unusedSize = isEncoded ? reader.encodedEnd - reader.encodedPos : reader.bufferEnd - reader.bufferPos;
    size_t punchEnd = (reader.pos - unusedSize) / FileUtil::PUNCH_HOLE_ALIGNMENT * FileUtil::PUNCH_HOLE_ALIGNMENT;
    if (punchEnd >= reader.punchEnd + 1024 * 1024 * 1024) {
        FileUtil::punchWholeBlocks(fileno(reader.file), reader.fileName, reader.punchEnd, punchEnd - reader.punchEnd);
        reader.punchEnd = punchEnd;
    }

    if (reader.bufferEnd > reader.bufferPos) {
        memmove(reader.buffer.data(), reader.buffer.data() + reader.bufferPos, reader.bufferEnd - reader.bufferPos);
    }
    reader.bufferEnd -= reader.bufferPos;
    reader.recordEnd -= std::min(reader.recordEnd, reader.bufferPos);
    reader.lastRecord -= std::min(reader.lastRecord, reader.bufferPos);
    reader.bufferPos = 0;
    if (reader.encodedPos > 0) {
        memmove(reader.encoded.data(), reader.encoded.data() + reader.encodedPos, reader.encodedEnd - reader.encodedPos);
    }
    reader.encodedEnd -= reader.encodedPos;
    reader.encodedPos = 0;

    std::vector<char> &data = isEncoded ? reader.encoded : reader.buffer;
    size_t &dataEnd = isEncoded ? reader.encodedEnd : reader.bufferEnd;
    size_t readerBufferSize = std::min(std::max(size, bufferSize), dataEnd + reader.end - reader.pos);
    if (data.size() < readerBufferSize) {
        data.resize(readerBufferSize);
    }

    size_t readTotal = std::min(data.size() - dataEnd, reader.end - reader.pos);
    size_t readCount = (readTotal + BatchReader::MAX_READ_REQUEST_SIZE - 1) / BatchReader::MAX_READ_REQUEST_SIZE;
#pragma omp parallel for schedule(dynamic, 1) if (omp_in_parallel() == 0)
    for (size_t i = 0; i < readCount; i++) {
        size_t readOffset = i * BatchReader::MAX_READ_REQUEST_SIZE;
        FileUtil::preadAll(fileno(reader.file), reader.fileName.c_str(), data.data() + dataEnd + readOffset,
                           std::min(BatchReader::MAX_READ_REQUEST_SIZE, readTotal - readOffset), reader.pos + readOffset);
    }
    reader.pos += readTotal;
    dataEnd += readTotal;
}

static void decodeExchangeReader(MMseqsNode::ExchangeReader &reader, size_t size, bool isClusterPair, bool byMember) {
    size_t headerSize = sizeof(ClusterPair) + (isClusterPair ? 0 : sizeof(unsigned int));
    const char *end = reader.encoded.data() + reader.encodedEnd;
    while (reader.bufferEnd - reader.bufferPos < size && reader.encodedPos < reader.encodedEnd) {
        const char *data = reader.encoded.data() + reader.encodedPos;
        ClusterPair previous = reader.previous;
        if (*data == 0) {
            previous.repKey = 0;
            previous.memberKey = 0;
            data++;
        }
        uint64_t keyDelta;
        uint64_t otherKeyDelta;
        uint64_t length = 0;
        if ((data = Util::getVarint(data, end, keyDelta)) == NULL || (data = Util::getVarint(data, end, otherKeyDelta)) == NULL
            || (isClusterPair == false && ((data = Util::getVarint(data, end, length)) == NULL || static_cast<size_t>(end - data) < length))) {
            break;
        }
        DBKeyType previousKey = byMember ? previous.memberKey : previous.repKey;
        DBKeyType key = previousKey + keyDelta - 1;
        DBKeyType otherKey = ((key == previousKey) ? (byMember ? previous.repKey : previous.memberKey) : key) + ((otherKeyDelta >> 1) ^ (0 - (otherKeyDelta & 1)));
        ClusterPair pair = { byMember ? otherKey : key, byMember ? key : otherKey };
        if (reader.buffer.size() < reader.bufferEnd + headerSize + length) {
            reader.buffer.resize(std::max(reader.bufferEnd + headerSize + length, std::min(2 * reader.buffer.size(), reader.bufferPos + size + headerSize)));
        }
        char *record = reader.buffer.data() + reader.bufferEnd;
        memcpy(record, &pair, sizeof(ClusterPair));
        if (isClusterPair == false) {
            unsigned int recordLength = static_cast<unsigned int>(length);
            memcpy(record + sizeof(ClusterPair), &recordLength, sizeof(unsigned int));
            memcpy(record + headerSize, data, length);
            data += length;
        }
        reader.bufferEnd += headerSize + length;
        reader.previous = pair;
        reader.encodedPos = data - reader.encoded.data();
    }
    if (reader.bufferEnd - reader.bufferPos < size && reader.encodedPos < reader.encodedEnd && reader.pos == reader.end) {
        Debug(Debug::ERROR) << "Cannot read " << reader.fileName << ": its last record is cut off\n";
        EXIT(EXIT_FAILURE);
    }
}

static void releaseExchangeReader(MMseqsNode::ExchangeReader &reader) {
    if (getUnreadSize(reader) == 0 && reader.bufferEnd > 0 && reader.bufferPos == reader.bufferEnd) {
        if (reader.ownRecords != NULL) {
            Util::releasePages(reader.ownRecords, reader.end);
            free(reader.ownRecords);
            reader.ownRecords = NULL;
        } else {
            FileUtil::punchWholeBlocks(fileno(reader.file), reader.fileName, reader.punchEnd, reader.end - reader.punchEnd);
            std::vector<char>().swap(reader.buffer);
            std::vector<char>().swap(reader.encoded);
        }
        reader.bufferPos = 0;
        reader.bufferEnd = 0;
        reader.recordEnd = 0;
        reader.lastRecord = 0;
    }
}

size_t MMseqsNode::readExchangeRecordsUpTo(std::vector<ExchangeReader> &readers, size_t bufferMemory, size_t (*getRecordSize)(const char *, size_t),
                                           bool (*compare)(const ClusterPair &, const ClusterPair &), const ClusterPair &last,
                                           std::vector<char> &records, std::vector<size_t> *recordOffsets, const std::string &prefix) {
    size_t bufferSize = std::max(EXCHANGE_BUFFER_SIZE, bufferMemory / 2 / std::max((size_t) 1, readers.size()));
    size_t threads = static_cast<size_t>(Parameters::getInstance().threads);
    bool isClusterPair = getRecordSize == NULL;
    bool byMember = compare == ClusterPair::compareByMember;
    std::vector<char> needsRead(readers.size());
    for (size_t i = 0; i < readers.size(); i++) {
        const ExchangeReader &reader = readers[i];
        needsRead[i] = getUnreadSize(reader) > 0 && (reader.bufferEnd - reader.bufferPos < bufferSize / 2 || reader.recordEnd == reader.bufferPos);
    }

#pragma omp parallel for schedule(dynamic, 1) if (readers.size() >= threads)
    for (size_t i = 0; i < readers.size(); i++) {
        if (needsRead[i]) {
            fillExchangeReader(readers[i], bufferSize, bufferSize, true);
        }
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < readers.size(); i++) {
        ExchangeReader &reader = readers[i];
        if (needsRead[i] == false) {
            continue;
        }
        for (size_t fillSize = bufferSize; ; fillSize *= 2) {
            fillExchangeReader(reader, fillSize, fillSize, true);
            decodeExchangeReader(reader, fillSize, isClusterPair, byMember);
            const char *data = getReaderData(reader);
            if (isClusterPair && reader.bufferEnd - reader.recordEnd >= sizeof(ClusterPair)) {
                reader.recordEnd += (reader.bufferEnd - reader.recordEnd) / sizeof(ClusterPair) * sizeof(ClusterPair);
                reader.lastRecord = reader.recordEnd - sizeof(ClusterPair);
            }
            for (size_t size; isClusterPair == false && (size = getRecordSize(data + reader.recordEnd, reader.bufferEnd - reader.recordEnd)) > 0; reader.recordEnd += size) {
                reader.lastRecord = reader.recordEnd;
            }
            if (reader.recordEnd > reader.bufferPos || getUnreadSize(reader) == 0) {
                break;
            }
        }
        if (getUnreadSize(reader) == 0 && reader.recordEnd != reader.bufferEnd) {
            Debug(Debug::ERROR) << "Cannot read " << prefix << ": its last record is cut off\n";
            EXIT(EXIT_FAILURE);
        }
    }

    ClusterPair lastRead = last;
    for (size_t i = 0; i < readers.size(); i++) {
        if (getUnreadSize(readers[i]) > 0) {
            ClusterPair readerLast;
            memcpy(&readerLast, getReaderData(readers[i]) + readers[i].lastRecord, sizeof(ClusterPair));
            if (compare(readerLast, lastRead)) {
                lastRead = readerLast;
            }
        }
    }

    std::vector<size_t> readerEnds(readers.size());
    std::vector<size_t> readerByteOffsets(readers.size() + 1, 0);
    std::vector<size_t> readerRecordOffsets(readers.size() + 1, 0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < readers.size(); i++) {
        const ExchangeReader &reader = readers[i];
        const char *data = getReaderData(reader);
        size_t pos = reader.bufferPos;
        size_t recordCount = 0;
        if (isClusterPair) {
            const ClusterPair *pairs = (const ClusterPair *) (data + reader.bufferPos);
            recordCount = std::upper_bound(pairs, pairs + (reader.recordEnd - reader.bufferPos) / sizeof(ClusterPair), lastRead, compare) - pairs;
            pos += recordCount * sizeof(ClusterPair);
        }
        for (ClusterPair pair; isClusterPair == false && pos < reader.recordEnd; pos += getRecordSize(data + pos, reader.recordEnd - pos), recordCount++) {
            memcpy(&pair, data + pos, sizeof(ClusterPair));
            if (compare(lastRead, pair)) {
                break;
            }
        }
        readerEnds[i] = pos;
        readerByteOffsets[i + 1] = pos - reader.bufferPos;
        readerRecordOffsets[i + 1] = recordCount;
    }

    for (size_t i = 0; i < readers.size(); i++) {
        readerByteOffsets[i + 1] += readerByteOffsets[i];
        readerRecordOffsets[i + 1] += readerRecordOffsets[i];
    }
    if (records.size() < readerByteOffsets.back()) {
        records.resize(readerByteOffsets.back());
    }
    if (recordOffsets != NULL) {
        recordOffsets->resize(readerRecordOffsets.back() + 1);
        recordOffsets->back() = readerByteOffsets.back();
    }

    size_t copySize = std::max(EXCHANGE_BUFFER_SIZE, readerByteOffsets.back() / threads + 1);
    size_t copyCount = (readerByteOffsets.back() + copySize - 1) / copySize;
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t threadCopy = 0; threadCopy < copyCount; threadCopy++) {
        size_t copyBegin = threadCopy * copySize;
        size_t copyEnd = std::min(readerByteOffsets.back(), copyBegin + copySize);
        for (size_t i = std::upper_bound(readerByteOffsets.begin(), readerByteOffsets.end(), copyBegin) - readerByteOffsets.begin() - 1; i < readers.size() && readerByteOffsets[i] < copyEnd; i++) {
            size_t from = std::max(copyBegin, readerByteOffsets[i]);
            size_t to = std::min(copyEnd, readerByteOffsets[i + 1]);
            memcpy(records.data() + from, getReaderData(readers[i]) + readers[i].bufferPos + (from - readerByteOffsets[i]), to - from);
        }
    }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < readers.size(); i++) {
        ExchangeReader &reader = readers[i];
        if (recordOffsets != NULL) {
            size_t pos = readerByteOffsets[i];
            for (size_t record = readerRecordOffsets[i]; record < readerRecordOffsets[i + 1]; record++) {
                (*recordOffsets)[record] = pos;
                pos += isClusterPair ? sizeof(ClusterPair) : getRecordSize(records.data() + pos, readerByteOffsets[i + 1] - pos);
            }
        }
        reader.bufferPos = readerEnds[i];
        releaseExchangeReader(reader);
    }
    return readerRecordOffsets.back();
}

static bool isLongerLength(const std::pair<size_t, size_t> &bin, size_t length) {
    return bin.first > length;
}

size_t MMseqsNode::readExchangeCompressedBlocks(std::vector<ExchangeReader> &readers, const std::vector<std::vector<std::pair<size_t, size_t> > > &readerLengthOffsets, size_t bufferMemory, size_t maxCompressedBlockSize,
                                                size_t bufferBegin, size_t bufferEnd, char *buffer, std::vector<std::pair<size_t, size_t> > *compressedBlocks, const std::string &prefix) {
    if (readers.empty()) {
        return SIZE_MAX;
    }
    size_t bufferSize = std::max(4 * sizeof(uint64_t) + maxCompressedBlockSize, bufferMemory / readers.size());
    size_t nextOffset = SIZE_MAX;
#pragma omp parallel reduction(min:nextOffset)
    {
        std::vector<std::pair<size_t, size_t> > threadBlocks;
        ZSTD_DCtx *dctx = ZSTD_createDCtx();
        if (dctx == NULL) {
            Debug(Debug::ERROR) << "ZSTD_createDCtx() error\n";
            EXIT(EXIT_FAILURE);
        }
#pragma omp for schedule(dynamic, 1) nowait
        for (size_t i = 0; i < readers.size(); i++) {
            ExchangeReader &reader = readers[i];
            // consecutive blocks mostly share their length
            std::vector<std::pair<size_t, size_t> >::const_iterator lengthOffset = readerLengthOffsets[i].end();
            uint64_t blockHeader[4];
            for (;;) {
                fillExchangeReader(reader, sizeof(blockHeader), bufferSize);
                if (reader.bufferEnd - reader.bufferPos < sizeof(blockHeader)) {
                    break;
                }
                memcpy(blockHeader, getReaderData(reader) + reader.bufferPos, sizeof(blockHeader));
                if (lengthOffset == readerLengthOffsets[i].end() || lengthOffset->first != blockHeader[0]) {
                    lengthOffset = std::lower_bound(readerLengthOffsets[i].begin(), readerLengthOffsets[i].end(), blockHeader[0], isLongerLength);
                }
                size_t offset = lengthOffset->second + blockHeader[1];
                if (offset >= bufferEnd) {
                    nextOffset = std::min(nextOffset, offset);
                    break;
                }
                fillExchangeReader(reader, sizeof(blockHeader) + blockHeader[3], bufferSize);
                if (reader.bufferEnd - reader.bufferPos < sizeof(blockHeader) + blockHeader[3]) {
                    Debug(Debug::ERROR) << "Cannot read " << prefix << ": its last record is cut off\n";
                    EXIT(EXIT_FAILURE);
                }
                const char *data = getReaderData(reader) + reader.bufferPos + sizeof(blockHeader);
                if (blockHeader[3] == blockHeader[2]) {
                    memcpy(buffer + (offset - bufferBegin), data, blockHeader[2]);
                } else if (ZSTD_decompressDCtx(dctx, buffer + (offset - bufferBegin), blockHeader[2], data, blockHeader[3]) != blockHeader[2]) {
                    Debug(Debug::ERROR) << "Cannot decompress a record of " << prefix << "\n";
                    EXIT(EXIT_FAILURE);
                }
                if (compressedBlocks != NULL) {
                    threadBlocks.push_back(std::make_pair(offset, blockHeader[2]));
                }
                reader.bufferPos += sizeof(blockHeader) + blockHeader[3];
            }
            releaseExchangeReader(reader);
        }
        ZSTD_freeDCtx(dctx);
        if (compressedBlocks != NULL) {
#pragma omp critical
            compressedBlocks->insert(compressedBlocks->end(), threadBlocks.begin(), threadBlocks.end());
        }
    }
    return nextOffset;
}

void MMseqsNode::closeExchangeFiles(std::vector<FILE *> &files, const std::string &prefix) {
    for (size_t node = 0; node < files.size(); node++) {
        if (files[node] != NULL && fclose(files[node]) != 0) {
            Debug(Debug::ERROR) << "Cannot close " << prefix << "." << node << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

static const size_t BALANCE_BINS_PER_NODE = 1024;

static size_t getBinKey(size_t keyEnd, size_t bin) {
    size_t binCount = BALANCE_BINS_PER_NODE * MMseqsNode::nodeCount;
    return keyEnd / binCount * bin + keyEnd % binCount * bin / binCount;
}

static void addBinOffsets(const ClusterPair *pairs, size_t pairCount, bool (*compare)(const ClusterPair &, const ClusterPair &), size_t keyEnd, std::vector<size_t> &binOffsets) {
    size_t binCount = BALANCE_BINS_PER_NODE * MMseqsNode::nodeCount;
    size_t flushBegin = binOffsets.size();
    binOffsets.resize(flushBegin + binCount + 1);
#pragma omp parallel for schedule(static)
    for (size_t bin = 0; bin < binCount; bin++) {
        DBKeyType binKey = static_cast<DBKeyType>(getBinKey(keyEnd, bin));
        ClusterPair binFirstPair = { binKey, binKey };
        binOffsets[flushBegin + bin] = std::lower_bound(pairs, pairs + pairCount, binFirstPair, compare) - pairs;
    }
    binOffsets[flushBegin + binCount] = pairCount;
}

// 0 resets, else key delta + 1 and zigzag delta
void MMseqsNode::encodeExchangeRecords(const char *records, std::vector<size_t> &threadOffsets, std::vector<size_t> &cutOffsets, size_t skipBegin, size_t skipEnd,
                                       bool isClusterPair, bool (*compare)(const ClusterPair &, const ClusterPair &), std::vector<std::vector<char> > &threadRecords) {
    bool byMember = compare == ClusterPair::compareByMember;
    size_t headerSize = sizeof(ClusterPair) + (isClusterPair ? 0 : sizeof(unsigned int));
    size_t threads = threadOffsets.size() - 1;
    threadRecords.resize(threads);
    std::vector<size_t> cutEncodedOffsets(cutOffsets.size(), 0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t thread = 0; thread < threads; thread++) {
        std::vector<char> &encoded = threadRecords[thread];
        size_t encodedSize = 0;
        size_t cut = std::upper_bound(cutOffsets.begin(), cutOffsets.end(), threadOffsets[thread]) - cutOffsets.begin();
        ClusterPair previous = { 0, 0 };
        bool isDeltaReset = true;
        for (size_t pos = threadOffsets[thread]; pos < threadOffsets[thread + 1];) {
            for (; cut < cutOffsets.size() && cutOffsets[cut] <= pos; cut++) {
                cutEncodedOffsets[cut] = encodedSize;
                isDeltaReset = true;
            }
            if (pos >= skipBegin && pos < skipEnd) {
                pos = skipEnd;
                isDeltaReset = true;
                continue;
            }
            ClusterPair pair;
            memcpy(&pair, records + pos, sizeof(ClusterPair));
            unsigned int length = 0;
            if (isClusterPair == false) {
                memcpy(&length, records + pos + sizeof(ClusterPair), sizeof(unsigned int));
            }
            // reset byte and three varints at most
            size_t maxSize = 31 + length;
            if (encoded.size() < encodedSize + maxSize) {
                encoded.resize(std::max(2 * encoded.size(), encodedSize + maxSize));
            }
            char *data = encoded.data() + encodedSize;
            if (isDeltaReset) {
                previous.repKey = 0;
                previous.memberKey = 0;
                *data++ = 0;
                isDeltaReset = false;
            }
            DBKeyType key = byMember ? pair.memberKey : pair.repKey;
            DBKeyType otherKey = byMember ? pair.repKey : pair.memberKey;
            DBKeyType previousKey = byMember ? previous.memberKey : previous.repKey;
            uint64_t otherKeyDelta = static_cast<uint64_t>(otherKey) - ((key == previousKey) ? (byMember ? previous.repKey : previous.memberKey) : key);
            data += Util::putVarint(data, static_cast<uint64_t>(key) - previousKey + 1);
            data += Util::putVarint(data, (otherKeyDelta << 1) ^ (0 - (otherKeyDelta >> 63)));
            if (isClusterPair == false) {
                data += Util::putVarint(data, length);
                memcpy(data, records + pos + headerSize, length);
                data += length;
            }
            encodedSize = data - encoded.data();
            previous = pair;
            pos += headerSize + length;
        }
        encoded.resize(encodedSize);
    }

    std::vector<size_t> recordThreadOffsets(threadOffsets);
    threadOffsets[0] = 0;
    for (size_t thread = 0; thread < threads; thread++) {
        threadOffsets[thread + 1] = threadOffsets[thread] + threadRecords[thread].size();
    }
    for (size_t i = 0; i < cutOffsets.size(); i++) {
        size_t thread = std::upper_bound(recordThreadOffsets.begin(), recordThreadOffsets.end(), cutOffsets[i]) - recordThreadOffsets.begin() - 1;
        cutOffsets[i] = threadOffsets[thread] + ((recordThreadOffsets[thread] == cutOffsets[i]) ? 0 : cutEncodedOffsets[i]);
    }
}

static void writeEncodedPairs(const ClusterPair *pairs, size_t pairCount, std::vector<size_t> &cutOffsets, size_t skipBegin, size_t skipEnd, bool (*compare)(const ClusterPair &, const ClusterPair &),
                              FILE *file, const std::string &fileName, std::vector<size_t> &threadOffsets) {
    int threads = Parameters::getInstance().threads;
    threadOffsets.resize(threads + 1);
    for (int thread = 0; thread <= threads; thread++) {
        threadOffsets[thread] = pairCount * thread / threads * sizeof(ClusterPair);
    }
    std::vector<std::vector<char> > threadRecords;
    MMseqsNode::encodeExchangeRecords((const char *) pairs, threadOffsets, cutOffsets, skipBegin, skipEnd, true, compare, threadRecords);
    for (int thread = 0; thread < threads; thread++) {
        if (fwrite(threadRecords[thread].data(), 1, threadRecords[thread].size(), file) != threadRecords[thread].size()) {
            Debug(Debug::ERROR) << "Cannot write " << fileName << ". Please check the free disk space\n";
            EXIT(EXIT_FAILURE);
        }
    }
}

static size_t writePairs(ClusterPair *pairs, size_t pairCount, bool (*compare)(const ClusterPair &, const ClusterPair &), const std::vector<size_t> &nodeKeyOffsets,
                         FILE *file, const std::string &fileName, std::vector<size_t> &indexData, size_t &writtenSize, size_t ownPairLimit) {
    std::vector<size_t> nodeOffsets(MMseqsNode::nodeCount + 1, pairCount * sizeof(ClusterPair));
    for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
        ClusterPair nodeFirstPair = { static_cast<DBKeyType>(nodeKeyOffsets[node]), static_cast<DBKeyType>(nodeKeyOffsets[node]) };
        nodeOffsets[node] = (std::lower_bound(pairs, pairs + pairCount, nodeFirstPair, compare) - pairs) * sizeof(ClusterPair);
    }

    size_t ownBegin = nodeOffsets[MMseqsNode::rank] / sizeof(ClusterPair);
    size_t ownEnd = ownBegin + std::min(nodeOffsets[MMseqsNode::rank + 1] / sizeof(ClusterPair) - ownBegin, ownPairLimit);
    std::vector<size_t> threadOffsets;
    writeEncodedPairs(pairs, pairCount, nodeOffsets, ownBegin * sizeof(ClusterPair), ownEnd * sizeof(ClusterPair), compare, file, fileName, threadOffsets);
    if (ownBegin > 0) {
        memmove(pairs, pairs + ownBegin, (ownEnd - ownBegin) * sizeof(ClusterPair));
    }
    // one index line per thread group
    size_t threads = threadOffsets.size() - 1;
    size_t lineCount = std::max((size_t) 1, threads / MMseqsNode::nodeCount);
    for (size_t line = 0; line < lineCount; line++) {
        MMseqsNode::addExchangeFlush(indexData, writtenSize, nodeOffsets, threadOffsets[threads * line / lineCount], threadOffsets[threads * (line + 1) / lineCount]);
    }
    return ownEnd - ownBegin;
}

MMseqsNode::ClusterPairWriter::ClusterPairWriter(const std::string &exchange, size_t pairCapacity, bool (*compare)(const ClusterPair &, const ClusterPair &), const std::vector<size_t> &nodeKeyOffsets,
                                                 std::vector<size_t> *balancedKeyOffsets)
    : exchange(exchange), fileName(exchange + "." + SSTR(rank)), file(FileUtil::openAndDelete(fileName.c_str(), "w")), pairs(static_cast<ClusterPair *>(malloc(pairCapacity * sizeof(ClusterPair)))),
      pairCapacity(pairCapacity), pairCount(0), compare(compare), nodeKeyOffsets(nodeKeyOffsets), balancedKeyOffsets(balancedKeyOffsets), writtenSize(0), keptPairCount(0) {
    Util::checkAllocation(pairs, "Can not allocate pairs memory in ClusterPairWriter");
}

MMseqsNode::ClusterPairWriter::~ClusterPairWriter() {
    free(pairs);
}

void MMseqsNode::ClusterPairWriter::flush() {
    SORT_PARALLEL(pairs, pairs + pairCount, compare);
    if (balancedKeyOffsets != NULL) {
        addBinOffsets(pairs, pairCount, compare, nodeKeyOffsets[nodeCount], binOffsets);
        // each bin decodes on its own
        std::vector<size_t> binCutOffsets(binOffsets.end() - BALANCE_BINS_PER_NODE * nodeCount - 1, binOffsets.end());
        for (size_t bin = 0; bin < binCutOffsets.size(); bin++) {
            binCutOffsets[bin] *= sizeof(ClusterPair);
        }
        std::vector<size_t> threadOffsets;
        writeEncodedPairs(pairs, pairCount, binCutOffsets, 0, 0, compare, file, fileName, threadOffsets);
        binByteOffsets.insert(binByteOffsets.end(), binCutOffsets.begin(), binCutOffsets.end());
        pairCount = 0;
        return;
    }

    size_t ownPairCount = writePairs(pairs, pairCount, compare, nodeKeyOffsets, file, fileName, indexData, writtenSize, pairCapacity - keptPairCount);
    if (ownPairCount > 0) {
        ClusterPair *ownPairs = static_cast<ClusterPair *>(malloc(ownPairCount * sizeof(ClusterPair)));
        Util::checkAllocation(ownPairs, "Can not allocate own pairs memory in ClusterPairWriter");
        memcpy(ownPairs, pairs, ownPairCount * sizeof(ClusterPair));
        keepOwnExchangeRecords(exchange, (char *) ownPairs, ownPairCount * sizeof(ClusterPair));
        keptPairCount += ownPairCount;
    }
    pairCount = 0;
}

std::string MMseqsNode::ClusterPairWriter::close(const uint64_t *singletonBits, size_t firstKey, size_t keyCount) {
    SORT_PARALLEL(pairs, pairs + pairCount, compare);
    if (balancedKeyOffsets != NULL) {
        addBinOffsets(pairs, pairCount, compare, nodeKeyOffsets[nodeCount], binOffsets);
        size_t binCount = BALANCE_BINS_PER_NODE * nodeCount;
        size_t keyEnd = nodeKeyOffsets[nodeCount];
        std::vector<uint64_t> binLines(binCount, 0);
#pragma omp parallel for schedule(static)
        for (size_t bin = 0; bin < binCount; bin++) {
            for (size_t binOffset = bin; binOffset < binOffsets.size(); binOffset += binCount + 1) {
                binLines[bin] += binOffsets[binOffset + 1] - binOffsets[binOffset];
            }
            size_t from = std::max(firstKey, getBinKey(keyEnd, bin));
            size_t to = std::min(firstKey + keyCount, getBinKey(keyEnd, bin + 1));
            if (singletonBits != NULL && from < to) {
                binLines[bin] += Util::countSetBits(singletonBits, from - firstKey, to - firstKey);
            }
        }

        std::string binFile = exchange + ".bins";
        publishRunFile(binFile + "." + SSTR(rank), std::string((const char *) binLines.data(), binCount * sizeof(uint64_t)));
        std::vector<uint64_t> nodeBinOffsets(nodeCount + 1, binCount);
        if (isMaster()) {
            std::string nodeBinLines = gatherRunFiles(binFile + ".");
            std::fill(binLines.begin(), binLines.end(), 0);
            for (size_t i = 0; i < nodeCount * binCount; i++) {
                uint64_t lineCount;
                memcpy(&lineCount, nodeBinLines.data() + i * sizeof(uint64_t), sizeof(uint64_t));
                binLines[i % binCount] += lineCount;
            }
            uint64_t totalLines = 0;
            for (size_t bin = 0; bin < binCount; bin++) {
                totalLines += binLines[bin];
            }
            nodeBinOffsets[0] = 0;
            size_t bin = 0;
            uint64_t linesBefore = 0;
            for (size_t node = 1; node < nodeCount; node++) {
                while (linesBefore * nodeCount < totalLines * node) {
                    linesBefore += binLines[bin++];
                }
                nodeBinOffsets[node] = bin;
            }
            publishRunFile(binFile, std::string((const char *) nodeBinOffsets.data(), nodeBinOffsets.size() * sizeof(uint64_t)));
        }

        std::string cutOffsets = waitForRunFile(binFile);
        removeOnceRead(binFile);
        memcpy(nodeBinOffsets.data(), cutOffsets.data(), nodeBinOffsets.size() * sizeof(uint64_t));
        balancedKeyOffsets->resize(nodeCount + 1);
        for (size_t node = 0; node <= nodeCount; node++) {
            (*balancedKeyOffsets)[node] = getBinKey(keyEnd, nodeBinOffsets[node]);
        }

        std::vector<size_t> nodeOffsets(nodeCount + 1);
        size_t lineCount = std::max((size_t) 1, static_cast<size_t>(Parameters::getInstance().threads) / nodeCount);
        for (size_t flushBegin = 0; flushBegin < binByteOffsets.size(); flushBegin += binCount + 1) {
            for (size_t node = 0; node <= nodeCount; node++) {
                nodeOffsets[node] = binByteOffsets[flushBegin + nodeBinOffsets[node]];
            }
            for (size_t line = 0; line < lineCount; line++) {
                addExchangeFlush(indexData, writtenSize, nodeOffsets, binByteOffsets[flushBegin + binCount * line / lineCount], binByteOffsets[flushBegin + binCount * (line + 1) / lineCount]);
            }
        }
        std::vector<size_t>().swap(binOffsets);
        std::vector<size_t>().swap(binByteOffsets);
    }

    size_t ownPairCount = 0;
    if (pairCount > 0) {
        ownPairCount = writePairs(pairs, pairCount, compare, (balancedKeyOffsets != NULL) ? *balancedKeyOffsets : nodeKeyOffsets, file, fileName, indexData, writtenSize, pairCapacity - keptPairCount);
        pairCount = 0;
    }
    if (ownPairCount > 0) {
        pairs = static_cast<ClusterPair *>(realloc(pairs, ownPairCount * sizeof(ClusterPair)));
        Util::checkAllocation(pairs, "Can not shrink pairs memory in ClusterPairWriter");
        keepOwnExchangeRecords(exchange, (char *) pairs, ownPairCount * sizeof(ClusterPair));
    } else {
        Util::releasePages(pairs, pairCapacity * sizeof(ClusterPair));
        free(pairs);
    }
    pairs = NULL;
    return closeExchange(file, fileName, exchange + ".index", indexData);
}

static const size_t CLUSTER_SPLIT_MEMORY_DIVISOR = 16;
static const size_t RECEIVED_MEMORY_DIVISOR = 64;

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

static bool readEntryKeys(DBReader<DBKeyType> &cluDb, DBReader<DBKeyType>::Index &entry, size_t memoryLimit, std::vector<char> &buffer, std::vector<DBKeyType> &keys) {
    buffer.resize(std::min(memoryLimit / CLUSTER_SPLIT_MEMORY_DIVISOR, BatchReader::MAX_INFLIGHT_READ_SIZE));
    // without the trailing '\0'
    size_t size = std::min(buffer.size() - 1, entry.length - 1);
    if (size == 0) {
        std::vector<char>().swap(buffer);
        return false;
    }
    cluDb.readData(entry.offset, size, buffer.data());
    size_t keySize = size;
    while (buffer[keySize - 1] != '\n') {
        keySize--;
    }
    buffer[keySize] = '\0';
    keys.clear();
    char keyBuffer[255];
    for (char *data = buffer.data(); *data != '\0'; data = Util::skipLine(data)) {
        Util::parseKey(data, keyBuffer);
        keys.push_back(Util::fast_atoi<DBKeyType>(keyBuffer));
    }
    entry.offset += keySize;
    entry.length -= keySize;
    return true;
}

// members with an entry have repKey DB_KEY_INVALID
static void sendMembersWithoutEntry(MMseqsNode::ClusterPairWriter &pairWriter, const ClusterPair *pairs, size_t pairCount, uint64_t *representativeBits, size_t firstKey) {
    for (size_t i = 0; i < pairCount; i++) {
        if (pairs[i].repKey != DB_KEY_INVALID) {
            pairWriter.add(pairs[i].repKey, pairs[i].memberKey);
            representativeBits[(pairs[i].memberKey - firstKey) / 64] &= ~(1ULL << ((pairs[i].memberKey - firstKey) % 64));
        }
    }
}

// empty if its first entry is larger than splitSize
size_t MMseqsNode::findSplitEnd(DBReader<DBKeyType> &cluDb, size_t splitBegin, size_t splitOffset, size_t splitSize, size_t splitEntries, size_t entryEnd) {
    size_t sizeEnd = (splitOffset + splitSize >= cluDb.getDataSize()) ? cluDb.getSize() : cluDb.findEntryByOffset(splitOffset + splitSize + 1) - 1;
    return std::min(std::min(sizeEnd, splitBegin + splitEntries), entryEnd);
}

// halve until the names and two words per key fit in splitSize
size_t MMseqsNode::findHeaderSplitEnd(DBReader<DBKeyType> &headers, size_t keyBegin, size_t keyEnd, size_t splitSize) {
    while (keyEnd - keyBegin > 1 && headers.getHeadersSize(keyBegin, keyEnd) + (keyEnd - keyBegin) * 2 * sizeof(uint64_t) > splitSize) {
        keyEnd = keyBegin + (keyEnd - keyBegin) / 2;
    }
    return keyEnd;
}

std::string MMseqsNode::sendClusterPairs(const std::string &clu, bool withRepresentative, bool (*compare)(const ClusterPair &, const ClusterPair &), const std::vector<size_t> &nodeKeyOffsets,
                                         const std::string &exchange, const std::string &receivedIndex, const std::string &receivedPrefix,
                                         uint64_t *representativeBits, const std::vector<size_t> &cluKeyOffsets, size_t firstKey, size_t keyCount,
                                         std::vector<size_t> *balancedKeyOffsets) {
    std::vector<ExchangeReader> receivedReaders;
    std::vector<FILE *> receivedFiles;
    if (receivedPrefix.empty() == false) {
        openExchange(receivedIndex, receivedPrefix, receivedReaders, receivedFiles);
    }

    size_t memoryLimit = Util::computeMemory(Parameters::getInstance().splitMemoryLimit);
    ClusterPairWriter pairWriter(exchange, memoryLimit / 4 / sizeof(ClusterPair), compare, nodeKeyOffsets, balancedKeyOffsets);

    std::vector<DBKeyType> repKeys;
    std::vector<size_t> pairOffsets;
    std::vector<char> received;
    std::vector<char> entryBuffer;
    std::vector<DBKeyType> streamedKeys;
    std::vector<size_t> cluNodes;
    for (size_t node = 0; node < nodeCount; node++) {
        if (cluKeyOffsets.empty() ? node == rank : std::max(firstKey, cluKeyOffsets[node]) < std::min(firstKey + keyCount, cluKeyOffsets[node + 1])) {
            cluNodes.push_back(node);
        }
    }
    PrintedProgress progress;
    for (size_t i = 0; i < cluNodes.size(); i++) {
        size_t node = cluNodes[i];
        DBReader<DBKeyType> cluDb((clu + "." + SSTR(node)).c_str(), (clu + ".index." + SSTR(node)).c_str(), Parameters::getInstance().threads,
                                  DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
        cluDb.open(DBReader<DBKeyType>::NOSORT);
        size_t entryBegin = cluKeyOffsets.empty() ? 0 : cluDb.findEntryByKey(firstKey);
        size_t entryEnd = cluKeyOffsets.empty() ? cluDb.getSize() : cluDb.findEntryByKey(firstKey + keyCount);
        size_t splitSize = memoryLimit / CLUSTER_SPLIT_MEMORY_DIVISOR;
        size_t splitEntries = std::max((size_t) 1, memoryLimit / CLUSTER_SPLIT_MEMORY_DIVISOR / (2 * sizeof(uint64_t) + 2 * sizeof(size_t)));
        std::vector<DBKeyType> entryKeys;
        DBReader<DBKeyType>::Index streamedEntry;
        size_t splitOffset = (entryBegin < entryEnd) ? cluDb.getIndexEntry(entryBegin).offset : 0;
        for (size_t splitBegin = entryBegin, splitEnd = findSplitEnd(cluDb, entryBegin, splitOffset, splitSize, splitEntries, entryEnd), nextSplitEnd; splitBegin < entryEnd; splitBegin = splitEnd, splitEnd = nextSplitEnd) {
            printProgress(progress, 0, i * (entryEnd - entryBegin) + splitBegin - entryBegin, cluNodes.size() * (entryEnd - entryBegin));
            bool isStreamed = splitEnd == splitBegin;
            if (isStreamed) {
                streamedEntry = cluDb.getIndexEntry(splitBegin);
                entryKeys.assign(1, streamedEntry.id);
                splitOffset += streamedEntry.length;
                splitEnd++;
            } else {
                cluDb.loadData(splitBegin, splitEnd);
                entryKeys.resize(splitEnd - splitBegin);
#pragma omp parallel for schedule(static) reduction(+:splitOffset)
                for (size_t i = splitBegin; i < splitEnd; i++) {
                    entryKeys[i - splitBegin] = cluDb.getDbKey(i);
                    splitOffset += cluDb.getEntryLen(i);
                }
            }

            nextSplitEnd = findSplitEnd(cluDb, splitEnd, splitOffset, splitSize, splitEntries, entryEnd);
            if (nextSplitEnd > splitEnd) {
                cluDb.prefetchData(splitEnd, nextSplitEnd);
            }
            repKeys = entryKeys;
            if (representativeBits != NULL) {
                for (size_t i = 0; i < entryKeys.size(); i++) {
                    representativeBits[(entryKeys[i] - firstKey) / 64] &= ~(1ULL << ((entryKeys[i] - firstKey) % 64));
                }
            }

            ClusterPair splitLast = { entryKeys.back(), entryKeys.back() };
            size_t receivedCount;
            while ((receivedCount = readExchangeRecordsUpTo(receivedReaders, memoryLimit / RECEIVED_MEMORY_DIVISOR, NULL, ClusterPair::compareByMember, splitLast, received, NULL, receivedPrefix)) > 0) {
                ClusterPair *receivedPairs = (ClusterPair *) received.data();
                SORT_PARALLEL(receivedPairs, receivedPairs + receivedCount, ClusterPair::compareByMember);
#pragma omp parallel for schedule(static)
                for (size_t i = 0; i < receivedCount; i++) {
                    DBKeyType memberKey = receivedPairs[i].memberKey;
                    size_t entry = std::lower_bound(entryKeys.begin(), entryKeys.end(), memberKey) - entryKeys.begin();
                    bool isEntry = entry < entryKeys.size() && entryKeys[entry] == memberKey;
                    if (isEntry == false && representativeBits == NULL) {
                        Debug(Debug::ERROR) << "Key " << memberKey << " is not a representative of " << clu << "\n";
                        EXIT(EXIT_FAILURE);
                    }
                    if (isEntry) {
                        repKeys[entry] = receivedPairs[i].repKey;
                        receivedPairs[i].repKey = DB_KEY_INVALID;
                    }
                }
                if (representativeBits != NULL) {
                    sendMembersWithoutEntry(pairWriter, receivedPairs, receivedCount, representativeBits, firstKey);
                }
            }
            if (isStreamed) {
                while (readEntryKeys(cluDb, streamedEntry, memoryLimit, entryBuffer, streamedKeys)) {
                    for (size_t i = 0; i < streamedKeys.size(); i++) {
                        if (withRepresentative || streamedKeys[i] != entryKeys[0]) {
                            pairWriter.add(repKeys[0], streamedKeys[i]);
                        }
                    }
                }
                continue;
            }

            pairOffsets.resize(splitEnd - splitBegin + 1);
            pairOffsets[0] = 0;
#pragma omp parallel
            {
                unsigned int thread_idx = 0;
#ifdef OPENMP
                thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
#pragma omp for schedule(dynamic, 100)
                for (size_t i = splitBegin; i < splitEnd; i++) {
                    pairOffsets[i - splitBegin + 1] = Util::countLines(cluDb.getData(i, thread_idx), cluDb.getEntryLen(i)) - (withRepresentative ? 0 : 1);
                }
            }
            for (size_t i = 1; i < pairOffsets.size(); i++) {
                pairOffsets[i] += pairOffsets[i - 1];
            }
            for (size_t firstEntry = splitBegin; firstEntry < splitEnd;) {
                size_t firstPair = pairOffsets[firstEntry - splitBegin];
                size_t endEntry = splitBegin + (std::upper_bound(pairOffsets.begin() + (firstEntry - splitBegin) + 1, pairOffsets.end(),
                                                                       firstPair + pairWriter.pairCapacity - pairWriter.pairCount) - pairOffsets.begin()) - 1;
                if (endEntry == firstEntry) {
                    pairWriter.flush();
                    continue;
                }
#pragma omp parallel
                {
                    unsigned int thread_idx = 0;
#ifdef OPENMP
                    thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
                    char keyBuffer[255];
#pragma omp for schedule(dynamic, 100)
                    for (size_t i = firstEntry; i < endEntry; i++) {
                        DBKeyType entryKey = cluDb.getDbKey(i);
                        char *data = cluDb.getData(i, thread_idx);
                        size_t pairOffset = pairWriter.pairCount + pairOffsets[i - splitBegin] - firstPair;
                        while (*data != '\0') {
                            Util::parseKey(data, keyBuffer);
                            DBKeyType key = Util::fast_atoi<DBKeyType>(keyBuffer);
                            if (withRepresentative || key != entryKey) {
                                pairWriter.pairs[pairOffset].repKey = repKeys[i - splitBegin];
                                pairWriter.pairs[pairOffset].memberKey = key;
                                pairOffset++;
                            }
                            data = Util::skipLine(data);
                        }
                    }
                }
                pairWriter.pairCount += pairOffsets[endEntry - splitBegin] - firstPair;
                firstEntry = endEntry;
            }
        }
        cluDb.close();
    }
    printProgress(progress, 0, 1, 1);

    ClusterPair lastPair = { DB_KEY_INVALID, DB_KEY_INVALID };
    size_t receivedCount;
    while ((receivedCount = readExchangeRecordsUpTo(receivedReaders, memoryLimit / RECEIVED_MEMORY_DIVISOR, NULL, ClusterPair::compareByMember, lastPair, received, NULL, receivedPrefix)) > 0) {
        if (representativeBits == NULL) {
            Debug(Debug::ERROR) << "Key " << ((ClusterPair *) received.data())->memberKey << " is not a representative of " << clu << "\n";
            EXIT(EXIT_FAILURE);
        }
        sendMembersWithoutEntry(pairWriter, (ClusterPair *) received.data(), receivedCount, representativeBits, firstKey);
    }
    closeExchangeFiles(receivedFiles, receivedPrefix);
    if (balancedKeyOffsets != NULL && representativeBits != NULL) {
        writeKeyBits(exchange + ".bits." + SSTR(rank), representativeBits, firstKey, keyCount);
    }
    return pairWriter.close(representativeBits, firstKey, keyCount);
}

static void readKeyBits(int fd, const std::string &fileName, size_t fileOffset, size_t fileFirstKey, size_t from, size_t to, size_t firstKey, uint64_t *bits) {
    size_t firstWord = (from - fileFirstKey) / 64;
    std::vector<uint64_t> fileBits((to - 1 - fileFirstKey) / 64 + 1 - firstWord);
    FileUtil::preadAll(fd, fileName.c_str(), (char *) fileBits.data(), fileBits.size() * sizeof(uint64_t), fileOffset + firstWord * sizeof(uint64_t));
    for (size_t word = 0; word < fileBits.size(); word++) {
        size_t wordKey = fileFirstKey + (firstWord + word) * 64;
        uint64_t value = fileBits[word];
        value &= (wordKey < from) ? ~0ULL << (from - wordKey) : ~0ULL;
        value &= (to - wordKey < 64) ? (1ULL << (to - wordKey)) - 1 : ~0ULL;
        if (wordKey < firstKey) {
            value >>= firstKey - wordKey;
        }
        size_t bit = (wordKey < firstKey) ? 0 : wordKey - firstKey;
        bits[bit / 64] |= value << (bit % 64);
        if (bit % 64 != 0) {
            bits[bit / 64 + 1] |= value >> (64 - bit % 64);
        }
    }
}

uint64_t *MMseqsNode::readRepresentativeBits(const std::string &db, const std::vector<size_t> &fileKeyOffsets, size_t firstKey, size_t keyCount) {
    size_t words = (keyCount + 63) / 64 + 1;
    uint64_t *bits = new(std::nothrow) uint64_t[words];
    Util::checkAllocation(bits, "Can not allocate representative bit memory");
    memset(bits, 0, words * sizeof(uint64_t));
    for (size_t node = 0; node + 1 < fileKeyOffsets.size(); node++) {
        size_t from = std::max(firstKey, fileKeyOffsets[node]);
        size_t to = std::min(firstKey + keyCount, fileKeyOffsets[node + 1]);
        if (from >= to) {
            continue;
        }
        std::string bitsFile = db + ".bits." + SSTR(node);
        FILE *file = FileUtil::openSharedFile(bitsFile, "r");
        uint64_t keyRange[2];
        FileUtil::preadAll(fileno(file), bitsFile.c_str(), (char *) keyRange, sizeof(keyRange), 0);
        if (keyRange[0] > from || keyRange[0] + keyRange[1] < to) {
            Debug(Debug::ERROR) << bitsFile << " does not hold the keys " << from << " to " << to << ". Run all steps on the same number of nodes\n";
            EXIT(EXIT_FAILURE);
        }
        readKeyBits(fileno(file), bitsFile, sizeof(keyRange), keyRange[0], from, to, firstKey, bits);
        if (fclose(file) != 0) {
            Debug(Debug::ERROR) << "Cannot close " << bitsFile << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
    return bits;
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

std::vector<size_t> MMseqsNode::getClusterKeyOffsets(const std::string &barrierFile, const std::string &clu, size_t keyCount, const std::string &firstKeySource) {
    std::string cluIndex = firstKeySource.empty() ? clu + ".index." + SSTR(rank) : firstKeySource;
    FILE *handle = FileUtil::openSharedFile(cluIndex, "r");
    uint64_t firstPair[2];
    if (fread(firstPair, sizeof(uint64_t), 2, handle) != 2 || fclose(handle) != 0) {
        Debug(Debug::ERROR) << "Cannot read " << cluIndex << "\n";
        EXIT(EXIT_FAILURE);
    }
    std::string firstKeys = barrier(barrierFile, SSTR(firstPair[0]) + "\n");
    removeOnceRead(barrierFile);
    std::vector<size_t> offsets(nodeCount + 1, keyCount);
    char *line = (char *) firstKeys.c_str();
    for (size_t node = 0; node < nodeCount; node++, line = Util::skipLine(line)) {
        offsets[node] = Util::fast_atoi<size_t>(line);
    }
    for (size_t node = nodeCount; node > 0; node--) {
        offsets[node - 1] = std::min(offsets[node - 1], offsets[node]);
    }
    return offsets;
}

std::vector<size_t> MMseqsNode::getBalancedClusterKeyOffsets(const std::string &file, const std::string &clu, size_t keyCount) {
    if (isMaster()) {
        std::vector<size_t> partOffsets(nodeCount + 1, 0);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t node = 0; node < nodeCount; node++) {
            DBReader<DBKeyType> cluDb((clu + "." + SSTR(node)).c_str(), (clu + ".index." + SSTR(node)).c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
            cluDb.open(DBReader<DBKeyType>::NOSORT);
            partOffsets[node + 1] = cluDb.getDataSize();
            cluDb.close();
        }
        for (size_t node = 0; node < nodeCount; node++) {
            partOffsets[node + 1] += partOffsets[node];
        }

        std::vector<size_t> splitFirstKeys(nodeCount, keyCount);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t split = 1; split < nodeCount; split++) {
            size_t offset = partOffsets[nodeCount] * split / nodeCount;
            size_t node = std::upper_bound(partOffsets.begin(), partOffsets.end(), offset) - partOffsets.begin() - 1;
            if (node == nodeCount) {
                continue;
            }
            DBReader<DBKeyType> cluDb((clu + "." + SSTR(node)).c_str(), (clu + ".index." + SSTR(node)).c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
            cluDb.open(DBReader<DBKeyType>::NOSORT);
            size_t entry = cluDb.findEntryByOffset(offset - partOffsets[node]);
            splitFirstKeys[split] = (entry < cluDb.getSize()) ? static_cast<size_t>(cluDb.getIndexEntry(entry).id) : static_cast<size_t>(cluDb.getIndexEntry(cluDb.getSize() - 1).id) + 1;
            cluDb.close();
        }
        std::string firstKeys;
        for (size_t split = 1; split < nodeCount; split++) {
            firstKeys += SSTR(splitFirstKeys[split]) + "\n";
        }
        publishRunFile(file, firstKeys);
    }

    std::string firstKeys = waitForRunFile(file);
    removeOnceRead(file);
    std::vector<size_t> offsets(nodeCount + 1, keyCount);
    offsets[0] = 0;
    char *line = (char *) firstKeys.c_str();
    for (size_t node = 1; node < nodeCount; node++, line = Util::skipLine(line)) {
        offsets[node] = Util::fast_atoi<size_t>(line);
    }
    return offsets;
}

void MMseqsNode::readClusterKeys(const std::string &clu, const std::vector<size_t> &cluKeyOffsets, size_t keyBegin, size_t keyEnd, std::vector<DBKeyType> &keys) {
    keys.clear();
    size_t pairsPerRead = 1024 * 1024 / (2 * sizeof(uint64_t));
    for (size_t node = 0; node < nodeCount; node++) {
        size_t from = std::max(keyBegin, cluKeyOffsets[node]);
        size_t to = std::min(keyEnd, cluKeyOffsets[node + 1]);
        if (from >= to) {
            continue;
        }
        std::string cluData = clu + "." + SSTR(node);
        std::string cluIndex = clu + ".index." + SSTR(node);
        DBReader<DBKeyType> cluDb(cluData.c_str(), cluIndex.c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
        cluDb.open(DBReader<DBKeyType>::NOSORT);
        size_t entryBegin = cluDb.findEntryByKey(from);
        size_t entryEnd = cluDb.findEntryByKey(to);
        size_t nodeKeysBegin = keys.size();
        keys.resize(nodeKeysBegin + entryEnd - entryBegin);
#pragma omp parallel
        {
            std::vector<uint64_t> indexPairs(2 * pairsPerRead);
#pragma omp for schedule(dynamic, 1)
            for (size_t entry = entryBegin; entry < entryEnd; entry += pairsPerRead) {
                size_t pairCount = std::min(pairsPerRead, entryEnd - entry);
                cluDb.readIndexPairs(entry, entry + pairCount, indexPairs.data());
                for (size_t i = 0; i < pairCount; i++) {
                    keys[nodeKeysBegin + entry - entryBegin + i] = indexPairs[2 * i];
                }
            }
        }
        cluDb.close();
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

static DBKeyType getLastRepKey(const ClusterPair *pairs, const ClusterPair *singletons, size_t pairsBefore, size_t singletonsBefore) {
    bool isPair = singletonsBefore == 0 || (pairsBefore > 0 && ClusterPair::compareByRep(singletons[singletonsBefore - 1], pairs[pairsBefore - 1]));
    return isPair ? pairs[pairsBefore - 1].repKey : singletons[singletonsBefore - 1].repKey;
}

template <typename Pair, typename Compare>
static size_t getMergePathSplit(const Pair *first, size_t firstCount, const Pair *second, size_t secondCount, size_t mergedCount, Compare compare) {
    size_t low = mergedCount - std::min(mergedCount, secondCount);
    size_t high = std::min(mergedCount, firstCount);
    while (low < high) {
        size_t mid = low + (high - low) / 2;
        if (compare(second[mergedCount - mid - 1], first[mid])) {
            high = mid;
        } else {
            low = mid + 1;
        }
    }
    return low;
}

void MMseqsNode::writeClustering(const std::string &index, const std::string &prefix, const std::string &clu, const uint64_t *singletonBits, size_t firstKey, size_t keyCount) {
    const Parameters &par = Parameters::getInstance();
    std::vector<ExchangeReader> repReaders;
    std::vector<FILE *> repFiles;
    openExchange(index, prefix, repReaders, repFiles);

    size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
    std::string resultDb = clu + "." + SSTR(rank);
    std::string resultIndex = clu + ".index." + SSTR(rank);
    FILE *dataFile = FileUtil::openAndDelete(resultDb.c_str(), "w");
    FILE *indexFile = FileUtil::openAndDelete(resultIndex.c_str(), "w");
    size_t dataSize = 0;
    size_t indexSize = 0;
    BatchWriter batchWriter(memoryLimit / 16, par.threads, fileno(dataFile));

    std::vector<char> records;
    std::vector<ClusterPair> singletons;
    std::vector<size_t> threadSingletonOffsets(par.threads + 1, 0);
    std::vector<std::string> threadBuffers(par.threads);
    std::vector<std::vector<uint64_t> > threadEntries(par.threads);
    DBKeyType previousRepKey = DB_KEY_INVALID;
    size_t splitKeys = std::max((size_t) 1, memoryLimit / 16 / sizeof(ClusterPair));
    size_t keyEnd = firstKey + keyCount;
    PrintedProgress progress;
    for (size_t splitBegin = firstKey; splitBegin < keyEnd; splitBegin += splitKeys) {
        size_t splitEnd = std::min(keyEnd, splitBegin + splitKeys);
        ClusterPair lastPair = { static_cast<DBKeyType>(splitEnd - 1), DB_KEY_INVALID };
        size_t nextSingletonKey = splitBegin;
        size_t pairCount;
        do {
            pairCount = readExchangeRecordsUpTo(repReaders, memoryLimit / 8, NULL, ClusterPair::compareByRep, lastPair, records, NULL, prefix);
            ClusterPair *pairs = (ClusterPair *) records.data();
            SORT_PARALLEL(pairs, pairs + pairCount, ClusterPair::compareByRep);
            singletons.clear();
            if (singletonBits != NULL) {
                size_t singletonEnd = (pairCount > 0) ? std::max(nextSingletonKey, (size_t) (pairs[pairCount - 1].repKey + 1)) : splitEnd;
                size_t bitBegin = nextSingletonKey - firstKey;
                size_t bitEnd = singletonEnd - firstKey;
                size_t wordBegin = bitBegin / 64;
                size_t wordCount = (bitEnd + 63) / 64 - wordBegin;
#pragma omp parallel for schedule(dynamic, 1)
                for (int thread = 0; thread < par.threads; thread++) {
                    threadSingletonOffsets[thread + 1] = Util::countSetBits(singletonBits, std::max(bitBegin, (wordBegin + wordCount * thread / par.threads) * 64),
                                                                            std::min(bitEnd, (wordBegin + wordCount * (thread + 1) / par.threads) * 64));
                }
                for (int thread = 0; thread < par.threads; thread++) {
                    threadSingletonOffsets[thread + 1] += threadSingletonOffsets[thread];
                }
                singletons.resize(threadSingletonOffsets[par.threads]);
#pragma omp parallel for schedule(dynamic, 1)
                for (int thread = 0; thread < par.threads; thread++) {
                    size_t singleton = threadSingletonOffsets[thread];
                    for (size_t word = wordBegin + wordCount * thread / par.threads; word < wordBegin + wordCount * (thread + 1) / par.threads; word++) {
                        uint64_t bits = singletonBits[word] & ((word == wordBegin) ? ~0ULL << (bitBegin % 64) : ~0ULL);
                        if (bitEnd - word * 64 < 64) {
                            bits &= (1ULL << (bitEnd - word * 64)) - 1;
                        }
                        for (; bits != 0; bits &= bits - 1) {
                            DBKeyType key = firstKey + word * 64 + __builtin_ctzll(bits);
                            singletons[singleton].repKey = key;
                            singletons[singleton].memberKey = key;
                            singleton++;
                        }
                    }
                }
                nextSingletonKey = std::max(nextSingletonKey, singletonEnd);
            }

            size_t singletonCount = singletons.size();
            size_t writeCount = pairCount + singletonCount;
            if (writeCount == 0) {
                break;
            }
#pragma omp parallel for schedule(dynamic, 1)
            for (int thread = 0; thread < par.threads; thread++) {
                std::string &data = threadBuffers[thread];
                std::vector<uint64_t> &entries = threadEntries[thread];
                data.clear();
                entries.clear();
                char buffer[32];
                size_t begin = writeCount * thread / par.threads;
                size_t end = writeCount * (thread + 1) / par.threads;
                size_t singleton = getMergePathSplit(singletons.data(), singletonCount, pairs, pairCount, begin, ClusterPair::compareByRep);
                size_t pair = begin - singleton;
                size_t endSingleton = getMergePathSplit(singletons.data(), singletonCount, pairs, pairCount, end, ClusterPair::compareByRep);
                size_t endPair = end - endSingleton;
                DBKeyType repKey = (begin > 0) ? getLastRepKey(pairs, singletons.data(), pair, singleton) : previousRepKey;
                while (pair < endPair || singleton < endSingleton) {
                    const ClusterPair &next = (singleton == endSingleton || (pair < endPair && ClusterPair::compareByRep(pairs[pair], singletons[singleton]))) ? pairs[pair++] : singletons[singleton++];
                    if (next.repKey != repKey) {
                        if (repKey != DB_KEY_INVALID) {
                            data.push_back('\0');
                        }
                        repKey = next.repKey;
                        entries.push_back(static_cast<uint64_t>(repKey));
                        entries.push_back(data.size());
                        char *tmpBuff = Itoa::u64toa_sse2(static_cast<uint64_t>(repKey), buffer);
                        *(tmpBuff - 1) = '\n';
                        data.append(buffer, tmpBuff - buffer);
                    }
                    if (next.memberKey != repKey) {
                        char *tmpBuff = Itoa::u64toa_sse2(static_cast<uint64_t>(next.memberKey), buffer);
                        *(tmpBuff - 1) = '\n';
                        data.append(buffer, tmpBuff - buffer);
                    }
                }
            }
            writeClusterThreadEntries(batchWriter, dataFile, resultDb, indexFile, resultIndex, threadBuffers, threadEntries, dataSize, indexSize);
            previousRepKey = getLastRepKey(pairs, singletons.data(), pairCount, singletonCount);
            printProgress(progress, 0, previousRepKey + 1 - firstKey, keyCount);
        } while (pairCount > 0);
    }
    printProgress(progress, 0, 1, 1);

    batchWriter.waitForWrites();
    if (previousRepKey != DB_KEY_INVALID) {
        FileUtil::pwriteAll(fileno(dataFile), resultDb.c_str(), "\0", 1, dataSize);
        dataSize++;
    }
    closeClusterFiles(dataFile, resultDb, indexFile, resultIndex, dataSize, indexSize);
    closeExchangeFiles(repFiles, prefix);
}

void MMseqsNode::removeExchanges(const std::string &prefix, const std::string &lastExchange, const std::vector<std::string> &exchanges, const std::string &phaseTimes) {
    barrier(prefix + ".merged");
    FileUtil::remove((lastExchange + "." + SSTR(rank)).c_str());
    for (size_t i = 0; isMaster() && i < exchanges.size(); i++) {
        FileUtil::remove((exchanges[i] + ".index").c_str());
    }
    printPhaseTimes(removeOnceRead(prefix + ".merged", phaseTimes));
}
