#include "BatchReader.h"
#include "Debug.h"
#include "FileUtil.h"
#include "Util.h"

#include <algorithm>
#include <cerrno>
#include <ctime>
#include <unistd.h>

#ifdef __linux__
#include <sys/stat.h>
#include <sys/sysmacros.h>
#include <sys/vfs.h>
#endif

StorageType getStorageType(int fd) {
#ifdef __linux__
    struct statfs fs;
    if (fstatfs(fd, &fs) != 0) {
        return STORAGE_UNKNOWN;
    }
    // GPFS, Lustre | NFS | tmpfs | ext2/3/4, xfs, btrfs, f2fs, zfs, overlayfs
    switch (static_cast<unsigned int>(fs.f_type)) {
        case 0x47504653: case 0x0BD00BD0:
            return STORAGE_PARALLEL_FS;
        case 0x6969:
            return STORAGE_NFS;
        case 0x01021994:
            return STORAGE_MEMORY;
        case 0xEF53: case 0x58465342: case 0x9123683E: case 0xF2F52010: case 0x2FC12FC1: case 0x794C7630:
            break;
        default:
            return STORAGE_UNKNOWN;
    }
    struct stat st;
    if (fstat(fd, &st) == 0) {
        const char *queues[] = { "queue", "../queue" };
        for (size_t i = 0; i < 2; i++) {
            char path[64];
            snprintf(path, sizeof(path), "/sys/dev/block/%u:%u/%s/rotational", major(st.st_dev), minor(st.st_dev), queues[i]);
            FILE *file = fopen(path, "r");
            if (file != NULL) {
                int rotational = fgetc(file);
                fclose(file);
                return (rotational == '1') ? STORAGE_LOCAL_DISK : STORAGE_LOCAL_FLASH;
            }
        }
    }
#endif
    return STORAGE_LOCAL_FLASH;
}

static int getStorageThreads(StorageType storage, int maxIoThreads) {
    switch (storage) {
        case STORAGE_LOCAL_FLASH: case STORAGE_MEMORY: return maxIoThreads;
        case STORAGE_PARALLEL_FS: return std::min(128, maxIoThreads);
        case STORAGE_LOCAL_DISK: return 1;
        default: return std::min(16, maxIoThreads);
    }
}

BatchReader::BatchReader(int maxIoThreads, int fd)
    : nextSplitReadRequest(0), readError(0), readErrorFileName(NULL), startingThreads(0), readingThreads(0), isClosing(false) {
    maxThreads = std::max(1, getStorageThreads(getStorageType(fd), maxIoThreads));
}

BatchReader::~BatchReader() {
    waitForReads();
    {
        std::lock_guard<std::mutex> lock(readMutex);
        isClosing = true;
    }
    startCondition.notify_all();
    for (size_t i = 0; i < preadThreads.size(); i++) {
        preadThreads[i].join();
    }
}

void BatchReader::readSync(const std::vector<ReadRequest> &requests) {
    readAsync(requests, true);
    waitForReads();
}

void BatchReader::waitForReads() {
    readWithPread();
    {
        std::unique_lock<std::mutex> lock(readMutex);
        // no request is left for threads that did not start
        startingThreads = 0;
        while (readingThreads > 0) {
            doneCondition.wait(lock);
        }
    }
    if (readError != 0) {
        Debug(Debug::ERROR) << "Cannot read " << readErrorFileName << ": " << (readError > 0 ? strerror(readError) : "unexpected end of file") << "\n";
        EXIT(EXIT_FAILURE);
    }
}

void BatchReader::readAsync(const std::vector<ReadRequest> &requests, bool callingThreadReads) {
    waitForReads();
    splitReadRequests.clear();
    nextSplitReadRequest = 0;
    for (size_t i = 0; i < requests.size(); i++) {
        const ReadRequest &request = requests[i];
        size_t end = request.fileOffset + request.size;
        size_t minEnd = request.fileOffset + request.minSize;
        for (size_t at = request.fileOffset; at < minEnd;) {
            size_t next = std::min((at / MAX_READ_REQUEST_SIZE + 1) * MAX_READ_REQUEST_SIZE, end);
            ReadRequest split = request;
            split.destination += at - request.fileOffset;
            split.fileOffset = at;
            split.size = next - at;
            split.minSize = std::min(next, minEnd) - at;
            splitReadRequests.push_back(split);
            at = next;
        }
    }
    size_t threads = std::min(static_cast<size_t>(maxThreads), splitReadRequests.size());
    threads -= (callingThreadReads && threads > 0) ? 1 : 0;
    std::lock_guard<std::mutex> lock(readMutex);
    while (preadThreads.size() < threads) {
        preadThreads.emplace_back(&BatchReader::readBatches, this);
    }
    startingThreads = threads;
    for (size_t i = 0; i < threads; i++) {
        startCondition.notify_one();
    }
}

void BatchReader::readBatches() {
    std::unique_lock<std::mutex> lock(readMutex);
    while (true) {
        while (startingThreads == 0 && isClosing == false) {
            startCondition.wait(lock);
        }
        if (startingThreads == 0) {
            return;
        }
        startingThreads--;
        readingThreads++;
        lock.unlock();
        readWithPread();
        lock.lock();
        readingThreads--;
        if (readingThreads == 0) {
            doneCondition.notify_all();
        }
    }
}

bool BatchReader::preadRequest(const ReadRequest &request, int &error) {
    size_t pageSize = Util::getPageSize();
    for (size_t done = 0; done < request.minSize;) {
        ssize_t count = pread(request.fd, request.destination + done, request.size - done, request.fileOffset + done);
        if (count < 0 && errno == EINTR) {
            continue;
        }
        if (count < static_cast<ssize_t>(std::min(pageSize, request.minSize - done))) {
            error = (count < 0) ? errno : -1;
            return false;
        }
        done += count;
        if (done < request.minSize) {
            done -= done % pageSize;
        }
    }
    return true;
}

void BatchReader::readWithPread() {
    while (__atomic_load_n(&readError, __ATOMIC_RELAXED) == 0) {
        size_t i = __sync_fetch_and_add(&nextSplitReadRequest, 1);
        if (i >= splitReadRequests.size()) {
            return;
        }
        const ReadRequest &request = splitReadRequests[i];
        int error = 0;
        time_t failedSince = 0;
        unsigned int attempts = 0;
        while (preadRequest(request, error) == false) {
            if (__atomic_load_n(&readError, __ATOMIC_RELAXED) != 0
                || FileUtil::waitBeforePreadRetry(request.fd, request.fileName, error, (error > 0) ? strerror(error) : "unexpected end of file", failedSince, attempts) == false) {
                if (__sync_bool_compare_and_swap(&readError, 0, error)) {
                    readErrorFileName = request.fileName;
                }
                return;
            }
        }
    }
}

const size_t BatchReader::MAX_READ_REQUEST_SIZE;
