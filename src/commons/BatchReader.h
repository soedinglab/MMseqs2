#ifndef MMSEQS_BATCHREADER_H
#define MMSEQS_BATCHREADER_H

#include <condition_variable>
#include <cstddef>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

enum StorageType { STORAGE_LOCAL_FLASH, STORAGE_LOCAL_DISK, STORAGE_MEMORY, STORAGE_PARALLEL_FS, STORAGE_NFS, STORAGE_UNKNOWN };
StorageType getStorageType(int fd);

class BatchReader {
public:
    static const size_t MAX_READ_REQUEST_SIZE = 16 * 1024 * 1024;

    struct ReadRequest {
        int fd;
        const char *fileName;
        char *destination;
        size_t fileOffset;
        size_t size;
        size_t minSize;
    };

    BatchReader(int maxIoThreads, int fd);
    ~BatchReader();

    void readAsync(const std::vector<ReadRequest> &requests, bool callingThreadReads = false);
    void waitForReads();
    void readSync(const std::vector<ReadRequest> &requests);
    static bool preadRequest(const ReadRequest &request, int &error);

private:
    void readWithPread();
    void readBatches();

    int maxThreads;
    std::vector<ReadRequest> splitReadRequests;
    size_t nextSplitReadRequest;
    // errno, -1 for an unexpected end of file
    int readError;
    const char *readErrorFileName;
    // the threads stay for the next reads
    std::vector<std::thread> preadThreads;
    std::mutex readMutex;
    std::condition_variable startCondition;
    std::condition_variable doneCondition;
    size_t startingThreads;
    size_t readingThreads;
    bool isClosing;
};

#endif
