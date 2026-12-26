#ifndef MMSEQS_BATCHREADER_H
#define MMSEQS_BATCHREADER_H

#include <condition_variable>
#include <cstddef>
#include <deque>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

enum StorageType { STORAGE_LOCAL_FLASH, STORAGE_LOCAL_DISK, STORAGE_MEMORY, STORAGE_PARALLEL_FS, STORAGE_NFS, STORAGE_S3, STORAGE_UNKNOWN };
StorageType getStorageType(int fd);
const char *getStorageName(StorageType storage);

class BatchReader {
public:
    static const size_t MAX_READ_REQUEST_SIZE = 16 * 1024 * 1024;
    // 64 requests if unaligned
    static const size_t MAX_INFLIGHT_READ_SIZE = 63 * MAX_READ_REQUEST_SIZE;

    struct ReadRequest {
        int fd;
        const char *fileName;
        char *destination;
        size_t fileOffset;
        size_t size;
        size_t minSize;
    };

    BatchReader(int maxIoThreads, int fdToDetectStorage);
    ~BatchReader();

    void readAsync(const std::vector<ReadRequest> &requests);
    void waitForReads();
    void readSync(const std::vector<ReadRequest> &requests);
    static bool preadRequest(const ReadRequest &request, size_t pageSize, int &error);

private:
    void startRead(const std::vector<ReadRequest> &requests, bool callingThreadReads);
    void readWithPread();
    void readBatches();
    bool retryRead(const ReadRequest &request, int &error);

    int maxInflightRequests;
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

class BatchWriter {
public:
    BatchWriter(size_t memorySize, int maxIoThreads, int fdToDetectStorage);
    ~BatchWriter();

    void write(int fd, const char *fileName, const char *data, size_t size, size_t fileOffset);

    void waitForWrites();
    void remove(const std::string &fileName, const std::vector<std::string> &objectKeys);
    size_t getWrittenSize();

private:
    static const size_t BUFFER_SIZE = 64 * 1024 * 1024;
    // common Lustre stripe size
    static const size_t STRIPE_SIZE = 4 * 1024 * 1024;
    struct WriteRequest {
        int fd;
        const char *fileName;
        size_t bufferOffset;
        size_t size;
        size_t fileOffset;

        static bool compareByFile(const WriteRequest &first, const WriteRequest &second) {
            return first.fd < second.fd || (first.fd == second.fd && first.fileOffset < second.fileOffset);
        }
    };
    struct Buffer {
        char *data;
        size_t size;
        size_t activeCopyCount;
        std::vector<WriteRequest> writeRequests;
    };
    void queueCopiedBuffer(Buffer *buffer);
    void writeBuffers(char *joinedWrites);

    const size_t bufferSize;
    char *memory;
    size_t allocatedSize;
    std::vector<Buffer> buffers;
    std::vector<Buffer *> freeBuffers;
    std::deque<Buffer *> fullBuffers;
    std::deque<std::pair<std::string, std::vector<std::string> > > removals;
    Buffer *currentBuffer;
    bool isClosing;
    std::mutex bufferMutex;
    std::condition_variable freeCondition;
    std::condition_variable fullCondition;
    std::vector<std::thread> writeThreads;
    size_t writtenSize;
};

#endif
