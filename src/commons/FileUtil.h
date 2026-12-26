#ifndef MMSEQS_FILEUTIL_H
#define MMSEQS_FILEUTIL_H

#include <cerrno>
#include <cstdio>
#include <ctime>
#include <list>
#include <string>
#include <vector>
#include <cstddef>
#include <utility>
#include <fcntl.h>
#include <sys/stat.h>
#include "Parameters.h"

class FileUtil {

public:
    static bool fileExists(const char *fileName);

    static bool directoryExists(const char *directoryName);

    static FILE* openFileOrDie(const char *fileName, const char *mode, bool shouldExist);

    static size_t countLines(const char *name);

    static bool makeDir(const char *dirName, const int mode = 0777);

    static void deleteTempFiles(const std::list<std::string> &tmpFiles);

    static std::string getRealPathFromSymLink(const std::string path);

    static std::string getHashFromSymLink(const std::string path);

    static void* mmapFile(FILE * file, size_t *dataSize);

    static void munmapData(void * ptr, size_t dataSize);

    static void writeFile(const std::string &pathToFile, const unsigned char *sh, size_t len);
    static void publishFile(const std::string &file, const std::string &content);

    static void sleepInWait(unsigned int waits);
    static bool hasFailedTooLong(time_t &failedSince, unsigned int &attempts, time_t maxSeconds = 300);
    static bool waitBeforeReadRetry(const std::string &file, int error, time_t &failedSince, unsigned int &attempts);
    static bool waitBeforeWriteRetry(const std::string &file, int error, time_t &failedSince, unsigned int &attempts);
    static int openFd(const std::string &file, int flags = O_RDONLY);
    static int openListedFd(const std::string &file, int flags = O_RDONLY);
    static int openSharedFd(const std::string &file, int flags, size_t *size = NULL);
    static FILE *openSharedFile(const std::string &file, const char *mode);
    static bool statSharedFile(const std::string &file, struct stat *sb = NULL);
    static std::string readFile(const std::string &file);

    static bool isTransientError(int error) {
        return error == EIO || error == ESTALE || error == ESHUTDOWN || error == ENOTCONN || error == ETIMEDOUT;
    }
    static size_t tryPreadAll(int fd, char *data, size_t size, size_t offset, int &readError);
    static size_t tryPwriteAll(int fd, const char *data, size_t size, size_t offset, int &writeError);
    static bool waitBeforePreadRetry(int fd, const char *fileName, int readError, const char *reason, time_t &failedSince, unsigned int &attempts);
    static void preadAll(int fd, const char *fileName, char *data, size_t size, size_t offset);
    static void pwriteAll(int fd, const char *fileName, const char *data, size_t size, size_t offset);
    static void pwriteSynced(int &fd, const std::string &file, int flags, const char *data, size_t size, size_t offset);
    static void punchHole(int fd, const std::string &fileName, size_t offset, size_t size);
    static const size_t PUNCH_HOLE_ALIGNMENT = 1024 * 1024;
    static void punchWholeBlocks(int fd, const std::string &fileName, size_t offset, size_t size);

    static std::string dirName(const std::string &file);

    static bool needsDirectoryRefresh(const std::string &file);
    static void refreshDirectory(const std::string &file);
    // fsync first on parallel file systems
    static int tryCloseSharedFile(FILE *file, const std::string &fileName);
    static void closeSharedFile(FILE *file, const std::string &fileName);
    static int tryCloseSharedFd(int fd, const std::string &fileName);
    static void closeSharedFd(int fd, const std::string &fileName);

    static std::string baseName(const std::string &file);

    static size_t getFreeSpace(const char *dir);
    // without the blocks reserved for root
    static size_t getAvailableSpace(const char *dir);

    static int tryReserve(int fd, size_t offset, size_t size);

    static std::string getCurrentWorkingDirectory();

    static void symlinkAlias(const std::string &file, const std::string &alias);
    static void symlinkAbs(const std::string &target, const std::string &link);

    static size_t getFileSize(const std::string &fileName);

    static char *allocPageBufferWithAdvice(int input_desc, size_t insize);

    static bool symlinkExists(const std::string &path);

    static void copyFile(const char *src, const char *dst);
    static void copyFile(const std::string& src, const std::string& dst);

    static FILE *openAndDelete(const char *fileName, const char *mode);

    static std::vector<std::string> findDatafiles(const char * datafiles);

    static void remove(const char * file);

    static void move(const char * src, const char * dst);

    static int parseDbType(const char *name);

    static std::string createTemporaryDirectory(const std::string& basePath, const std::string& subDirectory);

    static void fixRlimitNoFile(bool toHardLimit = false);

    // remove forbidden symbols in from filenames
    static std::string sanitizeFilename(std::string name);
};


#endif //MMSEQS_FILEUTIL_H
