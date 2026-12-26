#ifndef MMSEQS_S3CLIENT_H
#define MMSEQS_S3CLIENT_H

#include <cstddef>
#include <cstdio>
#include <string>
#include <vector>

class S3Client {
public:
    // fd of a file in S3
    static const int OBJECT_FD = -2;
    static const size_t SEGMENT_SIZE = 64 * 1024 * 1024;

    static bool isEnabled() {
        return enabled;
    }
    static void init(const std::string &uri, const std::string &stagingDirectory, int threads);

    static FILE *createUpload(const std::string &fileName);
    static bool isUpload(int fd);
    static size_t getMaxStagingSize();
    static void write(int fd, const char *fileName, const char *data, size_t size, size_t offset);
    static void addHole(int fd, size_t offset, size_t size);
    static void finishUpload(FILE *file);

    static void read(const std::string &fileName, char *destination, size_t offset, size_t size);
    static void addSegmentObjectKeys(std::vector<std::string> &objectKeys, const std::string &fileName, size_t offset, size_t size, size_t fileSize);
    static void removeObjects(const std::vector<std::string> &objectKeys);
    static void removeFiles(const std::string &fileNamePrefix);

private:
    static bool enabled;
};

#endif
