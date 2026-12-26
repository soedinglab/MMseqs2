#include "S3Client.h"
#include "Debug.h"
#include "FileUtil.h"
#include "Util.h"

bool S3Client::enabled = false;
const int S3Client::OBJECT_FD;
const size_t S3Client::SEGMENT_SIZE;

void S3Client::init(const std::string &, const std::string &, int) {
    Debug(Debug::ERROR) << "MMseqs2 was not compiled with S3 support. Cannot use --s3-tmp\n";
    EXIT(EXIT_FAILURE);
}

FILE *S3Client::createUpload(const std::string &) {
    return NULL;
}

bool S3Client::isUpload(int) {
    return false;
}

void S3Client::write(int fd, const char *fileName, const char *data, size_t size, size_t offset) {
    FileUtil::pwriteAll(fd, fileName, data, size, offset);
}

void S3Client::addHole(int, size_t, size_t) {}

void S3Client::finishUpload(FILE *) {}

void S3Client::read(const std::string &, char *, size_t, size_t) {}

void S3Client::addSegmentObjectKeys(std::vector<std::string> &, const std::string &, size_t, size_t, size_t) {}

void S3Client::removeObjects(const std::vector<std::string> &) {}

void S3Client::removeFiles(const std::string &) {}

size_t S3Client::getMaxStagingSize() {
    return 0;
}
