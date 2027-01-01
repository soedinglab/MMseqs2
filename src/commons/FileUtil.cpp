#include "FileUtil.h"
#include "Util.h"
#include "Debug.h"
#include "simd.h"
#include "BatchReader.h"

#include <cstddef>
#include <cerrno>
#include <cstring>
#include <climits>
#include <algorithm>
#include <mutex>
#include <stdio.h>
#include <fcntl.h>
#include <unistd.h>

#include <sys/stat.h>
#include <dirent.h>
#include <sys/statvfs.h>
#include <sys/types.h>
#include <sys/mman.h>
#include <sys/resource.h>

bool FileUtil::fileExists(const char* fileName) {
    struct stat st;
    return stat(fileName, &st) == 0;
}

bool FileUtil::directoryExists(const char* directoryName) {
    struct stat st;
    return stat(directoryName, &st) == 0 && S_ISDIR(st.st_mode);
}

bool FileUtil::makeDir(const char* directoryName, const int mode ) {
    return mkdir(directoryName, mode) == 0;
}

void* FileUtil::mmapFile(FILE * file, size_t *dataSize){
    struct stat sb;
    if (fstat(fileno(file), &sb) < 0) {
        int errsv = errno;
        Debug(Debug::ERROR) << "Failed to fstat." << ". Error " << errsv << ".\n";
        EXIT(EXIT_FAILURE);
    }
    *dataSize = sb.st_size;
    int mode = PROT_READ;
    int fd =  fileno(file);

    void * ret = mmap(NULL, *dataSize, mode, MAP_PRIVATE, fd, 0);
    if(ret == MAP_FAILED){
        int errsv = errno;
        Debug(Debug::ERROR) << "Failed to mmap memory dataSize=" << *dataSize <<". Error " << errsv << ".\n";
        EXIT(EXIT_FAILURE);
    }
    return ret;
}

void FileUtil::munmapData(void * ptr, size_t dataSize){
    if(munmap(ptr, dataSize) < 0){
        Debug(Debug::ERROR) << "Failed to munmap memory\n";
        EXIT(EXIT_FAILURE);
    }
}

FILE* FileUtil::openFileOrDie(const char * fileName, const char * mode, bool shouldExist) {
    bool exists = FileUtil::fileExists(fileName);
    if (exists && !shouldExist) {
        errno = EEXIST;
        perror(fileName);
        EXIT(EXIT_FAILURE);
    }
    if (!exists && shouldExist) {
        errno = ENOENT;
        perror(fileName);
        EXIT(EXIT_FAILURE);
    }

    FILE* file;
    file = fopen(fileName, mode);
    if(file == NULL) { perror(fileName); EXIT(EXIT_FAILURE); }
    return file;
}
size_t FileUtil::countLines(const char* name) {
    FILE *fp = FileUtil::openFileOrDie(name, "r", true);
    size_t cnt = 0;
    while (!feof(fp)) {
        char ch = fgetc(fp);
        cnt += (ch == '\n') ? 1 : 0;
    }
    if (fclose(fp) != 0) {
        Debug(Debug::ERROR) << "Cannot close file " << name << "\n";
        EXIT(EXIT_FAILURE);
    }
    return cnt;
}


void FileUtil::deleteTempFiles(const std::list<std::string> &tmpFiles) {
    for (std::list<std::string>::const_iterator it = tmpFiles.begin(); it != tmpFiles.end(); it++) {
        Debug(Debug::INFO) << "Deleting " << *it << "\n";
        std::string file = *it;
        FileUtil::remove(file.c_str());
    }
}

void FileUtil::sleepInWait(unsigned int waits) {
    usleep(10000u << std::min(waits, 7u));
}

bool FileUtil::hasFailedTooLong(time_t &failedSince, unsigned int &attempts, time_t maxSeconds) {
    time_t now = time(NULL);
    if (attempts++ == 0) {
        failedSince = now;
    }
    return attempts >= 100 && now - failedSince >= maxSeconds;
}

static bool waitBeforeRetry(const char *file, const char *error, time_t &failedSince, unsigned int &attempts) {
    if (FileUtil::hasFailedTooLong(failedSince, attempts)) {
        return false;
    }
    if (attempts > 1) {
        if (attempts == 2) {
            Debug(Debug::WARNING) << "Cannot access " << file << ": " << error << ", retrying\n";
        }
        FileUtil::sleepInWait(attempts - 1);
    }
    return true;
}

void FileUtil::waitBeforeReadRetry(const char *action, const std::string &file, int error, time_t &failedSince, unsigned int &attempts) {
    bool isCachedMissing = error == ENOENT && FileUtil::needsDirectoryRefresh(file);
    if ((FileUtil::isTransientError(error) || isCachedMissing) == false || waitBeforeRetry(file.c_str(), strerror(error), failedSince, attempts) == false) {
        Debug(Debug::ERROR) << "Cannot " << action << " " << file << ": " << strerror(error) << "\n";
        EXIT(EXIT_FAILURE);
    }
}

static bool isListed(const std::string &file) {
    if (FileUtil::needsDirectoryRefresh(file) == false) {
        return false;
    }
    static time_t lastListing = 0;
    time_t now = time(NULL);
    time_t last = __atomic_load_n(&lastListing, __ATOMIC_RELAXED);
    if (now == last || __sync_bool_compare_and_swap(&lastListing, last, now) == false) {
        return false;
    }
    std::string name = FileUtil::baseName(file);
    DIR *directory = opendir(FileUtil::dirName(file).c_str());
    if (directory == NULL) {
        return false;
    }
    bool isFound = false;
    for (struct dirent *entry; isFound == false && (entry = readdir(directory)) != NULL;) {
        isFound = name == entry->d_name;
    }
    closedir(directory);
    return isFound;
}

int FileUtil::openFd(const std::string &file, int flags) {
    int fd;
    do {
        fd = open(file.c_str(), flags, 0666);
    } while (fd < 0 && errno == EINTR);
    return fd;
}

int FileUtil::openListedFd(const std::string &file, int flags) {
    int fd = openFd(file, flags);
    int openError = errno;
    if (fd < 0 && openError == ENOENT && isListed(file)) {
        return openFd(file, flags);
    }
    errno = openError;
    return fd;
}

int FileUtil::openSharedFd(const std::string &file, int flags, size_t *size) {
    time_t failedSince = 0;
    unsigned int attempts = 0;
    for (;;) {
        int fd = openListedFd(file, flags | O_CLOEXEC);
        struct stat sb;
        if (fd >= 0 && (size == NULL || fstat(fd, &sb) == 0)) {
            if (size != NULL) {
                *size = sb.st_size;
            }
            return fd;
        }
        int openError = errno;
        if (fd >= 0) {
            close(fd);
        }
        waitBeforeReadRetry((fd < 0) ? "open" : "read", file, openError, failedSince, attempts);
    }
}

bool FileUtil::statSharedFile(const std::string &file, struct stat *sb) {
    time_t failedSince = 0;
    unsigned int attempts = 0;
    struct stat st;
    for (;;) {
        if (stat(file.c_str(), (sb != NULL) ? sb : &st) == 0) {
            return true;
        }
        int statError = errno;
        if (statError == ENOENT || statError == ENOTDIR) {
            return false;
        }
        waitBeforeReadRetry("stat", file, statError, failedSince, attempts);
    }
}

std::string FileUtil::readFile(const std::string &file) {
    size_t size;
    int fd = openSharedFd(file, O_RDONLY, &size);
    std::string content(size, '\0');
    FileUtil::preadAll(fd, file.c_str(), &content[0], content.size(), 0);
    close(fd);
    return content;
}

size_t FileUtil::tryPreadAll(int fd, char *data, size_t size, size_t offset, int &readError) {
    for (size_t done = 0; done < size;) {
        ssize_t count = pread(fd, data + done, size - done, offset + done);
        if (count < 0 && errno == EINTR) {
            continue;
        }
        if (count <= 0) {
            readError = (count < 0) ? errno : 0;
            return done;
        }
        done += count;
    }
    readError = 0;
    return size;
}

bool FileUtil::waitBeforePreadRetry(int fd, const char *fileName, int readError, const char *reason, time_t &failedSince, unsigned int &attempts) {
    if ((readError <= 0 || readError == EAGAIN || isTransientError(readError)) == false
        || waitBeforeRetry(fileName, reason, failedSince, attempts) == false) {
        return false;
    }

    if (attempts > 1 && isTransientError(readError)) {
        int fileFlags = fcntl(fd, F_GETFL);
        int fdFlags = fcntl(fd, F_GETFD);
        int reopenedFd = (fileFlags < 0 || fdFlags < 0) ? -1 : open(fileName, fileFlags);
        if (reopenedFd >= 0) {
            dup2(reopenedFd, fd);
            fcntl(fd, F_SETFD, fdFlags);
            close(reopenedFd);
        }
    }
    return true;
}

void FileUtil::preadAll(int fd, const char *fileName, char *data, size_t size, size_t offset) {
    time_t failedSince = 0;
    unsigned int attempts = 0;
    int readError;
    for (size_t done = tryPreadAll(fd, data, size, offset, readError); done < size;) {
        const char *reason = (readError == 0) ? "end of file" : strerror(readError);
        if (waitBeforePreadRetry(fd, fileName, readError, reason, failedSince, attempts) == false) {
            Debug(Debug::ERROR) << "Cannot read " << fileName << " at offset " << offset + done
                                << " (" << size - done << " bytes remaining): " << reason << "\n";
            EXIT(EXIT_FAILURE);
        }
        size_t count = tryPreadAll(fd, data + done, size - done, offset + done, readError);
        attempts = (count > 0) ? 0 : attempts;
        done += count;
    }
}

void FileUtil::writeFile(const std::string &pathToFile, const unsigned char *data, size_t len) {
    int fd = open(pathToFile.c_str(), O_WRONLY | O_CREAT | O_TRUNC, S_IRUSR | S_IWUSR | S_IXUSR);
    if (fd == -1) {
        Debug(Debug::ERROR) << "Could not write file " << pathToFile << "!\n";
        EXIT(EXIT_FAILURE);
    }

    ssize_t res = write(fd, data, len);
    if (res == -1) {
        Debug(Debug::ERROR) << "Error writing file " << pathToFile << "!\n";
        EXIT(EXIT_FAILURE);
    }

    if (close(fd) != 0) {
        Debug(Debug::ERROR) << "Error closing file " << pathToFile << "!\n";
        EXIT(EXIT_FAILURE);
    }
}

static StorageType getDirectoryStorageType(const std::string &file) {
    static std::mutex directoriesMutex;
    static std::vector<std::pair<std::string, StorageType> > directories;
    std::string directory = FileUtil::dirName(file);
    std::lock_guard<std::mutex> lock(directoriesMutex);
    for (size_t i = 0; i < directories.size(); i++) {
        if (directories[i].first == directory) {
            return directories[i].second;
        }
    }
    StorageType storage = STORAGE_UNKNOWN;
#ifdef __linux__
    int fd = open(directory.c_str(), O_RDONLY | O_DIRECTORY | O_CLOEXEC);
    if (fd < 0) {
        return STORAGE_UNKNOWN;
    }
    storage = getStorageType(fd);
    close(fd);
#endif
    directories.push_back(std::make_pair(directory, storage));
    return storage;
}

bool FileUtil::needsDirectoryRefresh(const std::string &file) {
    StorageType storage = getDirectoryStorageType(file);
    return storage == STORAGE_NFS || storage == STORAGE_UNKNOWN;
}

std::string FileUtil::dirName(const std::string &file) {
    size_t pos = file.find_last_of("\\/");
    return (std::string::npos == pos)
           ? "."
           : file.substr(0, pos);
}

std::string FileUtil::baseName(const std::string &file) {
    size_t pos = file.find_last_of("\\/");
    return (std::string::npos == pos)
           ? file
           : file.substr(pos+1, file.length());
}

size_t FileUtil::getFreeSpace(const char *path) {
    struct statvfs stat;
    if (statvfs(path, &stat) != 0) {
        // error happens, just quits here
        return SIZE_MAX;
    }

    // the available size is f_bsize * f_bavail
    return stat.f_bfree * stat.f_frsize;
}


std::string FileUtil::getRealPathFromSymLink(const std::string path){
    char *p = realpath(path.c_str(), NULL);
    if (p == NULL) {
        Debug(Debug::ERROR) << "Could not get path of " << path << "!\n";
        EXIT(EXIT_FAILURE);
    }

    std::string name(p);
    free(p);
    return name;
}

std::string FileUtil::getHashFromSymLink(const std::string path){
    char *p = realpath(path.c_str(), NULL);
    if (p == NULL) {
        Debug(Debug::ERROR) << "Could not get path of " << path << "!\n";
        EXIT(EXIT_FAILURE);
    }

    std::string base = baseName(p);
    free(p);

    return base;
}

void FileUtil::symlinkAlias(const std::string &file, const std::string &alias) {
    char *p = realpath(file.c_str(), NULL);
    if (p == NULL) {
        Debug(Debug::ERROR) << "Could not get path of " << file << "!\n";
        EXIT(EXIT_FAILURE);
    }

    std::string path = dirName(p);
    std::string base = baseName(p);
    free(p);

    std::string pathToAlias = (path + "/" + alias);
    if (symlinkExists(pathToAlias) == true){
        FileUtil::remove(pathToAlias.c_str());
    }
    // symlinkat is not available in Conda macOS
    // Conda uses the macOS 10.9 SDK, and symlinkat was introduced in 10.10
    // We emulate symlinkat by manipulating the CWD instead
    std::string oldWd = FileUtil::getCurrentWorkingDirectory();
    if (chdir(path.c_str()) != 0) {
        Debug(Debug::ERROR) << "Could not change working directory to " << path << "\n";
        EXIT(EXIT_FAILURE);
    }
    if (symlink(base.c_str(), alias.c_str()) != 0) {
        Debug(Debug::ERROR) << "Could not create symlink of " << file << "!\n";
        EXIT(EXIT_FAILURE);
    }
    if (chdir(oldWd.c_str()) != 0) {
        Debug(Debug::ERROR) << "Could not change working directory to " << oldWd << "\n";
        EXIT(EXIT_FAILURE);
    }
}

std::string FileUtil::getCurrentWorkingDirectory() {
    // CWD can be larger than PATH_MAX and allocating enough memory is somewhat tricky
    char* wd = NULL;
#ifdef PATH_MAX
    size_t bufferSize = PATH_MAX;
#else
    size_t bufferSize = 1024;
#endif
    do {
        if (wd != NULL) {
            free(wd);
            bufferSize *= 2;
        }
        errno = 0;
        wd = getcwd(NULL, bufferSize);
        if (wd == NULL && errno != ERANGE && errno != 0) {
            Debug(Debug::ERROR) << "Could not get current working directory\n";
            EXIT(EXIT_FAILURE);
        }
    } while (wd == NULL && errno == ERANGE);
    std::string cwd(wd);
    free(wd);
    return cwd;
}

void FileUtil::symlinkAbs(const std::string &target, const std::string &link) {
    if(FileUtil::fileExists(link.c_str())){
        FileUtil::remove(link.c_str());
    }
    char *t = realpath(target.c_str(), NULL);
    if (t == NULL) {
        Debug(Debug::ERROR) << "Could not get realpath of " << target << "!\n";
        EXIT(EXIT_FAILURE);
    }

    std::string realLink;
    char *l = realpath(link.c_str(), NULL);
    if (l == NULL) {
        std::string path = dirName(link);
        std::string base = baseName(link);
        l = realpath(path.c_str(), NULL);
        if (l == NULL) {
            Debug(Debug::ERROR) << "Could not get realpath of " << link << "!\n";
            EXIT(EXIT_FAILURE);
        } else {
            realLink = (std::string(l) + "/" + base);
        }
    } else {
        realLink = l;
        if (symlinkExists(realLink) == true){
            FileUtil::remove(realLink.c_str());
        }
    }

    if (symlink(t, realLink.c_str()) != 0) {
        Debug(Debug::ERROR) << "Could not create symlink of " << target << "!\n";
        EXIT(EXIT_FAILURE);
    }

    free(t);
    free(l);
}

size_t FileUtil::getFileSize(const std::string &fileName) {
    struct stat stat_buf;
    int rc = stat(fileName.c_str(), &stat_buf);
    return rc == 0 ? stat_buf.st_size : -1;
}

char *FileUtil::allocPageBufferWithAdvice(int input_desc, size_t insize) {
    const size_t page_size = getpagesize();
    void *inbuf = mem_align(page_size, insize);
#if HAVE_POSIX_FADVISE
    if (posix_fadvise(input_desc, 0, 0, POSIX_FADV_SEQUENTIAL) != 0) {
        Debug(Debug::ERROR) << "posix_fadvise returned an error\n";
    }
#else
    (void)input_desc;
#endif
    return static_cast<char *>(inbuf);
}


bool FileUtil::symlinkExists(const std::string &path)  {
    struct stat buf;
    int result = lstat(path.c_str(), &buf);
    return (result == 0);
}

void FileUtil::copyFile(const char *src, const char *dst) {
    //https://stackoverflow.com/questions/10195343/copy-a-file-in-a-sane-safe-and-efficient-way
    char buf[BUFSIZ];
    size_t size;

    int source = open(src, O_RDONLY, 0);
    if (source == -1) {
        Debug(Debug::ERROR) << "Could not open file " << src << "!\n";
        EXIT(EXIT_FAILURE);
    }
    int dest = open(dst, O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (dest == -1) {
        Debug(Debug::ERROR) << "Could not open file " << dst << "!\n";
        EXIT(EXIT_FAILURE);
    }
    while ((size = read(source, buf, BUFSIZ)) > 0) {
        size_t res = write(dest, buf, size);
        if (res != size) {
            Debug(Debug::ERROR) << "Error writing file " << dst << "!\n";
            EXIT(EXIT_FAILURE);
        }
    }
    close(source);
    close(dest);
}

void FileUtil::copyFile(const std::string& src, const std::string& dst) {
    copyFile(src.c_str(), dst.c_str());
}

FILE * FileUtil::openAndDelete(const char *fileName, const char *mode) {
    if(FileUtil::fileExists(fileName) == true){
        if(FileUtil::directoryExists(fileName)){
            Debug(Debug::ERROR) << "Can not open " << fileName << " for writing. It is a directory.\n";
            EXIT(EXIT_FAILURE);
        }else {
            FileUtil::remove(fileName);
        }
    }
    FILE * file = fopen(fileName, mode);
    if (file == NULL) {
        Debug(Debug::ERROR) << "Could not open " << fileName << " for writing!\n";
        EXIT(EXIT_FAILURE);
    }
    return file;
}

std::vector<std::string> FileUtil::findDatafiles(const char * datafiles){
    std::string baseName = std::string(datafiles);
    std::string checkName = baseName + ".0";
    std::vector<std::string> filenames;
    size_t cnt = 0;
    while(statSharedFile(checkName) == true){
        filenames.push_back(checkName);
        cnt++;
        checkName = baseName + "." + SSTR(cnt);
    }
    if(cnt == 0){
        if(statSharedFile(baseName)){
            filenames.push_back(baseName);
        }
    }
    return filenames;
}

void FileUtil::remove(const char * file ) {
    time_t failedSince = 0;
    unsigned int attempts = 0;
    while (std::remove(file) != 0 && errno != ENOENT) {
        int removeError = errno;
        waitBeforeReadRetry("delete", file, removeError, failedSince, attempts);
    }
}

void FileUtil::move(const char * src, const char * dst) {
    struct stat srcFileInfo;
    FILE * srcFile = FileUtil::openFileOrDie(src, "rw", true);
    if (fstat(fileno(srcFile), &srcFileInfo) < 0) {
        int errsv = errno;
        Debug(Debug::ERROR) << "Failed to fstat File=" << src << ". Error " << errsv << ".\n";
        EXIT(EXIT_FAILURE);
    }
    struct stat srcDirInfo;
    std::string dirName = FileUtil::dirName(dst);
    FILE * dstDir = FileUtil::openFileOrDie(dirName.c_str(), "r", true);
    if (fstat(fileno(dstDir), &srcDirInfo) < 0) {
        int errsv = errno;
        Debug(Debug::ERROR) << "Failed to fstat File=" << dirName << ". Error " << errsv << ".\n";
        EXIT(EXIT_FAILURE);
    }
    bool sameFileSystem = (srcDirInfo.st_dev == srcFileInfo.st_dev);
    if (fclose(srcFile) != 0) {
        Debug(Debug::ERROR) << "Cannot close file " << src << "\n";
        EXIT(EXIT_FAILURE);
    }
    if (fclose(dstDir) != 0) {
        Debug(Debug::ERROR) << "Cannot close directory " << dirName << "\n";
        EXIT(EXIT_FAILURE);
    }
    if(sameFileSystem){
        if (std::rename(src, dst) != 0){
            Debug(Debug::ERROR) << "Could not copy file " << src << " to " << dst << "!\n";
            EXIT(EXIT_FAILURE);
        }
    }else{
        FileUtil::copyFile(src, dst);
        FileUtil::remove(src);
    }
}

int FileUtil::parseDbType(const char *name) {
    std::string dbTypeFile = std::string(name) + ".dbtype";
    struct stat sb;
    if (statSharedFile(dbTypeFile, &sb) == false) {
        return Parameters::DBTYPE_GENERIC_DB;
    }

    size_t fileSize = sb.st_size;
    if (fileSize != sizeof(int)) {
        Debug(Debug::ERROR) << "File size of " << dbTypeFile << " seems to be wrong!\n";
        Debug(Debug::ERROR) << "It should have 4 bytes but it has " <<  fileSize << " bytes.";
        EXIT(EXIT_FAILURE);
    }
    int dbtype;
    memcpy(&dbtype, readFile(dbTypeFile).data(), sizeof(int));
#if SIMDE_ENDIAN_ORDER == SIMDE_ENDIAN_BIG
    dbtype = __builtin_bswap32(dbtype);
#endif
    return dbtype;
}

std::string FileUtil::createTemporaryDirectory(const std::string& basePath, const std::string& subDirectory) {
    std::string tmpDir(basePath);
    if (FileUtil::directoryExists(tmpDir.c_str()) == false) {
        Debug(Debug::INFO) << "Path " << tmpDir << " does not exist or is not a directory.\n";
        if (FileUtil::makeDir(tmpDir.c_str()) == false) {
            Debug(Debug::ERROR) << "Cannot create temporary folder " << tmpDir << ".\n";
            EXIT(EXIT_FAILURE);
        } else {
            Debug(Debug::INFO) << "Created directory " << tmpDir << "\n";
        }
    }
    tmpDir += "/" + subDirectory;
    if (FileUtil::directoryExists(tmpDir.c_str()) == false) {
        if (FileUtil::makeDir(tmpDir.c_str()) == false) {
            Debug(Debug::ERROR) << "Cannot create temporary subfolder " << tmpDir << ".\n";
            EXIT(EXIT_FAILURE);
        }
    }
    FileUtil::symlinkAlias(tmpDir, "latest");
    return tmpDir;
}

void FileUtil::fixRlimitNoFile() {
    static bool increasedRlimitNoFile(false);
    if (increasedRlimitNoFile == false) {
        increasedRlimitNoFile = true;
        struct rlimit limit;
        if (getrlimit(RLIMIT_NOFILE, &limit) != 0) {
            Debug(Debug::WARNING) << "Could not increase maximum number of open files (getrlimit " << errno << "). Use ulimit manually\n";
            return;
        }
        limit.rlim_cur = std::min(std::max((rlim_t)8192, limit.rlim_cur), limit.rlim_max);
        limit.rlim_max = std::min(RLIM_INFINITY, limit.rlim_max);
        if (setrlimit(RLIMIT_NOFILE, &limit) != 0) {
            Debug(Debug::WARNING) << "Could not increase maximum number of open files (setrlimit " << errno << "). Use ulimit manually\n";
        }
    }
}

std::string FileUtil::sanitizeFilename(std::string name){
    static const std::vector<std::pair<char, char>> symbolTable =
            {{'\\', '@'},
             {'/', '@'},
             {':', '@'},
             {'*', '@'},
             {'?', '@'},
             {'<', '@'},
             {'>', '@'},
             {'|', '!'}};

    std::vector<std::pair<char, char>>::const_iterator it;
    for (it = symbolTable.begin(); it != symbolTable.end(); ++it) {
        std::replace(name.begin(), name.end(), it->first, it->second);
    }
    return name;
}
