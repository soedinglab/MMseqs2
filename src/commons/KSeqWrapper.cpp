#include "KSeqWrapper.h"
#include "kseq.h"
#include "FileUtil.h"
#include "Util.h"
#include "Debug.h"
#include <unistd.h>

static int openInput(const char *fileName, size_t &size) {
    struct stat sb;
    if (FileUtil::statSharedFile(fileName, &sb) == false) {
        Debug(Debug::ERROR) << "File " << fileName << " does not exist\n";
        EXIT(EXIT_FAILURE);
    }
    size = S_ISREG(sb.st_mode) ? sb.st_size : SIZE_MAX;
    return FileUtil::openSharedFd(fileName, O_RDONLY);
}

namespace KSEQFILE {
    static ssize_t readInput(KSeqFile::InputFile *file, char *buffer, int length) {
        if (file->fileSize == SIZE_MAX) {
            return read(file->fd, buffer, length);
        }
        size_t size = std::min((size_t) length, file->fileSize - file->offset);
        FileUtil::preadAll(file->fd, file->fileName.c_str(), buffer, size, file->offset);
        file->offset += size;
        return size;
    }
    KSEQ_INIT(KSeqFile::InputFile*, readInput)
}

KSeqFile::KSeqFile(const char* fileName, size_t start, size_t end) : end(end) {
    file.fd = openInput(fileName, file.fileSize);
    file.fileName = fileName;
    file.offset = start;
    seq = (void*) KSEQFILE::kseq_init(&file);
    type = KSEQ_FILE;
    if (start > 0) {
        KSEQFILE::kseq_t* s = (KSEQFILE::kseq_t*) seq;
        s->f->cur_buf_pos = start;
        int c;
        while ((c = KSEQFILE::ks_getc(s->f)) >= 0 && c != '\n');
    }
}

bool KSeqFile::ReadEntry() {
    KSEQFILE::kseq_t* s = (KSEQFILE::kseq_t*) seq;
    int64_t result = KSEQFILE::kseq_read(s);
    if (ks_err(s->f)) {
        Debug(Debug::ERROR) << "Cannot read " << file.fileName << "\n";
        EXIT(EXIT_FAILURE);
    }
    if (result < 0 || s->headerOffset - 1 > end) {
        return false;
    }
    entry.headerOffset = s->headerOffset;
    entry.sequenceOffset = s->sequenceOffset;
    entry.newlineCount = s->newlineCount;
    entry.name = s->name;
    entry.comment = s->comment;
    entry.sequence = s->seq;
    entry.qual = s->qual;

    return true;
}

KSeqFile::~KSeqFile() {
    kseq_destroy((KSEQFILE::kseq_t*)seq);
    if (close(file.fd) != 0) {
        Debug(Debug::ERROR) << "Cannot close " << file.fileName << "\n";
        EXIT(EXIT_FAILURE);
    }
}


namespace KSEQSTREAM {
    KSEQ_INIT(int, read)
}

KSeqStream::KSeqStream() {
    seq = (void*) KSEQSTREAM::kseq_init(STDIN_FILENO);
    type = KSEQ_STREAM;
}

bool KSeqStream::ReadEntry() {
    KSEQSTREAM::kseq_t* s = (KSEQSTREAM::kseq_t*) seq;
    if (KSEQSTREAM::kseq_read(s) < 0)
        return false;

    entry.name = s->name;
    entry.comment = s->comment;
    entry.sequence = s->seq;
    entry.qual = s->qual;

    return true;
}

KSeqStream::~KSeqStream() {
    kseq_destroy((KSEQSTREAM::kseq_t*)seq);
}

#ifdef HAVE_ZLIB
namespace KSEQGZIP {
    KSEQ_INIT(gzFile, gzread)
}

KSeqGzip::KSeqGzip(const char* fileName) : fileName(fileName) {
    size_t fileSize;
    file = gzdopen(openInput(fileName, fileSize), "r");
    if(file == NULL) {
        perror(fileName); EXIT(EXIT_FAILURE);
    }

    seq = (void*) KSEQGZIP::kseq_init(file);
    type = KSEQ_GZIP;
}

bool KSeqGzip::ReadEntry() {
    KSEQGZIP::kseq_t* s = (KSEQGZIP::kseq_t*) seq;
    int64_t result = KSEQGZIP::kseq_read(s);
    // gzread takes a truncated file as end of input
    int error = Z_OK;
    const char *message = gzerror(file, &error);
    if (ks_err(s->f) || error != Z_OK) {
        Debug(Debug::ERROR) << "Cannot read " << fileName << ": " << message << "\n";
        EXIT(EXIT_FAILURE);
    }
    if (result < 0) {
        return false;
    }

    entry.name = s->name;
    entry.comment = s->comment;
    entry.sequence = s->seq;
    entry.qual = s->qual;
    entry.headerOffset = 0;
    entry.sequenceOffset = 0;
    entry.newlineCount = s->newlineCount;

    return true;
}

KSeqGzip::~KSeqGzip() {
    kseq_destroy((KSEQGZIP::kseq_t*)seq);
    gzclose(file);
}
#endif


#ifdef HAVE_BZLIB
namespace KSEQBZIP {
    KSEQ_INIT(BZFILE *, BZ2_bzread)
}

KSeqBzip::KSeqBzip(const char* fileName) : fileName(fileName) {
    if(FileUtil::fileExists(fileName) == false) {
        errno = ENOENT;
        perror(fileName);
        EXIT(EXIT_FAILURE);
    }
    FILE *fp = FileUtil::openFileOrDie(fileName, "r+b", true);
    int bzError;
    file = BZ2_bzReadOpen(&bzError, fp, 0, 0, NULL, 0);
    if(bzError != 0){
        perror(fileName); EXIT(EXIT_FAILURE);
    }
    seq = (void*) KSEQBZIP::kseq_init(file);
    type = KSEQ_BZIP;
}

bool KSeqBzip::ReadEntry() {
    KSEQBZIP::kseq_t* s = (KSEQBZIP::kseq_t*) seq;
    int64_t result = KSEQBZIP::kseq_read(s);
    if (ks_err(s->f)) {
        Debug(Debug::ERROR) << "Cannot read " << fileName << "\n";
        EXIT(EXIT_FAILURE);
    }
    if (result < 0) {
        return false;
    }

    entry.name = s->name;
    entry.comment = s->comment;
    entry.sequence = s->seq;
    entry.qual = s->qual;
    entry.headerOffset = 0;
    entry.sequenceOffset = 0;
    entry.newlineCount = s->newlineCount;

    return true;
}

KSeqBzip::~KSeqBzip() {
    kseq_destroy((KSEQBZIP::kseq_t*)seq);
    int bzError;
    BZ2_bzReadClose(&bzError, file);
}
#endif

namespace KSEQZSTD {
    static int zstdread(KSeqZstd::ZstdFile *file, char *buffer, int length) {
        ZSTD_outBuffer output = {buffer, (size_t) length, 0};
        while (output.pos == 0) {
            if (file->input.pos == file->input.size) {
                size_t readSize = ZSTD_DStreamInSize();
                if (file->inputFile.offset < file->end) {
                    readSize = std::min(readSize, file->end - file->inputFile.offset);
                } else if (file->outputEnd == SIZE_MAX) {
                    readSize = 0;
                }
                ssize_t bytes = KSEQFILE::readInput(&file->inputFile, (char *) file->input.src, readSize);
                if (bytes < 0) {
                    Debug(Debug::ERROR) << "Cannot read " << file->inputFile.fileName << ": " << strerror(errno) << "\n";
                    EXIT(EXIT_FAILURE);
                }
                file->input.size = bytes;
                file->input.pos = 0;
                if (file->input.size == 0 && file->toRead == 0) {
                    break;
                }
            }
            file->toRead = ZSTD_decompressStream(file->dstream, &output, &file->input);
            if (ZSTD_isError(file->toRead)) {
                Debug(Debug::ERROR) << "Cannot read " << file->inputFile.fileName << ": " << ZSTD_getErrorName(file->toRead) << "\n";
                EXIT(EXIT_FAILURE);
            }
            if (file->input.size == 0 && output.pos == 0) {
                Debug(Debug::ERROR) << "Cannot read " << file->inputFile.fileName << ": it ends inside a zstd frame\n";
                EXIT(EXIT_FAILURE);
            }
            if (file->outputEnd == SIZE_MAX && file->inputFile.offset >= file->end && file->input.pos == file->input.size && file->toRead == 0) {
                file->outputEnd = file->outputPosition + output.pos;
            }
        }
        file->outputPosition += output.pos;
        return output.pos;
    }

    KSEQ_INIT(KSeqZstd::ZstdFile*, zstdread)
}

KSeqZstd::KSeqZstd(const char* fileName, size_t start, size_t end) {
    file.inputFile.fd = openInput(fileName, file.inputFile.fileSize);
    file.inputFile.fileName = fileName;
    file.dstream = ZSTD_createDStream();
    if (file.dstream == NULL) {
        Debug(Debug::ERROR) << "ZSTD_createDStream() error\n";
        EXIT(EXIT_FAILURE);
    }
    void *input = malloc(ZSTD_DStreamInSize());
    Util::checkAllocation(input, "Can not allocate input memory in KSeqZstd");
    file.input.src = input;
    file.input.size = 0;
    file.input.pos = 0;
    file.toRead = 0;
    file.inputFile.offset = start;
    file.end = end;
    file.outputPosition = 0;
    file.outputEnd = SIZE_MAX;
    seq = (void*) KSEQZSTD::kseq_init(&file);
    type = KSEQ_ZSTD;
    if (start > 0) {
        KSEQZSTD::kseq_t* s = (KSEQZSTD::kseq_t*) seq;
        int c;
        while ((c = KSEQZSTD::ks_getc(s->f)) >= 0 && c != '\n');
    }
}

bool KSeqZstd::ReadEntry() {
    KSEQZSTD::kseq_t* s = (KSEQZSTD::kseq_t*) seq;
    if (KSEQZSTD::kseq_read(s) < 0 || s->headerOffset - 1 > file.outputEnd)
        return false;

    entry.name = s->name;
    entry.comment = s->comment;
    entry.sequence = s->seq;
    entry.qual = s->qual;
    entry.headerOffset = 0;
    entry.sequenceOffset = 0;
    entry.newlineCount = s->newlineCount;

    return true;
}

KSeqZstd::~KSeqZstd() {
    kseq_destroy((KSEQZSTD::kseq_t*)seq);
    ZSTD_freeDStream(file.dstream);
    free((void*) file.input.src);
    if (close(file.inputFile.fd) != 0) {
        Debug(Debug::ERROR) << "Cannot close " << file.inputFile.fileName << "\n";
        EXIT(EXIT_FAILURE);
    }
}

KSeqWrapper* KSeqFactory(const char* file, size_t start, size_t end) {
    KSeqWrapper* kseq = NULL;
    if( strcmp(file, "stdin") == 0 ){
        kseq = new KSeqStream();
        return kseq;
    }

    if(Util::endsWith(".gz", file) == false && Util::endsWith(".bz2", file) == false
       && Util::endsWith(".zst", file) == false && Util::endsWith(".zstd", file) == false) {
        kseq = new KSeqFile(file, start, end);
        return kseq;
    }
#ifdef HAVE_ZLIB
    else if(Util::endsWith(".gz", file) == true) {
        kseq = new KSeqGzip(file);
        return kseq;
    }
#else
    else if(Util::endsWith(".gz", file) == true) {
        Debug(Debug::ERROR) << "MMseqs was not compiled with zlib support. Can not read compressed input!\n";
        EXIT(EXIT_FAILURE);
    }
#endif

#ifdef HAVE_BZLIB
    else if(Util::endsWith(".bz2", file) == true) {
        kseq = new KSeqBzip(file);
        return kseq;
    }
#else
    else if(Util::endsWith(".bz2", file) == true) {
        Debug(Debug::ERROR) << "MMseqs was not compiled with bz2lib support. Can not read compressed input!\n";
        EXIT(EXIT_FAILURE);
    }
#endif
    else if(Util::endsWith(".zst", file) == true || Util::endsWith(".zstd", file) == true) {
        kseq = new KSeqZstd(file, start, end);
        return kseq;
    }

    return kseq;
}

namespace KSEQBUFFER {
    KSEQ_INIT(kseq_buffer_t*, kseq_buffer_reader)
}

KSeqBuffer::KSeqBuffer(const char* buffer, size_t length) {
    d.buffer = (char*)buffer;
    d.length = length;
    d.position = 0;
    seq = (void*) KSEQBUFFER::kseq_init(&d);
    type = KSEQ_BUFFER;
}

bool KSeqBuffer::ReadEntry() {
    KSEQBUFFER::kseq_t* s = (KSEQBUFFER::kseq_t*) seq;
    if (KSEQBUFFER::kseq_read(s) < 0)
        return false;
    entry.headerOffset = s->headerOffset;
    entry.sequenceOffset = s->sequenceOffset;
    entry.newlineCount = s->newlineCount;
    entry.name = s->name;
    entry.comment = s->comment;
    entry.sequence = s->seq;
    entry.qual = s->qual;

    return true;
}

KSeqBuffer::~KSeqBuffer() {
    kseq_destroy((KSEQBUFFER::kseq_t*)seq);
}
