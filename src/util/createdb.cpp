/*
 * createdb
 * written by Martin Steinegger <martin.steinegger@snu.ac.kr>.
 * modified by Maria Hauser <mhauser@genzentrum.lmu.de> (splitting into sequences/headers databases)
 * modified by Milot Mirdita <milot@mirdita.de>
 */
#include "FileUtil.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "KSeqWrapper.h"
#include "itoa.h"
#include "FastSort.h"
#include "Masker.h"
#include "MMseqsNode.h"
#include "BatchReader.h"

#include "zstd/contrib/seekable_format/zstd_seekable.h"
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <algorithm>
#include <map>
#include <unordered_map>

#ifdef OPENMP
#include <omp.h>
#endif

// Sort the data file in-place using your index array
int sortWithIndex(const char *dataFileSeq,
                  const char *indexFileSeq,
                  const char *dataFileHeader,
                  const char *indexFileHeader)
{
    DBReader<DBKeyType> reader(dataFileSeq, indexFileSeq, 1, DBReader<DBKeyType>::USE_INDEX);
    reader.open(DBReader<DBKeyType>::HARDNOSORT);
    DBReader<DBKeyType>::Index *index = reader.getIndex();
    struct stat st;
    if (stat(dataFileSeq, &st) != 0) {
        Debug(Debug::ERROR) << "stat failed: " << dataFileSeq << "\n";
        EXIT(EXIT_FAILURE);
    }
    const size_t seqfileSize = st.st_size;

    FILE *fin = FileUtil::openFileOrDie(dataFileSeq, "rb", true);
    char * buf = new char [seqfileSize];
    size_t got = fread(buf, 1, seqfileSize, fin);
    if (got != seqfileSize) {
        Debug(Debug::ERROR) << "short read: " << dataFileSeq << "\n";
        EXIT(EXIT_FAILURE);
    }
    fclose(fin);
    // needed to keep the information in what line the id was originally
    for (size_t i = 0; i < reader.getSize(); i++) {
        index[i].id = i;
    }

    SORT_PARALLEL(index, index + reader.getSize(), DBReader<DBKeyType>::Index::compareByLength);

    FILE *seqOut = FileUtil::openFileOrDie(dataFileSeq, "wb", true);
    setvbuf(seqOut, NULL, _IOFBF, 1024*1024*50);
    size_t offset = 0;
    for (size_t i = 0; i < reader.getSize(); i++) {
        size_t written = fwrite(buf + index[i].offset, 1, index[i].length, seqOut);
        if (written != static_cast<size_t>(index[i].length)) {
            Debug(Debug::ERROR) << "Can not write to data file " << dataFileSeq << "\n";
            EXIT(EXIT_FAILURE);
        }
        index[i].offset = offset;
        offset += written;
    }
    fclose(seqOut);

    if (stat(dataFileHeader, &st) != 0) {
        Debug(Debug::ERROR) << "stat failed: " << dataFileHeader << "\n";
        EXIT(EXIT_FAILURE);
    }
    const size_t headFileSize = st.st_size;
    if(headFileSize > seqfileSize){
        delete [] buf;
        buf = new char [headFileSize];
    }
    fin = FileUtil::openFileOrDie(dataFileHeader, "rb", true);
    got = fread(buf, 1, headFileSize, fin);
    if (got != headFileSize) {
        Debug(Debug::ERROR) << "short read: " << dataFileHeader << "\n";
        EXIT(EXIT_FAILURE);
    }
    fclose(fin);

    DBReader<DBKeyType> header(dataFileHeader, indexFileHeader, 1, DBReader<DBKeyType>::USE_INDEX);
    header.open(DBReader<DBKeyType>::HARDNOSORT);
    DBReader<DBKeyType>::Index *headerIndex = header.getIndex();
    FILE *headerout = FileUtil::openFileOrDie(dataFileHeader, "wb", true);
    setvbuf(headerout, NULL, _IOFBF, 1024*1024*50);
    offset = 0;
    for (size_t i = 0; i < header.getSize(); i++) {
        size_t sortedId = static_cast<size_t>(index[i].id);
        size_t written = fwrite(buf + headerIndex[sortedId].offset, 1, headerIndex[sortedId].length, headerout);
        // reconstruct old id
        index[i].id = headerIndex[sortedId].id;
        if (written != static_cast<size_t>(headerIndex[sortedId].length)) {
            Debug(Debug::ERROR) << "Can not write to data file " << dataFileHeader << "\n";
            EXIT(EXIT_FAILURE);
        }
        headerIndex[sortedId].offset = offset;
        offset += written;
    }
    fclose(headerout);
    delete [] buf;

    SORT_PARALLEL(index, index + reader.getSize(), DBReader<DBKeyType>::Index::compareByOffset);
    {
        std::string tmpIndex = std::string(indexFileSeq) + ".tmp";
        FILE *indexout = FileUtil::openFileOrDie(tmpIndex.c_str(), "wb", false);
        DBWriter::writeIndex(indexout, reader.getSize(), index);
        fclose(indexout);
        FileUtil::move(tmpIndex.c_str(), indexFileSeq);

        std::string tmpHeaderIndex = std::string(indexFileHeader) + ".tmp";
        FILE *headerIndexOut = FileUtil::openFileOrDie(tmpHeaderIndex.c_str(), "wb", false);
        DBWriter::writeIndex(headerIndexOut, header.getSize(), headerIndex);
        fclose(headerIndexOut);
        FileUtil::move(tmpHeaderIndex.c_str(), indexFileHeader);
    }

    reader.close();
    header.close();
    return 0;
}

int mergeSequentialByJointIndex(
        char ** dataFiles,
        char ** indexFiles,
        char ** dataFilesHeader,
        char ** indexFilesHeader,
        char * outDataFile,
        char * outIndexFile,
        char * outHeaderDataFile,
        char * outHeaderIndexFile,
        const char * outLookupFile,
        std::vector<unsigned int>* sourceLookup,
        size_t totalEntries,
        size_t shuffleSplits
) {
    struct JointEntry {
        unsigned int fileIdx;
        DBKeyType id;
        unsigned int length;
        JointEntry(unsigned int fileIdx, DBKeyType id, unsigned int length)
            : fileIdx(fileIdx), id(id), length(length) {}

        bool operator<(JointEntry const &o) const {
            if (length != o.length){
                return length < o.length;
            }
            return id < o.id;
        }
    };

    std::vector<JointEntry> joint;
    joint.reserve(totalEntries);
    size_t maxLen = 0;
    for (size_t i = 0; i < shuffleSplits; i++) {
        DBReader<DBKeyType> reader(
                dataFiles[i],
                indexFiles[i],
                1,
                DBReader<DBKeyType>::USE_INDEX
        );
        reader.open(DBReader<DBKeyType>::HARDNOSORT);
        DBReader<DBKeyType>::Index* index = reader.getIndex();
        for(size_t j = 0; j < reader.getSize(); j++){
            joint.emplace_back((unsigned int)i, index[j].id, index[j].length);
            maxLen = std::max(maxLen, static_cast<size_t>(index[j].length));
        }
        reader.close();
    }

    SORT_PARALLEL(joint.begin(), joint.end());

    // 4) Open each data file once (no fseek later)
    std::vector<FILE*> inFileSeq(shuffleSplits);
    std::vector<FILE*> inFileHeader(shuffleSplits);

    for (size_t i = 0; i < shuffleSplits; i++) {
        inFileSeq[i] = FileUtil::openFileOrDie(
            dataFiles[i], "rb", true
        );
        inFileHeader[i] = FileUtil::openFileOrDie(
            dataFilesHeader[i], "rb", true
        );
    }

    FILE *fout = FileUtil::openAndDelete(outDataFile, "wb");
    setvbuf(fout, NULL, _IOFBF, 1024*1024*50);
    FILE *idxOut = FileUtil::openAndDelete(outIndexFile, "wb");
    setvbuf(idxOut, NULL, _IOFBF, 1024*1024*50);
    FILE *foutHeader  = FileUtil::openAndDelete(outHeaderDataFile, "wb");
    setvbuf(foutHeader, NULL, _IOFBF, 1024*1024*50);
    FILE *foutLookup  = FileUtil::openAndDelete(outLookupFile, "wb");
    setvbuf(foutLookup, NULL, _IOFBF, 1024*1024*50);
    FILE *idxOutHeader = FileUtil::openAndDelete(outHeaderIndexFile, "wb");
    setvbuf(idxOutHeader, NULL, _IOFBF, 1024*1024*50);

    struct FileBuffer {
        std::vector<char> buffer;
        size_t pos, end;
        FILE *file;
        FileBuffer(FILE* f) : buffer(1024 * 1024), pos(0), end(0), file(f) {}

        bool refill() {
            pos = 0;
            // read 1 MB
            end = fread(buffer.data(), 1, 1024 * 1024, file);
            return end != 0;
        }

        bool getChar(char &ch) {
            if (pos >= end && !refill()) { return false; }
            ch = buffer[pos++];
            return true;
        }
    };

    // Create buffers for each header file
    std::vector<FileBuffer> headerBuffers;
    std::vector<char> writeHeaderBuf;
    headerBuffers.reserve(shuffleSplits);
    for (size_t i = 0; i < shuffleSplits; i++) {
        headerBuffers.emplace_back(inFileHeader[i]);
    }
    size_t mergedOffset = 0;
    size_t mergedOffsetHeader = 0;
    std::vector<char> scratch(maxLen);
    DBReader<DBKeyType>::Index entry;
    DBReader<DBKeyType>::LookupEntry lookupEntry;

    char indexBuffer[1024];
    std::string lookupBuffer;
    const int ALIGN = 4;
    const char pad_buffer[4] = {20, 20, 20, 20}; // pre-filled buffer
    for(size_t i = 0; i < joint.size(); i++){
        JointEntry qe = joint[i];
        size_t read = fread(scratch.data(), 1, qe.length, inFileSeq[qe.fileIdx]);
        if (UNLIKELY(read != static_cast<size_t>(qe.length))) {
            Debug(Debug::ERROR) << "Can not read to data file " << dataFiles[qe.fileIdx] << "\n";
            EXIT(EXIT_FAILURE);
        }
        size_t written = fwrite(scratch.data(), 1, qe.length, fout);
        const size_t sequencepadding = (qe.length % ALIGN == 0) ? 0 : ALIGN - qe.length % ALIGN;
        written +=  fwrite(pad_buffer, 1, sequencepadding, fout);
        if (UNLIKELY(written != qe.length + sequencepadding)) {
            Debug(Debug::ERROR) << "Can not write to data file " << outDataFile << "\n";
            EXIT(EXIT_FAILURE);
        }

        writeHeaderBuf.clear();
        char ch;
        do {
            if (!headerBuffers[qe.fileIdx].getChar(ch)) {
                Debug(Debug::ERROR) << "Unexpected EOF in header file " <<  qe.fileIdx << "\n";
                EXIT(EXIT_FAILURE);
            }
            writeHeaderBuf.push_back(ch);
        } while (ch != '\0');

        lookupEntry.id = i;
        lookupEntry.entryName = Util::parseFastaHeader(writeHeaderBuf.data());
        if (lookupEntry.entryName.empty()) {
            Debug(Debug::WARNING) << "Cannot extract identifier from entry " << lookupEntry.id  << "\n";
        }
        lookupEntry.fileNumber = sourceLookup[qe.fileIdx][(qe.id - qe.fileIdx) / 32];
        lookupBuffer.clear();
        DBReader<DBKeyType>::lookupEntryToBuffer(lookupBuffer, lookupEntry);
        written = fwrite(lookupBuffer.data(), 1, lookupBuffer.size(), foutLookup);
        if (UNLIKELY(written != lookupBuffer.size())) {
            Debug(Debug::ERROR) << "Can not write to lookup file " << outLookupFile << "\n";
            EXIT(EXIT_FAILURE);
        }
        written = fwrite(writeHeaderBuf.data(), 1, writeHeaderBuf.size(), foutHeader);
        if (UNLIKELY(written != writeHeaderBuf.size())) {
            Debug(Debug::ERROR) << "Can not write to header file " << outHeaderDataFile << "\n";
            EXIT(EXIT_FAILURE);
        }

        entry.offset = mergedOffset;
        // + 2 is needed for newline and null character
        entry.length = qe.length + 2;
        entry.id = i;
        DBWriter::writeIndexEntryToFile(idxOut, indexBuffer, entry);
        entry.length = writeHeaderBuf.size();
        entry.offset = mergedOffsetHeader;
        DBWriter::writeIndexEntryToFile(idxOutHeader, indexBuffer, entry);
        mergedOffset += qe.length + sequencepadding;
        mergedOffsetHeader += writeHeaderBuf.size();
    }

    fclose(fout);
    fclose(idxOut);
    fclose(foutHeader);
    fclose(foutLookup);
    fclose(idxOutHeader);
    for (size_t i = 0; i < inFileSeq.size(); i++) {
        fclose(inFileSeq[i]);
        fclose(inFileHeader[i]);
        FileUtil::remove(dataFiles[i]);
        FileUtil::remove(indexFiles[i]);
        FileUtil::remove(dataFilesHeader[i]);
        FileUtil::remove(indexFilesHeader[i]);
    }
    return 0;
}

static bool compareByLengthDescending(const std::pair<size_t, size_t> &x, const std::pair<size_t, size_t> &y) {
    return (x.first != y.first) ? x.first > y.first : x.second < y.second;
}

struct CompareOutOffset {
    const std::vector<size_t> &outOffsets;

    bool operator()(size_t x, size_t y) const {
        return outOffsets[x] < outOffsets[y];
    }
};

static void writeInLengthOrder(DBReader<DBKeyType> &reader, const std::string &dataFile, const std::vector<std::pair<size_t, size_t>> &lengthOrder,
                               size_t identifierOffset, size_t threads, size_t memoryLimit) {
    const DBReader<DBKeyType>::Index *index = reader.getIndex();
    const size_t entries = reader.getSize();
    std::vector<size_t> outOffsets(entries);
    std::vector<size_t> dataOffsets(threads + 1, 0);
    std::vector<size_t> indexOffsets(threads + 1, 0);

    size_t arrayMemory = entries * (sizeof(std::pair<size_t, size_t>) + sizeof(size_t));
    size_t chunkSize = (memoryLimit > arrayMemory) ? (memoryLimit - arrayMemory) / (2 * threads) : 0;
    chunkSize = std::min(chunkSize, std::min((reader.getDataSize() + threads - 1) / threads, static_cast<size_t>(64 * 1024 * 1024)));
    std::vector<size_t> chunkStarts;
    size_t maxChunkSize = 0;
    for (size_t i = 0, currentSize = 0; i < entries; i++) {
        if (i == 0 || currentSize + index[i].length > chunkSize) {
            chunkStarts.push_back(i);
            currentSize = 0;
        }
        currentSize += index[i].length;
        maxChunkSize = std::max(maxChunkSize, currentSize);
    }
    chunkStarts.push_back(entries);

    std::string dataFileTmp = dataFile + ".tmp";
    std::string indexFile = dataFile + ".index";
    std::string indexFileTmp = indexFile + ".tmp";
    FILE *dataIn = FileUtil::openFileOrDie(dataFile.c_str(), "r", true);
    FILE *dataOut = FileUtil::openAndDelete(dataFileTmp.c_str(), "w");
    FILE *indexOut = FileUtil::openAndDelete(indexFileTmp.c_str(), "w");
#pragma omp parallel num_threads(threads)
    {
        std::vector<char> indexBuffer(1024 * 1024);
#pragma omp for schedule(static)
        for (size_t block = 0; block < threads; block++) {
            for (size_t i = entries * block / threads; i < entries * (block + 1) / threads; i++) {
                dataOffsets[block + 1] += index[lengthOrder[i].second].length;
            }
        }
#pragma omp single
        for (size_t block = 0; block < threads; block++) {
            dataOffsets[block + 1] += dataOffsets[block];
        }
#pragma omp for schedule(static)
        for (size_t block = 0; block < threads; block++) {
            size_t offset = dataOffsets[block];
            for (size_t i = entries * block / threads; i < entries * (block + 1) / threads; i++) {
                size_t id = lengthOrder[i].second;
                outOffsets[id] = offset;
                indexOffsets[block + 1] += DBWriter::indexToBuffer(indexBuffer.data(), identifierOffset + i, offset, index[id].length);
                offset += index[id].length;
            }
        }
#pragma omp single
        for (size_t block = 0; block < threads; block++) {
            indexOffsets[block + 1] += indexOffsets[block];
        }
#pragma omp for schedule(static)
        for (size_t block = 0; block < threads; block++) {
            size_t writeOffset = indexOffsets[block];
            size_t bufferPos = 0;
            for (size_t i = entries * block / threads; i < entries * (block + 1) / threads; i++) {
                if (bufferPos + 1024 > indexBuffer.size()) {
                    FileUtil::pwriteAll(fileno(indexOut), indexFileTmp.c_str(), indexBuffer.data(), bufferPos, writeOffset);
                    writeOffset += bufferPos;
                    bufferPos = 0;
                }
                size_t id = lengthOrder[i].second;
                bufferPos += DBWriter::indexToBuffer(indexBuffer.data() + bufferPos, identifierOffset + i, outOffsets[id], index[id].length);
            }
            FileUtil::pwriteAll(fileno(indexOut), indexFileTmp.c_str(), indexBuffer.data(), bufferPos, writeOffset);
        }

        std::vector<char> readBuffer(maxChunkSize);
        std::vector<char> writeBuffer(maxChunkSize);
        std::vector<size_t> chunkOrder;
#pragma omp for schedule(dynamic, 1)
        for (size_t chunk = 0; chunk < chunkStarts.size() - 1; chunk++) {
            size_t first = chunkStarts[chunk];
            size_t last = chunkStarts[chunk + 1];
            size_t readOffset = index[first].offset;
            FileUtil::preadAll(fileno(dataIn), dataFile.c_str(), readBuffer.data(), index[last - 1].offset + index[last - 1].length - readOffset, readOffset);
            chunkOrder.resize(last - first);
            for (size_t i = first; i < last; i++) {
                chunkOrder[i - first] = i;
            }
            CompareOutOffset compare = { outOffsets };
            SORT_SERIAL(chunkOrder.begin(), chunkOrder.end(), compare);
            size_t bufferStart = 0;
            size_t fileOffset = outOffsets[chunkOrder[0]];
            size_t writePos = 0;
            for (size_t i = 0; i < chunkOrder.size(); i++) {
                size_t id = chunkOrder[i];
                if (outOffsets[id] != fileOffset + writePos - bufferStart) {
                    FileUtil::pwriteAll(fileno(dataOut), dataFileTmp.c_str(), writeBuffer.data() + bufferStart, writePos - bufferStart, fileOffset);
                    bufferStart = writePos;
                    fileOffset = outOffsets[id];
                }
                memcpy(writeBuffer.data() + writePos, readBuffer.data() + index[id].offset - readOffset, index[id].length);
                writePos += index[id].length;
            }
            FileUtil::pwriteAll(fileno(dataOut), dataFileTmp.c_str(), writeBuffer.data() + bufferStart, writePos - bufferStart, fileOffset);
        }
    }
    if (fclose(dataIn) != 0 || fclose(dataOut) != 0 || fclose(indexOut) != 0) {
        Debug(Debug::ERROR) << "Cannot close database " << dataFile << "\n";
        EXIT(EXIT_FAILURE);
    }
    FileUtil::move(dataFileTmp.c_str(), dataFile.c_str());
    FileUtil::move(indexFileTmp.c_str(), indexFile.c_str());
}

void processSeqBatch(Parameters & par, DBWriter &seqWriter, DBWriter &hdrWriter, BaseMatrix *subMat, int querySeqType,
                     Masker ** masker, Sequence ** seqs, size_t currId,
                     std::vector<std::pair<std::vector<char>, std::string>> &entries, const size_t entriesSize,
                     unsigned int shuffleSplits){
    if(masker[0] == NULL){
        for(int i = 0; i < par.threads; i++){
            masker[i] = new Masker(*subMat);
            seqs[i] = new Sequence(par.maxSeqLen, querySeqType, subMat, 0, false, false);
        }
    }

#pragma omp parallel num_threads(par.threads)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
#pragma omp for schedule(dynamic, 10)
        for (size_t i = 0; i < entriesSize; i++) {
            seqs[thread_idx]->mapSequence(currId + i, currId + i, entries[i].first.data(), entries[i].first.size());
            const unsigned char *numSequence = seqs[thread_idx]->numSequence;
            std::copy_n(numSequence, seqs[thread_idx]->L, entries[i].first.begin());
            masker[thread_idx]->maskSequence(*seqs[thread_idx], par.maskMode, par.maskProb, par.maskLowerCaseMode,
                                             par.maskNrepeats);

            for (int j = 0; j < seqs[thread_idx]->L; j++) {
                entries[i].first[j] = (numSequence[j] == masker[thread_idx]->maskLetterNum) ? entries[i].first[j] + 32
                                                                                            : entries[i].first[j];
            }
        }
    }

    for (size_t i = 0; i < entriesSize; i++) {
        size_t id = currId + i;
        size_t splitIdx = id % shuffleSplits;
        seqWriter.writeData(entries[i].first.data(), entries[i].first.size(), currId + i, splitIdx, false);
        hdrWriter.writeData(entries[i].second.c_str(), entries[i].second.length(), currId + i, splitIdx);
    }
}

static bool isNucleotideSequence(const char *seq, size_t len) {
    size_t cnt = 0;
    for (size_t i = 0; i < len; i++) {
        switch (toupper(seq[i])) {
            case 'T':
            case 'A':
            case 'G':
            case 'C':
            case 'U':
            case 'N':
                cnt++;
                break;
        }
    }
    const float nuclDNAFraction = static_cast<float>(cnt) / static_cast<float>(len);
    return nuclDNAFraction > 0.9;
}

static DBKeyType writeFilesInParallel(Parameters &par, const std::vector<std::string> &filenames, const std::string &dataFile,
                                      std::vector<unsigned int> *sourceLookup, size_t shuffleSplits, size_t &isNuclCnt, size_t &sampleCount) {
    const size_t fileCount = filenames.size();
    const int threads = std::min(par.threads, static_cast<int>(fileCount));
    const std::string dataFiles[2] = {dataFile, dataFile + "_h"};
    std::vector<size_t> entryCount(fileCount, 0);
    std::vector<std::vector<size_t>> noIdentifier(fileCount);
    std::vector<char> isNucleotide(fileCount * 10, 0);
    // sizes in pass 0, then offsets
    std::vector<size_t> splitOffsets(fileCount * 2 * shuffleSplits, 0);
    std::vector<size_t> fileEntryOffsets(fileCount + 1, 0);
    size_t *entryLength[2] = {NULL, NULL};
    FILE *dataOut[2] = {NULL, NULL};
    size_t bufferSize = std::min(static_cast<size_t>(1024 * 1024), Util::computeMemory(par.splitMemoryLimit) / (threads * 2 * shuffleSplits));
    Debug::Progress progress(2 * fileCount);
    for (size_t pass = 0; pass < 2; pass++) {
        if (pass == 1) {
            for (size_t fileIdx = 0; fileIdx < fileCount; fileIdx++) {
                for (size_t i = 0; i < noIdentifier[fileIdx].size(); i++) {
                    Debug(Debug::WARNING) << "Cannot extract identifier from entry " << noIdentifier[fileIdx][i] << "\n";
                }
                if (entryCount[fileIdx] == 0) {
                    Debug(Debug::WARNING) << "File " << FileUtil::baseName(filenames[fileIdx]) << " is empty or invalid and was ignored\n";
                }
                for (size_t i = 0; sampleCount < 10 && i < std::min(entryCount[fileIdx], static_cast<size_t>(10)); i++) {
                    isNuclCnt += isNucleotide[fileIdx * 10 + i];
                    sampleCount++;
                }
                fileEntryOffsets[fileIdx + 1] = fileEntryOffsets[fileIdx] + entryCount[fileIdx];
            }
            for (size_t type = 0; type < 2; type++) {
                size_t offset = 0;
                for (size_t split = 0; split < shuffleSplits; split++) {
                    for (size_t fileIdx = 0; fileIdx < fileCount; fileIdx++) {
                        size_t fileSplit = (split + shuffleSplits - (par.identifierOffset + fileEntryOffsets[fileIdx]) % shuffleSplits) % shuffleSplits;
                        size_t bytes = splitOffsets[(fileIdx * 2 + type) * shuffleSplits + fileSplit];
                        splitOffsets[(fileIdx * 2 + type) * shuffleSplits + fileSplit] = offset;
                        offset += bytes;
                        if (type == 0) {
                            sourceLookup[split].insert(sourceLookup[split].end(), (entryCount[fileIdx] + shuffleSplits - 1 - fileSplit) / shuffleSplits, fileIdx);
                        }
                    }
                }
                entryLength[type] = new(std::nothrow) size_t[fileEntryOffsets[fileCount]];
                Util::checkAllocation(entryLength[type], "Can not allocate entryLength memory in writeFilesInParallel");
                for (size_t i = 0; i < shuffleSplits; i++) {
                    std::string splitFile = dataFiles[type] + "." + SSTR(i);
                    if (FileUtil::fileExists(splitFile.c_str())) {
                        FileUtil::remove(splitFile.c_str());
                    }
                }
                dataOut[type] = FileUtil::openAndDelete(dataFiles[type].c_str(), "w");
            }
        }
#pragma omp parallel num_threads(threads)
        {
            std::string header;
            header.reserve(1024);
            std::vector<std::string> buffers(2 * shuffleSplits);
            if (pass == 1) {
                for (size_t i = 0; i < buffers.size(); i++) {
                    buffers[i].reserve(bufferSize);
                }
            }
#pragma omp for schedule(dynamic, 1)
            for (size_t fileIdx = 0; fileIdx < fileCount; fileIdx++) {
                progress.updateProgress();
                size_t *offsets = &splitOffsets[fileIdx * 2 * shuffleSplits];
                KSeqWrapper *kseq = KSeqFactory(filenames[fileIdx].c_str());
                size_t entry = 0;
                while (kseq->ReadEntry()) {
                    const KSeqWrapper::KSeqEntry &e = kseq->entry;
                    if (e.name.l == 0) {
                        Debug(Debug::ERROR) << "Fasta entry " << entry << " is invalid\n";
                        EXIT(EXIT_FAILURE);
                    }
                    header.append(e.name.s, e.name.l);
                    if (e.comment.l > 0) {
                        header.append(" ", 1);
                        header.append(e.comment.s, e.comment.l);
                    }
                    if (pass == 0 && entry < 10) {
                        isNucleotide[fileIdx * 10 + entry] = isNucleotideSequence(e.sequence.s, e.sequence.l);
                    }
                    if (pass == 0 && Util::parseFastaHeader(header.c_str()).empty()) {
                        noIdentifier[fileIdx].push_back(entry);
                    }
                    const char *data[2] = {e.sequence.s, header.c_str()};
                    const size_t length[2] = {e.sequence.l, header.length()};
                    for (size_t type = 0; type < 2; type++) {
                        size_t size = length[type] + 2;
                        size_t &offset = offsets[type * shuffleSplits + entry % shuffleSplits];
                        if (pass == 0) {
                            offset += size;
                            continue;
                        }
                        entryLength[type][fileEntryOffsets[fileIdx] + entry] = size;
                        std::string &buffer = buffers[type * shuffleSplits + entry % shuffleSplits];
                        if (buffer.size() + size > bufferSize) {
                            FileUtil::pwriteAll(fileno(dataOut[type]), dataFiles[type].c_str(), buffer.data(), buffer.size(), offset);
                            offset += buffer.size();
                            buffer.clear();
                        }
                        if (size > bufferSize) {
                            FileUtil::pwriteAll(fileno(dataOut[type]), dataFiles[type].c_str(), data[type], length[type], offset);
                            offset += length[type];
                        } else {
                            buffer.append(data[type], length[type]);
                        }
                        buffer.append("\n\0", 2);
                    }
                    header.clear();
                    entry++;
                }
                entryCount[fileIdx] = entry;
                if (pass == 1) {
                    for (size_t i = 0; i < buffers.size(); i++) {
                        size_t type = i / shuffleSplits;
                        FileUtil::pwriteAll(fileno(dataOut[type]), dataFiles[type].c_str(), buffers[i].data(), buffers[i].size(), offsets[i]);
                        buffers[i].clear();
                    }
                }
                delete kseq;
            }
        }
    }

    const size_t entries = fileEntryOffsets[fileCount];
    char buffer[1024];
    for (size_t type = 0; type < 2; type++) {
        std::string indexFile = dataFiles[type] + ".index";
        FILE *indexOut = FileUtil::openAndDelete(indexFile.c_str(), "w");
        size_t offset = 0;
        for (size_t split = 0; split < shuffleSplits; split++) {
            for (size_t id = (split + shuffleSplits - par.identifierOffset % shuffleSplits) % shuffleSplits; id < entries; id += shuffleSplits) {
                size_t len = DBWriter::indexToBuffer(buffer, par.identifierOffset + id, offset, entryLength[type][id]);
                if (fwrite(buffer, sizeof(char), len, indexOut) != len) {
                    Debug(Debug::ERROR) << "Cannot write to index file " << indexFile << "\n";
                    EXIT(EXIT_FAILURE);
                }
                offset += entryLength[type][id];
            }
        }
        if (fclose(indexOut) != 0 || fclose(dataOut[type]) != 0) {
            Debug(Debug::ERROR) << "Cannot close database " << dataFiles[type] << "\n";
            EXIT(EXIT_FAILURE);
        }
        delete[] entryLength[type];
    }
    return entries;
}

enum DataFileType { SEQUENCE_DATA, HEADER_DATA, HEADER_OFFSETS, DATA_FILE_TYPE_COUNT };
static const char *const DATA_FILE_SUFFIXES[DATA_FILE_TYPE_COUNT] = {".", "_h.", "_h.index."};

struct LengthRangeLayout {
    size_t length;
    size_t sequenceCount;
    size_t headerSize;
    size_t firstKey;
    size_t offsets[DATA_FILE_TYPE_COUNT];
    size_t fileIdx;

    static bool compareByLength(const LengthRangeLayout &first, const LengthRangeLayout &second) {
        return first.length > second.length;
    }
};

struct InputSplit {
    size_t fileIdx;
    size_t start;
    size_t end;
};

// block header { length, offset in length, size, stored size }
static const size_t COMPRESSED_BLOCK_HEADER_SIZE = 4 * sizeof(uint64_t);
static const size_t MAX_COMPRESSED_BLOCK_SIZE = 64 * 1024;

static size_t getCompressedBlockHeaderSize(size_t entryCount, size_t lengthCount, size_t dataSize) {
    return (DATA_FILE_TYPE_COUNT * (std::min(entryCount, lengthCount) + 1) + dataSize / MAX_COMPRESSED_BLOCK_SIZE) * COMPRESSED_BLOCK_HEADER_SIZE;
}

static void copyToCompressedBlocks(char *buffer, size_t &written, const char *data, size_t size) {
    while (size > 0) {
        size_t bytes = std::min(size, MAX_COMPRESSED_BLOCK_SIZE - written % MAX_COMPRESSED_BLOCK_SIZE);
        memcpy(buffer + (written / MAX_COMPRESSED_BLOCK_SIZE + 1) * COMPRESSED_BLOCK_HEADER_SIZE + written, data, bytes);
        written += bytes;
        data += bytes;
        size -= bytes;
    }
}

struct SentLengthRow {
    uint64_t flush;
    uint64_t fileIdx;
    uint64_t length;
    uint64_t sequenceCount;
    uint64_t headerSize;
    uint64_t starts[DATA_FILE_TYPE_COUNT];
    uint64_t ends[DATA_FILE_TYPE_COUNT];

    static bool compareByLength(const SentLengthRow &first, const SentLengthRow &second) {
        if (first.length != second.length) {
            return first.length > second.length;
        }
        return first.flush < second.flush;
    }

    static bool compareByFlush(const SentLengthRow &first, const SentLengthRow &second) {
        if (first.flush != second.flush) {
            return first.flush < second.flush;
        }
        return first.length > second.length;
    }
};

struct SentFlush {
    size_t inputSplit;
    size_t inputSplitFlush;
    std::vector<SentLengthRow> rows;

    static bool compareByInputSplit(const SentFlush &first, const SentFlush &second) {
        if (first.inputSplit != second.inputSplit) {
            return first.inputSplit < second.inputSplit;
        }
        return first.inputSplitFlush < second.inputSplitFlush;
    }
};

static bool compareRangeToLength(const LengthRangeLayout &range, size_t length) {
    return range.length > length;
}

static bool compareRangeToFile(const LengthRangeLayout &range, size_t fileIdx) {
    return range.fileIdx < fileIdx;
}

static bool compareRowToLength(const SentLengthRow &row, size_t length) {
    return row.length > length;
}

struct SequenceRange {
    size_t node;
    size_t fileIdx;
    size_t start;
    size_t end;
    size_t directStart;
    size_t directEnd;
    size_t edgeOffset;
    size_t sentOffset;
};

static bool compareOffsetToSequenceRange(size_t sentOffset, const SequenceRange &seqRange) {
    return sentOffset < seqRange.sentOffset;
}

static void flushBufferToExchange(char *buffer, size_t bufferPos, char *sortedBuffer, ZSTD_CCtx *cctx, size_t inputSplit, size_t inputSplitFlush,
                                  FILE *exchangeFile, const std::string &exchangeFileName, FILE *sequenceFile, const std::string &sequenceFileName,
                                  std::vector<SentFlush> &sentFlushes, size_t &exchangeSize, size_t &writtenSequenceSize, size_t sentSequenceFileIdx) {
    SentFlush flush;
    flush.inputSplit = inputSplit;
    flush.inputSplitFlush = inputSplitFlush;
    std::unordered_map<size_t, size_t> lengthRows;
    for (size_t pos = 0; pos < bufferPos; ) {
        size_t seqSize = strlen(buffer + pos) + 1;
        size_t hdrSize = strlen(buffer + pos + seqSize) + 1;
        std::unordered_map<size_t, size_t>::iterator it = lengthRows.find(seqSize - 2);
        if (it == lengthRows.end()) {
            SentLengthRow row = {0, sentSequenceFileIdx, seqSize - 2, 0, 0, {}, {}};
            it = lengthRows.insert(std::make_pair(seqSize - 2, flush.rows.size())).first;
            flush.rows.push_back(row);
        }
        flush.rows[it->second].sequenceCount++;
        flush.rows[it->second].headerSize += hdrSize;
        pos += seqSize + hdrSize;
    }
    SORT_SERIAL(flush.rows.begin(), flush.rows.end(), SentLengthRow::compareByLength);

    size_t rowCount = flush.rows.size();
    std::vector<size_t> lengthSizes(DATA_FILE_TYPE_COUNT * rowCount);
    for (size_t i = 0; i < rowCount; i++) {
        lengthSizes[SEQUENCE_DATA * rowCount + i] = flush.rows[i].sequenceCount * (flush.rows[i].length + 2);
        lengthSizes[HEADER_DATA * rowCount + i] = flush.rows[i].headerSize;
        lengthSizes[HEADER_OFFSETS * rowCount + i] = flush.rows[i].sequenceCount * sizeof(uint64_t);
    }

    std::vector<size_t> lengthSortedOffsets(DATA_FILE_TYPE_COUNT * rowCount, 0);
    size_t sortedPos = 0;
    for (size_t fileType = 0; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
        for (size_t i = 0; i < flush.rows.size(); i++) {
            size_t lengthIndex = fileType * rowCount + i;
            lengthSortedOffsets[lengthIndex] = sortedPos;
            for (size_t compressedBlock = 0; compressedBlock * MAX_COMPRESSED_BLOCK_SIZE < lengthSizes[lengthIndex]; compressedBlock++) {
                size_t blockOffset = compressedBlock * MAX_COMPRESSED_BLOCK_SIZE;
                uint64_t blockHeader[COMPRESSED_BLOCK_HEADER_SIZE / sizeof(uint64_t)] = { flush.rows[i].length, blockOffset, std::min(MAX_COMPRESSED_BLOCK_SIZE, lengthSizes[lengthIndex] - blockOffset) };
                memcpy(sortedBuffer + sortedPos, blockHeader, COMPRESSED_BLOCK_HEADER_SIZE);
                sortedPos += COMPRESSED_BLOCK_HEADER_SIZE + blockHeader[2];
            }
        }
    }

    std::vector<size_t> writtenSizes(DATA_FILE_TYPE_COUNT * rowCount, 0);
    for (size_t pos = 0; pos < bufferPos; ) {
        size_t seqSize = strlen(buffer + pos) + 1;
        size_t hdrSize = strlen(buffer + pos + seqSize) + 1;
        size_t row = std::lower_bound(flush.rows.begin(), flush.rows.end(), seqSize - 2, compareRowToLength) - flush.rows.begin();
        size_t seqIdx = SEQUENCE_DATA * rowCount + row;
        size_t hdrIdx = HEADER_DATA * rowCount + row;
        size_t offsetIdx = HEADER_OFFSETS * rowCount + row;
        uint64_t headerOffset = writtenSizes[hdrIdx];
        copyToCompressedBlocks(sortedBuffer + lengthSortedOffsets[seqIdx], writtenSizes[seqIdx], buffer + pos, seqSize);
        copyToCompressedBlocks(sortedBuffer + lengthSortedOffsets[hdrIdx], writtenSizes[hdrIdx], buffer + pos + seqSize, hdrSize);
        copyToCompressedBlocks(sortedBuffer + lengthSortedOffsets[offsetIdx], writtenSizes[offsetIdx], (const char *) &headerOffset, sizeof(uint64_t));
        pos += seqSize + hdrSize;
    }

    size_t compressedPos = 0;
    size_t pos = 0;
    for (size_t fileType = 0; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
        for (size_t i = 0; i < flush.rows.size(); i++) {
            flush.rows[i].starts[fileType] = compressedPos;
            size_t lengthIndex = fileType * rowCount + i;
            for (size_t compressedBlock = 0; compressedBlock * MAX_COMPRESSED_BLOCK_SIZE < lengthSizes[lengthIndex]; compressedBlock++) {
                uint64_t blockHeader[COMPRESSED_BLOCK_HEADER_SIZE / sizeof(uint64_t)];
                memcpy(blockHeader, sortedBuffer + pos, COMPRESSED_BLOCK_HEADER_SIZE);
                const char *data = sortedBuffer + pos + COMPRESSED_BLOCK_HEADER_SIZE;
                char *compressed = buffer + compressedPos + COMPRESSED_BLOCK_HEADER_SIZE;
                size_t storedSize = ZSTD_compressCCtx(cctx, compressed, blockHeader[2] - 1, data, blockHeader[2], 1);
                if (ZSTD_isError(storedSize)) {
                    memcpy(compressed, data, blockHeader[2]);
                    storedSize = blockHeader[2];
                }
                blockHeader[3] = storedSize;
                memcpy(buffer + compressedPos, blockHeader, COMPRESSED_BLOCK_HEADER_SIZE);
                compressedPos += COMPRESSED_BLOCK_HEADER_SIZE + storedSize;
                pos += COMPRESSED_BLOCK_HEADER_SIZE + blockHeader[2];
            }
            flush.rows[i].ends[fileType] = compressedPos;
        }
    }

    size_t sequenceSize = flush.rows.back().ends[SEQUENCE_DATA];
    size_t sequenceOffset;
    size_t offset;
#pragma omp critical
    {
        sequenceOffset = writtenSequenceSize;
        writtenSequenceSize += sequenceSize;
        offset = exchangeSize;
        exchangeSize += compressedPos - sequenceSize;
        for (size_t i = 0; i < flush.rows.size(); i++) {
            flush.rows[i].starts[SEQUENCE_DATA] += sequenceOffset;
            flush.rows[i].ends[SEQUENCE_DATA] += sequenceOffset;
            for (size_t fileType = HEADER_DATA; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
                flush.rows[i].starts[fileType] = flush.rows[i].starts[fileType] - sequenceSize + offset;
                flush.rows[i].ends[fileType] = flush.rows[i].ends[fileType] - sequenceSize + offset;
            }
        }
        sentFlushes.push_back(std::move(flush));
    }
    FileUtil::pwriteAll(fileno(sequenceFile), sequenceFileName.c_str(), buffer, sequenceSize, sequenceOffset);
    FileUtil::pwriteAll(fileno(exchangeFile), exchangeFileName.c_str(), buffer + sequenceSize, compressedPos - sequenceSize, offset);
}

static int createdbLinfinity(Parameters &par, const std::vector<std::string> &filenames, const std::string &dataFile, int dbType) {
    std::string planPrefix = dataFile + ".splitplan.";
    if (MMseqsNode::isMaster()) {
        std::vector<size_t> fileSizes(filenames.size());
        size_t totalSize = 0;
#pragma omp parallel for schedule(dynamic, 1) num_threads(par.threads) reduction(+:totalSize)
        for (size_t i = 0; i < filenames.size(); i++) {
            struct stat sb;
            if (FileUtil::statSharedFile(filenames[i], &sb) == false) {
                Debug(Debug::ERROR) << "File " << filenames[i] << " does not exist\n";
                EXIT(EXIT_FAILURE);
            }
            if (S_ISREG(sb.st_mode) == false) {
                Debug(Debug::ERROR) << "Cannot split " << filenames[i] << ": linfinity createdb needs a regular file\n";
                EXIT(EXIT_FAILURE);
            }
            fileSizes[i] = sb.st_size;
            totalSize += fileSizes[i];
        }

        if (dbType == -1) {
            // check for the first 10 sequences if they are nucleotide sequences
            size_t sampleCount = 0;
            size_t isNuclCnt = 0;
            for (size_t i = 0; i < filenames.size() && sampleCount < 10; i++) {
                KSeqWrapper *kseq = KSeqFactory(filenames[i].c_str());
                for (; sampleCount < 10 && kseq->ReadEntry(); sampleCount++) {
                    isNuclCnt += isNucleotideSequence(kseq->entry.sequence.s, kseq->entry.sequence.l);
                }
                delete kseq;
            }
            if (isNuclCnt == sampleCount) {
                dbType = Parameters::DBTYPE_NUCLEOTIDES;
            } else {
                dbType = Parameters::DBTYPE_AMINO_ACIDS;
            }
        }

        size_t splitSize = std::max((size_t) 1, totalSize / (MMseqsNode::nodeCount * par.threads));
        std::vector<std::vector<size_t>> fileSplitOffsets(filenames.size(), std::vector<size_t>(1, 0));
        size_t unsplitFileCount = 0;
#pragma omp parallel for schedule(dynamic, 1) num_threads(par.threads) reduction(+:unsplitFileCount)
        for (size_t i = 0; i < filenames.size(); i++) {
            std::vector<size_t> &splitOffsets = fileSplitOffsets[i];
            if (fileSizes[i] > splitSize) {
                bool isSplittable = Util::endsWith(".gz", filenames[i]) == false && Util::endsWith(".bz2", filenames[i]) == false;
                if (isSplittable) {
                    KSeqWrapper *kseq = KSeqFactory(filenames[i].c_str());
                    bool hasEntry = kseq->ReadEntry();
                    while (hasEntry && kseq->entry.sequence.l == 0) {
                        hasEntry = kseq->ReadEntry();
                    }
                    isSplittable = hasEntry && kseq->entry.qual.l == 0;
                    delete kseq;
                }
                // pzstd files start with a skippable frame
                if (isSplittable && (Util::endsWith(".zst", filenames[i]) || Util::endsWith(".zstd", filenames[i]))) {
                    FILE *handle = FileUtil::openFileOrDie(filenames[i].c_str(), "r", true);
                    uint32_t header[3];
                    isSplittable = fread(header, sizeof(uint32_t), 3, handle) == 3 && header[0] == ZSTD_MAGIC_SKIPPABLE_START && header[1] == 4;
                    if (fclose(handle) != 0) {
                        Debug(Debug::ERROR) << "Cannot close file " << filenames[i] << "\n";
                        EXIT(EXIT_FAILURE);
                    }
                }
                for (size_t cut = splitSize; isSplittable && cut < fileSizes[i]; cut += splitSize) {
                    splitOffsets.push_back(cut);
                }
                unsplitFileCount += isSplittable ? 0 : 1;
            }
            splitOffsets.push_back(fileSizes[i]);
        }

        if (unsplitFileCount > 0) {
            Debug(Debug::WARNING) << unsplitFileCount << " input files larger than " << MMseqsNode::formatBytes(splitSize) << " cannot be split and are read by one thread each\n";
            Debug(Debug::WARNING) << "Please use uncompressed FASTA or compress it with pzstd\n";
        }

        std::vector<InputSplit> inputSplits;
        std::vector<size_t> inputSplitOffsets(1, 0);
        for (size_t i = 0; i < filenames.size(); i++) {
            for (size_t j = 0; j + 1 < fileSplitOffsets[i].size(); j++) {
                InputSplit inputSplit = {i, fileSplitOffsets[i][j], fileSplitOffsets[i][j + 1]};
                inputSplits.push_back(inputSplit);
                inputSplitOffsets.push_back(inputSplitOffsets.back() + (inputSplit.end - inputSplit.start));
            }
        }

        size_t inputSplitCount = inputSplits.size();
        std::vector<size_t> nodeInputSplitOffsets(MMseqsNode::nodeCount + 1, inputSplitCount);
        nodeInputSplitOffsets[0] = 0;
        for (unsigned int node = 0; node + 1 < MMseqsNode::nodeCount; node++) {
            size_t targetSize = totalSize / MMseqsNode::nodeCount * (node + 1);
            size_t maxEnd = (inputSplitCount >= MMseqsNode::nodeCount) ? inputSplitCount - (MMseqsNode::nodeCount - node - 1) : inputSplitCount;
            size_t nearestEnd = std::lower_bound(inputSplitOffsets.begin(), inputSplitOffsets.end(), targetSize) - inputSplitOffsets.begin();
            if (nearestEnd > 0 && targetSize - inputSplitOffsets[nearestEnd - 1] <= inputSplitOffsets[nearestEnd] - targetSize) {
                nearestEnd--;
            }
            nodeInputSplitOffsets[node + 1] = std::min(std::max(nearestEnd, nodeInputSplitOffsets[node] + 1), maxEnd);
        }

        for (unsigned int node = 0; node < MMseqsNode::nodeCount; node++) {
            std::string planData = SSTR(dbType) + "\n";
            for (size_t i = nodeInputSplitOffsets[node]; i < nodeInputSplitOffsets[node + 1]; i++) {
                planData += SSTR(inputSplits[i].fileIdx) + "\t" + SSTR(inputSplits[i].start) + "\t" + SSTR(inputSplits[i].end) + "\n";
            }
            MMseqsNode::publishRunFile(planPrefix + SSTR(node), planData);
        }
        Debug(Debug::INFO) << "Converting sequences from " << filenames.size() << " files (" << MMseqsNode::formatBytes(totalSize) << " in " << inputSplitCount
                           << " input splits) on " << MMseqsNode::nodeCount << " nodes\n";
    }

    std::string planFile = planPrefix + SSTR(MMseqsNode::rank);
    std::string planText = MMseqsNode::waitForRunFile(planFile);
    char *planPos = (char *) planText.c_str();
    dbType = Util::fast_atoi<int>(planPos);
    planPos = Util::skipLine(planPos);
    std::vector<InputSplit> nodeInputSplits;
    const char *cols[3];
    while (*planPos != '\0') {
        Util::getWordsOfLine(planPos, cols, 3);
        InputSplit inputSplit = {Util::fast_atoi<size_t>(cols[0]), Util::fast_atoi<size_t>(cols[1]), Util::fast_atoi<size_t>(cols[2])};
        nodeInputSplits.push_back(inputSplit);
        planPos = Util::skipLine(planPos);
    }
    FileUtil::remove(planFile.c_str());

    std::string phaseTimes;
    Timer timer;
    std::string exchange = dataFile + "_sent_entries";
    std::string exchangeFile = exchange + "." + SSTR(MMseqsNode::rank);
    std::string edges = dataFile + "_sent_edges";
    FILE *exchangeHandle = FileUtil::openAndDelete(exchangeFile.c_str(), "w");
    std::vector<SentFlush> sentFlushes;
    size_t exchangeSize = 0;
    size_t emptySequenceCount = 0;
    size_t localThreads = std::max((size_t) 1, std::min((size_t) par.threads, nodeInputSplits.size()));
    size_t inputSize = 0;
    size_t localTmpSize = 0;
    for (size_t i = 0; i < nodeInputSplits.size(); i++) {
        size_t splitBytes = nodeInputSplits[i].end - nodeInputSplits[i].start;
        const std::string &name = filenames[nodeInputSplits[i].fileIdx];
        bool isCompressed = Util::endsWith(".gz", name) || Util::endsWith(".bz2", name) || Util::endsWith(".zst", name) || Util::endsWith(".zstd", name);
        inputSize += splitBytes;
        localTmpSize += isCompressed ? splitBytes : splitBytes / 5 * 3;
    }

    std::string dataFileNames[DATA_FILE_TYPE_COUNT];
    FILE *dataFiles[DATA_FILE_TYPE_COUNT];
    for (size_t fileType = 0; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
        dataFileNames[fileType] = dataFile + DATA_FILE_SUFFIXES[fileType] + SSTR(MMseqsNode::rank);
        dataFiles[fileType] = FileUtil::openAndDelete(dataFileNames[fileType].c_str(), "w");
    }

    // check space on each node
    std::string reason = par.localTmp.empty() ? "no --local-tmp" : MMseqsNode::checkLocalTmp(par.localTmp, dataFileNames[SEQUENCE_DATA]);
    size_t localFreeSize = reason.empty() ? FileUtil::getAvailableSpace(par.localTmp.c_str()) : 0;
    std::string localDevice = reason.empty() ? MMseqsNode::getLocalDevice(par.localTmp) : "none";
    if (reason.empty() && (localFreeSize == SIZE_MAX || localDevice.empty())) {
        reason = "it cannot be read";
        localFreeSize = 0;
        localDevice = "none";
    }
    std::string nodeLocalTmpLines = MMseqsNode::barrier(dataFile + ".local_tmp", SSTR(localTmpSize) + "\t" + SSTR(localFreeSize) + "\t" + localDevice + "\t" + reason + "\n");
    bool hasLocalTmp = false;
    std::string nodeReason;
    std::map<std::string, std::pair<size_t, size_t> > deviceLocalTmpSizes;
    char *line = (char *) nodeLocalTmpLines.c_str();
    for (unsigned int node = 0; node < MMseqsNode::nodeCount; node++, line = Util::skipLine(line)) {
        const char *columns[4] = { NULL, NULL, NULL, NULL };
        Util::getFieldsOfLine(line, columns, 4);
        std::string nodeLineReason(columns[3], Util::skipLine(line) - 1 - columns[3]);
        hasLocalTmp |= nodeLineReason != "no --local-tmp";
        if (nodeReason.empty() && nodeLineReason.empty() == false) {
            nodeReason = "node " + SSTR(node) + ": " + nodeLineReason;
        }
        std::pair<size_t, size_t> &deviceLocalTmpSize = deviceLocalTmpSizes[std::string(columns[2], columns[3] - 1 - columns[2])];
        deviceLocalTmpSize.first += Util::fast_atoi<size_t>(columns[0]);
        deviceLocalTmpSize.second = Util::fast_atoi<size_t>(columns[1]);
    }
    for (std::map<std::string, std::pair<size_t, size_t> >::const_iterator it = deviceLocalTmpSizes.begin(); nodeReason.empty() && it != deviceLocalTmpSizes.end(); ++it) {
        if (it->second.first > it->second.second) {
            nodeReason = it->first + " has " + MMseqsNode::formatBytes(it->second.second) + " (" + SSTR(it->second.second) + " bytes) free, the read sequences may need "
                         + MMseqsNode::formatBytes(it->second.first) + " (" + SSTR(it->second.first) + " bytes)";
        }
    }
    std::vector<std::string> sentSequenceFileNames(1, exchangeFile);
    std::vector<FILE *> sentSequenceFiles(1, exchangeHandle);
    if (nodeReason.empty()) {
        Debug(Debug::INFO) << "Keeping the read sequences in --local-tmp " << par.localTmp << "\n";
        sentSequenceFileNames.assign(localThreads, par.localTmp + "/" + FileUtil::baseName(dataFile) + "_sent_sequences." + SSTR(MMseqsNode::rank) + ".XXXXXX");
        sentSequenceFiles.assign(localThreads, NULL);
        for (size_t i = 0; i < sentSequenceFileNames.size(); i++) {
            int fd = mkstemp(&sentSequenceFileNames[i][0]);
            if (fd < 0 || unlink(sentSequenceFileNames[i].c_str()) != 0 || (sentSequenceFiles[i] = fdopen(fd, "r+")) == NULL) {
                Debug(Debug::ERROR) << "Cannot create " << sentSequenceFileNames[i] << "\n";
                EXIT(EXIT_FAILURE);
            }
        }
    } else if (hasLocalTmp && MMseqsNode::isMaster()) {
        MMseqsNode::reportUnusableLocalTmp("Cannot write the read sequences to --local-tmp " + par.localTmp + ": " + nodeReason);
    }
    bool usesLocalTmp = sentSequenceFiles[0] != exchangeHandle;
    std::vector<size_t> sentSequenceSizes(sentSequenceFiles.size(), 0);
    size_t readSize = 0;
    size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
    size_t entryBufferSize = static_cast<size_t>(memoryLimit * 0.95) / (2 * localThreads);
    MMseqsNode::PrintedProgress progress;
#pragma omp parallel num_threads(localThreads) reduction(+:emptySequenceCount)
    {
        char *buffer = new(std::nothrow) char[entryBufferSize];
        Util::checkAllocation(buffer, "Can not allocate buffer memory in createdb");
        char *sortedBuffer = new(std::nothrow) char[entryBufferSize];
        Util::checkAllocation(sortedBuffer, "Can not allocate sortedBuffer memory in createdb");
        ZSTD_CCtx *cctx = ZSTD_createCCtx();
        if (cctx == NULL) {
            Debug(Debug::ERROR) << "ZSTD_createCCtx() error\n";
            EXIT(EXIT_FAILURE);
        }
        size_t sentSequenceFileIdx = 0;
#ifdef OPENMP
        sentSequenceFileIdx = usesLocalTmp ? omp_get_thread_num() : 0;
#endif
        size_t &writtenSequenceSize = usesLocalTmp ? sentSequenceSizes[sentSequenceFileIdx] : exchangeSize;
#pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < nodeInputSplits.size(); i++) {
            size_t bufferPos = 0;
            size_t entryCount = 0;
            size_t lengthCount = 0;
            size_t inputSplitFlush = 0;
            KSeqWrapper *kseq = KSeqFactory(filenames[nodeInputSplits[i].fileIdx].c_str(), nodeInputSplits[i].start, nodeInputSplits[i].end);
            while (kseq->ReadEntry()) {
                const KSeqWrapper::KSeqEntry &e = kseq->entry;
                size_t nameLength = strlen(e.name.s);
                if (nameLength == 0) {
                    Debug(Debug::ERROR) << "Fasta entry in " << filenames[nodeInputSplits[i].fileIdx] << " has an empty name\n";
                    EXIT(EXIT_FAILURE);
                }
                if (e.sequence.l == 0) {
                    emptySequenceCount++;
                    continue;
                }
                size_t entrySize = e.sequence.l + nameLength + 4;
                size_t dataSize = bufferPos + entrySize + (entryCount + 1) * sizeof(uint64_t);
                if (dataSize + getCompressedBlockHeaderSize(entryCount + 1, std::max(lengthCount, e.sequence.l + 1), dataSize) > entryBufferSize) {
                    if (entrySize + sizeof(uint64_t) + getCompressedBlockHeaderSize(1, e.sequence.l + 1, entrySize + sizeof(uint64_t)) > entryBufferSize) {
                        Debug(Debug::ERROR) << "Not enough memory for entry " << e.name.s << ". Use fewer --threads or raise --split-memory-limit\n";
                        EXIT(EXIT_FAILURE);
                    }
                    flushBufferToExchange(buffer, bufferPos, sortedBuffer, cctx, i, inputSplitFlush++, exchangeHandle, exchangeFile,
                                          sentSequenceFiles[sentSequenceFileIdx], sentSequenceFileNames[sentSequenceFileIdx], sentFlushes, exchangeSize, writtenSequenceSize, sentSequenceFileIdx);
                    bufferPos = 0;
                    entryCount = 0;
                    lengthCount = 0;
                }
                memcpy(buffer + bufferPos, e.sequence.s, e.sequence.l);
                std::replace(buffer + bufferPos, buffer + bufferPos + e.sequence.l, '\0', 'X');
                bufferPos += e.sequence.l;
                buffer[bufferPos++] = '\n';
                buffer[bufferPos++] = '\0';
                memcpy(buffer + bufferPos, e.name.s, nameLength);
                bufferPos += nameLength;
                buffer[bufferPos++] = '\n';
                buffer[bufferPos++] = '\0';
                lengthCount = std::max(lengthCount, e.sequence.l + 1);
                entryCount++;
            }
            if (bufferPos > 0) {
                flushBufferToExchange(buffer, bufferPos, sortedBuffer, cctx, i, inputSplitFlush, exchangeHandle, exchangeFile,
                                      sentSequenceFiles[sentSequenceFileIdx], sentSequenceFileNames[sentSequenceFileIdx], sentFlushes, exchangeSize, writtenSequenceSize, sentSequenceFileIdx);
            }
            delete kseq;
            size_t splitBytes = nodeInputSplits[i].end - nodeInputSplits[i].start;
            size_t readEnd = __sync_add_and_fetch(&readSize, splitBytes);
            MMseqsNode::printProgress(progress, readEnd - splitBytes, readEnd, inputSize);
        }
        Util::releasePages(buffer, entryBufferSize);
        Util::releasePages(sortedBuffer, entryBufferSize);
        delete[] buffer;
        delete[] sortedBuffer;
        ZSTD_freeCCtx(cctx);
    }

    // append the row table in input split order
    SORT_SERIAL(sentFlushes.begin(), sentFlushes.end(), SentFlush::compareByInputSplit);
    std::vector<SentLengthRow> sentRows;
    for (size_t i = 0; i < sentFlushes.size(); i++) {
        for (size_t j = 0; j < sentFlushes[i].rows.size(); j++) {
            SentLengthRow row = sentFlushes[i].rows[j];
            row.flush = i;
            sentRows.push_back(row);
        }
    }
    std::vector<SentFlush>().swap(sentFlushes);
    SORT_SERIAL(sentRows.begin(), sentRows.end(), SentLengthRow::compareByLength);

    std::string nodeLine = SSTR(exchangeSize) + "\t" + SSTR(emptySequenceCount);
    for (size_t i = 0, binEnd; i < sentRows.size(); i = binEnd) {
        size_t sequenceCount = 0;
        size_t headerSize = 0;
        for (binEnd = i; binEnd < sentRows.size() && sentRows[binEnd].length == sentRows[i].length; binEnd++) {
            sequenceCount += sentRows[binEnd].sequenceCount;
            headerSize += sentRows[binEnd].headerSize;
        }
        nodeLine += "\t" + SSTR(sentRows[i].length) + "\t" + SSTR(sequenceCount) + "\t" + SSTR(headerSize) + "\t" + SSTR(binEnd - i);
    }

    if (fseeko(exchangeHandle, exchangeSize, SEEK_SET) != 0
        || fwrite(sentRows.data(), sizeof(SentLengthRow), sentRows.size(), exchangeHandle) != sentRows.size()) {
        Debug(Debug::ERROR) << "Cannot write " << exchangeFile << ". Please check the free disk space\n";
        EXIT(EXIT_FAILURE);
    }
    FileUtil::closeSharedFile(exchangeHandle, exchangeFile);
    if (usesLocalTmp == false) {
        std::vector<SentLengthRow>().swap(sentRows);
    }

    MMseqsNode::addPhaseTime(phaseTimes, "sending sequences", timer);
    std::string nodeLines = MMseqsNode::barrier(exchange + ".index", nodeLine + "\n");
    if (MMseqsNode::nodeCount > 1) {
        MMseqsNode::addPhaseTime(phaseTimes, "waiting for the other nodes to send sequences", timer);
    }

    // every node computes the same layout
    std::vector<size_t> tableOffsets(MMseqsNode::nodeCount);
    std::vector<std::vector<LengthRangeLayout>> nodeHistograms(MMseqsNode::nodeCount);
    std::vector<LengthRangeLayout> globalHistogram;
    std::vector<std::vector<size_t>> nodeTableOffsets(MMseqsNode::nodeCount, std::vector<size_t>(1, 0));
    size_t totalEmptyCount = 0;
    char *nodeLinesPos = (char *) nodeLines.c_str();
    for (unsigned int node = 0; node < MMseqsNode::nodeCount; node++) {
        tableOffsets[node] = strtoull(nodeLinesPos, &nodeLinesPos, 10);
        totalEmptyCount += strtoull(nodeLinesPos, &nodeLinesPos, 10);
        while (*nodeLinesPos != '\n') {
            LengthRangeLayout range = {0, 0, 0, 0, {}, 0};
            range.length = strtoull(nodeLinesPos, &nodeLinesPos, 10);
            range.sequenceCount = strtoull(nodeLinesPos, &nodeLinesPos, 10);
            range.headerSize = strtoull(nodeLinesPos, &nodeLinesPos, 10);
            nodeHistograms[node].push_back(range);
            nodeTableOffsets[node].push_back(nodeTableOffsets[node].back() + strtoull(nodeLinesPos, &nodeLinesPos, 10));
        }
        nodeLinesPos++;
    }

    if (totalEmptyCount > 0 && MMseqsNode::isMaster()) {
        Debug(Debug::WARNING) << totalEmptyCount << " sequences without residues are skipped\n";
    }

    for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
        std::vector<LengthRangeLayout> merged(globalHistogram.size() + nodeHistograms[node].size());
        std::merge(globalHistogram.begin(), globalHistogram.end(), nodeHistograms[node].begin(), nodeHistograms[node].end(), merged.begin(), LengthRangeLayout::compareByLength);
        globalHistogram.clear();
        for (size_t i = 0; i < merged.size(); i++) {
            if (globalHistogram.empty() == false && globalHistogram.back().length == merged[i].length) {
                globalHistogram.back().sequenceCount += merged[i].sequenceCount;
                globalHistogram.back().headerSize += merged[i].headerSize;
            } else {
                globalHistogram.push_back(merged[i]);
            }
        }
    }

    if (globalHistogram.empty()) {
        if (MMseqsNode::isMaster()) {
            Debug(Debug::ERROR) << "The input files have no entry: ";
            for (size_t fileIdx = 0; fileIdx < filenames.size(); fileIdx++) {
                Debug(Debug::ERROR) << " - " << filenames[fileIdx] << "\n";
            }
            Debug(Debug::ERROR) << "Please check your input files. Only files in fasta/fastq[.gz|.bz2|.zst] are supported\n";
        }
        EXIT(EXIT_FAILURE);
    }

    size_t key = 0;
    size_t dataSize = 0;
    std::vector<size_t> rangeSizes(globalHistogram.size());
    size_t maxFileSize = 0;
    for (size_t i = 0; i < globalHistogram.size(); i++) {
        globalHistogram[i].firstKey = key;
        key += globalHistogram[i].sequenceCount;
        rangeSizes[i] = globalHistogram[i].sequenceCount * (globalHistogram[i].length + 2 + sizeof(uint64_t)) + globalHistogram[i].headerSize;
        dataSize += rangeSizes[i];
        maxFileSize = std::max(maxFileSize, rangeSizes[i]);
    }
    // keep equal lengths together
    maxFileSize = std::max(maxFileSize, (dataSize + MMseqsNode::nodeCount - 1) / MMseqsNode::nodeCount);
    for (size_t fittingFileSize = dataSize; maxFileSize < fittingFileSize; ) {
        size_t fileSize = maxFileSize + (fittingFileSize - maxFileSize) / 2;
        size_t files = 1;
        size_t fileFill = 0;
        for (size_t i = 0; i < rangeSizes.size(); i++) {
            if (fileFill + rangeSizes[i] > fileSize) {
                files++;
                fileFill = 0;
            }
            fileFill += rangeSizes[i];
        }
        if (files <= MMseqsNode::nodeCount) {
            fittingFileSize = fileSize;
        } else {
            maxFileSize = fileSize + 1;
        }
    }

    std::vector<size_t> dataFileSizes(DATA_FILE_TYPE_COUNT * MMseqsNode::nodeCount, 0);
    std::vector<LengthRangeLayout> nodeLengthRanges;
    size_t fileIdx = 0;
    size_t fileFill = 0;
    std::string indexData;
    for (size_t i = 0; i < globalHistogram.size(); i++) {
        LengthRangeLayout &range = globalHistogram[i];
        if (fileFill + rangeSizes[i] > maxFileSize) {
            fileIdx++;
            fileFill = 0;
        }
        fileFill += rangeSizes[i];
        range.fileIdx = fileIdx;
        for (size_t fileType = 0; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
            range.offsets[fileType] = dataFileSizes[fileType * MMseqsNode::nodeCount + fileIdx];
        }
        dataFileSizes[SEQUENCE_DATA * MMseqsNode::nodeCount + fileIdx] += range.sequenceCount * (range.length + 2);
        dataFileSizes[HEADER_DATA * MMseqsNode::nodeCount + fileIdx] += range.headerSize;
        dataFileSizes[HEADER_OFFSETS * MMseqsNode::nodeCount + fileIdx] += range.sequenceCount * sizeof(uint64_t);
        if (MMseqsNode::isMaster()) {
            indexData += SSTR(range.firstKey) + "\t" + SSTR(range.offsets[SEQUENCE_DATA]) + "\t" + SSTR(range.length + 2) + "\t"
                         + SSTR(range.sequenceCount) + "\t" + SSTR(range.fileIdx) + "\n";
        }
        if (range.fileIdx == MMseqsNode::rank) {
            nodeLengthRanges.push_back(range);
        }
    }

    if (MMseqsNode::isMaster()) {
        std::string fileKeysText;
        size_t fileFirstKey = 0;
        for (size_t i = HEADER_OFFSETS * MMseqsNode::nodeCount; i < dataFileSizes.size(); i++) {
            size_t fileKeyCount = dataFileSizes[i] / sizeof(uint64_t);
            fileKeysText += SSTR(fileFirstKey) + "\t" + SSTR(fileKeyCount) + "\n";
            fileFirstKey += fileKeyCount;
        }
        size_t freeSpace = FileUtil::getAvailableSpace(FileUtil::dirName(dataFile).c_str());
        if (freeSpace < dataSize) {
            Debug(Debug::ERROR) << "Not enough free space in " << FileUtil::dirName(dataFile) << " for the sequences of " << dataFile << ": need " << dataSize << " bytes, have " << freeSpace << " bytes\n";
            EXIT(EXIT_FAILURE);
        }
        FileUtil::publishFile(dataFile + ".index", indexData);
        FileUtil::publishFile(dataFile + ".file_keys", fileKeysText);
    }

    // resize early to fail on file size limits
    size_t headerDataSize = dataFileSizes[HEADER_DATA * MMseqsNode::nodeCount + MMseqsNode::rank];
    for (size_t fileType = 0; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
        size_t dataBytes = dataFileSizes[fileType * MMseqsNode::nodeCount + MMseqsNode::rank];
        size_t truncatedSize = dataBytes + ((fileType == HEADER_OFFSETS) ? sizeof(uint64_t) : 0);
        if (ftruncate(fileno(dataFiles[fileType]), truncatedSize) != 0) {
            int error = errno;
            Debug(Debug::ERROR) << "Cannot resize " << dataFileNames[fileType] << " to " << truncatedSize << " bytes: " << strerror(error) << ". Run on more nodes if the file system limits the file size\n";
            EXIT(EXIT_FAILURE);
        }
        if (fileType == HEADER_OFFSETS) {
            FileUtil::pwriteAll(fileno(dataFiles[fileType]), dataFileNames[fileType].c_str(), (const char *) &headerDataSize, sizeof(uint64_t), dataBytes);
        }
    }

    // one writer per page
    size_t pageSize = Util::getPageSize();
    std::vector<SequenceRange> sentRanges;
    std::vector<SequenceRange> edgeRanges;
    const std::vector<LengthRangeLayout> &sentHistogram = nodeHistograms[MMseqsNode::rank];
    std::vector<size_t> binSentOffsets(usesLocalTmp ? sentHistogram.size() : 0, 0);
    size_t sentSequenceSize = 0;
    if (usesLocalTmp) {
        std::vector<size_t> rangeOffsets(globalHistogram.size());
        for (size_t i = 0; i < globalHistogram.size(); i++) {
            rangeOffsets[i] = globalHistogram[i].offsets[SEQUENCE_DATA];
        }
        std::vector<SequenceRange> nodeRanges;
        for (unsigned int node = 0; node < MMseqsNode::nodeCount; node++) {
            nodeRanges.clear();
            const std::vector<LengthRangeLayout> &histogram = nodeHistograms[node];
            // start with the local split
            std::vector<LengthRangeLayout>::const_iterator firstFileRange = std::lower_bound(globalHistogram.begin(), globalHistogram.end(), node, compareRangeToFile);
            size_t firstBin = (firstFileRange == globalHistogram.end()) ? 0 : std::lower_bound(histogram.begin(), histogram.end(), firstFileRange->length, compareRangeToLength) - histogram.begin();
            for (size_t j = 0; j < histogram.size(); j++) {
                size_t i = (firstBin + j) % histogram.size();
                const LengthRangeLayout &bin = histogram[i];
                size_t range = std::lower_bound(globalHistogram.begin(), globalHistogram.end(), bin.length, compareRangeToLength) - globalHistogram.begin();
                size_t start = rangeOffsets[range];
                rangeOffsets[range] += bin.sequenceCount * (bin.length + 2);
                if (node == MMseqsNode::rank) {
                    binSentOffsets[i] = sentSequenceSize;
                    sentSequenceSize += bin.sequenceCount * (bin.length + 2);
                }
                if (nodeRanges.empty() == false && nodeRanges.back().fileIdx == globalHistogram[range].fileIdx && nodeRanges.back().end == start) {
                    nodeRanges.back().end = rangeOffsets[range];
                } else {
                    SequenceRange seqRange = {node, globalHistogram[range].fileIdx, start, rangeOffsets[range], 0, 0, 0, (node == MMseqsNode::rank) ? binSentOffsets[i] : 0};
                    nodeRanges.push_back(seqRange);
                }
            }
            size_t nodeEdgeSize = 0;
            for (size_t i = 0; i < nodeRanges.size(); i++) {
                SequenceRange &seqRange = nodeRanges[i];
                seqRange.directStart = seqRange.start;
                seqRange.directEnd = seqRange.end;
                if (seqRange.node != seqRange.fileIdx) {
                    seqRange.directStart = std::min((seqRange.start + pageSize - 1) / pageSize * pageSize, seqRange.end);
                    seqRange.directEnd = std::max(seqRange.end / pageSize * pageSize, seqRange.directStart);
                }
                seqRange.edgeOffset = nodeEdgeSize;
                nodeEdgeSize += (seqRange.directStart - seqRange.start) + (seqRange.end - seqRange.directEnd);
                if (node == MMseqsNode::rank) {
                    sentRanges.push_back(seqRange);
                } else if (seqRange.fileIdx == MMseqsNode::rank) {
                    edgeRanges.push_back(seqRange);
                }
            }
        }
    }

    size_t seqSize = 0;
    size_t headerSize = 0;
    for (unsigned int fileIdx = 0; fileIdx < MMseqsNode::nodeCount; fileIdx++) {
        seqSize += dataFileSizes[SEQUENCE_DATA * MMseqsNode::nodeCount + fileIdx];
        headerSize += dataFileSizes[HEADER_DATA * MMseqsNode::nodeCount + fileIdx];
    }
    Debug(Debug::INFO) << "Writing the database" << (par.compressHeaders ? " and compressing the headers" : "") << ": " << key << " sequences of " << globalHistogram.size()
                       << " lengths, " << MMseqsNode::formatBytes(seqSize) << " of sequences and " << MMseqsNode::formatBytes(headerSize) << " of headers in "
                       << MMseqsNode::nodeCount << " files\n";

    // receive the compressed blocks of this node
    std::string tmpHeaderName = dataFileNames[HEADER_DATA] + ".tmp";
    {
        std::vector<FILE *> exchangeFiles(MMseqsNode::nodeCount, NULL);
        std::vector<std::vector<SentLengthRow> > nodeSentRows(MMseqsNode::nodeCount);
        std::vector<std::pair<size_t, size_t> > nodeRowRanges(MMseqsNode::nodeCount, std::make_pair(0, 0));
        for (size_t node = 0; node < MMseqsNode::nodeCount && nodeLengthRanges.empty() == false; node++) {
            const std::vector<LengthRangeLayout> &histogram = nodeHistograms[node];
            size_t firstLength = std::lower_bound(histogram.begin(), histogram.end(), nodeLengthRanges.front().length, compareRangeToLength) - histogram.begin();
            size_t lastLength = std::lower_bound(histogram.begin(), histogram.end(), nodeLengthRanges.back().length - 1, compareRangeToLength) - histogram.begin();
            nodeRowRanges[node] = std::make_pair(nodeTableOffsets[node][firstLength], nodeTableOffsets[node][lastLength]);
        }
        std::vector<std::string> sequenceFileNames(MMseqsNode::nodeCount);
        for (size_t i = 0; i < sentRanges.size(); i++) {
            sequenceFileNames[sentRanges[i].fileIdx] = dataFile + "." + SSTR(sentRanges[i].fileIdx);
        }
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
            size_t firstRow = nodeRowRanges[node].first;
            size_t lastRow = nodeRowRanges[node].second;
            if (firstRow == lastRow) {
                continue;
            }
            std::string file = exchange + "." + SSTR(node);
            nodeSentRows[node].resize(lastRow - firstRow);
            // r+ to punch read bytes
            exchangeFiles[node] = FileUtil::openSharedFile(file, "r+");
            FileUtil::preadAll(fileno(exchangeFiles[node]), file.c_str(), (char *) nodeSentRows[node].data(),
                               nodeSentRows[node].size() * sizeof(SentLengthRow), tableOffsets[node] + firstRow * sizeof(SentLengthRow));
            SORT_SERIAL(nodeSentRows[node].begin(), nodeSentRows[node].end(), SentLengthRow::compareByFlush);
        }

        // one reader per flush and data file type
        std::vector<std::vector<MMseqsNode::ExchangeReader> > readers(DATA_FILE_TYPE_COUNT);
        std::vector<std::vector<std::vector<std::pair<size_t, size_t> > > > readerLengthOffsets(DATA_FILE_TYPE_COUNT);
        std::vector<std::pair<size_t, size_t> > rowHeaderStarts;
        size_t receivedRowCount = 0;
        for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
            const std::vector<SentLengthRow> &rows = nodeSentRows[node];
            for (size_t i = 0; i < rows.size(); i++) {
                LengthRangeLayout &start = *std::lower_bound(nodeLengthRanges.begin(), nodeLengthRanges.end(), rows[i].length, compareRangeToLength);
                bool isFlushStart = i == 0 || rows[i - 1].flush != rows[i].flush;
                for (size_t fileType = usesLocalTmp ? HEADER_DATA : SEQUENCE_DATA; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
                    if (isFlushStart) {
                        MMseqsNode::ExchangeReader reader = { exchangeFiles[node], exchange + "." + SSTR(node), rows[i].starts[fileType], rows[i].ends[fileType],
                                                               std::vector<char>(), 0, 0, 0, 0, NULL, rows[i].starts[fileType], std::vector<char>(), 0, 0, { 0, 0 } };
                        readers[fileType].push_back(reader);
                        readerLengthOffsets[fileType].push_back(std::vector<std::pair<size_t, size_t> >());
                    }
                    readers[fileType].back().end = rows[i].ends[fileType];
                    readerLengthOffsets[fileType].back().push_back(std::make_pair(rows[i].length, start.offsets[fileType]));
                }
                rowHeaderStarts.push_back(std::make_pair(start.offsets[HEADER_OFFSETS], start.offsets[HEADER_DATA]));
                start.offsets[SEQUENCE_DATA] += rows[i].sequenceCount * (rows[i].length + 2);
                start.offsets[HEADER_DATA] += rows[i].headerSize;
                start.offsets[HEADER_OFFSETS] += rows[i].sequenceCount * sizeof(uint64_t);
            }
            receivedRowCount += rows.size();
            std::vector<SentLengthRow>().swap(nodeSentRows[node]);
        }

        // read local sequences in node order
        SORT_SERIAL(sentRows.begin(), sentRows.end(), SentLengthRow::compareByFlush);
        for (size_t i = 0; i < sentRows.size(); i++) {
            size_t &sentOffset = binSentOffsets[std::lower_bound(sentHistogram.begin(), sentHistogram.end(), sentRows[i].length, compareRangeToLength) - sentHistogram.begin()];
            // start another reader at wraparound
            if (i == 0 || sentRows[i - 1].flush != sentRows[i].flush || sentOffset < readerLengthOffsets[SEQUENCE_DATA].back().back().second) {
                MMseqsNode::ExchangeReader reader = { sentSequenceFiles[sentRows[i].fileIdx], sentSequenceFileNames[sentRows[i].fileIdx], sentRows[i].starts[SEQUENCE_DATA], sentRows[i].ends[SEQUENCE_DATA],
                                                       std::vector<char>(), 0, 0, 0, 0, NULL, sentRows[i].starts[SEQUENCE_DATA], std::vector<char>(), 0, 0, { 0, 0 } };
                readers[SEQUENCE_DATA].push_back(reader);
                readerLengthOffsets[SEQUENCE_DATA].push_back(std::vector<std::pair<size_t, size_t> >());
            }
            readers[SEQUENCE_DATA].back().end = sentRows[i].ends[SEQUENCE_DATA];
            readerLengthOffsets[SEQUENCE_DATA].back().push_back(std::make_pair(sentRows[i].length, sentOffset));
            sentOffset += sentRows[i].sequenceCount * (sentRows[i].length + 2);
        }
        receivedRowCount += sentRows.size();
        std::vector<SentLengthRow>().swap(sentRows);

        SORT_SERIAL(rowHeaderStarts.begin(), rowHeaderStarts.end());

        // half for reader buffers, an eighth for writes
        size_t rowSize = sizeof(SentLengthRow) + (DATA_FILE_TYPE_COUNT + 1) * sizeof(std::pair<size_t, size_t>);
        size_t usableMemory = static_cast<size_t>(memoryLimit * 0.95);
        if (receivedRowCount * rowSize >= usableMemory) {
            Debug(Debug::ERROR) << "Not enough memory for the length table of " << receivedRowCount << " rows: need more than " << receivedRowCount * rowSize << " bytes, have " << usableMemory << " bytes. Run on more nodes or with more memory\n";
            EXIT(EXIT_FAILURE);
        }
        size_t receiveMemory = usableMemory - receivedRowCount * rowSize;
        size_t readerBufferSize = receiveMemory / 2;
        size_t writeBufferSize = receiveMemory / 8;
        size_t frameSize = 1024 * 1024;
        if (par.compressHeaders && writeBufferSize < std::min(frameSize, headerDataSize)) {
            Debug(Debug::ERROR) << "Cannot fit a header frame of " << std::min(frameSize, headerDataSize) << " bytes into " << writeBufferSize << " bytes. Raise --split-memory-limit\n";
            EXIT(EXIT_FAILURE);
        }
        size_t threadWriteSize = std::max((size_t) 1, writeBufferSize / par.threads);
        BatchWriter batchWriter(writeBufferSize, par.threads, fileno(dataFiles[SEQUENCE_DATA]));

        char *writeBuffer = NULL;
        if (readers[SEQUENCE_DATA].empty() == false || readers[HEADER_DATA].empty() == false || par.compressHeaders) {
            writeBuffer = new(std::nothrow) char[writeBufferSize + MAX_COMPRESSED_BLOCK_SIZE];
            Util::checkAllocation(writeBuffer, "Can not allocate write buffer memory in createdb");
        }

        size_t maxCompressedSize = ZSTD_compressBound(frameSize);
        FILE *tmpHeaderFile = NULL;
        char *compressedFrames = NULL;
        std::vector<uint32_t> seekTable;
        size_t compressedBytes = 0;
        if (par.compressHeaders) {
            tmpHeaderFile = FileUtil::openAndDelete(tmpHeaderName.c_str(), "w");
            compressedFrames = new(std::nothrow) char[((writeBufferSize + MAX_COMPRESSED_BLOCK_SIZE) / frameSize + 1) * maxCompressedSize];
            Util::checkAllocation(compressedFrames, "Can not allocate frame memory in createdb");
        }

        std::vector<int> sequenceFds(MMseqsNode::nodeCount, -1);
        std::string edgeFileName = edges + "." + SSTR(MMseqsNode::rank);
        FILE *edgeFile = usesLocalTmp ? FileUtil::openAndDelete(edgeFileName.c_str(), "w") : NULL;
        for (size_t fileIdx = 0; fileIdx < MMseqsNode::nodeCount; fileIdx++) {
            if (sequenceFileNames[fileIdx].empty()) {
                continue;
            }
            sequenceFds[fileIdx] = (fileIdx == MMseqsNode::rank) ? fileno(dataFiles[SEQUENCE_DATA]) : FileUtil::openSharedFd(sequenceFileNames[fileIdx], O_WRONLY);
        }

        std::vector<std::pair<size_t, size_t> > compressedBlocks;
        std::vector<std::pair<size_t, size_t> > writes;
        size_t writeTotal = 0;
        for (size_t fileType = 0; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
            writeTotal += (usesLocalTmp && fileType == SEQUENCE_DATA) ? sentSequenceSize : dataFileSizes[fileType * MMseqsNode::nodeCount + MMseqsNode::rank];
        }
        MMseqsNode::PrintedProgress writeProgress;
        for (size_t fileType = 0; fileType < DATA_FILE_TYPE_COUNT; fileType++) {
            bool isCompressedHeader = par.compressHeaders && fileType == HEADER_DATA;
            for (size_t writeBufferBegin = 0; writeBufferBegin != SIZE_MAX; ) {
                compressedBlocks.clear();
                size_t nextOffset = MMseqsNode::readExchangeCompressedBlocks(readers[fileType], readerLengthOffsets[fileType], readerBufferSize, MAX_COMPRESSED_BLOCK_SIZE,
                                                                             writeBufferBegin, writeBufferBegin + writeBufferSize, writeBuffer, isCompressedHeader ? NULL : &compressedBlocks, exchange);
                if (fileType == HEADER_OFFSETS) {
#pragma omp parallel for schedule(dynamic, 1)
                    for (size_t i = 0; i < compressedBlocks.size(); i++) {
                        std::pair<size_t, size_t> blockStart = std::make_pair(compressedBlocks[i].first, SIZE_MAX);
                        uint64_t headerStart = (std::upper_bound(rowHeaderStarts.begin(), rowHeaderStarts.end(), blockStart) - 1)->second;
                        uint64_t *headerOffsets = (uint64_t *) (writeBuffer + (compressedBlocks[i].first - writeBufferBegin));
                        for (size_t j = 0; j < compressedBlocks[i].second / sizeof(uint64_t); j++) {
                            headerOffsets[j] += headerStart;
                        }
                    }
                }
                writes.clear();
                if (isCompressedHeader) {
                    size_t writeBufferEnd = std::min(nextOffset, headerDataSize);
                    // carry the last partial frame
                    size_t frameEnd = (writeBufferEnd == headerDataSize) ? writeBufferEnd : writeBufferEnd - writeBufferEnd % frameSize;
                    size_t frameCount = (frameEnd - writeBufferBegin + frameSize - 1) / frameSize;
                    size_t framesPerBatch = std::max((size_t) 1, (frameCount + par.threads - 1) / par.threads);
                    size_t batchCount = (frameCount + framesPerBatch - 1) / framesPerBatch;
                    size_t firstFrame = seekTable.size() / 2;
                    seekTable.resize(seekTable.size() + 2 * frameCount);
                    std::vector<size_t> frameBatchOffsets(batchCount + 1, 0);
#pragma omp parallel
                    {
                        ZSTD_CCtx *cctx = ZSTD_createCCtx();
                        if (cctx == NULL) {
                            Debug(Debug::ERROR) << "ZSTD_createCCtx() error\n";
                            EXIT(EXIT_FAILURE);
                        }
#pragma omp for schedule(dynamic, 1)
                        for (size_t task = 0; task < batchCount; task++) {
                            for (size_t frame = task * framesPerBatch; frame < std::min(frameCount, (task + 1) * framesPerBatch); frame++) {
                                size_t size = std::min(frameSize, frameEnd - writeBufferBegin - frame * frameSize);
                                char *compressedFrame = compressedFrames + task * framesPerBatch * maxCompressedSize + frameBatchOffsets[task + 1];
                                size_t compressedSize = ZSTD_compressCCtx(cctx, compressedFrame, maxCompressedSize, writeBuffer + frame * frameSize, size, 3);
                                if (ZSTD_isError(compressedSize)) {
                                    Debug(Debug::ERROR) << "Cannot compress headers: " << ZSTD_getErrorName(compressedSize) << "\n";
                                    EXIT(EXIT_FAILURE);
                                }
                                seekTable[2 * (firstFrame + frame)] = compressedSize;
                                seekTable[2 * (firstFrame + frame) + 1] = size;
                                frameBatchOffsets[task + 1] += compressedSize;
                            }
                        }
                        ZSTD_freeCCtx(cctx);
                    }
                    for (size_t task = 0; task < batchCount; task++) {
                        frameBatchOffsets[task + 1] += frameBatchOffsets[task];
                    }
#pragma omp parallel for schedule(dynamic, 1)
                    for (size_t task = 0; task < batchCount; task++) {
                        batchWriter.write(fileno(tmpHeaderFile), tmpHeaderName.c_str(), compressedFrames + task * framesPerBatch * maxCompressedSize,
                                          frameBatchOffsets[task + 1] - frameBatchOffsets[task], compressedBytes + frameBatchOffsets[task]);
                    }
                    compressedBytes += frameBatchOffsets.back();
                    writeTotal += frameBatchOffsets.back();
                    writeTotal -= frameEnd - writeBufferBegin;
                    memmove(writeBuffer, writeBuffer + (frameEnd - writeBufferBegin), writeBufferEnd - frameEnd);
                    writeBufferBegin = (frameEnd == headerDataSize) ? SIZE_MAX : frameEnd;
                } else {
                    SORT_SERIAL(compressedBlocks.begin(), compressedBlocks.end());
                    for (size_t i = 0; i < compressedBlocks.size(); i++) {
                        if (writes.empty() == false && writes.back().first + writes.back().second == compressedBlocks[i].first
                            && writes.back().second + compressedBlocks[i].second <= threadWriteSize) {
                            writes.back().second += compressedBlocks[i].second;
                        } else {
                            writes.push_back(compressedBlocks[i]);
                        }
                    }
#pragma omp parallel for schedule(dynamic, 1)
                    for (size_t i = 0; i < writes.size(); i++) {
                        const char *data = writeBuffer + (writes[i].first - writeBufferBegin);
                        if (usesLocalTmp == false || fileType != SEQUENCE_DATA) {
                            batchWriter.write(fileno(dataFiles[fileType]), dataFileNames[fileType].c_str(), data, writes[i].second, writes[i].first);
                            continue;
                        }
                        // whole pages to db.<file>, partial pages to the edge file
                        for (size_t pos = writes[i].first, end = pos + writes[i].second; pos < end; ) {
                            const SequenceRange &seqRange = *(std::upper_bound(sentRanges.begin(), sentRanges.end(), pos, compareOffsetToSequenceRange) - 1);
                            size_t from = seqRange.start + (pos - seqRange.sentOffset);
                            size_t to = std::min(seqRange.end, seqRange.start + (end - seqRange.sentOffset));
                            const char *fromData = data + (pos - writes[i].first);
                            size_t headEnd = std::min(to, seqRange.directStart);
                            size_t directStart = std::max(from, seqRange.directStart);
                            size_t directEnd = std::min(to, seqRange.directEnd);
                            size_t tailStart = std::max(from, seqRange.directEnd);
                            if (from < headEnd) {
                                batchWriter.write(fileno(edgeFile), edgeFileName.c_str(), fromData, headEnd - from, seqRange.edgeOffset + (from - seqRange.start));
                            }
                            if (directStart < directEnd) {
                                batchWriter.write(sequenceFds[seqRange.fileIdx], sequenceFileNames[seqRange.fileIdx].c_str(), fromData + (directStart - from), directEnd - directStart, directStart);
                            }
                            if (tailStart < to) {
                                batchWriter.write(fileno(edgeFile), edgeFileName.c_str(), fromData + (tailStart - from), to - tailStart, seqRange.edgeOffset + (seqRange.directStart - seqRange.start) + (tailStart - seqRange.directEnd));
                            }
                            pos += to - from;
                        }
                    }
                    writeBufferBegin = nextOffset;
                }
                MMseqsNode::printProgress(writeProgress, 0, batchWriter.getWrittenSize(), writeTotal);
            }
        }

        batchWriter.waitForWrites();
        MMseqsNode::printProgress(writeProgress, 0, 1, 1);
        Util::releasePages(writeBuffer, writeBufferSize + MAX_COMPRESSED_BLOCK_SIZE);
        delete[] writeBuffer;
        MMseqsNode::closeExchangeFiles(exchangeFiles, exchange);

        if (usesLocalTmp) {
            FileUtil::closeSharedFile(edgeFile, edgeFileName);
            for (size_t i = 0; i < sentSequenceFiles.size(); i++) {
                if (fclose(sentSequenceFiles[i]) != 0) {
                    Debug(Debug::ERROR) << "Cannot close " << sentSequenceFileNames[i] << "\n";
                    EXIT(EXIT_FAILURE);
                }
            }
            MMseqsNode::barrier(edges + ".index");
            for (unsigned int fileIdx = 0; fileIdx < MMseqsNode::nodeCount; fileIdx++) {
                if (sequenceFds[fileIdx] != -1 && fileIdx != MMseqsNode::rank) {
                    FileUtil::closeSharedFd(sequenceFds[fileIdx], sequenceFileNames[fileIdx]);
                }
            }
            FileUtil::remove(exchangeFile.c_str());

            // write the partial pages of other nodes
            size_t chunkSize = std::max(2 * pageSize, writeBufferSize / par.threads);
            std::vector<size_t> chunkOffsets(1, 0);
            std::vector<FILE *> edgeFiles(MMseqsNode::nodeCount, NULL);
            for (size_t i = 0; i < edgeRanges.size(); i++) {
                const SequenceRange &first = edgeRanges[chunkOffsets.back()];
                if (i + 1 == edgeRanges.size() || edgeRanges[i + 1].node != first.node || edgeRanges[i + 1].edgeOffset - first.edgeOffset >= chunkSize) {
                    chunkOffsets.push_back(i + 1);
                }
                if (edgeFiles[edgeRanges[i].node] == NULL) {
                    edgeFiles[edgeRanges[i].node] = FileUtil::openSharedFile(edges + "." + SSTR(edgeRanges[i].node), "r");
                }
            }
            size_t chunkCount = chunkOffsets.size() - 1;
#pragma omp parallel
            {
                std::vector<char> edgeBuffer;
#pragma omp for schedule(dynamic, 1)
                for (size_t chunk = 0; chunk < chunkCount; chunk++) {
                    const SequenceRange &first = edgeRanges[chunkOffsets[chunk]];
                    const SequenceRange &last = edgeRanges[chunkOffsets[chunk + 1] - 1];
                    size_t size = last.edgeOffset + (last.directStart - last.start) + (last.end - last.directEnd) - first.edgeOffset;
                    edgeBuffer.resize(size);
                    FileUtil::preadAll(fileno(edgeFiles[first.node]), (edges + "." + SSTR(first.node)).c_str(), edgeBuffer.data(), size, first.edgeOffset);
                    for (size_t i = chunkOffsets[chunk]; i < chunkOffsets[chunk + 1]; i++) {
                        const SequenceRange &seqRange = edgeRanges[i];
                        const char *data = edgeBuffer.data() + (seqRange.edgeOffset - first.edgeOffset);
                        FileUtil::pwriteAll(fileno(dataFiles[SEQUENCE_DATA]), dataFileNames[SEQUENCE_DATA].c_str(), data, seqRange.directStart - seqRange.start, seqRange.start);
                        FileUtil::pwriteAll(fileno(dataFiles[SEQUENCE_DATA]), dataFileNames[SEQUENCE_DATA].c_str(), data + (seqRange.directStart - seqRange.start), seqRange.end - seqRange.directEnd, seqRange.directEnd);
                    }
                }
            }
            MMseqsNode::closeExchangeFiles(edgeFiles, edges);
        }

        if (par.compressHeaders) {
            delete[] compressedFrames;
            uint32_t skippableHeader[2] = {ZSTD_MAGIC_SKIPPABLE_START | 0xE, static_cast<uint32_t>(seekTable.size() * sizeof(uint32_t) + ZSTD_seekTableFooterSize)};
            uint32_t footerFrames = seekTable.size() / 2;
            char footerDescriptor = 0;
            uint32_t footerMagic = ZSTD_SEEKABLE_MAGICNUMBER;
            if (fseeko(tmpHeaderFile, compressedBytes, SEEK_SET) != 0
                || fwrite(skippableHeader, sizeof(uint32_t), 2, tmpHeaderFile) != 2
                || fwrite(seekTable.data(), sizeof(uint32_t), seekTable.size(), tmpHeaderFile) != seekTable.size()
                || fwrite(&footerFrames, sizeof(uint32_t), 1, tmpHeaderFile) != 1
                || fwrite(&footerDescriptor, sizeof(char), 1, tmpHeaderFile) != 1
                || fwrite(&footerMagic, sizeof(uint32_t), 1, tmpHeaderFile) != 1) {
                Debug(Debug::ERROR) << "Cannot write to data file " << tmpHeaderName << "\n";
                EXIT(EXIT_FAILURE);
            }
            FileUtil::closeSharedFile(tmpHeaderFile, tmpHeaderName);
        }
    }

#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < DATA_FILE_TYPE_COUNT; i++) {
        FileUtil::closeSharedFile(dataFiles[i], dataFileNames[i]);
    }

    if (par.compressHeaders) {
        FileUtil::move(tmpHeaderName.c_str(), dataFileNames[HEADER_DATA].c_str());
    }
    MMseqsNode::addPhaseTime(phaseTimes, "writing the database", timer);
    std::vector<std::string> exchanges = {exchange};
    if (usesLocalTmp) {
        exchanges.push_back(edges);
    }
    MMseqsNode::removeExchanges(dataFile, exchanges.back(), exchanges, phaseTimes);

    if (MMseqsNode::isMaster()) {
        FileUtil::remove((dataFile + ".local_tmp").c_str());
        std::string sourceData;
        for (size_t i = 0; i < filenames.size(); i++) {
            sourceData += SSTR(i) + "\t" + FileUtil::baseName(filenames[i]) + "\n";
        }
        FileUtil::publishFile(dataFile + ".source", sourceData);
        DBWriter::writeDbtypeFile((dataFile + "_h").c_str(), DBReader<DBKeyType>::setExtendedDbtype(Parameters::DBTYPE_GENERIC_DB, Parameters::DBTYPE_EXTENDED_LINFINITY), par.compressHeaders);
        dbType = DBReader<DBKeyType>::setExtendedDbtype(dbType, Parameters::DBTYPE_EXTENDED_LINFINITY);
        DBWriter::writeDbtypeFile(dataFile.c_str(), dbType, false);
        Debug(Debug::INFO) << "Database type: " << Parameters::getDbTypeName(dbType) << "\n";
    }

    return EXIT_SUCCESS;
}

int createdb(int argc, const char **argv, const Command& command) {
    MMseqsNode::init();
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, false, Parameters::PARSE_VARIADIC, 0);
    if(par.gpu){
        par.createdbMode = Parameters::SEQUENCE_SPLIT_MODE_GPU;
        par.maskMode = 1;
    }else{
        par.maskMode = 0;
    }
    par.printParameters(command.cmd, argc, argv, *command.params);

    std::vector<std::string> filenames(par.filenames);
    std::string dataFile = filenames.back();
    filenames.pop_back();

    if (Util::endsWith(".tsv", filenames[0])) {
	    if (filenames.size() > 1) {
		    Debug(Debug::ERROR) << "Only one tsv file can be given\n";
		    EXIT(EXIT_FAILURE);
	    }
	    std::string tsv = filenames.back();
	    filenames.pop_back();

	    FILE* file = FileUtil::openFileOrDie(tsv.c_str(), "r", true);
	    char* line = NULL;
	    size_t len = 0;
	    ssize_t read;
	    while ((read = getline(&line, &len, file)) != -1) {
		    if (line[read - 1] == '\n') {
			    line[read - 1] = '\0';
			    read--;
		    }
		    filenames.push_back(line);
	    }
	    free(line);
	    fclose(file);
    }

    // consistent order
    SORT_SERIAL(filenames.begin(), filenames.end(), [](const std::string &a, const std::string &b) {
        return FileUtil::baseName(a) < FileUtil::baseName(b);
    });
    
    // one rank checks the input files
    if (par.createdbMode != Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH || MMseqsNode::isMaster()) {
        for (size_t i = 0; i < filenames.size(); i++) {
            if (FileUtil::directoryExists(filenames[i].c_str()) == true) {
                Debug(Debug::ERROR) << "File " << filenames[i] << " is a directory\n";
                EXIT(EXIT_FAILURE);
            }
        }
    }

    bool dbInput = false;
    if (FileUtil::fileExists(par.db1dbtype.c_str()) == true) {
        if (filenames.size() > 1) {
            Debug(Debug::ERROR) << "Only one database can be used with database input\n";
            EXIT(EXIT_FAILURE);
        }
        if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH) {
            Debug(Debug::ERROR) << "Database input cannot be combined with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << "\n";
            EXIT(EXIT_FAILURE);
        }
        dbInput = true;
        if (par.createdbMode != Parameters::SEQUENCE_SPLIT_MODE_LENGTH_DESCENDING) {
            par.createdbMode = Parameters::SEQUENCE_SPLIT_MODE_HARD;
        }
    }

    int dbType = -1;
    BaseMatrix * subMat = NULL;
    if (par.dbType == 2) {
        dbType = Parameters::DBTYPE_NUCLEOTIDES;
        subMat = new NucleotideMatrix(par.scoringMatrixFile.values.nucleotide().c_str(), 2.0, -0.0f);
    } else if(par.dbType == 1) {
        dbType = Parameters::DBTYPE_AMINO_ACIDS;
        subMat = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, -0.0f);
    }

    std::string indexFile = dataFile + ".index";
    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT && par.shuffleDatabase) {
        Debug(Debug::WARNING) << "Shuffle database cannot be combined with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_SOFT << "\n";
        Debug(Debug::WARNING) << "We recompute with --shuffle 0\n";
        par.shuffleDatabase = false;
    }

    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LENGTH_DESCENDING && par.shuffleDatabase) {
        if (par.PARAM_SHUFFLE.wasSet) {
            Debug(Debug::WARNING) << "Shuffle database cannot be combined with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LENGTH_DESCENDING << "\n";
            Debug(Debug::WARNING) << "We recompute with --shuffle 0\n";
        }
        par.shuffleDatabase = false;
    }

    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_GPU && par.shuffleDatabase == false) {
        Debug(Debug::WARNING) << "Shuffle database cannot be turned off for --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_GPU << "\n";
        Debug(Debug::WARNING) << "We recompute with --shuffle 1\n";
        par.shuffleDatabase = true;
    }

    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH && sizeof(DBKeyType) < sizeof(uint64_t)) {
        Debug(Debug::ERROR) << "--createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << " needs 64-bit IDs. Compile MMseqs2 with -DMMSEQS_INT64_IDS=1\n";
        EXIT(EXIT_FAILURE);
    }

    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH && par.filenames[0] == "stdin") {
        Debug(Debug::ERROR) << "Stdin input cannot be combined with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << "\n";
        EXIT(EXIT_FAILURE);
    }

    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH) {
        if (MMseqsNode::isMaster()) {
            if (par.maskMode == 1 || par.maskNrepeats > 0) {
                Debug(Debug::WARNING) << "Masking can only be used with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_GPU << "\n";
                Debug(Debug::WARNING) << "We recompute with --mask 0 or --mask-n-repeat 0\n";
            }
            if (par.compressed) {
                Debug(Debug::WARNING) << "Compressed database cannot be combined with --createdb-mode " << par.createdbMode << "\n";
                Debug(Debug::WARNING) << "We recompute with --compressed 0\n";
            }
            if (par.parallelRead) {
                Debug(Debug::WARNING) << "Parallel read cannot be combined with --createdb-mode " << par.createdbMode << "\n";
                Debug(Debug::WARNING) << "We recompute with --parallel-read 0\n";
            }
            if (par.identifierOffset != 0) {
                Debug(Debug::WARNING) << "Identifier offset cannot be combined with --createdb-mode " << par.createdbMode << "\n";
                Debug(Debug::WARNING) << "We recompute with --id-offset 0\n";
            }
        }
        par.maskMode = false;
        par.maskNrepeats = 0;
        par.compressed = 0;
        par.parallelRead = 0;
        par.identifierOffset = 0;
    }

    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT && par.filenames[0] == "stdin") {
        Debug(Debug::WARNING) << "Stdin input cannot be combined with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_SOFT << "\n";
        Debug(Debug::WARNING) << "We recompute with --createdb-mode 1\n";
        par.createdbMode = Parameters::SEQUENCE_SPLIT_MODE_HARD;
    }

    if ((par.maskMode == 1 || par.maskNrepeats > 0) && par.createdbMode != Parameters::SEQUENCE_SPLIT_MODE_GPU) {
        Debug(Debug::WARNING) << "Masking can only be used with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_GPU << "\n";
        Debug(Debug::WARNING) << "We recompute with --mask 0 or --mask-n-repeat 0\n";
        par.maskMode = false;
        par.maskNrepeats = 0;
    }

    const unsigned int shuffleSplits = par.shuffleDatabase ? 32 : 1;
    if ((par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT || par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LENGTH_DESCENDING) && par.compressed) {
        Debug(Debug::WARNING) << "Compressed database cannot be combined with --createdb-mode " << par.createdbMode << "\n";
        Debug(Debug::WARNING) << "We recompute with --compressed 0\n";
        par.compressed = 0;
    }

    if ((par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT || par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_GPU) && par.parallelRead) {
        Debug(Debug::WARNING) << "Parallel read cannot be combined with --createdb-mode " << par.createdbMode << "\n";
        Debug(Debug::WARNING) << "We recompute with --parallel-read 0\n";
        par.parallelRead = 0;
    }

    if (par.createdbMode != Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH) {
        if (par.PARAM_COMPRESS_HEADERS.wasSet && par.compressHeaders) {
            Debug(Debug::WARNING) << "Header compression can only be used with --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << "\n";
            Debug(Debug::WARNING) << "We recompute with --compress-headers 0\n";
        }
        par.compressHeaders = 0;
    }

    if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH) {
        delete subMat;
        return createdbLinfinity(par, filenames, dataFile, dbType);
    }

    std::string hdrDataFile = dataFile + "_h";
    std::string hdrIndexFile = dataFile + "_h.index";

    DBKeyType entries_num = 0;
    const char newline = '\n';

    size_t sampleCount = 0;
    const size_t testForNucSequence = 100;
    size_t isNuclCnt = 0;
    Debug::Progress progress;
    std::vector<unsigned int>* sourceLookup = new std::vector<unsigned int>[shuffleSplits]();
    for (size_t i = 0; i < shuffleSplits; ++i) {
        sourceLookup[i].reserve(16384);
    }
    Debug(Debug::INFO) << "Converting sequences\n";

    std::string sourceFile = dataFile + ".source";

    bool parallelRead = par.parallelRead == true && dbInput == false && par.compressed == 0 && par.threads > 1 && filenames.size() > 1;
    if (parallelRead) {
        for (size_t i = 0; i < filenames.size(); i++) {
            struct stat st;
            if (filenames[i] == "stdin" || stat(filenames[i].c_str(), &st) != 0 || S_ISREG(st.st_mode) == false) {
                parallelRead = false;
                break;
            }
        }
    }

    redoComputation:
    FILE *source = fopen(sourceFile.c_str(), "w");
    if (source == NULL) {
        Debug(Debug::ERROR) << "Cannot open " << sourceFile << " for writing\n";
        EXIT(EXIT_FAILURE);
    }
    DBWriter hdrWriter(hdrDataFile.c_str(), hdrIndexFile.c_str(), shuffleSplits, par.compressed, Parameters::DBTYPE_GENERIC_DB);
    DBWriter seqWriter(dataFile.c_str(), indexFile.c_str(), shuffleSplits, par.compressed, (dbType == -1) ? Parameters::DBTYPE_OMIT_FILE : dbType );
    if (parallelRead == false) {
        hdrWriter.open();
        seqWriter.open();
    }
    size_t headerFileOffset = 0;
    size_t seqFileOffset = 0;

    size_t fileCount = filenames.size();
    DBReader<DBKeyType>* reader = NULL;
    if (dbInput == true) {
        reader = new DBReader<DBKeyType>(par.db1.c_str(), par.db1Index.c_str(), 1, DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_LOOKUP);
        reader->open(DBReader<DBKeyType>::LINEAR_ACCCESS);
        fileCount = reader->getSize();
    }

    // setup Sequence object pointer
    Sequence ** seqs = new Sequence * [par.threads];
    Masker ** masker = new Masker * [par.threads];
    masker[0] = NULL;
    const size_t BATCH_SIZE = par.threads * 10000;
    std::vector<std::pair<std::vector<char>, std::string>> batchEntries(BATCH_SIZE);
    size_t batchPos = 0;
    for (size_t fileIdx = 0; fileIdx < fileCount; fileIdx++) {
        size_t numEntriesInCurrFile = 0;
        std::string header;
        header.reserve(1024);

        std::string sourceName;
        if (dbInput == true) {
            DBKeyType dbKey = reader->getDbKey(fileIdx);
            size_t lookupId = reader->getLookupIdByKey(dbKey);
            sourceName = reader->getLookupEntryName(lookupId);
        } else {
            sourceName = FileUtil::baseName(filenames[fileIdx]);
        }
        char buffer[4096];
        size_t len = snprintf(buffer, sizeof(buffer), "%zu\t%s\n", fileIdx, sourceName.c_str());
        size_t written = fwrite(buffer, sizeof(char), len, source);
        if (written != len) {
            Debug(Debug::ERROR) << "Cannot write to source file " << sourceFile << "\n";
            EXIT(EXIT_FAILURE);
        }
        if (parallelRead) {
            continue;
        }

        KSeqWrapper* kseq = NULL;
        if (dbInput == true) {
            kseq = new KSeqBuffer(reader->getData(fileIdx, 0), reader->getEntryLen(fileIdx) - 1);
        } else {
            kseq = KSeqFactory(filenames[fileIdx].c_str());
        }

        bool resetNotFile = par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT && kseq->type != KSeqWrapper::KSEQ_FILE;
        if (resetNotFile) {
            Debug(Debug::WARNING) << "Only uncompressed fasta files can be used with --createdb-mode 0\n";
            Debug(Debug::WARNING) << "We recompute with --createdb-mode 1\n";
        }

        bool resetIncorrectNewline = false;
        if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT && kseq->type == KSeqWrapper::KSEQ_FILE) {
            // get last byte from filenames[fileIdx].c_str()
            FILE* fp = fopen(filenames[fileIdx].c_str(), "rb");
            if (fp == NULL) {
                Debug(Debug::ERROR) << "Cannot open file " << filenames[fileIdx] << "\n";
                EXIT(EXIT_FAILURE);
            }
            int res = fseek(fp, -1, SEEK_END);
            if (res != 0) {
                Debug(Debug::ERROR) << "Cannot seek at the end of file " << filenames[fileIdx] << "\n";
                EXIT(EXIT_FAILURE);
            }
            int lastChar = fgetc(fp);
            if (lastChar == EOF) {
                Debug(Debug::ERROR) << "Error reading from " << filenames[fileIdx] << "\n";
                EXIT(EXIT_FAILURE);
            }
            if (fclose(fp) != 0) {
                Debug(Debug::ERROR) << "Error closing " << filenames[fileIdx] << "\n";
                EXIT(EXIT_FAILURE);
            }
            if (lastChar != '\n') {
                Debug(Debug::WARNING) << "Last byte is not a newline. We recompute with --createdb-mode 1\n";
                resetIncorrectNewline = true;
            }
        }
        if (resetNotFile || resetIncorrectNewline) {
            par.createdbMode = Parameters::SEQUENCE_SPLIT_MODE_HARD;
            progress.reset(SIZE_MAX);
            hdrWriter.close();
            seqWriter.close();
            delete kseq;
            if (fclose(source) != 0) {
                Debug(Debug::ERROR) << "Cannot close file " << sourceFile << "\n";
                EXIT(EXIT_FAILURE);
            }
            for (size_t i = 0; i < shuffleSplits; ++i) {
                sourceLookup[i].clear();
            }
            goto redoComputation;
        }
        while (kseq->ReadEntry()) {
            progress.updateProgress();
            const KSeqWrapper::KSeqEntry &e = kseq->entry;
            if (e.name.l == 0) {
                Debug(Debug::ERROR) << "Fasta entry " << numEntriesInCurrFile << " is invalid\n";
                EXIT(EXIT_FAILURE);
            }

            DBKeyType id = static_cast<DBKeyType>(par.identifierOffset) + entries_num;
            if (dbType == -1) {
                // check for the first 10 sequences if they are nucleotide sequences
                if (sampleCount < 10 || (sampleCount % 100) == 0) {
                    if (sampleCount < testForNucSequence) {
                        isNuclCnt += isNucleotideSequence(e.sequence.s, e.sequence.l);
                    }
                    sampleCount++;
                }
            }

            if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT) {
                if (e.newlineCount != 1) {
                    if (e.newlineCount == 0) {
                        Debug(Debug::WARNING) << "Fasta entry " << numEntriesInCurrFile << " has no newline character\n";
                    } else if (e.newlineCount > 1) {
                        Debug(Debug::WARNING) << "Multiline fasta can not be combined with --createdb-mode 1\n";
                    }
                    Debug(Debug::WARNING) << "We recompute with --createdb-mode 0\n";
                    par.createdbMode = Parameters::SEQUENCE_SPLIT_MODE_HARD;
                    progress.reset(SIZE_MAX);
                    hdrWriter.close();
                    seqWriter.close();
                    delete kseq;
                    if (fclose(source) != 0) {
                        Debug(Debug::ERROR) << "Cannot close file " << sourceFile << "\n";
                        EXIT(EXIT_FAILURE);
                    }
                    for (size_t i = 0; i < shuffleSplits; ++i) {
                        sourceLookup[i].clear();
                    }
                    goto redoComputation;
                }
            }

            header.append(e.name.s, e.name.l);
            if (e.comment.l > 0) {
                header.append(" ", 1);
                header.append(e.comment.s, e.comment.l);
            }

            std::string headerId = Util::parseFastaHeader(header.c_str());
            if (headerId.empty()) {
                // An identifier is necessary for these two cases, so we should just give up
                Debug(Debug::WARNING) << "Cannot extract identifier from entry " << numEntriesInCurrFile << "\n";
            }
            header.push_back('\n');

            // Finally write down the entry
            unsigned int splitIdx = id % shuffleSplits;
            sourceLookup[splitIdx].emplace_back(fileIdx);
            if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT) {
                // +2 to emulate the \n\0
                hdrWriter.writeIndexEntry(id, headerFileOffset + e.headerOffset, (e.sequenceOffset-e.headerOffset)+1, 0);
                seqWriter.writeIndexEntry(id, seqFileOffset + e.sequenceOffset, e.sequence.l+2, 0);
            } else if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_HARD || par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LENGTH_DESCENDING) {
                hdrWriter.writeData(header.c_str(), header.length(), id, splitIdx);
                seqWriter.writeStart(splitIdx);
                seqWriter.writeAdd(e.sequence.s, e.sequence.l, splitIdx);
                seqWriter.writeAdd(&newline, 1, splitIdx);
                seqWriter.writeEnd(id, splitIdx, true);
            } else {
                // Add to batch, allocated sequence and masker and genrate submat on the fly
                batchEntries[batchPos].first.clear();
                //batchEntries[batchPos].first.reserve(e.sequence.l);
                for(size_t j = 0; j < e.sequence.l; j++){
                    batchEntries[batchPos].first.push_back(e.sequence.s[j]);
                }
//                batchEntries[batchPos].first.push_back('\n');
                //std::copy_n(e.sequence.s, e.sequence.l, batchEntries[batchPos].first.begin());
                batchEntries[batchPos].second.clear();
                batchEntries[batchPos].second.append(header.begin(), header.end());
                batchPos++;
                if(batchPos == BATCH_SIZE){
                    if(subMat == NULL){
                        if (isNuclCnt == sampleCount) {
                            subMat = new NucleotideMatrix(par.scoringMatrixFile.values.nucleotide().c_str(), 2.0, -0.0f);
                            dbType = Parameters::DBTYPE_NUCLEOTIDES;
                        } else{
                            subMat = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, -0.0f);
                            dbType = Parameters::DBTYPE_AMINO_ACIDS;
                        }
                    }
                    processSeqBatch(par, seqWriter, hdrWriter, subMat, dbType, masker, seqs,
                                    id - (batchPos - 1), batchEntries, batchPos, shuffleSplits);
                    batchPos = 0;
                }
            }

            entries_num++;
            numEntriesInCurrFile++;
            header.clear();
        }

        if(par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_GPU && batchPos > 0){
            if(subMat == NULL){
                if (isNuclCnt == sampleCount) {
                    subMat = new NucleotideMatrix(par.scoringMatrixFile.values.nucleotide().c_str(), 2.0, -0.0f);
                    dbType = Parameters::DBTYPE_NUCLEOTIDES;
                } else {
                    subMat = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, -0.0f);
                    dbType = Parameters::DBTYPE_AMINO_ACIDS;
                }
            }
            processSeqBatch(par, seqWriter, hdrWriter, subMat, dbType, masker, seqs,
                            (par.identifierOffset + entries_num) - (batchPos - 1), batchEntries, batchPos, shuffleSplits);
        }

        if (numEntriesInCurrFile == 0) {
            Debug(Debug::WARNING) << "File " << sourceName << " is empty or invalid and was ignored\n";
        }

        delete kseq;
        if (filenames.size() > 1 && par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT) {
            size_t fileSize = FileUtil::getFileSize(filenames[fileIdx].c_str());
            headerFileOffset += fileSize;
            seqFileOffset += fileSize;
        }
    }
    if (parallelRead) {
        entries_num = writeFilesInParallel(par, filenames, dataFile, sourceLookup, shuffleSplits, isNuclCnt, sampleCount);
    }
    Debug(Debug::INFO) << "\n";
    if (fclose(source) != 0) {
        Debug(Debug::ERROR) << "Cannot close file " << sourceFile << "\n";
        EXIT(EXIT_FAILURE);
    }

    // sort
    bool gpuCompatibleDB = false;
    Timer timer;
    if(par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_GPU){
        gpuCompatibleDB = true;
        hdrWriter.closeFiles();
        seqWriter.closeFiles();
        for(unsigned int i = 0; i < shuffleSplits; i++){
            sortWithIndex(seqWriter.getDataFileNames()[i], seqWriter.getIndexFileNames()[i],
                          hdrWriter.getDataFileNames()[i], hdrWriter.getIndexFileNames()[i]);
        }
        Debug(Debug::INFO) << "Sort single files in " << timer.lap() << "\n";
        std::string lookupFile = dataFile + ".lookup";

        timer.reset();
        mergeSequentialByJointIndex(seqWriter.getDataFileNames(), seqWriter.getIndexFileNames(),
                                    hdrWriter.getDataFileNames(), hdrWriter.getIndexFileNames(),
                                    seqWriter.getDataFileName(), seqWriter.getIndexFileName(),
                                    hdrWriter.getDataFileName(), hdrWriter.getIndexFileName(),
                                    lookupFile.c_str(), sourceLookup, entries_num, shuffleSplits);
        Debug(Debug::INFO) << "Merge all files " << timer.lap() << "\n";
        hdrWriter.clearMemory();
        seqWriter.clearMemory();
        //TODO we cannot have compressed seq. dbs anymore if wanted ot have GPU compatible dbs
    } else {
        if (parallelRead == false) {
            hdrWriter.close(true, false);
            seqWriter.close(true, false);
        }
        if (par.shuffleDatabase == true) {
            DBWriter::createRenumberedDB(dataFile, indexFile, "", "", DBReader<DBKeyType>::LINEAR_ACCCESS);
            DBWriter::createRenumberedDB(hdrDataFile, hdrIndexFile, "", "", DBReader<DBKeyType>::LINEAR_ACCCESS);
        }
        if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_LENGTH_DESCENDING) {
            DBReader<DBKeyType> seqReader(dataFile.c_str(), indexFile.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX);
            seqReader.open(DBReader<DBKeyType>::NOSORT);
            std::vector<std::pair<size_t, size_t>> lengthOrder(seqReader.getSize());
#pragma omp parallel for schedule(static) num_threads(par.threads)
            for (size_t i = 0; i < lengthOrder.size(); i++) {
                lengthOrder[i] = std::make_pair(seqReader.getEntryLen(i), i);
            }
            SORT_PARALLEL(lengthOrder.begin(), lengthOrder.end(), compareByLengthDescending);
            std::vector<unsigned int> sortedLookup(lengthOrder.size());
#pragma omp parallel for schedule(static) num_threads(par.threads)
            for (size_t i = 0; i < lengthOrder.size(); i++) {
                sortedLookup[i] = sourceLookup[0][lengthOrder[i].second];
            }
            sourceLookup[0].swap(sortedLookup);
            size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
            writeInLengthOrder(seqReader, dataFile, lengthOrder, par.identifierOffset, par.threads, memoryLimit);
            seqReader.close();
            DBReader<DBKeyType> hdrReader(hdrDataFile.c_str(), hdrIndexFile.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX);
            hdrReader.open(DBReader<DBKeyType>::NOSORT);
            writeInLengthOrder(hdrReader, hdrDataFile, lengthOrder, par.identifierOffset, par.threads, memoryLimit);
            hdrReader.close();
            Debug(Debug::INFO) << "Sort by length in " << timer.lap() << "\n";
        }
        if (par.createdbMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT) {
            if (filenames.size() == 1) {
                FileUtil::symlinkAbs(filenames[0], dataFile);
                FileUtil::symlinkAbs(filenames[0], hdrDataFile);
            } else {
                for (size_t fileIdx = 0; fileIdx < filenames.size(); fileIdx++) {
                    FileUtil::symlinkAbs(filenames[fileIdx], dataFile + "." + SSTR(fileIdx));
                    FileUtil::symlinkAbs(filenames[fileIdx], hdrDataFile + "." + SSTR(fileIdx));
                }
            }
        }
        if (par.writeLookup == true) {
            DBReader<DBKeyType> readerHeader(hdrDataFile.c_str(), hdrIndexFile.c_str(), 1, DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_INDEX);
            readerHeader.open(DBReader<DBKeyType>::NOSORT);
            // create lookup file
            std::string lookupFile = dataFile + ".lookup";
            FILE* file = FileUtil::openAndDelete(lookupFile.c_str(), "w");
            std::string buffer;
            buffer.reserve(2048);
            size_t splitIdx = 0;
            size_t splitCounter = 0;
            DBReader<DBKeyType>::LookupEntry entry;
            for (size_t id = 0; id < readerHeader.getSize(); id++) {
                size_t splitSize = sourceLookup[splitIdx].size();
                if (splitSize == 0 || splitCounter > sourceLookup[splitIdx].size() - 1) {
                    splitIdx++;
                    splitCounter = 0;
                }
                char *header = readerHeader.getData(id, 0);
                entry.id = id;
                entry.entryName = Util::parseFastaHeader(header);
                if (entry.entryName.empty()) {
                    Debug(Debug::WARNING) << "Cannot extract identifier from entry " << entries_num << "\n";
                }
                entry.fileNumber = sourceLookup[splitIdx][splitCounter];
                readerHeader.lookupEntryToBuffer(buffer, entry);
                int written = fwrite(buffer.c_str(), sizeof(char), buffer.size(), file);
                if (written != (int)buffer.size()) {
                    Debug(Debug::ERROR) << "Cannot write to lookup file " << lookupFile << "\n";
                    EXIT(EXIT_FAILURE);
                }
                buffer.clear();
                splitCounter++;
            }
            if (fclose(file) != 0) {
                Debug(Debug::ERROR) << "Cannot close file " << lookupFile << "\n";
                EXIT(EXIT_FAILURE);
            }
            readerHeader.close();
        }
    }

    if (dbType == -1) {
        if (isNuclCnt == sampleCount) {
            dbType = Parameters::DBTYPE_NUCLEOTIDES;
        } else {
            dbType = Parameters::DBTYPE_AMINO_ACIDS;
        }
    }
    if(gpuCompatibleDB){
        dbType = DBReader<DBKeyType>::setExtendedDbtype(dbType, Parameters::DBTYPE_EXTENDED_GPU);
    }
    DBWriter::writeDbtypeFile(seqWriter.getDataFileName(), dbType ,par.compressed);
    DBWriter::writeDbtypeFile(hdrWriter.getDataFileName(), Parameters::DBTYPE_GENERIC_DB, par.compressed);

    Debug(Debug::INFO) << "Database type: " << Parameters::getDbTypeName(dbType) << "\n";
    if (dbInput == true) {
        reader->close();
        delete reader;
    }

    if (entries_num == 0) {
        Debug(Debug::ERROR) << "The input files have no entry: ";
        for (size_t fileIdx = 0; fileIdx < filenames.size(); fileIdx++) {
            Debug(Debug::ERROR) << " - " << filenames[fileIdx] << "\n";
        }
        Debug(Debug::ERROR) << "Please check your input files. Only files in fasta/fastq[.gz|.bz2|.zst] are supported\n";
        EXIT(EXIT_FAILURE);
    }

    if(masker[0] != NULL){
        for(int i = 0; i < par.threads; i++){
            delete masker[i];
            delete seqs[i];
        }
    }
    delete [] masker;
    delete [] seqs;

    if (subMat != NULL) {
        delete subMat;
    }

    delete[] sourceLookup;

    return EXIT_SUCCESS;
}
