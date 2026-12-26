#include <cstdio>
#include <Parameters.h>

#include "DBReader.h"
#include "Debug.h"
#include "Util.h"
#include "FileUtil.h"
#include "MMseqsNode.h"

#ifdef OPENMP
#include <omp.h>
#endif

// the header, taken from the original queryDB
static void appendFastaHeader(std::string &buffer, char *header_data, bool useHeader) {
    buffer.push_back('>');
    std::string headerStr;
    if (useHeader) {
        size_t lineLen = Util::skipLine(header_data) - header_data;
        headerStr.assign(header_data, lineLen);

        if (headerStr.length() > 0) {
            if (headerStr[headerStr.length() - 1] == '\n') {
                headerStr[headerStr.length() - 1] = ' ';
            }
        }
    } else {
        headerStr = Util::parseFastaHeader(header_data);
    }
    buffer.append(headerStr);
    buffer.push_back('\n');
}

int result2flat(int argc, const char **argv, const Command &command) {
    MMseqsNode::init();
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);
    const bool isLinfinity = DBReader<DBKeyType>::getExtendedDbtype(FileUtil::parseDbType(par.db1.c_str())) & Parameters::DBTYPE_EXTENDED_LINFINITY;
    if (isLinfinity) {
        DBReader<DBKeyType> querydb_header(par.hdr1.c_str(), (par.db1 + ".file_keys").c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA|DBReader<DBKeyType>::USE_LINFINITY);
        querydb_header.open(DBReader<DBKeyType>::NOSORT);
        querydb_header.readMmapedDataInMemory();

        DBReader<DBKeyType> seqDbr(par.db1.c_str(), par.db1Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA|DBReader<DBKeyType>::USE_LINFINITY);
        seqDbr.open(DBReader<DBKeyType>::NOSORT);

        std::string fastaFile = par.db4 + "." + SSTR(MMseqsNode::rank);
        FILE *fastaFP = FileUtil::openAndDelete(fastaFile.c_str(), "w");

        // node key splits that fit in memory
        std::vector<size_t> cluKeyOffsets = MMseqsNode::getClusterKeyOffsets(par.db3 + "_fasta.cluster_key_offsets", par.db3, seqDbr.getSize());
        std::vector<size_t> fileKeyOffsets = seqDbr.getFileKeyOffsets(MMseqsNode::nodeCount);
        size_t fileFirstKey = fileKeyOffsets[MMseqsNode::rank];
        size_t fileEndKey = fileKeyOffsets[MMseqsNode::rank + 1];
        // name, offset and representative key
        size_t keySize = querydb_header.getHeadersSize(fileFirstKey, fileEndKey) / std::max((size_t) 1, fileEndKey - fileFirstKey) + 2 * sizeof(uint64_t);
        size_t splitSize = std::max((size_t) 1, Util::computeMemory(par.splitMemoryLimit) / 8);
        std::vector<size_t> sequenceKeyOffsets = seqDbr.getSplitKeyOffsets(fileFirstKey, fileEndKey, splitSize, keySize);
        // halve splits whose names do not fit
        std::vector<size_t> splitKeyOffsets(1, fileFirstKey);
        for (size_t split = 1; split < sequenceKeyOffsets.size(); split++) {
            while (splitKeyOffsets.back() < sequenceKeyOffsets[split]) {
                splitKeyOffsets.push_back(MMseqsNode::findHeaderSplitEnd(querydb_header, splitKeyOffsets.back(), sequenceKeyOffsets[split], splitSize));
            }
        }
        Debug(Debug::INFO) << "Writing the representative sequences to " << par.db4 << ".<node>, one file per node\n";
        size_t splitCount = splitKeyOffsets.size() - 1;

        size_t entriesPerBatch = 4096;
        size_t batchesPerWrite = 4 * static_cast<size_t>(par.threads);
        std::vector<std::string> batchFastaText(batchesPerWrite);
        std::vector<size_t> batchOffsets(batchesPerWrite + 1);
        size_t fastaSize = 0;
        // unwritten tail of the file
        std::vector<char> writeBuffer;
        size_t writtenSize = 0;
        std::vector<DBKeyType> repKeys;
        Debug::Progress progress(splitCount);
        for (size_t split = 0; split < splitCount; split++) {
            progress.updateProgress();
            querydb_header.loadData(splitKeyOffsets[split], splitKeyOffsets[split + 1]);
            seqDbr.loadData(splitKeyOffsets[split], splitKeyOffsets[split + 1]);
            if (split + 1 < splitCount) {
                querydb_header.prefetchData(splitKeyOffsets[split + 1], splitKeyOffsets[split + 2]);
                seqDbr.prefetchData(splitKeyOffsets[split + 1], splitKeyOffsets[split + 2]);
            }
            MMseqsNode::readClusterKeys(par.db3, cluKeyOffsets, splitKeyOffsets[split], splitKeyOffsets[split + 1], repKeys);
            size_t entryCount = repKeys.size();
            size_t batchCount = (entryCount + entriesPerBatch - 1) / entriesPerBatch;
            for (size_t writeBegin = 0; writeBegin < batchCount; writeBegin += batchesPerWrite) {
                size_t writeEnd = std::min(batchCount, writeBegin + batchesPerWrite);
#pragma omp parallel
                {
                    unsigned int thread_idx = 0;
#ifdef OPENMP
                    thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
#pragma omp for schedule(dynamic, 1)
                    for (size_t batch = writeBegin; batch < writeEnd; batch++) {
                        std::string &buffer = batchFastaText[batch - writeBegin];
                        buffer.clear();
                        for (size_t i = batch * entriesPerBatch; i < std::min(entryCount, (batch + 1) * entriesPerBatch); i++) {
                            DBKeyType key = repKeys[i];
                            appendFastaHeader(buffer, querydb_header.getData(key, thread_idx), par.useHeader);
                            // sequence with newline, without the null byte
                            buffer.append(seqDbr.getData(key, thread_idx), seqDbr.getSeqLen(key) + 1);
                        }
                    }
                }
                batchOffsets[0] = fastaSize;
                for (size_t batch = writeBegin; batch < writeEnd; batch++) {
                    batchOffsets[batch - writeBegin + 1] = batchOffsets[batch - writeBegin] + batchFastaText[batch - writeBegin].size();
                }
                size_t bufferedSize = batchOffsets[writeEnd - writeBegin] - writtenSize;
                if (writeBuffer.size() < bufferedSize) {
                    writeBuffer.resize(bufferedSize);
                }
#pragma omp parallel for schedule(dynamic, 1)
                for (size_t batch = writeBegin; batch < writeEnd; batch++) {
                    const std::string &buffer = batchFastaText[batch - writeBegin];
                    memcpy(writeBuffer.data() + batchOffsets[batch - writeBegin] - writtenSize, buffer.data(), buffer.size());
                }
                // concurrent writes share no page
                size_t alignedSize = bufferedSize / BatchReader::MAX_READ_REQUEST_SIZE * BatchReader::MAX_READ_REQUEST_SIZE;
#pragma omp parallel for schedule(dynamic, 1)
                for (size_t offset = 0; offset < alignedSize; offset += BatchReader::MAX_READ_REQUEST_SIZE) {
                    FileUtil::pwriteAll(fileno(fastaFP), fastaFile.c_str(), writeBuffer.data() + offset, BatchReader::MAX_READ_REQUEST_SIZE, writtenSize + offset);
                }
                memmove(writeBuffer.data(), writeBuffer.data() + alignedSize, bufferedSize - alignedSize);
                writtenSize += alignedSize;
                fastaSize = batchOffsets[writeEnd - writeBegin];
            }
        }

        FileUtil::pwriteAll(fileno(fastaFP), fastaFile.c_str(), writeBuffer.data(), fastaSize - writtenSize, writtenSize);
        FileUtil::closeSharedFile(fastaFP, fastaFile);
        seqDbr.close();
        querydb_header.close();
        return EXIT_SUCCESS;
    }

    DBReader<DBKeyType> querydb_header(par.hdr1.c_str(), par.hdr1Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA|DBReader<DBKeyType>::USE_LINFINITY);
    querydb_header.open(DBReader<DBKeyType>::NOSORT);
    querydb_header.readMmapedDataInMemory();

    DBReader<DBKeyType> targetdb_header(par.hdr2.c_str(), par.hdr2Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA);
    targetdb_header.open(DBReader<DBKeyType>::NOSORT);
    targetdb_header.readMmapedDataInMemory();

    DBReader<DBKeyType> dbr_data(par.db3.c_str(), par.db3Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA|DBReader<DBKeyType>::USE_LINFINITY);
    dbr_data.open(DBReader<DBKeyType>::LINEAR_ACCCESS);

    FILE *fastaFP = FileUtil::openAndDelete(par.db4.c_str(), "w");

    size_t entriesPerBatch = 1024;
    size_t batchesPerWrite = 16 * static_cast<size_t>(par.threads);
    std::vector<std::string> batchFastaText(batchesPerWrite);
    size_t entryCount = dbr_data.getSize();
    size_t batchCount = (entryCount + entriesPerBatch - 1) / entriesPerBatch;
    for (size_t writeBegin = 0; writeBegin < batchCount; writeBegin += batchesPerWrite) {
        size_t writeEnd = std::min(batchCount, writeBegin + batchesPerWrite);
#pragma omp parallel
        {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
#pragma omp for schedule(dynamic, 1)
            for (size_t batch = writeBegin; batch < writeEnd; batch++) {
                std::string &buffer = batchFastaText[batch - writeBegin];
                buffer.clear();
                for (size_t i = batch * entriesPerBatch; i < std::min(entryCount, (batch + 1) * entriesPerBatch); i++) {
                    DBKeyType key = dbr_data.getDbKey(i);
                    appendFastaHeader(buffer, querydb_header.getDataByDBKey(key, thread_idx), par.useHeader);

                    // write data
                    char *data = dbr_data.getData(i, thread_idx);
                    const char * words[2];
                    while (*data != '\0') {
                        Util::getWordsOfLine(data, words, 2);
                        char *target_header_data = NULL;
                        size_t keyLen = 0;
                        for(size_t  i = 0; i < DbValidator::resultDb.size(); i++){
                            if(Parameters::isEqualDbtype(dbr_data.getDbtype(), DbValidator::resultDb[i])  ) {
                                keyLen = Util::skipNoneWhitespace(words[0]);
                                const DBKeyType dbKey = Util::fast_atoi<DBKeyType>(words[0]);
                                target_header_data = targetdb_header.getDataByDBKey(dbKey, thread_idx);
                            }
                        }
                        std::string dataStr;
                        if (par.useHeader == true && target_header_data != NULL)
                        {
                            dataStr = Util::parseFastaHeader(target_header_data);
                            char *endLenData = Util::skipLine(data);
                            char *dataWithoutKey = data + keyLen;
                            size_t dataToCopySize = endLenData - dataWithoutKey;
                            dataStr.append(dataWithoutKey, dataToCopySize);
                        } else {
                            char *startLine = data;
                            char *endLine = Util::skipLine(data);
                            size_t n = endLine - startLine;
                            dataStr = std::string(startLine, n);
                        }

                        // newline at the end
                        if (dataStr.length() > 0) {
                            if (dataStr[dataStr.length() - 1] != '\n') {
                                dataStr.push_back('\n');
                            }
                        }

                        buffer.append(dataStr);
                        dataStr.clear();
                        data = Util::skipLine(data);
                    }
                }
            }
        }
        for (size_t batch = writeBegin; batch < writeEnd; batch++) {
            fwrite(batchFastaText[batch - writeBegin].data(), sizeof(char), batchFastaText[batch - writeBegin].size(), fastaFP);
        }
    }

    if (ferror(fastaFP) != 0 || fclose(fastaFP) != 0) {
        Debug(Debug::ERROR) << "Cannot write file " << par.db4 << "\n";
        EXIT(EXIT_FAILURE);
    }
    targetdb_header.close();
    dbr_data.close();
    querydb_header.close();

    return EXIT_SUCCESS;
}
