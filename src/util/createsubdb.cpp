#include "Parameters.h"
#include "FileUtil.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "MMseqsNode.h"
#include "FastSort.h"

#include <climits>

#ifdef OPENMP
#include <omp.h>
#endif

int createsubdb(int argc, const char **argv, const Command& command) {
    MMseqsNode::init();
    Parameters& par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);

    const bool isLinfinity = DBReader<DBKeyType>::getExtendedDbtype(FileUtil::parseDbType(par.db2.c_str())) & Parameters::DBTYPE_EXTENDED_LINFINITY;
    if (isLinfinity) {
        // write representatives and seed requests
        DBReader<DBKeyType> reader(par.db2.c_str(), par.db2Index.c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_LINFINITY);
        reader.open(DBReader<DBKeyType>::NOSORT);
        std::vector<size_t> fileKeyOffsets = reader.getFileKeyOffsets(MMseqsNode::nodeCount);
        std::vector<size_t> cluKeyOffsets = MMseqsNode::getClusterKeyOffsets(par.db3 + ".cluster_key_offsets", par.db1, reader.getSize());
        size_t firstKey = fileKeyOffsets[MMseqsNode::rank];
        size_t keyCount = fileKeyOffsets[MMseqsNode::rank + 1] - firstKey;
        std::vector<uint64_t> representativeBits((keyCount + 63) / 64, 0);
        std::string requestFileName = MMseqsNode::getSeedMemberRequestsFile(par.db3, MMseqsNode::rank);
        FILE *requestFile = FileUtil::openAndDelete(requestFileName.c_str(), "w");
        std::vector<size_t> requestOffsets;
        size_t requestSize = 0;
        std::vector<size_t> rangeSeedMemberCounts(reader.getIndexSize(), 0);
        std::vector<ClusterPair> seedMembers;
        const size_t seedMembersPerRep = static_cast<size_t>(par.seedMembersPerRep);
        size_t splitSize = Util::computeMemory(par.splitMemoryLimit) / 16;
        size_t splitEntries = std::max((size_t) 1, splitSize / (2 * seedMembersPerRep * sizeof(ClusterPair)));

        MMseqsNode::PrintedProgress progress;
        for (size_t node = 0; node < MMseqsNode::nodeCount; node++) {
            size_t keyBegin = std::max(firstKey, cluKeyOffsets[node]);
            size_t keyEnd = std::min(firstKey + keyCount, cluKeyOffsets[node + 1]);
            if (keyBegin >= keyEnd) {
                continue;
            }
            DBReader<DBKeyType> cluDb((par.db1 + "." + SSTR(node)).c_str(), (par.db1 + ".index." + SSTR(node)).c_str(), par.threads,
                                      DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
            cluDb.open(DBReader<DBKeyType>::NOSORT);
            size_t entryEnd = cluDb.findEntryByKey(keyEnd);
            size_t splitBegin = cluDb.findEntryByKey(keyBegin);
            // read a larger entry alone
            size_t splitEnd = (splitBegin < entryEnd) ? std::max(splitBegin + 1, MMseqsNode::findSplitEnd(cluDb, splitBegin, cluDb.getIndexEntry(splitBegin).offset, splitSize, splitEntries, entryEnd)) : entryEnd;
            for (size_t nextSplitEnd = splitEnd; splitBegin < entryEnd; splitBegin = splitEnd, splitEnd = nextSplitEnd) {
                cluDb.loadData(splitBegin, splitEnd);
                if (splitEnd < entryEnd) {
                    nextSplitEnd = std::max(splitEnd + 1, MMseqsNode::findSplitEnd(cluDb, splitEnd, cluDb.getIndexEntry(splitEnd).offset, splitSize, splitEntries, entryEnd));
                    cluDb.prefetchData(splitEnd, nextSplitEnd);
                }
                seedMembers.resize((splitEnd - splitBegin) * seedMembersPerRep);
#pragma omp parallel num_threads(par.threads)
                {
                    unsigned int thread_idx = 0;
#ifdef OPENMP
                    thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
                    char keyBuffer[255];
                    std::vector<DBKeyType> members;
#pragma omp for schedule(dynamic, 100)
                    for (size_t i = splitBegin; i < splitEnd; i++) {
                        DBKeyType repKey = cluDb.getDbKey(i);
                        members.clear();
                        for (char *data = cluDb.getData(i, thread_idx); *data != '\0'; data = Util::skipLine(data)) {
                            Util::parseKey(data, keyBuffer);
                            DBKeyType key = Util::fast_atoi<DBKeyType>(keyBuffer);
                            if (key != repKey) {
                                members.push_back(key);
                            }
                        }
                        // key order is length order
                        size_t memberCount = Util::pickSeedMembers(members, seedMembersPerRep, std::less<DBKeyType>());
                        for (size_t m = 0; m < seedMembersPerRep; m++) {
                            ClusterPair seedMember = { repKey, (m < memberCount) ? members[m] : DB_KEY_INVALID };
                            seedMembers[(i - splitBegin) * seedMembersPerRep + m] = seedMember;
                        }
                    }
                }

                size_t seedMemberCount = 0;
                for (size_t i = 0; i < seedMembers.size(); i++) {
                    DBKeyType repKey = seedMembers[i].repKey;
                    representativeBits[(repKey - firstKey) / 64] |= 1ULL << ((repKey - firstKey) % 64);
                    if (seedMembers[i].memberKey != DB_KEY_INVALID) {
                        rangeSeedMemberCounts[reader.findIdRange(repKey)]++;
                        seedMembers[seedMemberCount++] = seedMembers[i];
                    }
                }
                seedMembers.resize(seedMemberCount);
                SORT_PARALLEL(seedMembers.begin(), seedMembers.end(), ClusterPair::compareByMember);
                for (size_t fileIdx = 0; fileIdx <= MMseqsNode::nodeCount; fileIdx++) {
                    ClusterPair firstPair = { static_cast<DBKeyType>(fileKeyOffsets[fileIdx]), static_cast<DBKeyType>(fileKeyOffsets[fileIdx]) };
                    requestOffsets.push_back(requestSize + (std::lower_bound(seedMembers.begin(), seedMembers.end(), firstPair, ClusterPair::compareByMember) - seedMembers.begin()) * sizeof(ClusterPair));
                }
                if (fwrite(seedMembers.data(), sizeof(ClusterPair), seedMemberCount, requestFile) != seedMemberCount) {
                    Debug(Debug::ERROR) << "Cannot write " << requestFileName << ". Please check the free disk space\n";
                    EXIT(EXIT_FAILURE);
                }
                requestSize += seedMemberCount * sizeof(ClusterPair);
                MMseqsNode::printProgress(progress, 0, cluDb.getDbKey(splitEnd - 1) + 1 - firstKey, keyCount);
            }
            cluDb.close();
        }
        MMseqsNode::printProgress(progress, 0, 1, 1);

        MMseqsNode::closeExchangeTableFile(requestFile, requestFileName, requestOffsets, MMseqsNode::nodeCount + 1, requestSize);
        MMseqsNode::writeRepresentativeBits(par.db3, reader, representativeBits.data(), firstKey, keyCount, rangeSeedMemberCounts);
        MMseqsNode::gatherRepresentativeIndex(par.db3);

        if (MMseqsNode::isMaster()) {
            DBReader<DBKeyType>::softlinkDb(par.db2, par.db3, DBFiles::DATA);
            DBWriter::writeDbtypeFile(par.db3.c_str(), reader.getDbtype(), reader.isCompressed());
        }
        reader.close();
        return EXIT_SUCCESS;
    }

    FILE *orderFile = NULL;
    if (FileUtil::fileExists(par.db1Index.c_str())) {
        orderFile = FileUtil::openFileOrDie(par.db1Index.c_str(), "r", true);
    } else {
        if(FileUtil::fileExists(par.db1.c_str())){
            orderFile = FileUtil::openFileOrDie(par.db1.c_str(), "r", true);
        }else{
            Debug(Debug::ERROR) << "File " << par.db1 << " does not exist.\n";
            EXIT(EXIT_FAILURE);
        }
    }

    const bool lookupMode = par.dbIdMode == Parameters::ID_MODE_LOOKUP;
    int dbMode = DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA;
    if (lookupMode) {
        dbMode |= DBReader<DBKeyType>::USE_LOOKUP_REV;
    }
    DBReader<DBKeyType> reader(par.db2.c_str(), par.db2Index.c_str(), par.threads, dbMode);
    reader.open(DBReader<DBKeyType>::NOSORT);
    const bool isCompressed = reader.isCompressed();

    DBWriter writer(par.db3.c_str(), par.db3Index.c_str(), 1, 0, Parameters::DBTYPE_OMIT_FILE);
    writer.open();
    // read the list in blocks of whole lines, look up the keys in parallel and write the entries in list order
    const size_t BLOCK_SIZE = 32 * 1024 * 1024;
    std::vector<char> block(BLOCK_SIZE + 1);
    size_t blockSize = 0;
    std::vector<size_t> lineOffsets;
    std::vector<DBKeyType> keys;
    std::vector<size_t> ids;
    std::vector<DBReader<DBKeyType>::Index> entries;
    DBKeyType prevKey = 0;
    bool isOrdered = true;
    bool isEnd = false;
    while (isEnd == false) {
        if (blockSize == block.size() - 1) {
            block.resize(2 * block.size());
        }
        blockSize += fread(block.data() + blockSize, sizeof(char), block.size() - 1 - blockSize, orderFile);
        if (ferror(orderFile) != 0) {
            Debug(Debug::ERROR) << "Cannot read " << par.db1 << "\n";
            EXIT(EXIT_FAILURE);
        }
        isEnd = blockSize < block.size() - 1;
        block[blockSize] = '\0';
        lineOffsets.clear();
        size_t lineStart = 0;
        char *lineEnd;
        while ((lineEnd = (char *) memchr(block.data() + lineStart, '\n', blockSize - lineStart)) != NULL) {
            lineOffsets.push_back(lineStart);
            lineStart = lineEnd - block.data() + 1;
        }
        // the last line can end without a newline
        if (isEnd && lineStart < blockSize) {
            lineOffsets.push_back(lineStart);
            lineStart = blockSize;
        }

        keys.resize(lineOffsets.size());
        ids.resize(lineOffsets.size());
#pragma omp parallel for schedule(static)
        for (size_t i = 0; i < lineOffsets.size(); i++) {
            char dbKey[256];
            Util::parseKey(block.data() + lineOffsets[i], dbKey);
            if (lookupMode) {
                size_t lookupId = reader.getLookupIdByAccession(dbKey);
                keys[i] = (lookupId == SIZE_MAX) ? DB_KEY_INVALID : reader.getLookupKey(lookupId);
            } else {
                keys[i] = Util::fast_atoi<DBKeyType>(dbKey);
            }
            ids[i] = reader.getId(keys[i]);
        }

        for (size_t i = 0; i < lineOffsets.size(); i++) {
            const char *line = block.data() + lineOffsets[i];
            if (lookupMode && keys[i] == DB_KEY_INVALID) {
                Debug(Debug::WARNING) << "Could not find name " << std::string(line, Util::skipNoneWhitespace(line)) << " in lookup\n";
                continue;
            }
            isOrdered &= (prevKey <= keys[i]);
            prevKey = keys[i];
            const size_t id = ids[i];
            if (id == SIZE_MAX) {
                Debug(Debug::WARNING) << "Key " << std::string(line, Util::skipNoneWhitespace(line)) << " not found in database\n";
                continue;
            }
            if (par.subDbMode == Parameters::SUBDB_MODE_SOFT) {
                DBReader<DBKeyType>::Index entry = { keys[i], reader.getOffset(id), reader.getEntryLen(id) };
                entries.push_back(entry);
            } else {
                char* data = reader.getDataUncompressed(id);
                size_t originalLength = reader.getEntryLen(id);
                size_t entryLength = std::max(originalLength, static_cast<size_t>(1)) - 1;

                if (isCompressed) {
                    // copy also the null byte since it contains the information if compressed or not
                    entryLength = *(reinterpret_cast<unsigned int *>(data)) + sizeof(unsigned int) + 1;
                    writer.writeData(data, entryLength, keys[i], 0, false, false);
                } else {
                    writer.writeData(data, entryLength, keys[i], 0, true, false);
                }
                // do not write null byte since
                DBReader<DBKeyType>::Index entry = { keys[i], writer.getStart(0), originalLength };
                entries.push_back(entry);
            }
        }
        writer.writeIndexEntries(entries.data(), entries.size(), 0);
        entries.clear();

        // keep the unfinished line for the next block
        memmove(block.data(), block.data() + lineStart, blockSize - lineStart);
        blockSize -= lineStart;
    }
    // merge any kind of sequence database
    const bool shouldMerge = Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_HMM_PROFILE)
                             || Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_AMINO_ACIDS)
                             || Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES);
    writer.close(shouldMerge, !isOrdered);
    if (par.subDbMode == Parameters::SUBDB_MODE_SOFT) {
        DBReader<DBKeyType>::softlinkDb(par.db2, par.db3, DBFiles::DATA);
    }
    DBWriter::writeDbtypeFile(par.db3.c_str(), reader.getDbtype(), isCompressed);
    DBReader<DBKeyType>::softlinkDb(par.db2, par.db3, DBFiles::SEQUENCE_ANCILLARY);

    reader.close();
    if (fclose(orderFile) != 0) {
        Debug(Debug::ERROR) << "Cannot close file " << par.db1 << "\n";
        return EXIT_FAILURE;
    }

    return EXIT_SUCCESS;
}
