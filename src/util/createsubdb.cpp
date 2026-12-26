#include "Parameters.h"
#include "FileUtil.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "FastSort.h"

#include <climits>

#ifdef OPENMP
#include <omp.h>
#endif

int createsubdb(int argc, const char **argv, const Command& command) {
    Parameters& par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);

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
