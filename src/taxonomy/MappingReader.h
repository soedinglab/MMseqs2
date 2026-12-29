#ifndef MAPPING_READER_H
#define MAPPING_READER_H

#include "Util.h"
#include "MemoryMapped.h"
#include "NcbiTaxonomy.h"
#include <algorithm>

class MappingReader {
public:
    struct __attribute__((__packed__)) Pair{
        DBKeyType dbkey;
        TaxID taxon;
    };
    //                    T  A   X   M  Version
    static const char *magicBytes() {
        static const char m[5] = {19, 0, 23, 12, sizeof(DBKeyType) == sizeof(uint64_t) ? 2 : 0};
        return m;
    }
    static const size_t MAGIC_LEN = 5;

    static std::pair<char *, size_t> serialize(const MappingReader &reader) {
        size_t serialized_size = MAGIC_LEN + reader.count * sizeof(Pair);
        char* data = (char*)malloc(serialized_size);
        memcpy(data, magicBytes(), MAGIC_LEN);
        memcpy(data + MAGIC_LEN, reader.entries, reader.count * sizeof(Pair));
        return std::make_pair(data, serialized_size);
    }

    MappingReader(const std::string &db, const bool dbInput = true) {
        std::string input = dbInput ? db + "_mapping" : db;
        if (dbInput && !FileUtil::fileExists(input.c_str())) {
            std::string baseDb = Util::dbPathWithoutIndex(db);
            if (baseDb != db && FileUtil::fileExists((baseDb + "_mapping").c_str())) {
                input = baseDb + "_mapping";
            } else if (FileUtil::fileExists((db + ".idx_mapping").c_str())) {
                input = db + ".idx_mapping";
            }
        }
        file = new MemoryMapped(input, MemoryMapped::WholeFile, MemoryMapped::SequentialScan);
        if (!file->isValid()) {
            delete file;
            file = NULL;
            Debug(Debug::ERROR) << db << "_mapping does not exist. Please create the taxonomy mapping!\n";
            EXIT(EXIT_FAILURE);
        }
        char *data = (char *) file->getData();
        size_t dataSize = file->size();
        if (file->size() > MAGIC_LEN && memcmp(data, magicBytes(), MAGIC_LEN) == 0) {
            entries = reinterpret_cast<Pair*>(data + MAGIC_LEN);
            count = (dataSize - MAGIC_LEN) / sizeof(Pair);
            return;
        }
        std::vector<std::pair<DBKeyType, TaxID>> mapping;
        size_t currPos = 0;
        const char *cols[3];
        size_t isSorted = true;
        DBKeyType prevId = 0;
        while (currPos < dataSize) {
            Util::getWordsOfLine(data, cols, 2);
            DBKeyType id = Util::fast_atoi<DBKeyType>(cols[0]);
            isSorted *= (id >= prevId);
            TaxID taxid = Util::fast_atoi<TaxID>(cols[1]);
            data = Util::skipLine(data);
            mapping.push_back(std::make_pair(id, taxid));
            currPos = data - (char *) file->getData();
            prevId = id;
        }
        file->close();
        delete file;
        file = NULL;
        if (mapping.size() == 0) {
            Debug(Debug::ERROR) << db << "_mapping is empty. Rerun createtaxdb to recreate taxonomy mapping.\n";
            EXIT(EXIT_FAILURE);
        }

        count = mapping.size();
        entries = new Pair[count];
        for (size_t i = 0; i < count; ++i) {
            entries[i].dbkey = mapping[i].first;
            entries[i].taxon = mapping[i].second;
        }
        if (isSorted == false) {
            std::stable_sort(entries, entries + count, compareTaxa);
        }
    }

    ~MappingReader() {
        if (file != NULL) {
            file->close();
            delete file;
        } else {
            delete[] entries;
        }
    }

    TaxID lookup(DBKeyType key) {
        TaxID taxon = 0;
        // match dbKey to its taxon based on mapping
        Pair val;
        val.dbkey = key;
        Pair* end = entries + count;
        Pair* found = std::upper_bound(entries, end, val, compareTaxa);
        if (found == end || found->dbkey != key) {
            taxon = 0;
        } else {
            taxon = found->taxon;
        }
        return taxon;
    }

private:
    MemoryMapped* file;
    Pair* entries;
    size_t count;
    static bool compareTaxa(const Pair &lhs, const Pair &rhs) {
        return (lhs.dbkey <= rhs.dbkey);
    }
};

#endif
