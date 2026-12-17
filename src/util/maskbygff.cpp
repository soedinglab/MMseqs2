#include <string>
#include <fstream>
#include <climits>
#include <map>
#include <vector>
#include <algorithm>

#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"

int maskbygff(int argc, const char **argv, const Command& command) {
    Parameters& par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, 0, 0);

    DBReader<std::string> reader(par.db2.c_str(), par.db2Index.c_str(), par.threads,
                                 DBReader<std::string>::USE_INDEX | DBReader<std::string>::USE_DATA);
    reader.open(DBReader<std::string>::NOSORT);

    bool shouldCompareType = par.gffType.length() > 0;

    size_t entries_num = 0;
    // reader id -> 0-based inclusive intervals to mask
    std::map<size_t, std::vector<std::pair<size_t, size_t> > > intervals;

    std::ifstream  gffFile(par.db1);
    std::string gffLine;
    while(std::getline(gffFile, gffLine)) {
        entries_num++;

        // line is a comment
        if(gffLine.find_first_of("#", 0, 1) != std::string::npos) {
            continue;
        }

        std::vector<std::string> fields = Util::split(gffLine, "\t");

        // gff has always 9 fields
        if(fields.size() != 9) {
            Debug(Debug::WARNING) << "Invalid GFF format in line " << entries_num << "!";
            continue;
        }

        std::string name(fields[0]);

        std::string type(fields[2]);

        if(shouldCompareType && type.compare(par.gffType) != 0) {
            continue;
        }

        char* rest;
        errno = 0;
        size_t start = strtoull(fields[3].c_str(), &rest, 10);
        if ((rest != fields[3].c_str() && *rest != '\0') || errno == ERANGE) {
            Debug(Debug::WARNING) << "Invalid start position format in line " << entries_num << "!\n";
            continue;
        }
        errno = 0;
        size_t end = strtoull(fields[4].c_str(), &rest, 10);
        if ((rest != fields[4].c_str() && *rest != '\0') || errno == ERANGE) {
            Debug(Debug::WARNING) << "Invalid end position format in line " << entries_num << "!\n";
            continue;
        }

        // gff start and end are supposed to be 1-indexed
        if (end <= start || end == 0 || start == 0) {
            Debug(Debug::WARNING) << "Invalid sequence length in line " << entries_num << "!\n";
            continue;
        }

        // so 0-index them now
        start -= 1;
        end -= 1;

        size_t id = reader.getId(name);
        if(id == DB_ENTRY_NOT_FOUND) {
            Debug(Debug::ERROR) << "GFF entry not found in input database: " << name << "!\n";
            return EXIT_FAILURE;
        }

        size_t seqLen = reader.getSeqLen(id);
        if (start >= seqLen) {
            Debug(Debug::WARNING) << "Start position beyond sequence length in line " << entries_num << "!\n";
            continue;
        }
        end = std::min(end, seqLen - 1);
        intervals[id].emplace_back(start, end);

    }
    gffFile.close();

    DBWriter writer(par.db3.c_str(), par.db3Index.c_str(), 1, par.compressed, reader.getDecodedDbtype());
    writer.open();

    DBReader<std::string> headerReader(par.hdr2.c_str(), par.hdr2Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA);
    headerReader.open(DBReader<std::string>::NOSORT);

    DBWriter headerWriter(par.hdr3.c_str(), par.hdr3Index.c_str(), 1, par.compressed, Parameters::DBTYPE_GENERIC_DB);
    headerWriter.open();

    for(size_t i = 0; i < reader.getSize(); ++i ) {
        DBKeyType id = static_cast<DBKeyType>(par.identifierOffset) + static_cast<DBKeyType>(i);

        // ignore nulls
        std::map<size_t, std::vector<std::pair<size_t, size_t> > >::const_iterator it = intervals.find(i);
        if (it == intervals.end()) {
            writer.writeData(reader.getData(i, 0), reader.getEntryLen(i) - 1, id);
        } else {
            std::string seq(reader.getData(i, 0), reader.getEntryLen(i) - 1);
            for (size_t j = 0; j < it->second.size(); ++j) {
                std::fill(seq.begin() + it->second[j].first, seq.begin() + it->second[j].second + 1, 'X');
            }
            writer.writeData(seq.c_str(), seq.size(), id);
        }
        headerWriter.writeData(headerReader.getData(i, 0), headerReader.getEntryLen(i) - 1, id);
    }
    headerWriter.close();
    writer.close();
    headerReader.close();
    reader.close();

    return EXIT_SUCCESS;
}
