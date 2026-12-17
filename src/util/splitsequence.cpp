#include "Debug.h"
#include "Parameters.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Matcher.h"
#include "Util.h"
#include "itoa.h"

#include "Orf.h"

#include <unistd.h>
#include <climits>
#include <algorithm>

#ifdef OPENMP
#include <omp.h>
#endif

int splitsequence(int argc, const char **argv, const Command& command) {
    Parameters& par = Parameters::getInstance();
    par.maxSeqLen = 10000;
    par.sequenceOverlap = 300;
    par.parseParameters(argc, argv, command, true, 0, 0);
    int mode = DBReader<DBKeyType>::USE_INDEX;
    if (par.sequenceSplitMode == Parameters::SEQUENCE_SPLIT_MODE_HARD) {
        mode |= DBReader<DBKeyType>::USE_DATA;
    }
    DBReader<DBKeyType> reader(par.db1.c_str(), par.db1Index.c_str(), par.threads, mode);
    reader.open(DBReader<DBKeyType>::NOSORT);
    bool sizeLarger = false;
    for (size_t i = 0; i < reader.getSize(); i++) {
        sizeLarger |= (reader.getSeqLen(i) > par.maxSeqLen);
    }

    // if no sequence needs to be splitted
    if (sizeLarger == false) {
        DBReader<DBKeyType>::softlinkDb(par.db1, par.db2, DBFiles::SEQUENCE_DB);
        reader.close();
        return EXIT_SUCCESS;
    }

    if (par.sequenceSplitMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT && reader.isCompressed()) {
        Debug(Debug::ERROR) << "Cannot soft-split compressed input database " << par.db1 << ".\n"
                            << "The database contains sequences exceeding --max-seq-len (" << par.maxSeqLen
                            << "), but --sequence-split-mode 1 requires uncompressed sequence data.\n"
                            << "Use an uncompressed input database or hard splitting with '--sequence-split-mode 0'.\n"
                            << "Warning: hard splitting writes a new sequence database and may require substantial additional disk space.\n";
        reader.close();
        return EXIT_FAILURE;
    }

    DBReader<DBKeyType> headerReader(par.hdr1.c_str(), par.hdr1Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA);
    headerReader.open(DBReader<DBKeyType>::NOSORT);

    if (par.sequenceSplitMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT && par.compressed == true) {
        Debug(Debug::WARNING) << "Soft splitting (--sequence-split-mode 1) cannot create a compressed output database.\n"
                              << "Continuing with --compressed 0.\n";
        par.compressed = 0;
    }

    // hard split writes decoded letters; soft split links the original (possibly GPU-encoded) data
    const int outputDbtype = par.sequenceSplitMode == Parameters::SEQUENCE_SPLIT_MODE_HARD ? reader.getDecodedDbtype() : reader.getDbtype();
    DBWriter sequenceWriter(par.db2.c_str(), par.db2Index.c_str(), par.threads, par.compressed, outputDbtype);
    sequenceWriter.open();

    DBWriter headerWriter(par.hdr2.c_str(), par.hdr2Index.c_str(), par.threads, false, Parameters::DBTYPE_GENERIC_DB);
    headerWriter.open();

    size_t sequenceOverlap = par.sequenceOverlap;
    Debug::Progress progress(reader.getSize());
#pragma omp parallel
    {
        int thread_idx = 0;
#ifdef OPENMP
        thread_idx = omp_get_thread_num();
#endif
        size_t querySize = 0;
        size_t queryFrom = 0;
        reader.decomposeDomainByAminoAcid(thread_idx, par.threads, &queryFrom, &querySize);
        if (querySize == 0) {
            queryFrom = 0;
        }
        char buffer[1024];

        for (size_t i = queryFrom; i < (queryFrom + querySize); ++i) {
            progress.updateProgress();

            DBKeyType key = reader.getDbKey(i);
            const char* data=NULL;
            if (par.sequenceSplitMode == Parameters::SEQUENCE_SPLIT_MODE_HARD) {
                data = reader.getData(i, thread_idx);
            }
            size_t seqLen = reader.getSeqLen(i);
            char* header = headerReader.getData(i, thread_idx);
            size_t headerLen = headerReader.getEntryLen(i) - 1;
            Orf::SequenceLocation loc;
            loc.id = DB_KEY_INVALID;
            loc.strand = Orf::STRAND_PLUS;
            size_t from = 0;
            DBKeyType dbKey = key;
            if (par.headerSplitMode == 0) {
                loc = Orf::parseOrfHeader(header);
                if (loc.id != DB_KEY_INVALID) {
                    from = (loc.strand == Orf::STRAND_MINUS) ? loc.to : loc.from;
                    dbKey = loc.id;
                }
            }
            size_t splitCnt = (size_t) ceilf(static_cast<float>(seqLen) / static_cast<float>(par.maxSeqLen - sequenceOverlap));

            for (size_t split = 0; split < splitCnt; split++) {
                size_t len = std::min(par.maxSeqLen, seqLen - (split * par.maxSeqLen - split*sequenceOverlap));
                size_t startPos = split * par.maxSeqLen - split*sequenceOverlap;
                if (par.sequenceSplitMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT) {
                    // +2 to emulate the \n\0
                    sequenceWriter.writeIndexEntry(key, reader.getOffset(i) + startPos, len+2, thread_idx);
                } else {
                    sequenceWriter.writeStart(thread_idx);
                    sequenceWriter.writeAdd(data + startPos, len, thread_idx);
                    char newLine = '\n';
                    sequenceWriter.writeAdd(&newLine, 1, thread_idx);
                    sequenceWriter.writeEnd(key, thread_idx, true);
                }

                if (par.headerSplitMode == 0) {
                    size_t fromPos = from + startPos;
                    size_t toPos = (from + startPos) + (len - 1);
                    if (loc.id != DB_KEY_INVALID && loc.strand == Orf::STRAND_MINUS) {
                        fromPos = (seqLen - 1) - (from + startPos);
                        toPos   = fromPos - std::min(fromPos, len);
                    }

                    size_t bufferLen = Orf::writeOrfHeader(buffer, dbKey, fromPos, toPos, 0, 0);
                    headerWriter.writeData(buffer, bufferLen, key, thread_idx);
                } else {
                    headerWriter.writeData(header, headerLen, key, thread_idx);
                }
            }
        }
    }
    headerWriter.close(true);
    sequenceWriter.close(true);
    headerReader.close();
    reader.close();
    if (par.sequenceSplitMode == Parameters::SEQUENCE_SPLIT_MODE_SOFT) {
        DBReader<DBKeyType>::softlinkDb(par.db1, par.db2, DBFiles::DATA);
    }
    // make identifiers stable
#pragma omp parallel
    {
#pragma omp single
        {
#pragma omp task
            {
                DBWriter::createRenumberedDB(par.hdr2, par.hdr2Index, "", "");
            }

#pragma omp task
            {
                DBWriter::createRenumberedDB(par.db2, par.db2Index, par.createLookup ? par.db1 : "", par.createLookup ? par.db1Index : "");
            }
        }
    }
    DBReader<DBKeyType>::softlinkDb(par.db1, par.db2, DBFiles::SOURCE);

    return EXIT_SUCCESS;
}
