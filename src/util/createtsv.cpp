#include "Parameters.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "Util.h"
#include "IndexReader.h"
#include "FileUtil.h"
#include "ParquetDBWriter.h"

#ifdef OPENMP
#include <omp.h>

#endif

#ifndef SIZE_T_MAX
#define SIZE_T_MAX ((size_t) -1)
#endif

static std::vector<ParquetDBWriter::ColumnSpec> parquetColumns(const int dbtype, const ParquetDBWriter::LineLayout& layout,
                                                               const size_t targetColumn, const bool mappedTarget) {
    std::vector<ParquetDBWriter::ColumnSpec> native = ParquetDBWriter::dbTypeColumns(dbtype, layout);
    std::vector<ParquetDBWriter::ColumnSpec> columns;
    columns.push_back(ParquetDBWriter::ColumnSpec{native[0].name, ParquetDBWriter::COL_STRING});
    if (ParquetDBWriter::isLineBased(dbtype) == false) {
        columns.insert(columns.end(), native.begin() + 1, native.end());
        return columns;
    }
    if (targetColumn == 0) {
        if (native.size() > 1) {
            columns.push_back(ParquetDBWriter::ColumnSpec{native[1].name, mappedTarget ? ParquetDBWriter::COL_STRING : native[1].type});
            columns.insert(columns.end(), native.begin() + 2, native.end());
        }
        return columns;
    }
    if (targetColumn != SIZE_T_MAX && targetColumn + 1 >= native.size()) {
        Debug(Debug::ERROR) << "--target-column " << (targetColumn + 1) << " is larger than the " << (native.size() - 1)
                            << " columns of the " << Parameters::getDbTypeName(dbtype) << " DB\n";
        EXIT(EXIT_FAILURE);
    }
    ParquetDBWriter::ColumnSpec target{"target", (targetColumn == SIZE_T_MAX || mappedTarget) ? ParquetDBWriter::COL_STRING
                                                                                               : native[targetColumn + 1].type};
    for (size_t i = 1; i < native.size(); i++) {
        if (native[i].name == target.name) {
            target.name = "selected_target";
        }
    }
    columns.push_back(target);
    columns.insert(columns.end(), native.begin() + 1, native.end());
    return columns;
}

int createtsv(int argc, const char **argv, const Command &command) {
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, true, Parameters::PARSE_VARIADIC, 0);

    bool queryNucs = Parameters::isEqualDbtype(FileUtil::parseDbType(par.db1.c_str()), Parameters::DBTYPE_NUCLEOTIDES);
    bool targetNucs = Parameters::isEqualDbtype(FileUtil::parseDbType(par.db2.c_str()), Parameters::DBTYPE_NUCLEOTIDES);
    const bool touch = (par.preloadMode != Parameters::PRELOAD_MODE_MMAP);
    int queryHeaderType = (queryNucs) ? IndexReader::SRC_HEADERS : IndexReader::HEADERS;
    queryHeaderType = (par.idxSeqSrc == 0) ? queryHeaderType :  (par.idxSeqSrc == 1) ?  IndexReader::HEADERS : IndexReader::SRC_HEADERS;
    IndexReader qDbrHeader(par.db1, par.threads, queryHeaderType, (touch) ? (IndexReader::PRELOAD_INDEX | IndexReader::PRELOAD_DATA) : 0);
    IndexReader * tDbrHeader=NULL;
    DBReader<DBKeyType> * queryDB = qDbrHeader.sequenceReader;
    DBReader<DBKeyType> * targetDB = NULL;
    bool sameDB = (par.db2.compare(par.db1) == 0);
    const bool hasTargetDB = par.filenames.size() > 3;
    DBReader<DBKeyType>::Index * qHeaderIndex = qDbrHeader.sequenceReader->getIndex();
    DBReader<DBKeyType>::Index * tHeaderIndex = NULL;

    if (hasTargetDB) {
        if (sameDB) {
            tDbrHeader = &qDbrHeader;
            tHeaderIndex = qHeaderIndex;
            targetDB = queryDB;
        } else {

            int targetHeaderType = (targetNucs) ? IndexReader::SRC_HEADERS : IndexReader::HEADERS;
            targetHeaderType = (par.idxSeqSrc == 0) ? targetHeaderType :  (par.idxSeqSrc == 1) ?  IndexReader::HEADERS : IndexReader::SRC_HEADERS;

            tDbrHeader = new IndexReader(par.db2, par.threads, targetHeaderType, touch);
            tHeaderIndex = tDbrHeader->sequenceReader->getIndex();
            targetDB = tDbrHeader->sequenceReader;
        }
    }

    const bool parquetOut = (par.outputFormat == Parameters::OUTPUT_FORMAT_PARQUET);
    if (parquetOut && par.dbOut) {
        Debug(Debug::ERROR) << "--db-output cannot be combined with --output-format " << Parameters::OUTPUT_FORMAT_PARQUET << "\n";
        EXIT(EXIT_FAILURE);
    }

    DBReader<DBKeyType> *reader;
    if (hasTargetDB) {

        reader = new DBReader<DBKeyType>(par.db3.c_str(), par.db3Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA);
    } else {

        reader = new DBReader<DBKeyType>(par.db2.c_str(), par.db2Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX|DBReader<DBKeyType>::USE_DATA);
    }
    reader->open(parquetOut ? DBReader<DBKeyType>::SORT_BY_ID : DBReader<DBKeyType>::LINEAR_ACCCESS);

    const int resultDbtype = reader->getDbtype();
    const bool lineBased = ParquetDBWriter::isLineBased(resultDbtype);
    if (parquetOut) {
        const std::string& resultName = hasTargetDB ? par.db3 : par.db2;
        const bool headerDb = resultName.size() > 2 && resultName.compare(resultName.size() - 2, 2, "_h") == 0;
        const bool compressedProfile = Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_HMM_PROFILE)
                                       && reader->isCompressed() == DBReader<DBKeyType>::COMPRESSED;
        const bool supported = lineBased
                               || Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_AMINO_ACIDS)
                               || Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_NUCLEOTIDES)
                               || Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_HMM_PROFILE)
                               || Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_MSA_DB);
        if (Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_GENERIC_DB)) {
            if (headerDb) {
                Debug(Debug::ERROR) << "Header database currently not supported\n";
            } else {
                Debug(Debug::ERROR) << "Generic database currently not supported\n";
            }
            EXIT(EXIT_FAILURE);
        } else if (Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_CA3M_DB)) {
            Debug(Debug::ERROR) << "CA3M database currently not supported\n";
            EXIT(EXIT_FAILURE);
        } else if (Parameters::isEqualDbtype(resultDbtype, Parameters::DBTYPE_INDEX_DB)) {
            Debug(Debug::ERROR) << "Index database currently not supported\n";
            EXIT(EXIT_FAILURE);
        } else if (compressedProfile) {
            Debug(Debug::ERROR) << "Compressed profile database currently not supported\n";
            EXIT(EXIT_FAILURE);
        } else if (supported == false) {
            Debug(Debug::ERROR) << Parameters::getDbTypeName(resultDbtype) << " database currently not supported\n";
            EXIT(EXIT_FAILURE);
        }
        if (par.fullHeader) {
            Debug(Debug::WARNING) << "--full-header is ignored for parquet output\n";
        }
        if (lineBased == false && hasTargetDB) {
            Debug(Debug::WARNING) << "The target DB is not used for " << Parameters::getDbTypeName(resultDbtype) << " databases\n";
        }
    }

    uint16_t extended = DBReader<DBKeyType>::getExtendedDbtype(reader->getDbtype());
    bool needSET = false;
    std::map<DBKeyType, std::string> qSetToSource, tSetToSource;
    if (extended & Parameters::DBTYPE_EXTENDED_SET) {
        needSET = true;
        if (hasTargetDB) {
            qSetToSource = Util::readLookup((par.db1 + ".source"), 2);
            tSetToSource = Util::readLookup((par.db2 + ".source"), 2);
        } else {
            qSetToSource = Util::readLookup((par.db1 + ".source"), 2);
        }
    }

    const std::string& dataFile = hasTargetDB ? par.db4 : par.db3;
    const std::string& indexFile = hasTargetDB ? par.db4Index : par.db3Index;

    const size_t targetColumn = (par.targetTsvColumn == 0) ? SIZE_T_MAX :  par.targetTsvColumn - 1;

    // all output lines of one result entry: appended to outputBuffer (tsv), or rows of parquetWriter (parquet);
    // false if the query has no header (the entry is skipped)
    auto processEntry = [&](const DBKeyType queryKey, char *data, const size_t len, const unsigned int thread_idx,
                            std::string &outputBuffer, char *dbKey, const char **columnPointer, ParquetDBWriter *parquetWriter) {
            size_t queryIndex;
            char *headerData;
            if(needSET == false) {
                queryIndex = queryDB->getId(queryKey);
                headerData = queryDB->getData(queryIndex, thread_idx);
                if (headerData == NULL) {
                    Debug(Debug::WARNING) << "Invalid header entry in query " << queryKey << "!\n";
                    return false;
                }
            }

            std::string queryHeader;
            if (needSET == true) {
                queryHeader = qSetToSource[queryKey];
            } else if (par.fullHeader && parquetWriter == NULL) {
                queryHeader = "\"";
                queryHeader.append(headerData, qHeaderIndex[queryIndex].length - 2);
                queryHeader.append("\"");
            } else {
                queryHeader = Util::parseFastaHeader(headerData);
            }

            if (parquetWriter != NULL && lineBased == false) {
                parquetWriter->writeEntry(queryHeader, data, len);
                return true;
            }

            size_t entryIndex = 0;

            while (*data != '\0') {
                if(targetColumn != SIZE_T_MAX){
                    size_t foundElements = Util::getWordsOfLine(data, columnPointer, 255);
                    if (foundElements < targetColumn) {
                        Debug(Debug::WARNING) << "Not enough columns!" << "\n";
                        continue;
                    }
                    Util::parseKey(columnPointer[targetColumn], dbKey);
                }
                std::string targetAccession;
                if(targetColumn == SIZE_T_MAX){
                    targetAccession = "";
                } else if (hasTargetDB) {
                    DBKeyType targetKey = Util::fast_atoi<DBKeyType>(dbKey);
                    size_t targetIndex = targetDB->getId(targetKey);
                    char *targetData;
                    if(needSET == false) {
                        targetData = targetDB->getData(targetIndex, thread_idx);
                        if (targetData == NULL) {
                            Debug(Debug::WARNING) << "Invalid header entry in query " << queryKey << " and target " << targetKey << "!\n";
                            continue;
                        }
                        if (par.fullHeader && parquetWriter == NULL) {
                            targetAccession = "\"";
                            targetAccession.append(targetData, tHeaderIndex[targetIndex].length - 2);
                            targetAccession.append("\"");
                        } else {
                            targetAccession = Util::parseFastaHeader(targetData);
                        }
                    } else {
                        targetAccession = tSetToSource[targetKey];
                    }
                } else {
                    targetAccession = dbKey;
                }

                if (par.firstSeqRepr && !entryIndex) {
                    queryHeader = targetAccession;
                }

                char *nextLine = Util::skipLine(data);
                if (parquetWriter == NULL) {
                    outputBuffer.append(queryHeader);
                    outputBuffer.append("\t");
                    outputBuffer.append(targetAccession);

                    size_t offset = 0;
                    if (targetColumn != 0) {
                        outputBuffer.append("\t");
                        offset = 0;
                    } else {
                        offset = strlen(dbKey);
                    }

                    outputBuffer.append(data + offset, (nextLine - (data + offset)) - 1);
                    outputBuffer.append("\n");
                } else {
                    parquetWriter->writeCell(queryHeader, 0);
                    if (targetColumn == SIZE_T_MAX || hasTargetDB) {
                        parquetWriter->writeCell(targetAccession, 1);
                    } else {
                        parquetWriter->writeField(1, targetAccession.c_str(), targetAccession.size());
                    }
                    const char *lineEnd = nextLine - 1;
                    const char *rest = data;
                    if (targetColumn == 0) {
                        rest = data + strlen(dbKey);
                        rest = (rest < lineEnd) ? rest + 1 : lineEnd;
                    }
                    parquetWriter->writeFields(rest, lineEnd, 2, queryKey);
                    parquetWriter->endRow();
                }
                data = nextLine;
                entryIndex++;
            }
            return true;
    };

    if (parquetOut) {
        const ParquetDBWriter::LineLayout layout = lineBased ? ParquetDBWriter::detectLineLayout(*reader) : ParquetDBWriter::LineLayout();
        const std::vector<ParquetDBWriter::ColumnSpec> columns = parquetColumns(resultDbtype, layout, targetColumn, hasTargetDB);

        struct ThreadBuffers {
            std::string outputBuffer;
            std::vector<char> dbKey;
            const char *columnPointer[255];
        };
        std::vector<ThreadBuffers> buffers(par.threads);
        for (size_t i = 0; i < buffers.size(); i++) {
            buffers[i].dbKey.resize(par.maxSeqLen + 1);
        }

        ParquetDBWriter::ConvertHooks hooks;
        hooks.partNames = [&](size_t files) {
            return ParquetDBWriter::directoryPartNames(dataFile, files);
        };
        hooks.openPart = [&](ParquetDBWriter &writer, const std::string &file) {
            writer.setDbtype(resultDbtype);
            writer.init(file.c_str(), columns);
        };
        hooks.writeEntry = [&](ParquetDBWriter &writer, DBKeyType key, char *data, size_t len, unsigned int thread_idx) {
            ThreadBuffers &b = buffers[thread_idx];
            processEntry(key, data, len, thread_idx, b.outputBuffer, b.dbKey.data(), b.columnPointer, &writer);
        };
        hooks.minFiles = par.threads;
        ParquetDBWriter::writeDbAsParquet(*reader, ParquetDBWriter::SORT_MODE_AUTO, par.threads,
                                          ParquetDBWriter::writerOptionsFromParameters(par), hooks);
    } else {
        const bool shouldCompress = par.dbOut == true && par.compressed == true;
        const int dbType = par.dbOut == true ? Parameters::DBTYPE_GENERIC_DB : Parameters::DBTYPE_OMIT_FILE;
        DBWriter writer(dataFile.c_str(), indexFile.c_str(), par.threads, shouldCompress, dbType);
        writer.open();

#pragma omp parallel
        {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = (unsigned int) omp_get_thread_num();
#endif

            const char *columnPointer[255];
            char *dbKey = new char[par.maxSeqLen + 1];

            std::string outputBuffer;
            outputBuffer.reserve(10 * 1024);

#pragma omp for schedule(dynamic, 1000)
            for (size_t i = 0; i < reader->getSize(); ++i) {
                DBKeyType queryKey = reader->getDbKey(i);
                if (processEntry(queryKey, reader->getData(i, thread_idx), 0, thread_idx, outputBuffer, dbKey, columnPointer, NULL) == false) {
                    continue;
                }
                writer.writeData(outputBuffer.c_str(), outputBuffer.length(), queryKey, thread_idx, par.dbOut);
                outputBuffer.clear();
            }
            delete[] dbKey;
        }
        writer.close(par.dbOut == false);

        if (par.dbOut == false) {
            FileUtil::remove(indexFile.c_str());
        }
    }

    reader->close();
    delete reader;
    if (hasTargetDB) {
        if (sameDB == false) {
            delete tDbrHeader;
        }
    }
    qSetToSource.clear();
    tSetToSource.clear();

    return EXIT_SUCCESS;
}
#undef SIZE_T_MAX
