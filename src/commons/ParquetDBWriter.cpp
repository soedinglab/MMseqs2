#include "Debug.h"
#include "Util.h"
#include "Parameters.h"
#include "TranslateNucl.h"
#include "Orf.h"
#include "ParquetDBWriter.h"
#include "FileUtil.h"
#include "Sequence.h"
#include "Matcher.h"

#include <fast_float/fast_float.h>
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <system_error>
#include <dirent.h>
#include <mutex>
#include <thread>
#include <unistd.h>

#ifdef OPENMP
#include <omp.h>
#endif


#include <carquet/include/carquet/carquet.h>
const size_t ParquetDBWriter::DEFAULT_FLUSH_BYTES;


void ParquetDBWriter::checkStatus(const std::string& message){
    if (status != carquet_status_t::CARQUET_OK){
        Debug(Debug::ERROR) << message << "\n";
        EXIT(EXIT_FAILURE);
    }
}

ParquetDBWriter::~ParquetDBWriter(){
    if (writer != NULL){
        close();
    }
}

void ParquetDBWriter::init(const char* resultFile,const std::vector<int>& outcodes){
    std::vector<ColumnSpec> specs;
    for (size_t i = 0; i < outcodes.size(); i++){
        specs.push_back(outcodeSpec(outcodes[i]));
    }
    init(resultFile, specs);
};

void ParquetDBWriter::init(const char* resultFile, const std::vector<ColumnSpec>& specs){
    carquet_error_t err = CARQUET_ERROR_INIT;
    schema = carquet_schema_create(&err);
    if (!schema) {
        status = CARQUET_ERROR_INTERNAL;
        checkStatus("Schema initialisation error");
    }

    record_batch.clear();
    columnNames.clear();
    columnTypes.clear();
    for (size_t i = 0; i < specs.size(); i++){
        addSpecColumn(specs[i]);
        checkStatus("Adding column " + specs[i].name + " to schema failed");
    }
    openWriter(resultFile);
}

void ParquetDBWriter::openWriter(const char* resultFile){
    carquet_writer_options_t opts;
    carquet_writer_options_init(&opts);
    opts.compression = static_cast<carquet_compression_t>(writerOptions.compression);
    opts.compression_level = writerOptions.compressionLevel;
    opts.row_group_size = static_cast<int64_t>(writerOptions.rowGroupSize);
    opts.page_size = 1024 * 1024;
    opts.max_rows_per_page = 20000;
    opts.write_statistics = true;
    opts.write_crc = true;
    opts.write_page_index = true;
    opts.write_bloom_filters = true;
    opts.dictionary_encoding = CARQUET_ENCODING_PLAIN;
    opts.created_by = "MMseqs parquet writer";

    carquet_error_t err = CARQUET_ERROR_INIT;
    writer = carquet_writer_create(resultFile, schema, &opts, &err);
    carquet_schema_free(schema);
    if (!writer) {
        status = CARQUET_ERROR_INTERNAL;
        checkStatus("Writer initialisation error");
    }

    // statistics (min, max, row count), only keep for columns that are usually queried
    static const char* statsColumns[] = {"key", "query", "target", "representative", "member", "score", "seqId",
                                         "evalue", "bits", "fident", "pident", "prefScore", "taxid", "accession"};
    for (size_t c = 0; c < columnNames.size(); c++) {
        const std::string& name = columnNames[c];
        const int32_t column = static_cast<int32_t>(c);
        if (std::find(std::begin(statsColumns), std::end(statsColumns), name) == std::end(statsColumns)) {
            status = carquet_writer_set_column_statistics(writer, column, false);
            checkStatus("Disabling statistics failed");
        }
        // bloom filters only on query and target
        status = carquet_writer_set_column_bloom_filter_options(writer, column, name == "query" || name == "target", 0, 0.0);
        checkStatus("Setting the bloom filter of a column failed");
        // entry key delta encoding
        const bool keyColumnDelta = c == 0 && columnTypes[c] == COL_INT64
                                    && (name == "key" || name == "query" || name == "representative");
        status = carquet_writer_set_column_encoding(writer, column, keyColumnDelta ? CARQUET_ENCODING_DELTA_BINARY_PACKED
                                                                                   : CARQUET_ENCODING_PLAIN);
        checkStatus("Setting the column encoding failed");
    }
}

bool ParquetDBWriter::isLineBased(const int dbtype){
    switch (dbtype & Parameters::DBTYPE_MASK) {
        case Parameters::DBTYPE_ALIGNMENT_RES:
        case Parameters::DBTYPE_CLUSTER_RES:
        case Parameters::DBTYPE_PREFILTER_RES:
        case Parameters::DBTYPE_PREFILTER_REV_RES:
        case Parameters::DBTYPE_TAXONOMICAL_RESULT:
            return true;
        default:
            return false;
    }
}

std::vector<ParquetDBWriter::ColumnSpec> ParquetDBWriter::dbTypeColumns(const int dbtype, const LineLayout& layout){
    std::vector<ColumnSpec> c;
    const unsigned int optional = layout.optional;
    switch (dbtype & Parameters::DBTYPE_MASK) {
        case Parameters::DBTYPE_AMINO_ACIDS:
        case Parameters::DBTYPE_NUCLEOTIDES:
            c = {{"query", COL_STRING}, {"sequence", COL_STRING}};
            break;
        case Parameters::DBTYPE_HMM_PROFILE: {
            static const char* aaNames[20] = {"A","C","D","E","F","G","H","I","K","L",
                                              "M","N","P","Q","R","S","T","V","W","Y"};
            c = {{"query", COL_STRING}, {"position", COL_INT32}};
            for (size_t aa = 0; aa < 20; aa++) {
                c.push_back(ColumnSpec{aaNames[aa], COL_INT8});
            }
            c.insert(c.end(), {{"query_residue", COL_UINT8}, {"consensus_residue", COL_UINT8}, {"neff", COL_UINT8},
                               {"gap_del", COL_UINT8}, {"gap_ins", COL_UINT8}});
            break;
        }
        case Parameters::DBTYPE_MSA_DB:
            c = {{"query", COL_STRING}, {"msa", COL_STRING}};
            break;
        case Parameters::DBTYPE_ALIGNMENT_RES:
            c = {{"query", COL_INT64}, {"target", COL_INT64}, {"score", COL_INT32}, {"seqId", COL_FLOAT},
                 {"evalue", COL_DOUBLE}, {"qStart", COL_INT32}, {"qEnd", COL_INT32}, {"qLen", COL_INT32},
                 {"tStart", COL_INT32}, {"tEnd", COL_INT32}, {"tLen", COL_INT32}};
            if (optional & OPT_ORF) {
                c.insert(c.end(), {{"qOrfStart", COL_INT32}, {"qOrfEnd", COL_INT32},
                                   {"tOrfStart", COL_INT32}, {"tOrfEnd", COL_INT32}});
            }
            if (optional & OPT_BACKTRACE) {
                c.push_back(ColumnSpec{"backtrace", COL_STRING});
            }
            if (optional & OPT_TAX) {
                c.insert(c.end(), {{"taxid", COL_INT32}, {"rank", COL_STRING}, {"name", COL_STRING}});
            }
            break;
        case Parameters::DBTYPE_CLUSTER_RES:
            c = {{"representative", COL_INT64}, {"member", COL_INT64}};
            break;
        case Parameters::DBTYPE_PREFILTER_RES:
        case Parameters::DBTYPE_PREFILTER_REV_RES:
            c = {{"query", COL_INT64}, {"target", COL_INT64}, {"prefScore", COL_INT32}, {"diagonal", COL_INT16}};
            break;
        case Parameters::DBTYPE_TAXONOMICAL_RESULT:
            c = {{"query", COL_INT64}, {"taxid", COL_INT32}, {"rank", COL_STRING}, {"name", COL_STRING}};
            if (optional & OPT_TAX_AGGREGATE) {
                c.insert(c.end(), {{"num_seqs", COL_INT32}, {"assigned_seqs", COL_INT32},
                                   {"agree_seqs", COL_INT32}, {"support", COL_FLOAT}});
            }
            break;
        default:
            Debug(Debug::ERROR) << "Database type " << Parameters::getDbTypeName(dbtype) << " has no parquet layout\n";
            EXIT(EXIT_FAILURE);
    }
    if (optional & OPT_TAX_RANKS) {
        c.push_back(ColumnSpec{"ranks", COL_STRING});
    }
    if (optional & OPT_TAX_LINEAGE) {
        c.push_back(ColumnSpec{"lineage", COL_STRING});
    }
    for (size_t i = 0; i < layout.extraColumns; i++) {
        c.push_back(ColumnSpec{"col_" + SSTR(c.size()), COL_STRING});
    }
    return c;
}

void ParquetDBWriter::addColumn(const char* name, carquet_physical_type type, const carquet_logical_type_t* logical){
    status = carquet_schema_add_column(schema, name, type, logical, CARQUET_REPETITION_REQUIRED, 0, 0);
    record_batch.push_back(Column(type));
}

void ParquetDBWriter::addSpecColumn(const ColumnSpec& spec){
    carquet_logical_type_t string_type = {};
    string_type.id = CARQUET_LOGICAL_STRING;
    carquet_logical_type_t int_type = {};
    int_type.id = CARQUET_LOGICAL_INTEGER;
    int_type.params.integer.is_signed = true;
    switch (spec.type) {
        case COL_INT8:   int_type.params.integer.bit_width = 8;  addColumn(spec.name.c_str(), CARQUET_PHYSICAL_INT32, &int_type); break;
        case COL_INT16:  int_type.params.integer.bit_width = 16; addColumn(spec.name.c_str(), CARQUET_PHYSICAL_INT32, &int_type); break;
        case COL_UINT8:
            int_type.params.integer.bit_width = 8;
            int_type.params.integer.is_signed = false;
            addColumn(spec.name.c_str(), CARQUET_PHYSICAL_INT32, &int_type);
            break;
        case COL_INT32:  addColumn(spec.name.c_str(), CARQUET_PHYSICAL_INT32, NULL); break;
        case COL_INT64:  addColumn(spec.name.c_str(), CARQUET_PHYSICAL_INT64, NULL); break;
        case COL_FLOAT:  addColumn(spec.name.c_str(), CARQUET_PHYSICAL_FLOAT, NULL); break;
        case COL_DOUBLE: addColumn(spec.name.c_str(), CARQUET_PHYSICAL_DOUBLE, NULL); break;
        case COL_STRING: addColumn(spec.name.c_str(), CARQUET_PHYSICAL_BYTE_ARRAY, &string_type); break;
    }
    columnNames.push_back(spec.name);
    columnTypes.push_back(spec.type);
}

ParquetDBWriter::ColumnSpec ParquetDBWriter::outcodeSpec(const int outcode){
    switch (outcode) {
        case Parameters::OUTFMT_QUERY:     return ColumnSpec{"query",     COL_STRING};
        case Parameters::OUTFMT_TARGET:    return ColumnSpec{"target",    COL_STRING};
        case Parameters::OUTFMT_EVALUE:    return ColumnSpec{"evalue",    COL_DOUBLE};
        case Parameters::OUTFMT_GAPOPEN:   return ColumnSpec{"gapopen",   COL_INT32};
        case Parameters::OUTFMT_FIDENT:    return ColumnSpec{"fident",    COL_FLOAT};
        case Parameters::OUTFMT_PIDENT:    return ColumnSpec{"pident",    COL_FLOAT};
        case Parameters::OUTFMT_NIDENT:    return ColumnSpec{"nident",    COL_INT32};
        case Parameters::OUTFMT_QSTART:    return ColumnSpec{"qstart",    COL_INT32};
        case Parameters::OUTFMT_QEND:      return ColumnSpec{"qend",      COL_INT32};
        case Parameters::OUTFMT_QLEN:      return ColumnSpec{"qlen",      COL_INT32};
        case Parameters::OUTFMT_TSTART:    return ColumnSpec{"tstart",    COL_INT32};
        case Parameters::OUTFMT_TEND:      return ColumnSpec{"tend",      COL_INT32};
        case Parameters::OUTFMT_TLEN:      return ColumnSpec{"tlen",      COL_INT32};
        case Parameters::OUTFMT_ALNLEN:    return ColumnSpec{"alnlen",    COL_INT32};
        case Parameters::OUTFMT_RAW:       return ColumnSpec{"raw",       COL_INT32};
        case Parameters::OUTFMT_BITS:      return ColumnSpec{"bits",      COL_INT32};
        case Parameters::OUTFMT_CIGAR:     return ColumnSpec{"cigar",     COL_STRING};
        case Parameters::OUTFMT_QSEQ:      return ColumnSpec{"qseq",      COL_STRING};
        case Parameters::OUTFMT_TSEQ:      return ColumnSpec{"tseq",      COL_STRING};
        case Parameters::OUTFMT_QHEADER:   return ColumnSpec{"qheader",   COL_STRING};
        case Parameters::OUTFMT_THEADER:   return ColumnSpec{"theader",   COL_STRING};
        case Parameters::OUTFMT_QALN:      return ColumnSpec{"qaln",      COL_STRING};
        case Parameters::OUTFMT_TALN:      return ColumnSpec{"taln",      COL_STRING};
        case Parameters::OUTFMT_MISMATCH:  return ColumnSpec{"mismatch",  COL_INT32};
        case Parameters::OUTFMT_QCOV:      return ColumnSpec{"qcov",      COL_FLOAT};
        case Parameters::OUTFMT_TCOV:      return ColumnSpec{"tcov",      COL_FLOAT};
        case Parameters::OUTFMT_QSET:      return ColumnSpec{"qset",      COL_STRING};
        case Parameters::OUTFMT_QSETID:    return ColumnSpec{"qsetid",    COL_INT64};
        case Parameters::OUTFMT_TSET:      return ColumnSpec{"tset",      COL_STRING};
        case Parameters::OUTFMT_TSETID:    return ColumnSpec{"tsetid",    COL_INT64};
        case Parameters::OUTFMT_TAXID:     return ColumnSpec{"taxid",     COL_INT32};
        case Parameters::OUTFMT_TAXNAME:   return ColumnSpec{"taxname",   COL_STRING};
        case Parameters::OUTFMT_TAXLIN:    return ColumnSpec{"taxlineage", COL_STRING};
        case Parameters::OUTFMT_EMPTY:     return ColumnSpec{"empty",     COL_STRING};
        case Parameters::OUTFMT_QORFSTART: return ColumnSpec{"qorfstart", COL_INT32};
        case Parameters::OUTFMT_QORFEND:   return ColumnSpec{"qorfend",   COL_INT32};
        case Parameters::OUTFMT_TORFSTART: return ColumnSpec{"torfstart", COL_INT32};
        case Parameters::OUTFMT_TORFEND:   return ColumnSpec{"torfend",   COL_INT32};
        case Parameters::OUTFMT_PPOS:      return ColumnSpec{"ppos",      COL_FLOAT};
        case Parameters::OUTFMT_QFRAME:    return ColumnSpec{"qframe",    COL_INT32};
        case Parameters::OUTFMT_TFRAME:    return ColumnSpec{"tframe",    COL_INT32};
        default:
            Debug(Debug::ERROR) << "Tried to create schema for unkown field type, outcode number:" << outcode << "\n";
            EXIT(EXIT_FAILURE);
    }
}

void ParquetDBWriter::addSeqBasedOnAln(const int record_num, const char *seq, unsigned int offset,
                        const std::string &bt, bool reverse, bool isReverseStrand,
                        bool translateSequence, const TranslateNucl &translateNucl) {
    StringColumn* carbyte_pointer = &record_batch[record_num].str;
    // write directly into the column arena instead of a temporary string
    const size_t startSize = carbyte_pointer->arena.size();
    carbyte_pointer->startValue();
    unsigned int seqPos = 0;
    char codon[3];
    for (uint32_t i = 0; i < bt.size(); ++i) {
        char seqChar = (isReverseStrand == true) ? Orf::complement(seq[offset - seqPos]) : seq[offset + seqPos];
        if (translateSequence) {
            codon[0] = (isReverseStrand == true) ? Orf::complement(seq[offset - seqPos])     : seq[offset + seqPos];
            codon[1] = (isReverseStrand == true) ? Orf::complement(seq[offset - (seqPos+1)]) : seq[offset + (seqPos+1)];
            codon[2] = (isReverseStrand == true) ? Orf::complement(seq[offset - (seqPos+2)]) : seq[offset + (seqPos+2)];
            seqChar = translateNucl.translateSingleCodon(codon);
        }
        switch (bt[i]) {
            case 'M':
                carbyte_pointer->append(seqChar);
                seqPos += (translateSequence) ?  3 : 1;
                break;
            case 'I':
                if (reverse == true) {
                    carbyte_pointer->append('-');
                } else {
                    carbyte_pointer->append(seqChar);
                    seqPos += (translateSequence) ?  3 : 1;
                }
                break;
            case 'D':
                if (reverse == true) {
                    carbyte_pointer->append(seqChar);
                    seqPos += (translateSequence) ?  3 : 1;
                } else {
                    carbyte_pointer->append('-');
                }
                break;
        }
    }
    pending_bytes += carbyte_pointer->arena.size() - startSize;
}


void ParquetDBWriter::writeCell(const char* s, const size_t n, const int record_num){
    record_batch[record_num].str.add(s, n);
    pending_bytes += n;
}

void ParquetDBWriter::writeCell(const std::string& record_value, const int record_num){
    writeCell(record_value.data(), record_value.size(), record_num);
}

void ParquetDBWriter::writeCell(const double& record_value, const int record_num){
    record_batch[record_num].f64.push_back(record_value);
    pending_bytes += sizeof(double);
}

void ParquetDBWriter::writeCell(const int& record_value, const int record_num){
    record_batch[record_num].i32.push_back(record_value);
    pending_bytes += sizeof(int32_t);
}

void ParquetDBWriter::writeCell(const int64_t& record_value, const int record_num){
    record_batch[record_num].i64.push_back(record_value);
    pending_bytes += sizeof(int64_t);
}

void ParquetDBWriter::writeCell(const float& record_value, const int record_num){
    record_batch[record_num].f32.push_back(record_value);
    pending_bytes += sizeof(float);
}



void ParquetDBWriter::writeColumn(int column_number){
    Column& col = record_batch[column_number];
    const void* values = NULL;
    size_t count = 0;
    switch (col.type){
        case CARQUET_PHYSICAL_BYTE_ARRAY:
            col.str.finalize();
            values = col.str.values.data(); count = col.str.values.size(); break;
        case CARQUET_PHYSICAL_DOUBLE: values = col.f64.data(); count = col.f64.size(); break;
        case CARQUET_PHYSICAL_INT32:  values = col.i32.data(); count = col.i32.size(); break;
        case CARQUET_PHYSICAL_INT64:  values = col.i64.data(); count = col.i64.size(); break;
        case CARQUET_PHYSICAL_FLOAT:  values = col.f32.data(); count = col.f32.size(); break;
        default: break;
    }
    status = (values == NULL) ? CARQUET_ERROR_INTERNAL
                              : carquet_writer_write_batch(writer, column_number, values, static_cast<int64_t>(count), NULL, NULL);
    checkStatus("Column write" + std::to_string(column_number) + "error");
}

void ParquetDBWriter::endRow(){
    pending_rows++;
    rowsWritten++;
    if (pending_bytes >= flush_bytes) {
        flush();
    }
}

void ParquetDBWriter::flush(){
    if (pending_rows == 0 && pending_bytes == 0) {
        return;
    }
    for(size_t i = 0; i < record_batch.size(); i++){
        writeColumn(i);
    }
    for (Column& col : record_batch) {
        col.i32.clear();
        col.i64.clear();
        col.f32.clear();
        col.f64.clear();
        col.str.clear(2 * flush_bytes);
    }
    pending_bytes = 0;
    pending_rows = 0;
}

void ParquetDBWriter::close(){
    if (writer == NULL){
        Debug(Debug::WARNING) << "Writer already closed" << "\n";
        return;
    }
    flush();
    if (dbtype >= 0) {
        status = carquet_writer_add_metadata(writer, DBTYPE_METADATA_KEY, SSTR(dbtype).c_str());
        checkStatus("Adding the dbtype metadata failed");
    }
    // close releases the writer, also when it fails
    status = carquet_writer_close(writer);
    writer = NULL;
    checkStatus("Closing parquet writer failed");
}

ParquetDBWriter::WriterOptions ParquetDBWriter::writerOptionsFromParameters(const Parameters& par){
    static const int codecs[] = {CARQUET_COMPRESSION_UNCOMPRESSED, CARQUET_COMPRESSION_ZSTD, CARQUET_COMPRESSION_SNAPPY, CARQUET_COMPRESSION_GZIP};
    WriterOptions options;
    options.compression = codecs[par.parquetCompression];
    options.compressionLevel = par.parquetCompressionLevel;
    options.rowGroupSize = par.parquetRowGroupSize;
    return options;
}

void ParquetDBWriter::validateParameters(const Parameters& par){
    const int level = par.parquetCompressionLevel;
    switch (par.parquetCompression) {
        case 1:
            if (level < 1 || level > 22) {
                Debug(Debug::ERROR) << "--parquet-compression-level " << level << " is not valid for zstd (1-22)\n";
                EXIT(EXIT_FAILURE);
            }
            break;
        case 3:
            if (level < 1 || level > 9) {
                Debug(Debug::ERROR) << "--parquet-compression-level " << level << " is not valid for gzip (1-9)\n";
                EXIT(EXIT_FAILURE);
            }
            break;
        default:
            // uncompressed and snappy have no level, workflows pass the default level along
            if (level != WriterOptions().compressionLevel) {
                Debug(Debug::ERROR) << "--parquet-compression-level is not supported by "
                                    << (par.parquetCompression == 0 ? "uncompressed" : "snappy") << " output\n";
                EXIT(EXIT_FAILURE);
            }
            break;
    }
}

void ParquetDBWriter::setWriterOptions(const WriterOptions& options){
    writerOptions = options;
    flush_bytes = std::min<size_t>(DEFAULT_FLUSH_BYTES, options.rowGroupSize);
}

static std::vector<std::pair<const char*, const char*>> firstLineFields(const char* entry){
    std::vector<std::pair<const char*, const char*>> c;
    const char* start = entry;
    for (const char* p = entry; ; p++) {
        if (*p == '\t' || *p == '\n' || *p == '\0') {
            c.emplace_back(start, p);
            if (*p != '\t') break;
            start = p + 1;
        }
    }
    return c;
}

static bool isIntegerField(const std::pair<const char*, const char*>& f){
    const char* p = f.first;
    p += (p < f.second && *p == '-');
    if (p == f.second) return false;
    for (; p < f.second; p++) if (*p < '0' || *p > '9') return false;
    return true;
}

static bool isBacktraceField(const std::pair<const char*, const char*>& f){
    bool letter = false;
    for (const char* p = f.first; p < f.second; p++) {
        const bool op = (*p == 'M' || *p == 'I' || *p == 'D');
        if (op == false && (*p < '0' || *p > '9')) return false;
        letter |= op;
    }
    return letter;
}

static bool isLineageField(const char* s, const char* end){
    if (s == end) {
        return false;
    }
    bool allNumeric = true;
    bool allRankPrefixed = true;
    const char* e = s;
    while (e <= end) {
        if (e == end || *e == ';') {
            bool numeric = (e > s);
            for (const char* c = s; c < e; c++) {
                numeric = numeric && (*c >= '0' && *c <= '9');
            }
            allNumeric = allNumeric && numeric;
            allRankPrefixed = allRankPrefixed && (e - s >= 2 && s[1] == '_');
            s = e + 1;
        }
        e++;
    }
    return allNumeric || allRankPrefixed;
}

static unsigned int taxonomyTail(const std::vector<std::pair<const char*, const char*>>& c, const size_t base,
                                 size_t& extraColumns){
    const size_t extra = c.size() > base ? c.size() - base : 0;
    extraColumns = 0;
    if (extra == 2) {
        return ParquetDBWriter::OPT_TAX_RANKS | ParquetDBWriter::OPT_TAX_LINEAGE;
    } else if (extra == 1) {
        return isLineageField(c[base].first, c[base].second) ? ParquetDBWriter::OPT_TAX_LINEAGE : ParquetDBWriter::OPT_TAX_RANKS;
    }
    extraColumns = extra;
    return ParquetDBWriter::OPT_NONE;
}

unsigned int ParquetDBWriter::detectTaxonomyColumns(const char* entry, size_t& extraColumns){
    const std::vector<std::pair<const char*, const char*>> c = firstLineFields(entry);
    unsigned int optional = OPT_NONE;
    size_t base = 3;
    if (c.size() >= 7 && isIntegerField(c[3]) && isIntegerField(c[4]) && isIntegerField(c[5])) {
        optional |= OPT_TAX_AGGREGATE;
        base = 7;
    }
    return optional | taxonomyTail(c, base, extraColumns);
}

ParquetDBWriter::LineLayout ParquetDBWriter::detectLineLayout(DBReader<DBKeyType>& reader, const int thread_idx){
    LineLayout layout;
    if (Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_TAXONOMICAL_RESULT)) {
        bool found = false;
        for (size_t id = 0; id < reader.getSize(); id++) {
            const char* data = reader.getData(id, thread_idx);
            if (data == NULL || *data == '\0') {
                continue;
            }
            if (found == false) {
                layout.optional = detectTaxonomyColumns(data, layout.extraColumns);
                found = true;
            }
            if (Util::fast_atoi<int>(data) != 0) {
                layout.optional = detectTaxonomyColumns(data, layout.extraColumns);
                break;
            }
        }
        return layout;
    }
    if (Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_ALIGNMENT_RES) == false) {
        return layout;
    }
    for (size_t id = 0; id < reader.getSize(); id++) {
        const char* data = reader.getData(id, thread_idx);
        if (data == NULL || *data == '\0') {
            continue;
        }
        const std::vector<std::pair<const char*, const char*>> c = firstLineFields(data);
        size_t pos = Matcher::ALN_RES_WITHOUT_BT_COL_CNT;
        if (c.size() < pos) {
            Debug(Debug::ERROR) << "Unexpected number of alignment columns: " << c.size() << "\n";
            EXIT(EXIT_FAILURE);
        }
        if (c.size() >= pos + 4 && isIntegerField(c[pos]) && isIntegerField(c[pos + 1])
            && isIntegerField(c[pos + 2]) && isIntegerField(c[pos + 3])) {
            layout.optional |= OPT_ORF;
            pos += 4;
        }
        if (c.size() > pos && isBacktraceField(c[pos])) {
            layout.optional |= OPT_BACKTRACE;
            pos++;
        }
        if (c.size() >= pos + 3 && isIntegerField(c[pos])) {
            layout.optional |= OPT_TAX;
            pos += 3;
            layout.optional |= taxonomyTail(c, pos, layout.extraColumns);
        } else {
            layout.extraColumns = c.size() - pos;
        }
        if (layout.extraColumns > 0) {
            Debug(Debug::WARNING) << layout.extraColumns << " alignment columns of unknown meaning, written as string columns\n";
        }
        return layout;
    }
    return layout;
}

// strict integer parse: optional '-', 1-19 digits, within [lo, hi]
static bool parseInteger(const char* s, size_t n, const int64_t lo, const int64_t hi, int64_t& value){
    const bool negative = (n > 0 && s[0] == '-');
    s += negative;
    n -= negative;
    if (n == 0 || n > 19) {
        return false;
    }
    uint64_t v = 0;
    bool bad = false;
    for (size_t i = 0; i < n; i++) {
        const unsigned int d = static_cast<unsigned char>(s[i]) - '0';
        bad |= (d > 9);
        v = v * 10 + d;
    }
    if (bad || v > static_cast<uint64_t>(INT64_MAX) + negative) {
        return false;
    }
    value = negative ? static_cast<int64_t>(0 - v) : static_cast<int64_t>(v);
    return value >= lo && value <= hi;
}

template <typename T>
static bool parseFloating(const char* s, const size_t n, T& value){
    const fast_float::from_chars_result r = fast_float::from_chars(s, s + n, value);
    return n > 0 && r.ec == std::errc() && r.ptr == s + n;
}

void ParquetDBWriter::writeField(const int column, const char* s, const size_t n){
    const ColumnType type = columnTypes[column];
    bool ok = true;
    int64_t i = 0;
    switch (type) {
        case COL_INT8:   ok = parseInteger(s, n, INT8_MIN, INT8_MAX, i);   if (ok) writeCell(static_cast<int>(i), column); break;
        case COL_UINT8:  ok = parseInteger(s, n, 0, UINT8_MAX, i);         if (ok) writeCell(static_cast<int>(i), column); break;
        case COL_INT16:  ok = parseInteger(s, n, INT16_MIN, INT16_MAX, i); if (ok) writeCell(static_cast<int>(i), column); break;
        case COL_INT32:  ok = parseInteger(s, n, INT32_MIN, INT32_MAX, i); if (ok) writeCell(static_cast<int>(i), column); break;
        case COL_INT64:  ok = parseInteger(s, n, INT64_MIN, INT64_MAX, i); if (ok) writeCell(i, column); break;
        case COL_FLOAT:  { float v = 0;  ok = parseFloating(s, n, v); if (ok) writeCell(v, column); break; }
        case COL_DOUBLE: { double v = 0; ok = parseFloating(s, n, v); if (ok) writeCell(v, column); break; }
        case COL_STRING:
            writeCell(s, n, column);
            break;
    }
    if (ok == false) {
        Debug(Debug::ERROR) << "Entry " << currentKey << ": value '" << std::string(s, n) << "' of column "
                            << columnNames[column] << " is not a valid " << columnTypeName(type) << "\n";
        EXIT(EXIT_FAILURE);
    }
}

void ParquetDBWriter::writeFields(const char* start, const char* end, const int firstColumn, const DBKeyType key){
    currentKey = key;
    const int columns = static_cast<int>(columnTypes.size());
    int col = firstColumn;
    if (start < end) {
        const char* field = start;
        for (const char* p = start; ; p++) {
            if (p == end || *p == '\t') {
                if (col < columns) {
                    writeField(col, field, p - field);
                }
                col++;
                if (p == end) {
                    break;
                }
                field = p + 1;
            }
        }
    }
    if (col != columns) {
        Debug(Debug::ERROR) << "Entry " << key << " has a line with " << (col - firstColumn) << " columns, expected "
                            << (columns - firstColumn) << "\n";
        EXIT(EXIT_FAILURE);
    }
}

void ParquetDBWriter::writeEntry(const std::string& entryName, const char* data, const size_t len){
    switch (dbtype & Parameters::DBTYPE_MASK) {
        case Parameters::DBTYPE_AMINO_ACIDS:
        case Parameters::DBTYPE_NUCLEOTIDES: {
            size_t l = len;
            while (l > 0 && data[l - 1] == '\n') {
                l--;
            }
            writeCell(entryName, 0);
            writeCell(data, l, 1);
            endRow();
            break;
        }
        case Parameters::DBTYPE_MSA_DB:
            writeCell(entryName, 0);
            writeCell(data, len, 1);
            endRow();
            break;
        case Parameters::DBTYPE_HMM_PROFILE: {
            // 25 bytes per position: 20 scores (int8), query residue, consensus, neff, gap del, gap ins (uint8)
            const size_t positions = len / Sequence::PROFILE_READIN_SIZE;
            for (size_t pos = 0; pos < positions; pos++) {
                const char* p = data + pos * Sequence::PROFILE_READIN_SIZE;
                int col = 0;
                writeCell(entryName, col++);
                writeCell(static_cast<int>(pos), col++);
                for (size_t aa = 0; aa < Sequence::PROFILE_AA_SIZE; aa++) {
                    writeCell(static_cast<int>(static_cast<signed char>(p[aa])), col++);
                }
                for (size_t b = Sequence::PROFILE_AA_SIZE; b < Sequence::PROFILE_READIN_SIZE; b++) {
                    writeCell(static_cast<int>(static_cast<unsigned char>(p[b])), col++);
                }
                endRow();
            }
            break;
        }
        default:
            Debug(Debug::ERROR) << "writeEntry does not support " << Parameters::getDbTypeName(dbtype) << "\n";
            EXIT(EXIT_FAILURE);
    }
}

const char* ParquetDBWriter::columnTypeName(const ColumnType type){
    switch (type) {
        case COL_INT8:   return "int8";
        case COL_UINT8:  return "uint8";
        case COL_INT16:  return "int16";
        case COL_INT32:  return "int32";
        case COL_INT64:  return "int64";
        case COL_FLOAT:  return "float";
        case COL_DOUBLE: return "double";
        case COL_STRING: return "string";
    }
    return "unknown";
}

static size_t availableMemory(){
    // MemAvailable counts reclaimable page cache, unlike free memory
    FILE* fp = fopen("/proc/meminfo", "r");
    if (fp != NULL) {
        char line[256];
        while (fgets(line, sizeof(line), fp) != NULL) {
            unsigned long long kb = 0;
            if (sscanf(line, "MemAvailable: %llu kB", &kb) == 1) {
                fclose(fp);
                return static_cast<size_t>(kb) * 1024;
            }
        }
        fclose(fp);
    }
    return Util::getTotalSystemMemory() / 2;
}

static inline size_t entryLength(DBReader<DBKeyType>& reader, size_t id, const char* data){
    return (reader.isCompressed() == DBReader<DBKeyType>::COMPRESSED) ? strlen(data) : reader.getEntryLen(id) - 1;
}

static std::vector<size_t> splitByBytes(DBReader<DBKeyType>& reader, const std::vector<size_t>* order, size_t parts){
    std::vector<size_t> bounds(1, 0);
    const size_t n = reader.getSize();
    const size_t target = reader.getDataSize() / parts + 1;
    size_t acc = 0;
    for (size_t i = 0; i < n && bounds.size() < parts; i++) {
        acc += reader.getEntryLen(order != NULL ? (*order)[i] : i);
        if (acc >= target * bounds.size()) {
            bounds.push_back(i + 1);
        }
    }
    while (bounds.size() < parts + 1) {
        bounds.push_back(n);
    }
    bounds.back() = n;
    return bounds;
}

std::vector<std::string> ParquetDBWriter::directoryPartNames(const std::string& dir, const size_t files){
    if (FileUtil::directoryExists(dir.c_str())) {
        DIR* d = opendir(dir.c_str());
        if (d != NULL) {
            struct dirent* ent;
            while ((ent = readdir(d)) != NULL) {
                const std::string name = ent->d_name;
                if (name.compare(0, 5, "part-") == 0 && name.find(".parquet") != std::string::npos) {
                    FileUtil::remove((dir + "/" + name).c_str());
                }
            }
            closedir(d);
        }
    } else {
        if (FileUtil::fileExists(dir.c_str())) {
            FileUtil::remove(dir.c_str());
        }
        if (FileUtil::makeDir(dir.c_str()) == false) {
            Debug(Debug::ERROR) << "Cannot create output folder " << dir << "\n";
            EXIT(EXIT_FAILURE);
        }
    }
    std::vector<std::string> names;
    for (size_t f = 0; f < files; f++) {
        char buf[48];   // "/part-" + up to 20 digits of size_t + ".parquet" + NUL
        snprintf(buf, sizeof(buf), "/part-%05zu.parquet", f);
        names.push_back(dir + buf);
    }
    return names;
}

void ParquetDBWriter::writeDbAsParquet(DBReader<DBKeyType>& reader, const int sortMode, const int threads,
                                       const WriterOptions& options, const ConvertHooks& hooks){
    const size_t TARGET_FILE_BYTES = 2ULL * 1024 * 1024 * 1024;   // raw DB bytes per output file
    const size_t MIN_FILE_BYTES = 256ULL * 1024 * 1024;           // smallest file worth a separate worker
    const size_t SUB_BYTES = 256ULL * 1024 * 1024;                // spillsort key sub-range
    const size_t WORKER_BYTES = 512ULL * 1024 * 1024;             // memory estimate per writer

    const size_t rawBytes = reader.getDataSize();
    const size_t entries = reader.getSize();

    int mode = sortMode;
    if (mode == SORT_MODE_AUTO) {
        mode = (rawBytes < availableMemory() / 2) ? SORT_MODE_KEYORDER : SORT_MODE_SPILLSORT;
    }
    if (entries == 0) {
        mode = SORT_MODE_KEYORDER;
    }
    size_t files = std::max((rawBytes + TARGET_FILE_BYTES - 1) / TARGET_FILE_BYTES,
                            std::min<size_t>(threads, (rawBytes + MIN_FILE_BYTES - 1) / MIN_FILE_BYTES));
    files = std::max<size_t>(1, std::min(files, entries));
    files = std::max(files, std::min(hooks.minFiles, entries));
    const size_t perWorker = (mode == SORT_MODE_SPILLSORT) ? 3 * SUB_BYTES : WORKER_BYTES;
    const int workers = static_cast<int>(std::max<size_t>(1, std::min<size_t>(std::min<size_t>(threads, files), availableMemory() / perWorker)));

    const std::vector<std::string> names = hooks.partNames(files);
    const char* modeName[] = {"auto", "linear", "keyorder", "spillsort"};
    Debug(Debug::INFO) << "Writing " << files << " parquet file(s) with " << workers << " worker(s), sort mode "
                       << modeName[mode] << "\n";

    // each output file is written by one worker into <name>.tmp, renamed when complete
    auto openPart = [&](ParquetDBWriter& w, size_t f) {
        w.setWriterOptions(options);
        hooks.openPart(w, names[f] + ".tmp");
    };
    auto closePart = [&](ParquetDBWriter& w, size_t f) {
        w.close();
        FileUtil::move((names[f] + ".tmp").c_str(), names[f].c_str());
    };

    Debug::Progress progress(entries);
    // linear and spillsort read the data in file order, keyorder in id order
    std::vector<size_t> byOffset;
    if (mode != SORT_MODE_KEYORDER) {
        byOffset.resize(entries);
        for (size_t i = 0; i < entries; i++) {
            byOffset[i] = i;
        }
        std::sort(byOffset.begin(), byOffset.end(),
                  [&](size_t a, size_t b) { return reader.getOffset(a) < reader.getOffset(b); });
        reader.setSequentialAdvice();
    }

    if (mode != SORT_MODE_SPILLSORT) {
        const std::vector<size_t>* order = (mode == SORT_MODE_LINEAR) ? &byOffset : NULL;
        const std::vector<size_t> bounds = splitByBytes(reader, order, files);
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
        for (size_t f = 0; f < files; f++) {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
            ParquetDBWriter w;
            openPart(w, f);
            for (size_t i = bounds[f]; i < bounds[f + 1]; i++) {
                progress.updateProgress();
                const size_t id = (order != NULL) ? (*order)[i] : i;
                char* data = reader.getData(id, thread_idx);
                hooks.writeEntry(w, reader.getDbKey(id), data, entryLength(reader, id, data), thread_idx);
            }
            closePart(w, f);
        }
        return;
    }

    // spillsort phase 1: scatter entries in file order into one temporary file per key sub-range
    const size_t subs = std::max(files, (rawBytes + SUB_BYTES - 1) / SUB_BYTES);
    const std::vector<size_t> subBounds = splitByBytes(reader, NULL, subs);
    std::vector<DBKeyType> subFirstKey(subs);
    for (size_t s = 0; s < subs; s++) {
        subFirstKey[s] = reader.getDbKey(std::min(subBounds[s], entries - 1));
    }
    const std::string spillDir = names[0] + ".spill";
    FileUtil::makeDir(spillDir.c_str());
    struct Spill {
        std::mutex lock;
        FILE* fp;
        std::vector<char> buf;
    };
    std::vector<Spill> spills(subs);
    std::vector<std::string> spillNames(subs);
    for (size_t s = 0; s < subs; s++) {
        spillNames[s] = spillDir + "/sub-" + SSTR(s) + ".bin";
        spills[s].fp = FileUtil::openFileOrDie(spillNames[s].c_str(), "wb", false);
    }
    const size_t SPILL_BUFFER = 4 * 1024 * 1024;
#pragma omp parallel for schedule(dynamic, 1000) num_threads(threads)
    for (size_t i = 0; i < entries; i++) {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        progress.updateProgress();
        const size_t id = byOffset[i];
        const uint64_t key = reader.getDbKey(id);
        const char* data = reader.getData(id, thread_idx);
        const uint64_t len = entryLength(reader, id, data);
        const size_t s = std::upper_bound(subFirstKey.begin(), subFirstKey.end(), key) - subFirstKey.begin() - 1;
        std::lock_guard<std::mutex> guard(spills[s].lock);
        std::vector<char>& buf = spills[s].buf;
        buf.insert(buf.end(), reinterpret_cast<const char*>(&key), reinterpret_cast<const char*>(&key) + sizeof(key));
        buf.insert(buf.end(), reinterpret_cast<const char*>(&len), reinterpret_cast<const char*>(&len) + sizeof(len));
        buf.insert(buf.end(), data, data + len);
        buf.push_back('\0');
        if (buf.size() >= SPILL_BUFFER) {
            fwrite(buf.data(), 1, buf.size(), spills[s].fp);
            buf.clear();
        }
    }
    for (size_t s = 0; s < subs; s++) {
        fwrite(spills[s].buf.data(), 1, spills[s].buf.size(), spills[s].fp);
        std::vector<char>().swap(spills[s].buf);
        fclose(spills[s].fp);
    }

    // phase 2: each file gets consecutive sub-ranges;
    auto loadSpill = [&](size_t s, std::vector<char>& out) {
        FILE* fp = FileUtil::openFileOrDie(spillNames[s].c_str(), "rb", true);
        fseek(fp, 0, SEEK_END);
        const size_t size = ftell(fp);
        fseek(fp, 0, SEEK_SET);
        out.resize(size);
        if (size > 0 && fread(out.data(), 1, size, fp) != size) {
            Debug(Debug::ERROR) << "Could not read " << spillNames[s] << "\n";
            EXIT(EXIT_FAILURE);
        }
        fclose(fp);
    };
    Debug(Debug::INFO) << "Sorting and writing " << subs << " key ranges\n";
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers)
    for (size_t f = 0; f < files; f++) {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        struct Ent { uint64_t key; size_t off; uint64_t len; };
        std::vector<char> current, next;
        std::vector<Ent> ents;
        const size_t first = f * subs / files;
        const size_t last = (f + 1) * subs / files;
        ParquetDBWriter w;
        openPart(w, f);
        loadSpill(first, current);
        for (size_t s = first; s < last; s++) {
            std::thread prefetch;
            if (s + 1 < last) {
                prefetch = std::thread(loadSpill, s + 1, std::ref(next));
            }
            ents.clear();
            for (size_t o = 0; o < current.size();) {
                Ent e;
                memcpy(&e.key, current.data() + o, sizeof(e.key));
                memcpy(&e.len, current.data() + o + sizeof(e.key), sizeof(e.len));
                e.off = o + sizeof(e.key) + sizeof(e.len);
                ents.push_back(e);
                o = e.off + e.len + 1;
            }
            std::sort(ents.begin(), ents.end(), [](const Ent& a, const Ent& b) { return a.key < b.key; });
            for (size_t i = 0; i < ents.size(); i++) {
                hooks.writeEntry(w, static_cast<DBKeyType>(ents[i].key), current.data() + ents[i].off, ents[i].len, thread_idx);
            }
            if (prefetch.joinable()) {
                prefetch.join();
            }
            current.swap(next);
            FileUtil::remove(spillNames[s].c_str());
        }
        closePart(w, f);
    }
    rmdir(spillDir.c_str());
}
