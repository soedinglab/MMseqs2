#ifndef PARQUETWRITER_H
#define PARQUETWRITER_H
#include "MemoryTracker.h"
#include "Parameters.h"
#include "TranslateNucl.h"
#include "Orf.h"
#include "DBReader.h"
#include <carquet/include/carquet/carquet.h>
#include <functional>

class ParquetDBWriter : public MemoryTracker{
public:
    // optional columns of a line based DB, detected from its data (detectLineLayout)
    enum LayoutOptional {
        OPT_NONE         = 0,
        OPT_ORF          = 1,   // alignment: qOrfStart, qOrfEnd, tOrfStart, tOrfEnd
        OPT_BACKTRACE    = 2,   // alignment: backtrace
        OPT_TAX          = 4,   // alignment: taxid, rank, name appended by addtaxonomy
        OPT_TAX_RANKS    = 8,   // taxonomy (or OPT_TAX): ranks
        OPT_TAX_LINEAGE  = 16,  // taxonomy (or OPT_TAX): lineage
        OPT_TAX_AGGREGATE = 32  // taxonomy: num_seqs, assigned_seqs, agree_seqs, support (aggregatetax)
    };
    struct LineLayout {
        unsigned int optional;
        size_t extraColumns;
        LineLayout() : optional(OPT_NONE), extraColumns(0) {}
    };

    // createtsv and convertalis use SORT_MODE_AUTO: keyorder if the DB fits into half of the
    // available memory, else spillsort; SORT_MODE_LINEAR is only reachable from code
    enum SortMode {
        SORT_MODE_AUTO = 0,
        SORT_MODE_LINEAR = 1,
        SORT_MODE_KEYORDER = 2,
        SORT_MODE_SPILLSORT = 3
    };

    enum ColumnType { COL_INT8, COL_UINT8, COL_INT16, COL_INT32, COL_INT64, COL_FLOAT, COL_DOUBLE, COL_STRING };
    struct ColumnSpec {
        std::string name;
        ColumnType type;
    };
    static const char* columnTypeName(const ColumnType type);
    static bool isLineBased(const int dbtype);
    static std::vector<ColumnSpec> dbTypeColumns(const int dbtype, const LineLayout& layout);
    static LineLayout detectLineLayout(DBReader<DBKeyType>& reader, const int thread_idx = 0);

    struct WriterOptions {
        int compression = CARQUET_COMPRESSION_ZSTD;
        int compressionLevel = 3;
        size_t rowGroupSize = 128 * 1024 * 1024;
    };
    static WriterOptions writerOptionsFromParameters(const Parameters& par);
    void setWriterOptions(const WriterOptions& options);

    struct ConvertHooks {
        std::function<std::vector<std::string>(size_t files)> partNames;
        std::function<void(ParquetDBWriter& writer, const std::string& file)> openPart;
        std::function<void(ParquetDBWriter& writer, DBKeyType key, char* data, size_t len, unsigned int thread_idx)> writeEntry;
        size_t minFiles;
        ConvertHooks() : minFiles(0) {}
    };
    static void writeDbAsParquet(DBReader<DBKeyType>& reader, const int sortMode, const int threads,
                                 const WriterOptions& options, const ConvertHooks& hooks);
    static std::vector<std::string> directoryPartNames(const std::string& dir, const size_t files);
    static void removeNumberedParquet(const std::string& dir, const std::string& prefix);
    static constexpr const char* DBTYPE_METADATA_KEY = "mmseqs.dbtype";

    void init(const char* resultFile, const std::vector<int>& outcodes);
    void init(const char* resultFile, const std::vector<ColumnSpec>& specs);
    void setDbtype(const int dbtype) { this->dbtype = dbtype; }
    ~ParquetDBWriter();
    void checkStatus(const std::string& message);
    void writeCell(const char* s, const size_t n, const int record_num);
    void writeCell(const std::string& record_value, const int record_num);
    void writeCell(const double& record_value, const int record_num);
    void writeCell(const int& record_value, const int record_num);
    void writeCell(const int64_t& record_value, const int record_num);
    void writeCell(const float& record_value, const int record_num);
    void writeField(const int column, const char* s, const size_t n);
    void writeFields(const char* start, const char* end, const int firstColumn, const DBKeyType key);
    void writeEntry(const std::string& entryName, const char* data, const size_t len);
    void addSeqBasedOnAln(const int record_num, const char *seq, unsigned int offset,
                        const std::string &bt, bool reverse, bool isReverseStrand,
                        bool translateSequence, const TranslateNucl &translateNucl);
    void endRow();
    size_t getRowsWritten() const { return rowsWritten; }
    void flush();
    static const size_t DEFAULT_FLUSH_BYTES = 8 * 1024 * 1024;
    void close();
private:
    // all values of a batch are stored back to back in one arena, avoiding a heap allocation
    // and the std::string overhead per value; byte arrays are built at finalize, once the arena no longer moves
    struct StringColumn {
        std::vector<char> arena;
        std::vector<size_t> offsets;
        std::vector<carquet_byte_array_t> values;

        void add(const char* s, size_t len) {
            offsets.push_back(arena.size());
            if (arena.size() + len > arena.capacity() && len > arena.size()) {
                arena.reserve(arena.size() + len);
            }
            arena.insert(arena.end(), s, s + len);
        }

        // build a value char by char with append()
        void startValue() {
            offsets.push_back(arena.size());
        }

        void append(char c) {
            arena.push_back(c);
        }

        void finalize(){
            values.clear();
            values.reserve(offsets.size());
            uint8_t* base = reinterpret_cast<uint8_t*>(arena.data());
            for (size_t i = 0; i < offsets.size(); i++){
                const size_t end = (i + 1 < offsets.size()) ? offsets[i + 1] : arena.size();
                values.push_back(carquet_byte_array_t{base + offsets[i], static_cast<int32_t>(end - offsets[i])});
            }
        }

        void clear(size_t maxKeepBytes) {
            values.clear();
            offsets.clear();
            arena.clear();
            if (arena.capacity() > maxKeepBytes) {
                std::vector<char>().swap(arena);
                std::vector<carquet_byte_array_t>().swap(values);
                std::vector<size_t>().swap(offsets);
            }
        }
    };

    struct Column {
        carquet_physical_type type;
        std::vector<int32_t> i32;
        std::vector<int64_t> i64;
        std::vector<float> f32;
        std::vector<double> f64;
        StringColumn str;
        explicit Column(carquet_physical_type type) : type(type) {}
    };

    carquet_status_t status = CARQUET_OK;
    carquet_schema_t* schema = NULL;
    carquet_writer_t* writer = NULL;
    std::vector<Column> record_batch;
    size_t pending_bytes = 0;
    size_t pending_rows = 0;
    size_t flush_bytes = DEFAULT_FLUSH_BYTES;
    int dbtype = -1;
    size_t rowsWritten = 0;
    WriterOptions writerOptions;
    std::vector<std::string> columnNames;
    std::vector<ColumnType> columnTypes;
    DBKeyType currentKey = 0;

    void addSpecColumn(const ColumnSpec& spec);
    static unsigned int detectTaxonomyColumns(const char* entry, size_t& extraColumns);
    static ColumnSpec outcodeSpec(const int outcode);
    void addColumn(const char* name, carquet_physical_type type, const carquet_logical_type_t* logical);
    void openWriter(const char* resultFile);
    void writeColumn(int column_number);
};

#endif
