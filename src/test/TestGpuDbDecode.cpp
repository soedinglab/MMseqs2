#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

#include "DBConcat.h"
#include "DBReader.h"
#include "DBWriter.h"
#include "Parameters.h"

const char* binary_name = "test_gpudbdecode";
DEFAULT_PARAMETER_SINGLETON_INIT

static int failures = 0;

static void check(bool ok, const std::string &what) {
    if (!ok) {
        std::cerr << "FAIL: " << what << std::endl;
        failures++;
    }
}

typedef DBReader<DBKeyType> Reader;

// Writes entries of numeric residue codes the way makepaddedseqdb does:
// pad to 4 bytes with code 20, no newline, index length = residues + 2.
static void writeGpuDb(const std::string &name, const std::vector<std::string> &codes,
                       int baseType = Parameters::DBTYPE_AMINO_ACIDS, uint16_t extended = Parameters::DBTYPE_EXTENDED_GPU) {
    const int dbtype = Reader::setExtendedDbtype(baseType, extended);
    DBWriter writer(name.c_str(), (name + ".index").c_str(), 1, Parameters::WRITER_ASCII_MODE, dbtype);
    writer.open();
    for (size_t i = 0; i < codes.size(); i++) {
        std::string entry = codes[i];
        const size_t pad = (entry.size() % 4 == 0) ? 0 : 4 - entry.size() % 4;
        entry.append(pad, static_cast<char>(20));
        writer.writeData(entry.c_str(), entry.size(), i, 0, false, false);
        writer.writeIndexEntry(i, writer.getStart(0), codes[i].size() + 2, 0);
    }
    writer.close();
}

static void writePlainDb(const std::string &name, const std::vector<std::string> &seqs) {
    DBWriter writer(name.c_str(), (name + ".index").c_str(), 1, Parameters::WRITER_ASCII_MODE, Parameters::DBTYPE_AMINO_ACIDS);
    writer.open();
    for (size_t i = 0; i < seqs.size(); i++) {
        const std::string entry = seqs[i] + "\n";
        writer.writeData(entry.c_str(), entry.size(), i, 0);
    }
    writer.close();
}

static void checkConcat(const std::string &dir, const std::string &a, const std::string &b, const std::string &label) {
    const std::string c = dir + "/c_" + label;
    DBConcat concat((dir + "/" + a).c_str(), (dir + "/" + a + ".index").c_str(),
                    (dir + "/" + b).c_str(), (dir + "/" + b + ".index").c_str(),
                    c, c + ".index", 1);
    Reader reader(c.c_str(), (c + ".index").c_str(), 1, Reader::USE_INDEX | Reader::USE_DATA);
    reader.open(Reader::NOSORT);
    check((Reader::getExtendedDbtype(reader.getDbtype()) & Parameters::DBTYPE_EXTENDED_GPU) == 0,
          label + ": GPU flag cleared");
    check(reader.getSize() == 2, label + ": two entries");
    if (reader.getSize() == 2) {
        // plain entry is "MKV", GPU entry is codes 9 8 17 -> "LKV"
        const std::string expected[2] = {a == "gpu" ? "LKV\n" : "MKV\n", a == "gpu" ? "MKV\n" : "LKV\n"};
        for (size_t i = 0; i < 2; i++) {
            const std::string got(reader.getData(i, 0), reader.getEntryLen(i) - 1);
            check(got == expected[i], label + ": entry " + std::to_string(i) + " was '" + got + "'");
        }
    }
    reader.close();
}

static void checkDecodedDbtype(const std::string &dir) {
    const std::string name = dir + "/dbtype";
    const uint16_t others = Parameters::DBTYPE_EXTENDED_SET | Parameters::DBTYPE_EXTENDED_AUX_SEQ;
    const int expected = Reader::setExtendedDbtype(Parameters::DBTYPE_AMINO_ACIDS, others);
    const std::vector<std::string> codes(1, std::string("\x09\x08\x11", 3));
    const uint16_t flags[2] = {static_cast<uint16_t>(others | Parameters::DBTYPE_EXTENDED_GPU), others};
    for (int compressed = 0; compressed < 2; compressed++) {
        for (int i = 0; i < 2; i++) {
            writeGpuDb(name, codes);
            DBWriter::writeDbtypeFile(name.c_str(), Reader::setExtendedDbtype(Parameters::DBTYPE_AMINO_ACIDS, flags[i]), compressed == 1);
            Reader reader(name.c_str(), (name + ".index").c_str(), 1, Reader::USE_INDEX | Reader::USE_DATA);
            reader.open(Reader::NOSORT);
            const int want = compressed == 1 ? static_cast<int>(static_cast<unsigned int>(expected) | (1u << 31)) : expected;
            check(reader.getDecodedDbtype() == want, "getDecodedDbtype removes only the GPU bit");
            reader.close();
        }
    }
}

static std::string withMasked(const std::string &codes) {
    std::string out = codes;
    for (size_t i = 0; i < codes.size(); i++) {
        out.push_back(static_cast<char>(codes[i] + 32));
    }
    return out;
}

static void checkDecode(const std::string &dir, const std::string &label, int baseType, uint16_t extended,
                        const std::string &codes, const std::string &expected) {
    const std::string name = dir + "/dec_" + label;
    writeGpuDb(name, std::vector<std::string>(1, codes), baseType, extended);
    Reader reader(name.c_str(), (name + ".index").c_str(), 1, Reader::USE_INDEX | Reader::USE_DATA);
    reader.open(Reader::NOSORT);
    check(reader.getSize() == 1, label + ": one entry");
    if (reader.getSize() == 1) {
        const std::string got(reader.getData(0, 0), reader.getEntryLen(0) - 1);
        check(got == expected + "\n", label + ": decoded as '" + got + "'");
    }
    reader.close();
}

int main(int, const char**) {
    char tmpl[] = "/tmp/test_gpudbdecodeXXXXXX";
    const char* tmp = mkdtemp(tmpl);
    if (tmp == NULL) {
        std::cerr << "mkdtemp failed" << std::endl;
        return EXIT_FAILURE;
    }
    const std::string dir(tmp);

    // 1. getDecodedDbtype
    checkDecodedDbtype(dir);

    // 2. DBConcat of GPU and plain databases
    writeGpuDb(dir + "/gpu", std::vector<std::string>(1, std::string("\x09\x08\x11", 3)));
    writePlainDb(dir + "/plain", std::vector<std::string>(1, "MKV"));
    checkConcat(dir, "gpu", "plain", "gpu_plain");
    checkConcat(dir, "plain", "gpu", "plain_gpu");

    // 3. decoding tables
    const int nuc = Parameters::DBTYPE_NUCLEOTIDES;
    const uint16_t gpuFlag = Parameters::DBTYPE_EXTENDED_GPU;
    checkDecode(dir, "nuc_createdb", nuc, gpuFlag, withMasked(std::string("\x00\x01\x02\x03\x04", 5)), "ACTGNactgn");
    checkDecode(dir, "nuc_padded", nuc, gpuFlag, withMasked(std::string("\x00\x01\x05\x10\x0b", 5)), "ACGTNacgtn");
    checkDecode(dir, "nuc_iupac", nuc, gpuFlag, "\x0e\x13\x0f\x12\x08\x0a\x06\x11\x14", "RYSWKMHVX");
    {
        std::string all;
        for (int i = 0; i <= 20; i++) {
            all.push_back(static_cast<char>(i));
        }
        checkDecode(dir, "protein", Parameters::DBTYPE_AMINO_ACIDS, gpuFlag, withMasked(all),
                    "ACDEFGHIKLMNPQRSTVWYXacdefghiklmnpqrstvwyx");
    }
    checkDecode(dir, "protein_aux", Parameters::DBTYPE_AMINO_ACIDS, gpuFlag | Parameters::DBTYPE_EXTENDED_AUX_SEQ,
                "\x01\x64\xc8", "\x01\x64\xc8");

    const std::string cmd = "rm -rf '" + dir + "'";
    if (system(cmd.c_str()) != 0) {
        std::cerr << "warning: could not remove " << dir << std::endl;
    }
    return failures == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
