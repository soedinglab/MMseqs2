#include "ClusterDelta.h"
#include "Matcher.h"
#include "PrefilteringIndexReader.h"
#include "MappingReader.h"
#include "Sequence.h"
#include "Debug.h"
#include "FileUtil.h"
#include "Util.h"

#include <zstd.h>
#include <algorithm>
#include <cstring>
#include <limits>

#ifdef OPENMP
#include <omp.h>
#endif

namespace ClusterDelta {

struct FrameEntry {
    uint64_t offset;
    uint32_t startCKey;
    uint32_t reserved;
};

struct ClusterEntry {
    uint32_t firstFrame;
    uint16_t frameSubIdx;
    uint16_t numFrames; // 0 => empty; >=1 => numFrames frames starting at firstFrame (slice frameSubIdx in frame 0, 0 in rest)
};

namespace {

static const uint8_t REC_IS_SECONDARY = 1U << 0;
static const uint8_t REC_HAS_N_FLANK  = 1U << 1;
static const uint8_t REC_HAS_C_FLANK  = 1U << 2;
static const uint8_t REC_HAS_ALN      = 1U << 3;

static const size_t TARGET_PACKED_FRAME_BYTES = 4096;
static const size_t MAX_SUBFRAME_MEMBERS = 256;
static const size_t CACHE_SLOTS = 8;
static const DBKeyType INVALID_KEY = std::numeric_limits<DBKeyType>::max();

struct FrameClusterDir {
    uint32_t bId;
    uint32_t seqOffset;
    uint32_t hdrOffset;
    uint32_t firstCKey;
};

template <typename T>
inline void writePod(std::vector<uint8_t> &buf, T v) {
    const uint8_t *p = reinterpret_cast<const uint8_t *>(&v);
    buf.insert(buf.end(), p, p + sizeof(T));
}

template <typename T>
inline T readPod(const uint8_t *p) {
    T v;
    memcpy(&v, p, sizeof(T));
    return v;
}

inline void writeVarint(std::vector<uint8_t> &buf, uint64_t v) {
    while (v >= 0x80ULL) {
        buf.push_back(static_cast<uint8_t>((v & 0x7FULL) | 0x80ULL));
        v >>= 7;
    }
    buf.push_back(static_cast<uint8_t>(v));
}

inline void writeSVarint(std::vector<uint8_t> &buf, int64_t sv) {
    uint64_t u = (static_cast<uint64_t>(sv) << 1) ^ static_cast<uint64_t>(sv < 0 ? ~0ULL : 0ULL);
    writeVarint(buf, u);
}

inline bool readVarint(const uint8_t *&p, const uint8_t *end, uint64_t &out) {
    uint64_t v = 0;
    unsigned shift = 0;
    while (p < end) {
        uint8_t b = *p++;
        v |= static_cast<uint64_t>(b & 0x7FU) << shift;
        if ((b & 0x80U) == 0) {
            out = v;
            return true;
        }
        shift += 7;
        if (shift >= 64) {
            return false;
        }
    }
    return false;
}

inline bool readSVarint(const uint8_t *&p, const uint8_t *end, int64_t &out) {
    uint64_t u = 0;
    if (!readVarint(p, end, u)) {
        return false;
    }
    out = static_cast<int64_t>((u >> 1) ^ (~(u & 1ULL) + 1ULL));
    return true;
}

inline size_t stripTrailingNullNewline(const char *data, size_t entryLen) {
    while (entryLen > 0 && (data[entryLen - 1] == '\0' || data[entryLen - 1] == '\n')) {
        entryLen--;
    }
    return entryLen;
}

inline size_t stripTrailingNull(const char *data, size_t entryLen) {
    while (entryLen > 0 && data[entryLen - 1] == '\0') {
        entryLen--;
    }
    return entryLen;
}

// ASCII-offset opcodes (alphabet-agnostic):
//   0x00..0x7F : exact match run 1..128
//   0x80..0xBF : 'I' (gap in C / advance B) run 1..64
//   0xC0..0xDF : 'M' mismatch ('A'..'Z' at 0xC0..0xD9; 0xDF + raw byte escape)
//   0xE0..0xFF : 'D' insertion in C ('A'..'Z' at 0xE0..0xF9; 0xFF + raw byte escape)
inline void emitCharOp(std::vector<uint8_t> &opsOut, char ch, uint8_t base, uint8_t esc) {
    if (ch >= 'A' && ch <= 'Z') {
        opsOut.push_back(static_cast<uint8_t>(base + (ch - 'A')));
    } else {
        opsOut.push_back(esc);
        opsOut.push_back(static_cast<uint8_t>(ch));
    }
}

// Encode C[tStart..tEnd] against B[qStart..qEnd] along uncompressed backtrace.
// Returns false if backtrace coordinates are inconsistent with sequence lengths.
bool encodeDeltaOps(const char *bAscii, size_t bLen,
                    const char *cAscii, size_t cLen,
                    int qStart, int qEnd, int tStart, int tEnd,
                    const std::string &btUncomp,
                    std::vector<uint8_t> &opsOut) {
    opsOut.clear();
    if (qStart < 0 || tStart < 0 || qEnd < qStart || tEnd < tStart ||
        static_cast<size_t>(qEnd) >= bLen || static_cast<size_t>(tEnd) >= cLen ||
        btUncomp.empty()) {
        return false;
    }

    int qp = qStart;
    int tp = tStart;
    size_t i = 0;
    const size_t n = btUncomp.size();
    while (i < n) {
        char op = btUncomp[i];
        if (op == 'M') {
            if (qp > qEnd || tp > tEnd) return false;
            if (cAscii[tp] == bAscii[qp]) {
                int run = 0;
                while (i < n && btUncomp[i] == 'M' && run < 128 &&
                       qp <= qEnd && tp <= tEnd && cAscii[tp] == bAscii[qp]) {
                    run++; qp++; tp++; i++;
                }
                opsOut.push_back(static_cast<uint8_t>(run - 1));
            } else {
                emitCharOp(opsOut, cAscii[tp], 0xC0U, 0xDFU);
                qp++; tp++; i++;
            }
        } else if (op == 'D') {
            if (tp > tEnd) return false;
            emitCharOp(opsOut, cAscii[tp], 0xE0U, 0xFFU);
            tp++; i++;
        } else if (op == 'I') {
            int run = 0;
            while (i < n && btUncomp[i] == 'I' && run < 64 && qp <= qEnd) {
                run++; qp++; i++;
            }
            if (run == 0) return false;
            opsOut.push_back(static_cast<uint8_t>(0x80U + (run - 1)));
        } else {
            return false;
        }
    }
    return (qp == qEnd + 1 && tp == tEnd + 1);
}

// Decode delta ops against B[qStart..] into optional seqOut (appends aligned span) and optional btOut.
bool decodeDeltaOps(const uint8_t *ops, size_t opsLen,
                    const char *bAscii, size_t bLen,
                    int qStart,
                    std::string *seqOut,
                    std::string *btOut,
                    int &qEndOut,
                    int &tAlignedLenOut) {
    int qp = qStart;
    int tAligned = 0;
    size_t i = 0;
    while (i < opsLen) {
        uint8_t op = ops[i++];
        if (op < 0x80U) {
            int run = static_cast<int>(op) + 1;
            if (qp < 0 || static_cast<size_t>(qp) + static_cast<size_t>(run) > bLen) return false;
            if (seqOut != NULL) seqOut->append(bAscii + qp, static_cast<size_t>(run));
            if (btOut != NULL) btOut->append(static_cast<size_t>(run), 'M');
            qp += run;
            tAligned += run;
        } else if (op < 0xC0U) {
            int run = static_cast<int>(op - 0x80U) + 1;
            if (btOut != NULL) btOut->append(static_cast<size_t>(run), 'I');
            qp += run;
        } else {
            const bool isMismatch = (op < 0xE0U);
            const uint8_t base = isMismatch ? 0xC0U : 0xE0U;
            const uint8_t esc = isMismatch ? 0xDFU : 0xFFU;
            char ch;
            if (op == esc) {
                if (i >= opsLen) return false;
                ch = static_cast<char>(ops[i++]);
            } else {
                uint8_t idx = static_cast<uint8_t>(op - base);
                if (idx >= 26U) return false;
                ch = static_cast<char>('A' + idx);
            }
            if (seqOut != NULL) seqOut->push_back(ch);
            if (btOut != NULL) btOut->push_back(isMismatch ? 'M' : 'D');
            if (isMismatch) qp++;
            tAligned++;
        }
    }
    qEndOut = qp - 1;
    tAlignedLenOut = tAligned;
    return true;
}

struct BuildRecord {
    Matcher::result_t aln;
    size_t cId = 0;
    DBKeyType newKey = 0;
    bool isSecondary = false;
    bool hasAln = false;
    int tLen = 0;
};

struct FrameBuilder {
    struct Dir {
        uint32_t bId;
        uint32_t seqOff;
        uint32_t hdrOff;
        uint32_t firstCKey;
    };

    bool hasHeaders;
    int zstdLevel;
    ZSTD_CCtx *cctx;
    DBWriter &writer;
    unsigned int splitIdx;
    uint64_t runningDataOffset = 0;
    std::vector<FrameEntry> frameIndex;

    uint32_t startCKey = 0;
    std::vector<Dir> dirs;
    std::vector<uint8_t> seqBuf;
    std::vector<uint8_t> hdrBuf;
    std::vector<uint8_t> rawBuf;
    std::vector<uint8_t> compBuf;

    FrameBuilder(bool hasHeaders, int zstdLevel, DBWriter &writer, unsigned int splitIdx, size_t reserveFrames)
        : hasHeaders(hasHeaders), zstdLevel(zstdLevel), cctx(ZSTD_createCCtx()),
          writer(writer), splitIdx(splitIdx) {
        frameIndex.reserve(reserveFrames);
    }

    ~FrameBuilder() {
        ZSTD_freeCCtx(cctx);
    }

    size_t pendingBytes() const {
        return dirs.size() * 16U + seqBuf.size() + hdrBuf.size();
    }

    uint16_t appendSlice(uint32_t bId, uint32_t firstCKey,
                         const std::vector<uint8_t> &sliceSeq,
                         const std::vector<uint8_t> &sliceHdr) {
        if (dirs.empty()) {
            startCKey = firstCKey;
        }
        uint16_t subIdx = static_cast<uint16_t>(dirs.size());
        dirs.push_back({bId, static_cast<uint32_t>(seqBuf.size()), static_cast<uint32_t>(hdrBuf.size()), firstCKey});
        seqBuf.insert(seqBuf.end(), sliceSeq.begin(), sliceSeq.end());
        hdrBuf.insert(hdrBuf.end(), sliceHdr.begin(), sliceHdr.end());
        return subIdx;
    }

    void flush() {
        if (dirs.empty()) {
            return;
        }
        // Layout: [8B frame header] [16B * numClusters dir] [seqBlocks...] [hdrBlocks...]
        const uint16_t numClusters = static_cast<uint16_t>(dirs.size());
        const uint16_t flags = hasHeaders ? FLAG_HAS_HEADERS : 0;
        const uint32_t seqBase = 8U + 16U * numClusters;
        const uint32_t seqPayloadEnd = seqBase + static_cast<uint32_t>(seqBuf.size());

        rawBuf.clear();
        rawBuf.reserve(static_cast<size_t>(seqPayloadEnd) + hdrBuf.size());
        writePod<uint16_t>(rawBuf, numClusters);
        writePod<uint16_t>(rawBuf, flags);
        writePod<uint32_t>(rawBuf, seqPayloadEnd);
        for (uint16_t i = 0; i < numClusters; ++i) {
            writePod<uint32_t>(rawBuf, dirs[i].bId);
            writePod<uint32_t>(rawBuf, seqBase + dirs[i].seqOff);
            writePod<uint32_t>(rawBuf, dirs[i].hdrOff);
            writePod<uint32_t>(rawBuf, dirs[i].firstCKey);
        }
        rawBuf.insert(rawBuf.end(), seqBuf.begin(), seqBuf.end());
        rawBuf.insert(rawBuf.end(), hdrBuf.begin(), hdrBuf.end());

        size_t maxComp = ZSTD_compressBound(rawBuf.size());
        if (compBuf.size() < maxComp) {
            compBuf.resize(maxComp);
        }
        size_t cSize = ZSTD_compressCCtx(cctx, compBuf.data(), compBuf.size(),
                                         rawBuf.data(), rawBuf.size(), zstdLevel);
        if (ZSTD_isError(cSize)) {
            Debug(Debug::ERROR) << "ClusterDelta ZSTD_compressCCtx failed: " << ZSTD_getErrorName(cSize) << "\n";
            EXIT(EXIT_FAILURE);
        }

        frameIndex.push_back({runningDataOffset, startCKey, 0});
        writer.writeAdd(reinterpret_cast<const char *>(compBuf.data()), cSize, splitIdx);
        runningDataOffset += cSize;

        dirs.clear();
        seqBuf.clear();
        hdrBuf.clear();
    }
};

void encodeSliceBytes(const std::vector<BuildRecord> &recs,
                      size_t recBegin,
                      size_t recEnd,
                      const std::string &bAscii,
                      DBReader<DBKeyType> *dbr2,
                      DBReader<DBKeyType> *hdbr2,
                      std::vector<uint8_t> &opsScratch,
                      std::vector<uint8_t> &seqOut,
                      std::vector<uint8_t> &hdrOut,
                      uint32_t &maxHeaderLen,
                      size_t &alnFallbackWarnCount) {
    seqOut.clear();
    hdrOut.clear();
    writeVarint(seqOut, recEnd - recBegin);

    for (size_t i = recBegin; i < recEnd; ++i) {
        const BuildRecord &rec = recs[i];
        const char *cData = dbr2->getData(rec.cId, 0);
        size_t cLen = stripTrailingNullNewline(cData, dbr2->getEntryLen(rec.cId));

        bool encodedAln = false;
        if (rec.hasAln) {
            encodedAln = encodeDeltaOps(bAscii.data(), bAscii.size(),
                                        cData, cLen,
                                        rec.aln.qStartPos, rec.aln.qEndPos,
                                        rec.aln.dbStartPos, rec.aln.dbEndPos,
                                        rec.aln.backtrace, opsScratch);
            if (!encodedAln && alnFallbackWarnCount < 5) {
                alnFallbackWarnCount++;
                Debug(Debug::WARNING) << "ClusterDelta: could not delta-encode alignment for member "
                                      << rec.aln.dbKey << "; storing raw sequence without alignment\n";
            }
        }

        uint8_t rFlags = 0;
        if (rec.isSecondary) rFlags |= REC_IS_SECONDARY;
        if (encodedAln) {
            rFlags |= REC_HAS_ALN;
            if (rec.aln.dbStartPos > 0) rFlags |= REC_HAS_N_FLANK;
            if (static_cast<size_t>(rec.aln.dbEndPos + 1) < cLen) rFlags |= REC_HAS_C_FLANK;
        }
        seqOut.push_back(rFlags);
        if (rec.isSecondary) {
            writeVarint(seqOut, static_cast<uint64_t>(rec.newKey));
        }

        if (encodedAln) {
            writeVarint(seqOut, static_cast<uint64_t>(rec.aln.qStartPos));
            writeVarint(seqOut, static_cast<uint64_t>(rec.aln.dbStartPos));
            writeVarint(seqOut, static_cast<uint64_t>(cLen));
            writeSVarint(seqOut, static_cast<int64_t>(rec.aln.score));
            uint16_t seqId16 = static_cast<uint16_t>(
                std::max(0, std::min(10000, static_cast<int>(rec.aln.seqId * 10000.0f + 0.5f))));
            writePod<uint16_t>(seqOut, seqId16);
            writePod<double>(seqOut, rec.aln.eval);
            if (rFlags & REC_HAS_N_FLANK) {
                seqOut.insert(seqOut.end(),
                              reinterpret_cast<const uint8_t *>(cData),
                              reinterpret_cast<const uint8_t *>(cData + rec.aln.dbStartPos));
            }
            writeVarint(seqOut, opsScratch.size());
            seqOut.insert(seqOut.end(), opsScratch.begin(), opsScratch.end());
            if (rFlags & REC_HAS_C_FLANK) {
                size_t cFlankStart = static_cast<size_t>(rec.aln.dbEndPos + 1);
                size_t cFlankLen = cLen - cFlankStart;
                writeVarint(seqOut, cFlankLen);
                seqOut.insert(seqOut.end(),
                              reinterpret_cast<const uint8_t *>(cData + cFlankStart),
                              reinterpret_cast<const uint8_t *>(cData + cLen));
            }
        } else {
            writeVarint(seqOut, cLen);
            seqOut.insert(seqOut.end(),
                          reinterpret_cast<const uint8_t *>(cData),
                          reinterpret_cast<const uint8_t *>(cData + cLen));
        }

        if (hdbr2 != NULL && !rec.isSecondary) {
            size_t hId = hdbr2->getId(rec.aln.dbKey);
            if (hId != DB_ENTRY_NOT_FOUND) {
                const char *hData = hdbr2->getData(hId, 0);
                size_t hLen = stripTrailingNull(hData, hdbr2->getEntryLen(hId));
                if (hLen > maxHeaderLen) {
                    maxHeaderLen = static_cast<uint32_t>(hLen);
                }
                writeVarint(hdrOut, hLen);
                hdrOut.insert(hdrOut.end(),
                              reinterpret_cast<const uint8_t *>(hData),
                              reinterpret_cast<const uint8_t *>(hData + hLen));
            } else {
                writeVarint(hdrOut, 0);
            }
        }
    }
}

void extractRefSeq(DBReader<DBKeyType> *dbr1, size_t bId, int threadIdx,
                   const char num2aa[24], std::string &out) {
    out.clear();
    if (dbr1 == NULL || bId >= dbr1->getSize()) {
        return;
    }
    const char *data = dbr1->getData(bId, threadIdx);
    const size_t seqLen = dbr1->getSeqLen(bId);
    if (data == NULL || seqLen == 0) {
        return;
    }
    if (Parameters::isEqualDbtype(dbr1->getDbtype(), Parameters::DBTYPE_HMM_PROFILE)) {
        out.resize(seqLen);
        for (size_t i = 0; i < seqLen; ++i) {
            unsigned char aa = static_cast<unsigned char>(
                data[i * Sequence::PROFILE_READIN_SIZE + Sequence::PROFILE_CONSENSUS]);
            out[i] = (aa < 24U) ? num2aa[aa] : 'X';
        }
    } else {
        size_t len = stripTrailingNullNewline(data, dbr1->getEntryLen(bId));
        out.assign(data, len);
    }
}

inline size_t entryByteSpan(DBReader<DBKeyType> *dbr, size_t id) {
    return dbr->findNextOffsetid(id) - dbr->getOffset(id);
}

struct ParsedAlnRecord {
    uint64_t qStart, tStart, tLen, opsLen, cFlankLen;
    int64_t score;
    uint16_t seqId16;
    double evalue;
    const uint8_t *nFlankPtr;
    const uint8_t *opsPtr;
    const uint8_t *cFlankPtr;
};

bool parseAlnRecord(uint8_t rFlags, const uint8_t *&p, const uint8_t *end, ParsedAlnRecord &out) {
    if (!readVarint(p, end, out.qStart) || !readVarint(p, end, out.tStart) ||
        !readVarint(p, end, out.tLen) || !readSVarint(p, end, out.score) ||
        static_cast<size_t>(end - p) < 10U) {
        return false;
    }
    out.seqId16 = readPod<uint16_t>(p);
    out.evalue = readPod<double>(p + 2);
    p += 10;

    out.nFlankPtr = p;
    if (rFlags & REC_HAS_N_FLANK) {
        if (out.tStart > static_cast<size_t>(end - p)) return false;
        p += out.tStart;
    }
    if (!readVarint(p, end, out.opsLen) || out.opsLen > static_cast<size_t>(end - p)) {
        return false;
    }
    out.opsPtr = p;
    p += out.opsLen;

    out.cFlankLen = 0;
    out.cFlankPtr = NULL;
    if (rFlags & REC_HAS_C_FLANK) {
        if (!readVarint(p, end, out.cFlankLen) || out.cFlankLen > static_cast<size_t>(end - p)) {
            return false;
        }
        out.cFlankPtr = p;
        p += out.cFlankLen;
    }
    return true;
}

bool decodeAlnRecord(uint8_t rFlags, const ParsedAlnRecord &ap,
                     const char *bAscii, size_t bLen,
                     std::string *outSeq, std::string *outBt,
                     int &outQEnd, int &outTAligned) {
    if (outSeq != NULL) {
        outSeq->clear();
        outSeq->reserve(static_cast<size_t>(ap.tLen) + 2);
        if (rFlags & REC_HAS_N_FLANK) {
            outSeq->append(reinterpret_cast<const char *>(ap.nFlankPtr), static_cast<size_t>(ap.tStart));
        }
    }
    if (!decodeDeltaOps(ap.opsPtr, static_cast<size_t>(ap.opsLen),
                        bAscii, bLen, static_cast<int>(ap.qStart),
                        outSeq, outBt, outQEnd, outTAligned)) {
        return false;
    }
    if ((rFlags & REC_HAS_C_FLANK) && outSeq != NULL) {
        outSeq->append(reinterpret_cast<const char *>(ap.cFlankPtr), static_cast<size_t>(ap.cFlankLen));
    }
    return true;
}

} // anonymous namespace

void build(DBReader<DBKeyType> *dbr1,
           DBReader<DBKeyType> *dbr2,
           DBReader<DBKeyType> *hdbr2,
           DBReader<DBKeyType> *alndbr,
           const BaseMatrix *subMat,
           DBWriter &writer,
           unsigned int splitIdx,
           int zstdLevel,
           const std::string &inMappingPath,
           const std::string &outMappingPath) {
    const size_t nClusters = dbr1->getSize();
    const bool hasHeaders = (hdbr2 != NULL);
    const bool doRemap = (!inMappingPath.empty() && !outMappingPath.empty() &&
                          FileUtil::fileExists(inMappingPath.c_str()));

    char profileNum2aa[24];
    memset(profileNum2aa, 'X', sizeof(profileNum2aa));
    memcpy(profileNum2aa, subMat->num2aa, static_cast<size_t>(std::min(subMat->alphabetSize, 24)));

    // Dense cId -> canonical cKey table (4 B/member instead of ~48 B unordered_map)
    std::vector<uint32_t> cIdToNew(dbr2->getSize(), UINT32_MAX);
    std::vector<DBKeyType> newToOld;
    if (doRemap) {
        newToOld.reserve(dbr2->getSize());
    }

    std::vector<ClusterEntry> clusterIndex(nClusters);
    FrameBuilder fb(hasHeaders, zstdLevel, writer, splitIdx, nClusters / 4 + 16);

    std::vector<uint8_t> sliceSeq;
    std::vector<uint8_t> sliceHdr;
    std::vector<uint8_t> opsScratch;
    std::string bAscii;
    std::vector<BuildRecord> recs;
    const char *alnCols[12];
    char keyScratch[255];

    uint64_t totalEdges = 0;
    uint64_t totalAaCount = 0;
    uint32_t maxMemberSeqLen = 0;
    uint32_t maxHeaderLen = 0;
    size_t alnFallbackWarnCount = 0;
    DBKeyType nextCKey = 0;

    Debug(Debug::INFO) << "Write DELTAALNDATA (" << PrefilteringIndexReader::DELTAALNDATA << ")\n";
    writer.writeStart(splitIdx);

    for (size_t bId = 0; bId < nClusters; ++bId) {
        DBKeyType bKey = dbr1->getDbKey(bId);
        extractRefSeq(dbr1, bId, 0, profileNum2aa, bAscii);
        recs.clear();

        size_t alnId = alndbr->getId(bKey);
        if (alnId != DB_ENTRY_NOT_FOUND) {
            char *alnData = alndbr->getData(alnId, 0);
            while (alnData != NULL && *alnData != '\0') {
                size_t nCols = Util::getWordsOfLine(alnData, alnCols, 12);
                BuildRecord br;
                if (nCols >= Matcher::ALN_RES_WITHOUT_BT_COL_CNT) {
                    br.aln = Matcher::parseAlignmentRecord(alnData, false);
                    br.hasAln = !br.aln.backtrace.empty();
                } else {
                    Util::parseKey(alnData, keyScratch);
                    br.aln.dbKey = Util::fast_atoi<DBKeyType>(keyScratch);
                }
                alnData = Util::skipLine(alnData);
                br.cId = dbr2->getId(br.aln.dbKey);
                if (br.cId == DB_ENTRY_NOT_FOUND) {
                    continue;
                }
                br.tLen = static_cast<int>(dbr2->getSeqLen(br.cId));
                recs.push_back(std::move(br));
            }
        }

        if (recs.empty()) {
            clusterIndex[bId] = {0, 0, 0};
            continue;
        }

        // Assign canonical cKeys in cluster order
        uint32_t clusterFirstCKey = static_cast<uint32_t>(nextCKey);
        for (size_t i = 0; i < recs.size(); ++i) {
            uint32_t &slot = cIdToNew[recs[i].cId];
            if (slot == UINT32_MAX) {
                if (nextCKey >= static_cast<DBKeyType>(UINT32_MAX)) {
                    Debug(Debug::ERROR) << "ClusterDelta member count exceeds uint32_t key limit\n";
                    EXIT(EXIT_FAILURE);
                }
                DBKeyType assigned = nextCKey++;
                slot = static_cast<uint32_t>(assigned);
                if (doRemap) {
                    newToOld.push_back(recs[i].aln.dbKey);
                }
                recs[i].newKey = assigned;
                recs[i].isSecondary = false;
                totalAaCount += static_cast<uint64_t>(recs[i].tLen);
                if (static_cast<uint32_t>(recs[i].tLen) > maxMemberSeqLen) {
                    maxMemberSeqLen = static_cast<uint32_t>(recs[i].tLen);
                }
            } else {
                recs[i].newKey = static_cast<DBKeyType>(slot);
                recs[i].isSecondary = true;
            }
        }
        totalEdges += recs.size();

        if (recs.size() <= MAX_SUBFRAME_MEMBERS) {
            encodeSliceBytes(recs, 0, recs.size(), bAscii, dbr2, hdbr2, opsScratch,
                             sliceSeq, sliceHdr, maxHeaderLen, alnFallbackWarnCount);
            size_t sliceBytes = sliceSeq.size() + sliceHdr.size() + 16U;

            if (sliceBytes >= TARGET_PACKED_FRAME_BYTES) {
                fb.flush();
                uint32_t frameId = static_cast<uint32_t>(fb.frameIndex.size());
                fb.appendSlice(static_cast<uint32_t>(bId), clusterFirstCKey, sliceSeq, sliceHdr);
                fb.flush();
                clusterIndex[bId] = {frameId, 0, 1};
            } else {
                if (!fb.dirs.empty() && fb.pendingBytes() + sliceBytes > TARGET_PACKED_FRAME_BYTES) {
                    fb.flush();
                }
                uint32_t frameId = static_cast<uint32_t>(fb.frameIndex.size());
                uint16_t subIdx = fb.appendSlice(static_cast<uint32_t>(bId), clusterFirstCKey, sliceSeq, sliceHdr);
                clusterIndex[bId] = {frameId, subIdx, 1};
            }
        } else {
            fb.flush();
            uint32_t firstSubFrame = static_cast<uint32_t>(fb.frameIndex.size());
            uint16_t numTotalFrames = 0;
            uint32_t curCKey = clusterFirstCKey;

            for (size_t pos = 0; pos < recs.size(); pos += MAX_SUBFRAME_MEMBERS) {
                size_t chunkEnd = std::min(recs.size(), pos + MAX_SUBFRAME_MEMBERS);
                encodeSliceBytes(recs, pos, chunkEnd, bAscii, dbr2, hdbr2, opsScratch,
                                 sliceSeq, sliceHdr, maxHeaderLen, alnFallbackWarnCount);
                fb.appendSlice(static_cast<uint32_t>(bId), curCKey, sliceSeq, sliceHdr);
                fb.flush();
                for (size_t k = pos; k < chunkEnd; ++k) {
                    if (!recs[k].isSecondary) curCKey++;
                }
                if (numTotalFrames >= UINT16_MAX) {
                    Debug(Debug::ERROR) << "ClusterDelta cluster exceeds max sub-frames (" << UINT16_MAX << ")\n";
                    EXIT(EXIT_FAILURE);
                }
                numTotalFrames++;
            }
            clusterIndex[bId] = {firstSubFrame, 0, numTotalFrames};
        }
    }

    fb.flush();
    writer.writeEnd(PrefilteringIndexReader::DELTAALNDATA, splitIdx);
    writer.alignToPageSize(splitIdx);

    // Append sentinel FrameEntry at [nFrames]
    uint32_t nFrames = static_cast<uint32_t>(fb.frameIndex.size());
    fb.frameIndex.push_back({fb.runningDataOffset, static_cast<uint32_t>(nextCKey), 0});

    Meta meta;
    memset(&meta, 0, sizeof(meta));
    meta.magic = MAGIC;
    meta.version = FORMAT_VERSION;
    meta.nClusters = static_cast<uint32_t>(nClusters);
    meta.nFrames = nFrames;
    meta.totalMembers = static_cast<uint64_t>(nextCKey);
    meta.totalEdges = totalEdges;
    meta.totalAaCount = totalAaCount;
    meta.maxMemberSeqLen = maxMemberSeqLen;
    // Strip DBTYPE_EXTENDED_COMPRESSED bits so DELTA_SEQ never reports itself as DBReader-compressed
    int rawDbtype = dbr2->getDbtype();
    meta.memberDbtype = static_cast<uint32_t>(
        DBReader<DBKeyType>::setExtendedDbtype(rawDbtype & 0xFFFF, DBReader<DBKeyType>::getExtendedDbtype(rawDbtype)));
    meta.flags = hasHeaders ? FLAG_HAS_HEADERS : 0;
    meta.maxHeaderLen = maxHeaderLen;
    memcpy(meta.num2aa, profileNum2aa, sizeof(meta.num2aa));

    Debug(Debug::INFO) << "Write DELTAMETA (" << PrefilteringIndexReader::DELTAMETA << "): "
                       << meta.nClusters << " clusters, " << meta.totalMembers << " members, "
                       << meta.totalEdges << " edges, " << meta.nFrames << " frames, "
                       << fb.runningDataOffset << " bytes\n";
    writer.writeData(reinterpret_cast<const char *>(&meta), sizeof(Meta),
                     PrefilteringIndexReader::DELTAMETA, splitIdx);
    writer.alignToPageSize(splitIdx);

    Debug(Debug::INFO) << "Write DELTAFRAMEINDEX (" << PrefilteringIndexReader::DELTAFRAMEINDEX << ")\n";
    writer.writeData(reinterpret_cast<const char *>(fb.frameIndex.data()),
                     fb.frameIndex.size() * sizeof(FrameEntry),
                     PrefilteringIndexReader::DELTAFRAMEINDEX, splitIdx);
    writer.alignToPageSize(splitIdx);

    Debug(Debug::INFO) << "Write DELTACLUSTERINDEX (" << PrefilteringIndexReader::DELTACLUSTERINDEX << ")\n";
    if (!clusterIndex.empty()) {
        writer.writeData(reinterpret_cast<const char *>(clusterIndex.data()),
                         clusterIndex.size() * sizeof(ClusterEntry),
                         PrefilteringIndexReader::DELTACLUSTERINDEX, splitIdx);
    } else {
        char dummy = 0;
        writer.writeData(&dummy, 0, PrefilteringIndexReader::DELTACLUSTERINDEX, splitIdx);
    }
    writer.alignToPageSize(splitIdx);

    if (doRemap) {
        Debug(Debug::INFO) << "Remap taxonomy mapping " << inMappingPath << " -> " << outMappingPath << "\n";
        MappingReader oldMap(inMappingPath, false);
        FILE *fp = NULL;
        for (size_t newKey = 0; newKey < newToOld.size(); ++newKey) {
            TaxID tax = oldMap.lookup(newToOld[newKey]);
            if (tax == 0) {
                continue;
            }
            if (fp == NULL) {
                fp = fopen(outMappingPath.c_str(), "wb");
                if (fp == NULL || fwrite(MappingReader::magicBytes(), 1, MappingReader::MAGIC_LEN, fp) != MappingReader::MAGIC_LEN) {
                    Debug(Debug::ERROR) << "Could not write " << outMappingPath << "\n";
                    EXIT(EXIT_FAILURE);
                }
            }
            MappingReader::Pair pair{static_cast<DBKeyType>(newKey), tax};
            if (fwrite(&pair, sizeof(pair), 1, fp) != 1) {
                Debug(Debug::ERROR) << "Write error on " << outMappingPath << "\n";
                EXIT(EXIT_FAILURE);
            }
        }
        if (fp != NULL) {
            if (fclose(fp) != 0) {
                Debug(Debug::ERROR) << "Could not close " << outMappingPath << "\n";
                EXIT(EXIT_FAILURE);
            }
        } else if (FileUtil::fileExists(outMappingPath.c_str())) {
            FileUtil::remove(outMappingPath.c_str());
        }
    }
}

struct Reader::CachedFrame {
    uint32_t frameId = UINT32_MAX;
    uint64_t stamp = 0;
    uint16_t numClusters = 0;
    uint16_t flags = 0;
    uint32_t seqPayloadEnd = 0;
    std::vector<uint8_t> raw;

    FrameClusterDir dir(uint16_t i) const {
        FrameClusterDir d;
        memcpy(&d, raw.data() + 8U + 16U * i, sizeof(d));
        return d;
    }
    void seqRange(uint16_t subIdx, const uint8_t *&ptr, const uint8_t *&end) const {
        ptr = raw.data() + dir(subIdx).seqOffset;
        end = raw.data() + ((subIdx + 1 < numClusters) ? dir(subIdx + 1).seqOffset : seqPayloadEnd);
    }
    void hdrRange(uint16_t subIdx, const uint8_t *&ptr, const uint8_t *&end) const {
        ptr = raw.data() + seqPayloadEnd + dir(subIdx).hdrOffset;
        end = (subIdx + 1 < numClusters)
                  ? (raw.data() + seqPayloadEnd + dir(subIdx + 1).hdrOffset)
                  : (raw.data() + raw.size());
    }
};

struct Reader::ThreadState {
    struct LastEntry {
        DBKeyType key = INVALID_KEY;
        size_t len = 0;
        std::string buf;
    };
    ZSTD_DCtx *dctx = NULL;
    uint64_t clock = 0;
    CachedFrame cache[CACHE_SLOTS];
    std::string refBuf;
    LastEntry lastSeq;
    LastEntry lastHdr;
    std::string alnBuf;
    std::vector<DecodedMember> alnMembers;
    std::string alnLineScratch;
    size_t lastAlnBId = SIZE_MAX;
    size_t lastAlnLen = 0;
    char cacheLinePad[64];
};

bool Reader::hasClusterDelta(DBReader<DBKeyType> *indexDbr) {
    if (indexDbr == NULL) return false;
    return indexDbr->getId(PrefilteringIndexReader::DELTAMETA) != DB_ENTRY_NOT_FOUND &&
           indexDbr->getId(PrefilteringIndexReader::DELTAFRAMEINDEX) != DB_ENTRY_NOT_FOUND &&
           indexDbr->getId(PrefilteringIndexReader::DELTACLUSTERINDEX) != DB_ENTRY_NOT_FOUND &&
           indexDbr->getId(PrefilteringIndexReader::DELTAALNDATA) != DB_ENTRY_NOT_FOUND;
}

Reader::Reader(DBReader<DBKeyType> *indexDbr, DBReader<DBKeyType> *bDbr,
               int threads, bool touchData)
    : bDbr(bDbr), frameIndex(NULL), clusterIndex(NULL), frameData(NULL), frameDataSize(0),
      threadStates(NULL), numThreadStates(0) {
    memset(&meta, 0, sizeof(meta));

    size_t metaId = indexDbr->getId(PrefilteringIndexReader::DELTAMETA);
    size_t frameIdxId = indexDbr->getId(PrefilteringIndexReader::DELTAFRAMEINDEX);
    size_t cluIdxId = indexDbr->getId(PrefilteringIndexReader::DELTACLUSTERINDEX);
    size_t dataId = indexDbr->getId(PrefilteringIndexReader::DELTAALNDATA);
    if (metaId == DB_ENTRY_NOT_FOUND || frameIdxId == DB_ENTRY_NOT_FOUND ||
        cluIdxId == DB_ENTRY_NOT_FOUND || dataId == DB_ENTRY_NOT_FOUND) {
        Debug(Debug::ERROR) << "Index does not contain ClusterDelta entries\n";
        EXIT(EXIT_FAILURE);
    }

    if (entryByteSpan(indexDbr, metaId) < sizeof(Meta)) {
        Debug(Debug::ERROR) << "Truncated ClusterDelta DELTAMETA entry\n";
        EXIT(EXIT_FAILURE);
    }
    memcpy(&meta, indexDbr->getData(metaId, 0), sizeof(Meta));
    if (meta.magic != MAGIC || meta.version != FORMAT_VERSION) {
        Debug(Debug::ERROR) << "Unsupported ClusterDelta format/version\n";
        EXIT(EXIT_FAILURE);
    }

    const size_t expectedFrameIdxBytes = (static_cast<size_t>(meta.nFrames) + 1) * sizeof(FrameEntry);
    const size_t expectedCluIdxBytes = static_cast<size_t>(meta.nClusters) * sizeof(ClusterEntry);
    if (entryByteSpan(indexDbr, frameIdxId) < expectedFrameIdxBytes ||
        entryByteSpan(indexDbr, cluIdxId) < expectedCluIdxBytes) {
        Debug(Debug::ERROR) << "Truncated ClusterDelta index entries\n";
        EXIT(EXIT_FAILURE);
    }
    frameIndex = reinterpret_cast<const FrameEntry *>(indexDbr->getData(frameIdxId, 0));
    clusterIndex = reinterpret_cast<const ClusterEntry *>(indexDbr->getData(cluIdxId, 0));
    frameData = reinterpret_cast<const uint8_t *>(indexDbr->getData(dataId, 0));
    frameDataSize = frameIndex[meta.nFrames].offset;
    if (entryByteSpan(indexDbr, dataId) < frameDataSize) {
        Debug(Debug::ERROR) << "Truncated ClusterDelta DELTAALNDATA entry\n";
        EXIT(EXIT_FAILURE);
    }

    if (touchData && frameDataSize > 0) {
        Util::touchMemory(reinterpret_cast<const char *>(frameData), frameDataSize);
    }

    int nThreads = std::max(1, threads);
#ifdef OPENMP
    nThreads = std::max(nThreads, omp_get_max_threads());
#endif
    numThreadStates = static_cast<size_t>(nThreads);
    threadStates = new ThreadState[numThreadStates];
}

Reader::ThreadState &Reader::getThreadState(int &threadIdx) const {
    if (threadIdx < 0) {
#ifdef OPENMP
        threadIdx = omp_get_thread_num();
#else
        threadIdx = 0;
#endif
    }
    if (static_cast<size_t>(threadIdx) >= numThreadStates) {
        Debug(Debug::ERROR) << "ClusterDelta::Reader threadIdx " << threadIdx
                            << " out of bounds (allocated " << numThreadStates << ")\n";
        EXIT(EXIT_FAILURE);
    }
    return threadStates[static_cast<size_t>(threadIdx)];
}

Reader::~Reader() {
    for (size_t t = 0; t < numThreadStates; ++t) {
        if (threadStates[t].dctx != NULL) {
            ZSTD_freeDCtx(threadStates[t].dctx);
        }
    }
    delete[] threadStates;
}

const Reader::CachedFrame *Reader::loadFrame(uint32_t frameId, ThreadState &ts) const {
    if (frameId >= meta.nFrames) {
        return NULL;
    }
    ts.clock++;
    size_t victim = 0;
    uint64_t oldest = UINT64_MAX;
    for (size_t i = 0; i < CACHE_SLOTS; ++i) {
        if (ts.cache[i].frameId == frameId) {
            ts.cache[i].stamp = ts.clock;
            return &ts.cache[i];
        }
        if (ts.cache[i].stamp < oldest) {
            oldest = ts.cache[i].stamp;
            victim = i;
        }
    }

    if (ts.dctx == NULL) {
        ts.dctx = ZSTD_createDCtx();
    }

    const uint64_t off = frameIndex[frameId].offset;
    const uint64_t cSize = frameIndex[frameId + 1].offset - off;
    const uint8_t *src = frameData + off;

    unsigned long long decompSize = ZSTD_getFrameContentSize(src, static_cast<size_t>(cSize));
    if (decompSize == ZSTD_CONTENTSIZE_ERROR || decompSize == ZSTD_CONTENTSIZE_UNKNOWN) {
        Debug(Debug::ERROR) << "ClusterDelta invalid Zstd frame " << frameId << "\n";
        EXIT(EXIT_FAILURE);
    }

    CachedFrame &slot = ts.cache[victim];
    slot.raw.resize(static_cast<size_t>(decompSize));
    size_t res = ZSTD_decompressDCtx(ts.dctx, slot.raw.data(), slot.raw.size(),
                                     src, static_cast<size_t>(cSize));
    if (ZSTD_isError(res) || res < 8) {
        Debug(Debug::ERROR) << "ClusterDelta Zstd decompress error: " << ZSTD_getErrorName(res) << "\n";
        EXIT(EXIT_FAILURE);
    }

    const uint8_t *p = slot.raw.data();
    slot.numClusters = readPod<uint16_t>(p);
    slot.flags = readPod<uint16_t>(p + 2);
    slot.seqPayloadEnd = readPod<uint32_t>(p + 4);
    if (8U + 16U * slot.numClusters > res || slot.seqPayloadEnd > res) {
        Debug(Debug::ERROR) << "ClusterDelta corrupt frame header " << frameId << "\n";
        EXIT(EXIT_FAILURE);
    }
    slot.frameId = frameId;
    slot.stamp = ts.clock;
    return &slot;
}

uint32_t Reader::findFrameForCKey(DBKeyType cKey) const {
    if (cKey >= meta.totalMembers || meta.nFrames == 0) {
        return UINT32_MAX;
    }
    const FrameEntry *it = std::upper_bound(
        frameIndex, frameIndex + meta.nFrames, cKey,
        [](DBKeyType key, const FrameEntry &fe) { return key < fe.startCKey; });
    return (it > frameIndex) ? static_cast<uint32_t>((it - frameIndex) - 1) : UINT32_MAX;
}

const Reader::CachedFrame *Reader::loadFrameForCKey(DBKeyType cKey, ThreadState &ts) const {
    uint32_t frameId = findFrameForCKey(cKey);
    return (frameId != UINT32_MAX) ? loadFrame(frameId, ts) : NULL;
}

void Reader::decodeSlice(const CachedFrame *frame, uint16_t subIdx,
                         const char *bAscii, size_t bLen,
                         bool decodeBacktrace, bool decodeHeaders, bool decodeSeqs,
                         std::vector<DecodedMember> &out) const {
    if (frame == NULL || subIdx >= frame->numClusters) {
        return;
    }
    const FrameClusterDir dir = frame->dir(subIdx);
    const uint8_t *seqPtr, *seqEnd, *hdrPtr, *hdrEnd;
    frame->seqRange(subIdx, seqPtr, seqEnd);
    frame->hdrRange(subIdx, hdrPtr, hdrEnd);
    const bool frameHasHdrs = ((frame->flags & FLAG_HAS_HEADERS) != 0);

    uint64_t numRecords = 0;
    if (!readVarint(seqPtr, seqEnd, numRecords)) {
        Debug(Debug::ERROR) << "ClusterDelta corrupt slice header in frame " << frame->frameId << "\n";
        EXIT(EXIT_FAILURE);
    }
    out.reserve(out.size() + static_cast<size_t>(numRecords));

    uint32_t canonCKey = dir.firstCKey;
    for (uint64_t r = 0; r < numRecords; ++r) {
        if (seqPtr >= seqEnd) {
            Debug(Debug::ERROR) << "ClusterDelta truncated slice in frame " << frame->frameId << "\n";
            EXIT(EXIT_FAILURE);
        }
        uint8_t rFlags = *seqPtr++;
        DecodedMember m;
        m.isSecondary = (rFlags & REC_IS_SECONDARY) != 0;
        m.hasAln = (rFlags & REC_HAS_ALN) != 0;
        m.qLen = static_cast<int>(bLen);

        if (m.isSecondary) {
            uint64_t ck = 0;
            if (!readVarint(seqPtr, seqEnd, ck)) {
                Debug(Debug::ERROR) << "ClusterDelta corrupt secondary key in frame " << frame->frameId << "\n";
                EXIT(EXIT_FAILURE);
            }
            m.cKey = static_cast<DBKeyType>(ck);
        } else {
            m.cKey = static_cast<DBKeyType>(canonCKey++);
        }

        if (m.hasAln) {
            ParsedAlnRecord ap;
            int qEnd = 0, tAligned = 0;
            if (!parseAlnRecord(rFlags, seqPtr, seqEnd, ap) ||
                !decodeAlnRecord(rFlags, ap, bAscii, bLen,
                                 decodeSeqs ? &m.seq : NULL, decodeBacktrace ? &m.backtrace : NULL,
                                 qEnd, tAligned)) {
                Debug(Debug::ERROR) << "ClusterDelta corrupt alignment record in frame " << frame->frameId << "\n";
                EXIT(EXIT_FAILURE);
            }
            m.qStart = static_cast<int>(ap.qStart);
            m.qEnd = qEnd;
            m.tStart = static_cast<int>(ap.tStart);
            m.tEnd = m.tStart + tAligned - 1;
            m.tLen = static_cast<int>(ap.tLen);
            m.score = static_cast<int>(ap.score);
            m.seqId = static_cast<float>(ap.seqId16) / 10000.0f;
            m.evalue = ap.evalue;
        } else {
            uint64_t tLen = 0;
            if (!readVarint(seqPtr, seqEnd, tLen) || tLen > static_cast<size_t>(seqEnd - seqPtr)) {
                Debug(Debug::ERROR) << "ClusterDelta corrupt raw sequence record in frame " << frame->frameId << "\n";
                EXIT(EXIT_FAILURE);
            }
            m.qStart = m.qEnd = m.tStart = m.tEnd = 0;
            m.tLen = static_cast<int>(tLen);
            m.score = 0;
            m.seqId = 0.0f;
            m.evalue = 0.0;
            if (decodeSeqs) {
                m.seq.assign(reinterpret_cast<const char *>(seqPtr), static_cast<size_t>(tLen));
            }
            seqPtr += tLen;
        }

        if (decodeHeaders && frameHasHdrs && !m.isSecondary) {
            uint64_t hLen = 0;
            if (!readVarint(hdrPtr, hdrEnd, hLen) || hLen > static_cast<size_t>(hdrEnd - hdrPtr)) {
                Debug(Debug::ERROR) << "ClusterDelta corrupt header record in frame " << frame->frameId << "\n";
                EXIT(EXIT_FAILURE);
            }
            m.header.assign(reinterpret_cast<const char *>(hdrPtr), static_cast<size_t>(hLen));
            hdrPtr += hLen;
        }

        out.push_back(std::move(m));
    }
}

void Reader::decodeCluster(size_t bId, bool decodeBacktrace, bool decodeHeaders,
                           int threadIdx, std::vector<DecodedMember> &out, bool decodeSeqs) const {
    out.clear();
    if (bId >= meta.nClusters) {
        return;
    }
    const ClusterEntry &ce = clusterIndex[bId];
    if (ce.numFrames == 0) {
        return;
    }
    ThreadState &ts = getThreadState(threadIdx);
    const char *bAscii = NULL;
    size_t bLen = 0;
    if (decodeSeqs) {
        extractRefSeq(bDbr, bId, threadIdx, meta.num2aa, ts.refBuf);
        bAscii = ts.refBuf.data();
        bLen = ts.refBuf.size();
    } else {
        bLen = bDbr->getSeqLen(bId);
    }

    for (uint16_t f = 0; f < ce.numFrames; ++f) {
        const CachedFrame *frame = loadFrame(ce.firstFrame + f, ts);
        decodeSlice(frame, (f == 0) ? ce.frameSubIdx : 0, bAscii, bLen,
                    decodeBacktrace, decodeHeaders, decodeSeqs, out);
    }

    // Resolve headers for secondary references AFTER finishing frame pointers (safe against LRU eviction)
    if (decodeHeaders && hasHeaders()) {
        for (size_t i = 0; i < out.size(); ++i) {
            if (out[i].isSecondary && out[i].header.empty()) {
                size_t hLen = 0;
                const char *h = getHeader(out[i].cKey, threadIdx, hLen);
                if (h != NULL) {
                    out[i].header.assign(h, hLen);
                }
            }
        }
    }
}

bool Reader::decodeSingleCanonical(const CachedFrame *frame, DBKeyType cKey,
                                   bool wantHdr,
                                   int threadIdx, std::string &outBuf) const {
    if (frame == NULL || frame->numClusters == 0) {
        return false;
    }
    uint16_t subIdx = 0;
    for (uint16_t i = 1; i < frame->numClusters; ++i) {
        if (frame->dir(i).firstCKey <= cKey) {
            subIdx = i;
        } else {
            break;
        }
    }
    const FrameClusterDir dir = frame->dir(subIdx);
    const uint32_t targetCanonIdx = static_cast<uint32_t>(cKey - dir.firstCKey);

    if (wantHdr) {
        if ((frame->flags & FLAG_HAS_HEADERS) == 0) {
            return false;
        }
        const uint8_t *hdrPtr, *hdrEnd;
        frame->hdrRange(subIdx, hdrPtr, hdrEnd);
        for (uint32_t idx = 0; idx <= targetCanonIdx; ++idx) {
            uint64_t hLen = 0;
            if (!readVarint(hdrPtr, hdrEnd, hLen) || hLen > static_cast<size_t>(hdrEnd - hdrPtr)) {
                return false;
            }
            if (idx == targetCanonIdx) {
                outBuf.assign(reinterpret_cast<const char *>(hdrPtr), static_cast<size_t>(hLen));
                return true;
            }
            hdrPtr += hLen;
        }
        return false;
    }

    const uint8_t *seqPtr, *seqEnd;
    frame->seqRange(subIdx, seqPtr, seqEnd);
    uint64_t numRecords = 0;
    if (!readVarint(seqPtr, seqEnd, numRecords)) {
        return false;
    }

    uint32_t canonIdx = 0;
    for (uint64_t r = 0; r < numRecords && seqPtr < seqEnd; ++r) {
        uint8_t rFlags = *seqPtr++;
        bool isSec = (rFlags & REC_IS_SECONDARY) != 0;
        bool hasAln = (rFlags & REC_HAS_ALN) != 0;
        if (isSec) {
            uint64_t dummy = 0;
            if (!readVarint(seqPtr, seqEnd, dummy)) return false;
        }
        bool isTarget = (!isSec && canonIdx == targetCanonIdx);
        if (!isSec) canonIdx++;

        if (hasAln) {
            ParsedAlnRecord ap;
            if (!parseAlnRecord(rFlags, seqPtr, seqEnd, ap)) return false;
            if (isTarget) {
                ThreadState &ts = getThreadState(threadIdx);
                extractRefSeq(bDbr, dir.bId, threadIdx, meta.num2aa, ts.refBuf);
                int qEnd = 0, tAligned = 0;
                return decodeAlnRecord(rFlags, ap, ts.refBuf.data(), ts.refBuf.size(),
                                       &outBuf, NULL, qEnd, tAligned);
            }
        } else {
            uint64_t tLen = 0;
            if (!readVarint(seqPtr, seqEnd, tLen) || tLen > static_cast<size_t>(seqEnd - seqPtr)) return false;
            if (isTarget) {
                outBuf.assign(reinterpret_cast<const char *>(seqPtr), static_cast<size_t>(tLen));
                return true;
            }
            seqPtr += tLen;
        }
    }
    return false;
}

const char *Reader::getCanonicalEntry(DBKeyType cKey, int threadIdx, bool wantHdr, size_t &outLen) const {
    outLen = 0;
    ThreadState &ts = getThreadState(threadIdx);
    ThreadState::LastEntry &le = wantHdr ? ts.lastHdr : ts.lastSeq;
    if (le.key == cKey) {
        outLen = le.len;
        return le.buf.c_str();
    }
    if (!decodeSingleCanonical(loadFrameForCKey(cKey, ts), cKey, wantHdr, threadIdx, le.buf)) {
        le.key = INVALID_KEY;
        return NULL;
    }
    outLen = le.buf.size();
    if (!wantHdr) {
        le.buf.push_back('\n');
    }
    le.key = cKey;
    le.len = outLen;
    return le.buf.c_str();
}

const char *Reader::getSequence(DBKeyType cKey, int threadIdx, size_t &outLen) const {
    return getCanonicalEntry(cKey, threadIdx, false, outLen);
}

size_t Reader::getSequenceLen(DBKeyType cKey, int threadIdx) const {
    size_t len = 0;
    getSequence(cKey, threadIdx, len);
    return len;
}

const char *Reader::getHeader(DBKeyType cKey, int threadIdx, size_t &outLen) const {
    return getCanonicalEntry(cKey, threadIdx, true, outLen);
}

size_t Reader::getHeaderLen(DBKeyType cKey, int threadIdx) const {
    size_t len = 0;
    getHeader(cKey, threadIdx, len);
    return len;
}

const char *Reader::getAlignmentBlock(size_t bId, int threadIdx, size_t &outLen) const {
    outLen = 0;
    ThreadState &ts = getThreadState(threadIdx);
    if (ts.lastAlnBId == bId) {
        outLen = ts.lastAlnLen;
        return ts.alnBuf.c_str();
    }
    ts.alnBuf.clear();
    decodeCluster(bId, true, false, threadIdx, ts.alnMembers, false);
    if (ts.alnLineScratch.size() < 256) {
        ts.alnLineScratch.resize(256);
    }
    for (size_t i = 0; i < ts.alnMembers.size(); ++i) {
        const DecodedMember &m = ts.alnMembers[i];
        if (m.hasAln && !m.backtrace.empty()) {
            float qcov = SmithWaterman::computeCov(m.qStart, m.qEnd, m.qLen);
            float dbcov = SmithWaterman::computeCov(m.tStart, m.tEnd, m.tLen);
            std::string compBt = Matcher::compressAlignment(m.backtrace);
            Matcher::result_t r(m.cKey, m.score, qcov, dbcov, m.seqId, m.evalue,
                                static_cast<unsigned int>(m.backtrace.size()),
                                m.qStart, m.qEnd, m.qLen, m.tStart, m.tEnd, m.tLen, compBt);
            const size_t need = compBt.size() + 256;
            if (ts.alnLineScratch.size() < need) {
                ts.alnLineScratch.resize(need);
            }
            size_t len = Matcher::resultToBuffer(&ts.alnLineScratch[0], r, true, false, false);
            ts.alnBuf.append(ts.alnLineScratch.data(), len);
        } else {
            int len = snprintf(&ts.alnLineScratch[0], ts.alnLineScratch.size(), "%llu\n", static_cast<unsigned long long>(m.cKey));
            if (len > 0) {
                ts.alnBuf.append(ts.alnLineScratch.data(), static_cast<size_t>(len));
            }
        }
    }
    outLen = ts.alnBuf.size();
    ts.lastAlnBId = bId;
    ts.lastAlnLen = outLen;
    return ts.alnBuf.c_str();
}

size_t Reader::getAlignmentBlockLen(size_t bId, int threadIdx) const {
    size_t len = 0;
    getAlignmentBlock(bId, threadIdx, len);
    return len;
}

} // namespace ClusterDelta
