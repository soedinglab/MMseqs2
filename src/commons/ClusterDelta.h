#ifndef MMSEQS_CLUSTER_DELTA_H
#define MMSEQS_CLUSTER_DELTA_H

#include "DBReader.h"
#include "DBWriter.h"
#include "BaseMatrix.h"

#include <cstdint>
#include <string>
#include <vector>

namespace ClusterDelta {

static const uint32_t MAGIC = 0x43444C54U; // 'CDLT'
static const uint32_t FORMAT_VERSION = 1U;
static const uint32_t FLAG_HAS_HEADERS = 1U << 0;

struct Meta {
    uint32_t magic;
    uint32_t version;
    uint32_t nClusters;
    uint32_t nFrames;
    uint64_t totalMembers;
    uint64_t totalEdges;
    uint64_t totalAaCount;
    uint32_t maxMemberSeqLen;
    uint32_t memberDbtype;
    uint32_t flags;
    uint32_t maxHeaderLen;
    char num2aa[24];
};

struct FrameEntry;
struct ClusterEntry;

struct DecodedMember {
    DBKeyType cKey;
    int qStart;
    int qEnd;
    int qLen;
    int tStart;
    int tEnd;
    int tLen;
    int score;
    float seqId;
    double evalue;
    bool isSecondary;
    bool hasAln;
    std::string seq;
    std::string backtrace; // uncompressed ('M', 'I', 'D'), populated only when decodeBacktrace == true
    std::string header;    // populated only when decodeHeaders == true (canonical members directly; secondary via owner)
};

// Build ClusterDelta entries (DELTAMETA, DELTAFRAMEINDEX, DELTACLUSTERINDEX, DELTAALNDATA) into an open index DBWriter.
// Optionally remaps inMappingPath (text or binary TAXM) -> outMappingPath (binary TAXM) using the new canonical cKeys.
void build(DBReader<DBKeyType> *dbr1,
           DBReader<DBKeyType> *dbr2,
           DBReader<DBKeyType> *hdbr2,
           DBReader<DBKeyType> *alndbr,
           const BaseMatrix *subMat,
           DBWriter &writer,
           unsigned int splitIdx,
           int zstdLevel = 6,
           const std::string &inMappingPath = "",
           const std::string &outMappingPath = "");

class Reader {
public:
    // Construct from an already-opened .idx DBReader and its DBR1 sequence reader.
    // Does NOT take ownership of indexDbr or bDbr.
    Reader(DBReader<DBKeyType> *indexDbr, DBReader<DBKeyType> *bDbr,
           int threads, bool touchData = false);
    ~Reader();

    Reader(const Reader &) = delete;
    Reader &operator=(const Reader &) = delete;

    static bool hasClusterDelta(DBReader<DBKeyType> *indexDbr);

    const Meta &getMeta() const { return meta; }
    bool hasHeaders() const { return (meta.flags & FLAG_HAS_HEADERS) != 0; }

    // Stream-decode all members of cluster bId (internal dbr1 id).
    // If decodeBacktrace == false, skips building the uncompressed backtrace string.
    // If decodeHeaders == true, populates member.header (resolving secondary refs via their canonical owner).
    // If decodeSeqs == false, skips reconstructing member.seq (faster when only alignments/metadata are needed).
    void decodeCluster(size_t bId, bool decodeBacktrace, bool decodeHeaders,
                       int threadIdx, std::vector<DecodedMember> &out, bool decodeSeqs = true) const;

    // Random-access lookup by canonical cKey (0 .. totalMembers - 1).
    // Returns pointer valid until the next call on the same threadIdx (NULL if cKey >= totalMembers).
    // Sequences include trailing "\n\0" (outLen excludes "\n\0", matching DBReader::getSeqLen).
    const char *getSequence(DBKeyType cKey, int threadIdx, size_t &outLen) const;
    size_t getSequenceLen(DBKeyType cKey, int threadIdx = -1) const;
    const char *getHeader(DBKeyType cKey, int threadIdx, size_t &outLen) const;
    size_t getHeaderLen(DBKeyType cKey, int threadIdx = -1) const;

    // Format a cluster's _aln text block into thread-local buffer (for legacy DBReader::getData fallback).
    const char *getAlignmentBlock(size_t bId, int threadIdx, size_t &outLen) const;
    size_t getAlignmentBlockLen(size_t bId, int threadIdx = -1) const;

private:
    struct CachedFrame;
    struct ThreadState;

    ThreadState &getThreadState(int &threadIdx) const;
    const CachedFrame *loadFrame(uint32_t frameId, ThreadState &ts) const;
    const CachedFrame *loadFrameForCKey(DBKeyType cKey, ThreadState &ts) const;
    uint32_t findFrameForCKey(DBKeyType cKey) const;
    void decodeSlice(const CachedFrame *frame, uint16_t subIdx, const char *bAscii, size_t bLen,
                     bool decodeBacktrace, bool decodeHeaders, bool decodeSeqs,
                     std::vector<DecodedMember> &out) const;
    bool decodeSingleCanonical(const CachedFrame *frame, DBKeyType cKey, bool wantHdr,
                               int threadIdx, std::string &outBuf) const;
    const char *getCanonicalEntry(DBKeyType cKey, int threadIdx, bool wantHdr, size_t &outLen) const;

    DBReader<DBKeyType> *bDbr;
    Meta meta;
    const FrameEntry *frameIndex;
    const ClusterEntry *clusterIndex;
    const uint8_t *frameData;
    size_t frameDataSize;
    ThreadState *threadStates;
    size_t numThreadStates;
};

} // namespace ClusterDelta

#endif // MMSEQS_CLUSTER_DELTA_H
