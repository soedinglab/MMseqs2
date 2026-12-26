// include xxhash early to avoid incompatibilites with SIMDe
#define XXH_INLINE_ALL
#include "xxhash.h"

#include "kmermatcher.h"
#include "Debug.h"
#include "Indexer.h"
#include "SubstitutionMatrix.h"
#include "ReducedMatrix.h"
#include "ExtendedSubstitutionMatrix.h"
#include "NucleotideMatrix.h"
#include "tantan.h"
#include "QueryMatcher.h"
#include "KmerGenerator.h"
#include "MarkovKmerScore.h"
#include "FileUtil.h"
#include "FastSort.h"
#include "SequenceWeights.h"
#include "Masker.h"
#include "MemoryMapped.h"
#include "MMseqsNode.h"

#include <sys/stat.h>
#include <sys/mman.h>
#include <fcntl.h>

#include <limits>
#include <algorithm>

#ifdef OPENMP
#include <omp.h>
#endif
#ifndef SIZE_T_MAX
#define SIZE_T_MAX ((size_t) -1)
#endif

static float diagCovScale = 0.0f;
static bool strandlessKmers = false;

BaseMatrix *adjSubMat = NULL;

unsigned int PackedKmerPosition::kmerShift = 0;
unsigned int PackedKmerPosition::adjKeyShift = 0;
unsigned int PackedKmerPosition::seqLenShift = 0;
unsigned int PackedKmerPosition::idShift = 0;
unsigned int PackedKmerPosition::strandBits = 0;
unsigned int PackedKmerPosition::kmerLowBits = 0;
size_t PackedKmerPosition::posMask = 0;
size_t PackedKmerPosition::maxSeqLen = 0;
unsigned int PackedDiagonalKmerPosition::posShift = 0;
unsigned int PackedDiagonalKmerPosition::idShift = 0;
unsigned int PackedDiagonalKmerPosition::seqLenShift = 0;
unsigned int PackedDiagonalKmerPosition::kmerShift = 0;
size_t PackedDiagonalKmerPosition::maxSeqLen = 0;

static std::vector<SeedMember> seedMembers;
static char *seedMemberData = NULL;
static size_t seedMemberDataSize = 0;
static std::vector<size_t> splitReadChunkOffsets;
// all k-mers, then sampled k-mers
static const size_t HASH_DIST_SIZE = 2 * (USHRT_MAX + 1);

static inline unsigned short computeKmerScore(unsigned short hash, const std::vector<int> &selfScore, int maxSelfScore, int levelBits,
                                       const unsigned char *window, const unsigned char *patternPos, int kmerSize) {
    if (selfScore.empty()) {
        return hash;
    }
    int sum = 0;
    for (int i = 0; i < kmerSize; i++) {
        sum += selfScore[window[patternPos[i]]];
    }
    return static_cast<unsigned short>(((maxSelfScore - sum) << (16 - levelBits)) | (hash >> levelBits));
}

static inline unsigned char getAdjacentResidue(const Sequence &seq, const char *seqData, size_t pos,
                                            unsigned char maskedIndex, unsigned char xIndex) {
    return (seq.numSequence[pos] == maskedIndex)
           ? xIndex : adjSubMat->aa2num[static_cast<unsigned char>(seqData[pos])];
}

static inline bool isRepresentative(const KmerSource &source, size_t id) {
    return source.representativeBits == NULL || ((source.representativeBits[(id - source.firstKey) / 64] >> ((id - source.firstKey) % 64)) & 1);
}

uint64_t hashUInt64(uint64_t in, uint64_t seed) {
#if SIMDE_ENDIAN_ORDER == SIMDE_ENDIAN_BIG
    in = __builtin_bswap64(in);
#endif
    // XXH64 of the 8 bytes
    uint64_t hash = seed + XXH_PRIME64_5 + sizeof(uint64_t);
    hash ^= XXH64_round(0, XXH_readLE64(&in));
    return XXH64_avalanche(XXH_rotl64(hash, 27) * XXH_PRIME64_1 + XXH_PRIME64_4);
}

template <int TYPE>
static inline bool isCountTableKmer(uint64_t kmer, const Parameters &par) {
    // clear the strand bit
    kmer = (TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? BIT_CLEAR(kmer, 63) : kmer;
    return (hashUInt64(kmer, par.hashShift) >> 48) < par.countTableScale * (USHRT_MAX + 1);
}

template <int TYPE, typename KmerPositionType>
static void fillCountTable(const KmerPositionType *hashSeqPair, size_t kmerCount, unsigned char *countTable, const Parameters &par) {
    const uint64_t strandBit = (TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? (1ULL << 63) : 0;
#pragma omp parallel for schedule(static) num_threads(par.threads)
    for (size_t i = 0; i < kmerCount; i++) {
        if (((i > 0 && (hashSeqPair[i - 1].getKmer() | strandBit) == (hashSeqPair[i].getKmer() | strandBit))
             || (i + 1 < kmerCount && (hashSeqPair[i + 1].getKmer() | strandBit) == (hashSeqPair[i].getKmer() | strandBit)))
            && isCountTableKmer<TYPE>(hashSeqPair[i].getKmer(), par)) {
            unsigned char count = countTable[hashSeqPair[i].getId()];
            unsigned char seen;
            while (count < UCHAR_MAX && (seen = __sync_val_compare_and_swap(&countTable[hashSeqPair[i].getId()], count, count + 1)) != count) {
                count = seen;
            }
        }
    }
}

static inline uint64_t mixKmerIndex(uint64_t kmerIdx, unsigned int kmerBits) {
    uint64_t mask = (kmerBits == 64) ? ~0ULL : (1ULL << kmerBits) - 1;
    return ((kmerIdx * 0x9E3779B97F4A7C15ULL) & mask) << (64 - kmerBits);
}

template <typename KmerPositionType>
static KmerPositionType *initKmerPositionArray(size_t size) {
    KmerPositionType * hashSeqPair = new(std::nothrow) KmerPositionType[size + 1];
    Util::checkAllocation(hashSeqPair, "Can not allocate memory");
    size_t pageSize = Util::getPageSize()/sizeof(KmerPositionType);
#pragma omp parallel
    {
#pragma omp for schedule(static)
        for (size_t page = 0; page < size+1; page += pageSize) {
            size_t readUntil = std::min(size+1, page + pageSize) - page;
            memset(hashSeqPair+page, 0xFF, sizeof(KmerPositionType)* readUntil);
        }
    }
    return hashSeqPair;
}

template <typename T, bool includeAdjacency, typename L>
KmerPosition<T, includeAdjacency, L> *initKmerPositionMemory(size_t size) {
    return initKmerPositionArray<KmerPosition<T, includeAdjacency, L>>(size);
}

static const size_t KMER_STAGING_BUFFER_SIZE = 65536;

template <typename T, bool includeAdjacency, typename L, typename KmerPositionType>
static void flushKmerBuffer(KmerPositionType *kmerArray,
                            size_t kmerArraySize,
                            KmerPosition<T, includeAdjacency, L> *threadKmerBuffer,
                            size_t bufferPos,
                            size_t *offset) {
    size_t writeOffset = __sync_fetch_and_add(offset, bufferPos);
    if (writeOffset > kmerArraySize || bufferPos > kmerArraySize - writeOffset) {
        Debug(Debug::ERROR) << "Kmer array overflow. currKmerArrayOffset=" << writeOffset
                            << ", kmerBufferPos=" << bufferPos
                            << ", kmerArraySize=" << kmerArraySize << ".\n";
        EXIT(EXIT_FAILURE);
    }
    if (kmerArray != NULL) {
        memcpy(kmerArray + writeOffset, threadKmerBuffer,
               sizeof(KmerPositionType) * bufferPos);
    }
}

template <typename T, bool includeAdjacency, typename L>
static void encodeKmerPosition(KmerPosition<T, includeAdjacency, L> *, KmerPosition<T, includeAdjacency, L> *, size_t, bool, size_t, unsigned int) {
}

template <typename T, bool includeAdjacency, typename L>
static void encodeKmerPosition(KmerPositionRev<T, includeAdjacency, L> *, KmerPosition<T, includeAdjacency, L> *threadKmerBuffer, size_t bufferPos, bool, size_t, unsigned int strands) {
    if (strands == FORWARD_STRAND) {
        threadKmerBuffer[bufferPos].kmer = BIT_SET(threadKmerBuffer[bufferPos].kmer, 63);
    }
}

template <typename KmerPositionType, typename T, bool includeAdjacency, typename L>
static void encodeKmerPosition(KmerPositionType *, KmerPosition<T, includeAdjacency, L> *threadKmerBuffer, size_t bufferPos, bool isWholeSequence, size_t firstKey,
                               unsigned int strands) {
    KmerPosition<T, includeAdjacency, L> &kmer = threadKmerBuffer[bufferPos];
    KmerPositionType packedKmer;
    packedKmer.set(kmer.kmer, kmer.getAdjKey(), static_cast<size_t>(kmer.seqLen), kmer.id - firstKey, static_cast<size_t>(kmer.pos), strands, isWholeSequence);
    memcpy((char *) threadKmerBuffer + bufferPos * sizeof(packedKmer), &packedKmer, sizeof(packedKmer));
}

template <int TYPE, typename T, bool includeAdjacency, typename L, typename KmerPositionType>
std::pair<size_t, size_t> fillKmerPositionArray(KmerPositionType * kmerArray, size_t kmerArraySize, DBReader<DBKeyType> &seqDbr,
                                                Parameters & par, BaseMatrix * subMat, bool hashWholeSequence,
                                                size_t hashStartRange, size_t hashEndRange, size_t * hashDistribution,
                                                const std::vector<size_t> &readChunkOffsets, const KmerSource &source, bool onlyCountTableKmers){
    size_t offset = 0;
    int querySeqType  =  seqDbr.getDbtype();
    size_t longestKmer = par.kmerSize;
    const unsigned char xIndex = includeAdjacency ? adjSubMat->aa2num[static_cast<int>('X')] : 0;
    const unsigned char maskedIndex = subMat->aa2num[static_cast<int>('X')];
    std::vector<int> selfScore;
    int maxSelfScore = 0;
    int levelBits = 0;
    if (TYPE == Parameters::DBTYPE_AMINO_ACIDS && par.kmerScoreMode == 1) {
        int minLetterScore = INT_MAX;
        int maxLetterScore = INT_MIN;
        for (int i = 0; i < subMat->alphabetSize; i++) {
            selfScore.push_back(subMat->subMatrix[i][i]);
            if (i != maskedIndex) {
                minLetterScore = std::min(minLetterScore, selfScore.back());
                maxLetterScore = std::max(maxLetterScore, selfScore.back());
            }
        }
        maxSelfScore = par.kmerSize * maxLetterScore;
        while ((1 << levelBits) <= par.kmerSize * (maxLetterScore - minLetterScore)) {
            levelBits++;
        }
    }
    if (TYPE == Parameters::DBTYPE_NUCLEOTIDES && par.spacedKmer && par.adjustKmerLength) {
        Debug(Debug::ERROR) << "--adjust-kmer-len cannot be combined with spaced k-mers for nucleotide databases\n";
        EXIT(EXIT_FAILURE);
    }
    const bool isLinfinity = DBReader<DBKeyType>::getExtendedDbtype(querySeqType) & Parameters::DBTYPE_EXTENDED_LINFINITY;
    unsigned int kmerBits = isLinfinity ? getKmerBits(subMat, getAdjustedKmerSize(par, querySeqType)) : 0;
    const bool isStrandless = TYPE == Parameters::DBTYPE_NUCLEOTIDES && strandlessKmers;
    size_t firstKey = readChunkOffsets.front();
    // skip chunks without representatives
    std::vector<size_t> readChunks;
    for (size_t i = 0; i + 1 < readChunkOffsets.size(); i++) {
        if (source.representativeBits == NULL
            || Util::countSetBits(source.representativeBits, readChunkOffsets[i] - source.firstKey, readChunkOffsets[i + 1] - source.firstKey) > 0) {
            readChunks.push_back(i);
        }
    }

    ScoreMatrix two;
    ScoreMatrix three;
    if (TYPE == Parameters::DBTYPE_HMM_PROFILE) {
        two = ExtendedSubstitutionMatrix::calcScoreMatrix(*subMat, 2);
        three = ExtendedSubstitutionMatrix::calcScoreMatrix(*subMat, 3);
    }

    Debug::Progress progress(readChunkOffsets.back() - readChunkOffsets.front());
    // shrink oversized k-mer buffers after each sequence
    size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
    size_t threadMemory = memoryLimit / par.threads;
#pragma omp parallel num_threads(par.threads)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        size_t threadLongestKmer = par.kmerSize;
        unsigned short * scoreDist= new(std::nothrow) unsigned short[65536];
        Util::checkAllocation(scoreDist, "Can not allocate scoreDist memory in fillKmerPositionArray");
        memset(scoreDist, 0, sizeof(unsigned short) * 65536);
        unsigned int * hierarchicalScoreDist= new(std::nothrow) unsigned int[128];
        Util::checkAllocation(hierarchicalScoreDist, "Can not allocate hierarchicalScoreDist memory in fillKmerPositionArray");

        Masker *masker = NULL;
        if (par.maskMode == 1) {
            masker = new Masker(*subMat);
        }
        const int adjustedKmerSize = (par.adjustKmerLength) ? std::min( par.kmerSize+5, 23) :   par.kmerSize;
        Sequence seq(par.maxSeqLen, querySeqType, subMat, adjustedKmerSize, par.spacedKmer, false, true, par.spacedKmerPattern);
        KmerGenerator* generator;
        if (TYPE == Parameters::DBTYPE_HMM_PROFILE) {
            generator = new KmerGenerator( par.kmerSize, subMat->alphabetSize, 150);
            generator->setDivideStrategy(&three, &two);
        }
        Indexer idxer(subMat->alphabetSize - 1,  par.kmerSize);
        std::vector<unsigned char> revSequence;
        size_t alphabetSize = subMat->alphabetSize - 1;
        size_t kmerIdxRange = idxer.powers[par.kmerSize - 1] * alphabetSize;
        bool contiguousKmer = (TYPE == Parameters::DBTYPE_AMINO_ACIDS) && seq.getEffectiveKmerSize() == static_cast<unsigned int>(par.kmerSize);
        // spaced k-mers by blocks
        bool hasSpacedBlocks = (TYPE == Parameters::DBTYPE_AMINO_ACIDS) && contiguousKmer == false && seq.getKmerSize() == static_cast<unsigned int>(par.kmerSize);
        std::vector<unsigned int> blockStarts;
        std::vector<unsigned int> blockLengths;
        std::vector<size_t> blockWeights;
        unsigned int maxBlockLength = 0;
        if (hasSpacedBlocks) {
            const unsigned char *patternPositions = seq.getAAPosInSpacedPattern();
            for (int i = 0; i < par.kmerSize; i++) {
                if (i == 0 || patternPositions[i] != patternPositions[i - 1] + 1) {
                    blockStarts.push_back(patternPositions[i]);
                    blockLengths.push_back(0);
                    blockWeights.push_back(idxer.powers[i]);
                }
                blockLengths.back()++;
                maxBlockLength = std::max(maxBlockLength, blockLengths.back());
            }
        }
        std::vector<size_t> blockKmers;
        std::vector<unsigned char> blockHasX;
        const unsigned int BUFFER_SIZE = static_cast<unsigned int>(KMER_STAGING_BUFFER_SIZE);
        size_t bufferPos = 0;
        KmerPosition<T, includeAdjacency, L> * threadKmerBuffer = NULL;
        size_t *threadHashDist = NULL;
        if (hashDistribution == NULL) {
            threadKmerBuffer = new(std::nothrow) KmerPosition<T, includeAdjacency, L>[BUFFER_SIZE];
            Util::checkAllocation(threadKmerBuffer, "Can not allocate threadKmerBuffer memory in fillKmerPositionArray");
        } else {
            threadHashDist = new(std::nothrow) size_t[HASH_DIST_SIZE];
            Util::checkAllocation(threadHashDist, "Can not allocate threadHashDistribution memory in fillKmerPositionArray");
            memset(threadHashDist, 0, sizeof(size_t) * HASH_DIST_SIZE);
        }
        size_t defaultKmerBytes = (par.pickNbest * (par.maxSeqLen + 1) + 1) * sizeof(SequencePosition) * 2;
        SequencePosition * kmers = (SequencePosition *) malloc(defaultKmerBytes);
        Util::checkAllocation(kmers, "Can not allocate kmers memory in fillKmerPositionArray");
        size_t kmersArraySize = par.maxSeqLen;
        for (size_t readChunk = 0; readChunk < readChunks.size() + (source.seedMembers.empty() ? 0 : 1); readChunk++) {
            const bool isSeedMember = readChunk == readChunks.size();
            size_t start = isSeedMember ? 0 : readChunkOffsets[readChunks[readChunk]];
            size_t bucketSize = isSeedMember ? source.seedMembers.size() : readChunkOffsets[readChunks[readChunk] + 1] - start;
            if (thread_idx == 0 && isSeedMember == false) {
                seqDbr.loadData(start, start + bucketSize);
                if (readChunk + 1 < readChunks.size()) {
                    size_t nextChunk = readChunks[readChunk + 1];
                    seqDbr.prefetchData(readChunkOffsets[nextChunk], readChunkOffsets[nextChunk + 1]);
                }
            }
#pragma omp barrier
            if (thread_idx == 0 && isSeedMember == false && source.copyFds != NULL && *source.copyError == 0) {
                *source.copyError = seqDbr.writeLoadedData(*source.copyFds);
            }
            if (thread_idx == 0 && splitReadChunkOffsets.empty() == false && readChunk + 1 < readChunks.size()) {
                size_t nextChunk = readChunks[readChunk + 1];
                size_t indexStart = readChunkOffsets[nextChunk] * sizeof(DBReader<DBKeyType>::Index) / Util::getPageSize() * Util::getPageSize();
                size_t indexEnd = readChunkOffsets[nextChunk + 1] * sizeof(DBReader<DBKeyType>::Index);
                Util::touchMemory((const char *) seqDbr.getIndex() + indexStart, indexEnd - indexStart);
            }

            DBReader<DBKeyType>::LoadedBufferCursor cursor;
#pragma omp for schedule(dynamic, 100)
            for (size_t id = start; id < (start + bucketSize); id++) {
                if (isLinfinity == false && isSeedMember == false) {
                    progress.updateProgress();
                }
                if (isSeedMember == false && isRepresentative(source, id) == false) {
                    continue;
                }
                memset(hierarchicalScoreDist, 0, sizeof(unsigned int) * 128);

                const char *seqData;
                if (isSeedMember) {
                    const SeedMember &seedMember = source.seedMembers[id];
                    seqData = seedMember.seqData;
                    seq.mapSequence(seedMember.memberId, seedMember.repKey, seqData, seedMember.seqLen);
                } else {
                    seqData = isLinfinity ? seqDbr.getDataFromLoadedBuffer(id, cursor) : seqDbr.getData(id, thread_idx);
                    seq.mapSequence(id, seqDbr.getDbKey(id), seqData, isLinfinity ? seqDbr.getSeqLenFromRange(cursor.range, id) : seqDbr.getSeqLen(id));
                }
                const L recordSeqLen = static_cast<L>(isSeedMember ? source.seedMembers[id].repLen : seq.L);
                // seed members have no position
                const T memberPos = static_cast<T>(-1);

                size_t seqHash =  SIZE_T_MAX;
                // seed member strand is unknown
                unsigned int seqStrands = isStrandless ? (FORWARD_STRAND | REVERSE_STRAND) : 0;
                if(hashWholeSequence){
                    seqHash = Util::hash(seq.numSequence, seq.L);
                    seqHash = hashUInt64(seqHash, par.hashShift);
                    if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                        // use the smaller hash of both strands, so that reverse complements share it
                        revSequence.resize(seq.L);
                        for (int pos = 0; pos < seq.L; pos++) {
                            revSequence[pos] = static_cast<NucleotideMatrix*>(subMat)->reverseResidue(seq.numSequence[(seq.L - 1) - pos]);
                        }
                        size_t revSeqHash = BIT_CLEAR(hashUInt64(Util::hash(revSequence.data(), seq.L), par.hashShift), 63);
                        seqHash = BIT_CLEAR(seqHash, 63);
                        if (isStrandless && isSeedMember == false) {
                            seqStrands = (revSeqHash < seqHash) ? REVERSE_STRAND : FORWARD_STRAND;
                        }
                        seqHash = (revSeqHash < seqHash || isStrandless) ? std::min(revSeqHash, seqHash) : BIT_SET(seqHash, 63);
                        // linfinity splits use high hash bits
                        if (isLinfinity) {
                            seqHash = hashUInt64(BIT_CLEAR(seqHash, 63), par.hashShift);
                        }
                    }
                }
                if(masker != NULL){
                    masker->maskSequence(seq, par.maskMode,  par.maskProb, par.maskLowerCaseMode, par.maskNrepeats);
                }
                if (TYPE == Parameters::DBTYPE_NUCLEOTIDES && includeAdjacency) {
                    // adjacent residues of reverse k-mers are read from the reverse complement
                    revSequence.resize(seq.L);
                    for (int pos = 0; pos < seq.L; pos++) {
                        revSequence[pos] = static_cast<NucleotideMatrix*>(subMat)->reverseResidue(seq.numSequence[(seq.L - 1) - pos]);
                    }
                }
                size_t seqKmerCount = 0;
                DBKeyType seqId = seq.getDbKey();
                size_t reservedBytes = 0;
                if (static_cast<size_t>(seq.L) > kmersArraySize) {
                    size_t kmerBytes = (par.pickNbest * (seq.L + 1) + 1) * sizeof(SequencePosition) * 2;
                    if (kmerBytes > threadMemory) {
                        reservedBytes = kmerBytes;
                        Util::reserveMemory(reservedBytes, memoryLimit);
                    }
                    kmersArraySize = seq.L;
                    SequencePosition *newKmers = (SequencePosition *) realloc(kmers, kmerBytes);
                    Util::checkAllocation(newKmers, "Can not reallocate kmers memory in fillKmerPositionArray");
                    kmers = newKmers;
                }
                if (contiguousKmer && seq.L >= par.kmerSize) {
                    const unsigned char *numSequence = seq.numSequence;
                    int lastPos = seq.L - par.kmerSize;
                    size_t kmerIdx = idxer.int2index(numSequence, lastPos, seq.L);
                    (kmers + lastPos)->kmer = kmerIdx;
                    for (int pos = lastPos - 1; pos >= 0; pos--) {
                        kmerIdx = numSequence[pos] + alphabetSize * kmerIdx - numSequence[pos + par.kmerSize] * kmerIdxRange;
                        (kmers + pos)->kmer = kmerIdx;
                    }
                    int residuesSinceX = 0;
                    for (int i = 0; i < seq.L; i++) {
                        residuesSinceX = (numSequence[i] == maskedIndex) ? 0 : residuesSinceX + 1;
                        if (residuesSinceX < par.kmerSize) {
                            continue;
                        }
                        int pos = i - par.kmerSize + 1;
                        kmerIdx = (kmers + pos)->kmer;
                        (kmers + seqKmerCount)->kmer = kmerIdx;
                        (kmers + seqKmerCount)->pos = pos;
                        unsigned short score = computeKmerScore(hashUInt64(kmerIdx, par.hashShift), selfScore, maxSelfScore, levelBits,
                                                         numSequence + pos, seq.getAAPosInSpacedPattern(), par.kmerSize);
                        (kmers + seqKmerCount)->score = score;
                        scoreDist[score]++;
                        hierarchicalScoreDist[score >> 9]++;
                        seqKmerCount++;
                    }
                }
                if (hasSpacedBlocks && static_cast<unsigned int>(seq.L) >= seq.getEffectiveKmerSize()) {
                    const unsigned char *numSequence = seq.numSequence;
                    size_t stride = seq.L;
                    if (blockKmers.size() < maxBlockLength * stride) {
                        blockKmers.resize(maxBlockLength * stride);
                        blockHasX.resize(maxBlockLength * stride);
                    }
                    for (int p = 0; p < seq.L; p++) {
                        blockKmers[p] = numSequence[p];
                        blockHasX[p] = (numSequence[p] == maskedIndex);
                    }
                    for (unsigned int length = 2; length <= maxBlockLength; length++) {
                        size_t row = (length - 1) * stride;
                        for (int p = 0; p + static_cast<int>(length) <= seq.L; p++) {
                            blockKmers[row + p] = numSequence[p] + alphabetSize * blockKmers[row - stride + p + 1];
                            blockHasX[row + p] = blockHasX[p] | blockHasX[row - stride + p + 1];
                        }
                    }
                    int lastPos = seq.L - static_cast<int>(seq.getEffectiveKmerSize());
                    for (int pos = 0; pos <= lastPos; pos++) {
                        size_t kmerIdx = 0;
                        unsigned char hasX = 0;
                        for (size_t b = 0; b < blockStarts.size(); b++) {
                            size_t at = (blockLengths[b] - 1) * stride + pos + blockStarts[b];
                            kmerIdx += blockKmers[at] * blockWeights[b];
                            hasX |= blockHasX[at];
                        }
                        if (hasX) {
                            continue;
                        }
                        (kmers + seqKmerCount)->kmer = kmerIdx;
                        (kmers + seqKmerCount)->pos = pos;
                        unsigned short score = computeKmerScore(hashUInt64(kmerIdx, par.hashShift), selfScore, maxSelfScore, levelBits,
                                                         numSequence + pos, seq.getAAPosInSpacedPattern(), par.kmerSize);
                        (kmers + seqKmerCount)->score = score;
                        scoreDist[score]++;
                        hierarchicalScoreDist[score >> 9]++;
                        seqKmerCount++;
                    }
                }
                while (contiguousKmer == false && hasSpacedBlocks == false && seq.hasNextKmer()) {
                    unsigned char *kmer = (unsigned char*) seq.nextKmer();
                    if(seq.kmerContainsX()){
                        continue;
                    }
                    if(TYPE == Parameters::DBTYPE_NUCLEOTIDES){
                        NucleotideMatrix * nuclMatrix = (NucleotideMatrix*)subMat;
                        size_t kmerLen =  par.kmerSize;
                        size_t kmerIdx = Indexer::computeKmerIdx(kmer, kmerLen);
                        size_t revkmerIdx = 0;
                        const int span = seq.getEffectiveKmerSize();
                        if (par.spacedKmer) {
                            // the reverse strand reads the window backwards, so its k-mer uses the mirrored pattern
                            const unsigned char *window = seq.numSequence + seq.getCurrentPosition();
                            const unsigned char *patternPos = seq.getAAPosInSpacedPattern();
                            for (size_t i = 0; i < kmerLen; i++) {
                                revkmerIdx = (revkmerIdx << 2) | nuclMatrix->reverseResidue(window[span - 1 - patternPos[i]]);
                            }
                        } else {
                            revkmerIdx = Util::revComplement(kmerIdx, kmerLen);
                        }
                        // skip forward and rev. identical k-mers.
                        // We can not know how to align these afterwards
                        if(revkmerIdx == kmerIdx){
                            continue;
                        }
                        bool pickReverseKmer = (revkmerIdx<kmerIdx);
                        kmerIdx = (pickReverseKmer) ? revkmerIdx : kmerIdx;
                        const unsigned short hash = hashUInt64(kmerIdx, par.hashShift);

                        if(par.adjustKmerLength) {
                            unsigned char revKmer[32];
                            unsigned char * kmerToHash = kmer;
                            if(pickReverseKmer){
                                for(int pos = static_cast<int>(adjustedKmerSize)-1; pos > -1; pos--){
                                    revKmer[(adjustedKmerSize - 1) - pos]=nuclMatrix->reverseResidue(kmer[pos]);
                                }
                                kmerToHash = revKmer;
                            }
                            kmerLen = MarkovKmerScore::adjustedLength(kmerToHash, adjustedKmerSize,
                                                                      (par.kmerSize - MarkovScores::MARKOV_ORDER) * MarkovScores::MEDIAN_SCORE);
                            threadLongestKmer = std::max(kmerLen, threadLongestKmer);
                            kmerIdx = Indexer::computeKmerIdx(kmerToHash, kmerLen);
                        }

                        // set signed bit for normal kmers to make the  SIZE_T_MAX logic easier
                        // reversed kmers do not have a signed bit
                        size_t kmerRev = (pickReverseKmer) ? BIT_CLEAR(kmerIdx, 63) : BIT_SET(kmerIdx, 63);
                        (kmers + seqKmerCount)->kmer = kmerRev;
                        int pos = seq.getCurrentPosition();
                        (kmers + seqKmerCount)->pos = (pickReverseKmer) ? (seq.L) - pos - span : pos;
                        (kmers + seqKmerCount)->score = hash;
                        scoreDist[hash]++;
                        hierarchicalScoreDist[hash >> 9]++;
                        seqKmerCount++;
                    } else if(TYPE == Parameters::DBTYPE_HMM_PROFILE) {
                        std::pair<size_t*, size_t>  scoreMat = generator->generateKmerList(kmer, true);
                        for(size_t kmerPos = 0; kmerPos < scoreMat.second && kmerPos < static_cast<size_t >(par.pickNbest); kmerPos++){
                            size_t kmerIdx = scoreMat.first[kmerPos];
                            (kmers + seqKmerCount)->kmer = kmerIdx;
                            (kmers + seqKmerCount)->pos = seq.getCurrentPosition();
                            const unsigned short hash = hashUInt64(kmerIdx, par.hashShift);
                            (kmers + seqKmerCount)->score = hash;
                            scoreDist[hash]++;
                            hierarchicalScoreDist[hash >> 9]++;
                            seqKmerCount++;
                        }
                    } else {
                        size_t kmerIdx = idxer.int2index(kmer, 0, par.kmerSize);
                        (kmers + seqKmerCount)->kmer = kmerIdx;
                        (kmers + seqKmerCount)->pos = seq.getCurrentPosition();
                        const unsigned short score = computeKmerScore(hashUInt64(kmerIdx, par.hashShift), selfScore, maxSelfScore, levelBits,
                                                               seq.numSequence + seq.getCurrentPosition(), seq.getAAPosInSpacedPattern(), par.kmerSize);
                        (kmers + seqKmerCount)->score = score;
                        scoreDist[score]++;
                        hierarchicalScoreDist[score >> 9]++;
                        seqKmerCount++;
                    }
                }
                float kmersPerSequenceScale = (TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? par.kmersPerSequenceScale.values.nucleotide()
                                                                                       : par.kmersPerSequenceScale.values.aminoacid();
                size_t kmerConsidered = std::min(static_cast<size_t >(par.kmersPerSequence  - 1 + (kmersPerSequenceScale * seq.L)), seqKmerCount);

                unsigned int threshold = 0;
                size_t kmerInBins = 0;
                if (seqKmerCount > 0) {
                    size_t hierarchicaThreshold = 0;
                    for(hierarchicaThreshold = 0; hierarchicaThreshold < 128 && kmerInBins < kmerConsidered; hierarchicaThreshold++){
                        kmerInBins += hierarchicalScoreDist[hierarchicaThreshold];
                    }
                    hierarchicaThreshold -= (hierarchicaThreshold > 0) ? 1: 0;
                    kmerInBins -= hierarchicalScoreDist[hierarchicaThreshold];
                    for(threshold = hierarchicaThreshold*512; threshold <= USHRT_MAX && kmerInBins < kmerConsidered; threshold++){
                        kmerInBins += scoreDist[threshold];
                    }
                }
                int tooMuchElemInLastBin = (kmerInBins - kmerConsidered);

                // add k-mer to represent the identity
                bool seqHashInRange = static_cast<unsigned short>(seqHash) >= hashStartRange && static_cast<unsigned short>(seqHash) <= hashEndRange
                                      && (onlyCountTableKmers == false || isCountTableKmer<TYPE>(seqHash, par));
                if (seqHashInRange) {
                    if(hashDistribution != NULL){
                        threadHashDist[static_cast<unsigned short>(seqHash)]++;
                        threadHashDist[USHRT_MAX + 1 + static_cast<unsigned short>(seqHash)] += isCountTableKmer<TYPE>(seqHash, par);
                    }
                    else{
                        threadKmerBuffer[bufferPos].kmer = seqHash;
                        threadKmerBuffer[bufferPos].id = seqId;
                        threadKmerBuffer[bufferPos].pos = isSeedMember ? memberPos : 0;
                        threadKmerBuffer[bufferPos].seqLen = recordSeqLen;
                        if (includeAdjacency) {
                            for (int i = 0; i < 6; i++) {
                                threadKmerBuffer[bufferPos].setAdjacentSeq(i, xIndex);
                            }
                        }
                        encodeKmerPosition(kmerArray, threadKmerBuffer, bufferPos, true, firstKey, seqStrands);
                        bufferPos++;
                        if (bufferPos >= BUFFER_SIZE) {
                            flushKmerBuffer(kmerArray, kmerArraySize, threadKmerBuffer, bufferPos, &offset);
                            bufferPos = 0;
                        }
                    }
                }

                if(par.ignoreMultiKmer){
                    if(TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                        SORT_SERIAL(kmers, kmers + seqKmerCount, SequencePosition::compareByScoreReverse);
                    }else{
                        SORT_SERIAL(kmers, kmers + seqKmerCount, SequencePosition::compareByScore);
                    }
                } else if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                    // ties in the last bin are picked in order, and the sequence order depends on the strand
                    size_t candidates = 0;
                    for (size_t i = 0; i < seqKmerCount; i++) {
                        if (kmers[i].score < threshold) {
                            std::swap(kmers[candidates++], kmers[i]);
                        }
                    }
                    SORT_SERIAL(kmers, kmers + candidates, SequencePosition::compareByScoreReverse);
                }
                size_t selectedKmer = 0;
                for (size_t kmerIdx = 0; kmerIdx < seqKmerCount && selectedKmer < kmerConsidered; kmerIdx++) {

                    /* skip repeated kmer */
                    if (par.ignoreMultiKmer) {
                        size_t kmer = (kmers + kmerIdx)->kmer;
                        if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                            kmer = BIT_SET(kmer, 63);
                        }
                        if (kmerIdx + 1 < seqKmerCount) {
                            size_t nextKmer = (kmers + kmerIdx + 1)->kmer;
                            if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                                nextKmer = BIT_SET(nextKmer, 63);
                            }
                            if (kmer == nextKmer) {
                                while (kmer == nextKmer && kmerIdx < seqKmerCount) {
                                    kmerIdx++;
                                    if(kmerIdx >= seqKmerCount)
                                        break;
                                    nextKmer = (kmers + kmerIdx)->kmer;
                                    if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                                        nextKmer = BIT_SET(nextKmer, 63);
                                    }
                                }
                            }
                        }
                        if(kmerIdx >= seqKmerCount)
                            break;
                    }

                    if ((kmers + kmerIdx)->score < threshold ){
                        if((kmers + kmerIdx)->score == (threshold - 1) && tooMuchElemInLastBin){
                            tooMuchElemInLastBin--;
                            threshold -= (tooMuchElemInLastBin == 0) ? 1 : 0;
                        }

                        selectedKmer++;
                        size_t kmer = isStrandless ? BIT_CLEAR((kmers + kmerIdx)->kmer, 63) : (kmers + kmerIdx)->kmer;
                        // rehash adjusted k-mers
                        const unsigned short rangeHash = (TYPE == Parameters::DBTYPE_NUCLEOTIDES && par.adjustKmerLength)
                                                         ? hashUInt64(BIT_CLEAR(kmer, 63), par.hashShift) : (kmers + kmerIdx)->score;
                        bool kmerInRange = rangeHash >= hashStartRange && rangeHash <= hashEndRange
                                           && (onlyCountTableKmers == false || isCountTableKmer<TYPE>(kmer, par));
                        if (kmerInRange)
                        {
                            if(hashDistribution != NULL){
                                threadHashDist[rangeHash]++;
                                threadHashDist[USHRT_MAX + 1 + rangeHash] += isCountTableKmer<TYPE>(kmer, par);
                                continue;
                            }
                            unsigned int strands = seqStrands;
                            if (isStrandless && isSeedMember == false) {
                                strands = BIT_CHECK((kmers + kmerIdx)->kmer, 63) ? FORWARD_STRAND : REVERSE_STRAND;
                            }
                            threadKmerBuffer[bufferPos].kmer = isLinfinity ? mixKmerIndex(kmer, kmerBits) : kmer;
                            threadKmerBuffer[bufferPos].id = seqId;
                            threadKmerBuffer[bufferPos].pos = isSeedMember ? memberPos : static_cast<T>((kmers + kmerIdx)->pos);
                            threadKmerBuffer[bufferPos].seqLen = recordSeqLen;
                            if (includeAdjacency) {
                                unsigned int startPos = (kmers + kmerIdx)->pos;
                                unsigned int endPos = (kmers + kmerIdx)->pos + seq.getEffectiveKmerSize() - 1;
                                // pos of a reverse k-mer is on the reverse strand
                                const bool isReverse = (TYPE == Parameters::DBTYPE_NUCLEOTIDES) && BIT_CHECK((kmers + kmerIdx)->kmer, 63) == false;
                                const unsigned char *adjacent = isReverse ? revSequence.data() : seq.numSequence;
                                for (int i = 0; i < 6; i++) {
                                    threadKmerBuffer[bufferPos].setAdjacentSeq(i, xIndex);
                                }
                                for (int o = 0; o < 3; o++) {
                                    const int before = static_cast<int>(startPos) - 3 + o;
                                    if (before >= 0) {
                                        threadKmerBuffer[bufferPos].setAdjacentSeq(o, isReverse ? adjacent[before]
                                            : getAdjacentResidue(seq, seqData, before, maskedIndex, xIndex));
                                    }
                                    const unsigned int after = endPos + 1 + o;
                                    if (after <= static_cast<unsigned int>(seq.L) - 1) {
                                        threadKmerBuffer[bufferPos].setAdjacentSeq(3 + o, isReverse ? adjacent[after]
                                            : getAdjacentResidue(seq, seqData, after, maskedIndex, xIndex));
                                    }
                                }
                            }
                            encodeKmerPosition(kmerArray, threadKmerBuffer, bufferPos, false, firstKey, strands);
                            bufferPos++;

                            if (bufferPos >= BUFFER_SIZE) {
                                flushKmerBuffer(kmerArray, kmerArraySize, threadKmerBuffer, bufferPos, &offset);
                                bufferPos = 0;
                            }
                        }
                    }
                }
                for (size_t i = 0; i < seqKmerCount; i++) {
                    scoreDist[(kmers + i)->score] = 0;
                }
                if (reservedBytes > 0) {
                    kmersArraySize = par.maxSeqLen;
                    kmers = (SequencePosition *) realloc(kmers, defaultKmerBytes);
                    Util::checkAllocation(kmers, "Can not reallocate kmers memory in fillKmerPositionArray");
                    Util::releaseMemory(reservedBytes);
                }
            }
            if (isLinfinity == false) {
                // keep the prefetched chunk
                if (thread_idx == 0 && (splitReadChunkOffsets.empty() || readChunk + 1 >= readChunks.size())) {
                    seqDbr.releaseDataPages();
                }
#pragma omp barrier
            }
        }
        if (masker != NULL) {
            delete masker;
        }

        if(threadKmerBuffer != NULL && bufferPos > 0){
            flushKmerBuffer(kmerArray, kmerArraySize, threadKmerBuffer, bufferPos, &offset);
        }
        free(kmers);
        delete[] threadKmerBuffer;
        delete[] hierarchicalScoreDist;
        delete[] scoreDist;
        if (TYPE == Parameters::DBTYPE_HMM_PROFILE) {
            delete generator;
        }
#pragma omp critical
        {
            longestKmer = std::max(threadLongestKmer, longestKmer);
            for (size_t i = 0; threadHashDist != NULL && i < HASH_DIST_SIZE; i++) {
                hashDistribution[i] += threadHashDist[i];
            }
        }
        delete[] threadHashDist;
    }

    if (TYPE == Parameters::DBTYPE_HMM_PROFILE) {
        ExtendedSubstitutionMatrix::freeScoreMatrix(three);
        ExtendedSubstitutionMatrix::freeScoreMatrix(two);
    }

    return std::make_pair(offset, longestKmer);
}

template <int TYPE, typename T, bool includeAdjacency, typename L, typename KmerPositionType>
std::pair<size_t, size_t> fillKmerPositionArray(KmerPositionType * kmerArray, size_t kmerArraySize, DBReader<DBKeyType> &seqDbr,
                                                Parameters & par, BaseMatrix * subMat, bool hashWholeSequence,
                                                size_t hashStartRange, size_t hashEndRange, size_t * hashDistribution, bool onlyCountTableKmers){
    const size_t flushSize = 100000000;
    std::vector<size_t> readChunkOffsets;
    for (size_t start = 0; start < seqDbr.getSize(); start += flushSize) {
        readChunkOffsets.push_back(start);
    }
    readChunkOffsets.push_back(seqDbr.getSize());
    KmerSource source = { NULL, 0, seedMembers, NULL, NULL };
    return fillKmerPositionArray<TYPE, T, includeAdjacency, L>(kmerArray, kmerArraySize, seqDbr, par, subMat, hashWholeSequence,
                                                               hashStartRange, hashEndRange, hashDistribution,
                                                               splitReadChunkOffsets.empty() ? readChunkOffsets : splitReadChunkOffsets, source, onlyCountTableKmers);
}

template <int TYPE, typename T, bool includeAdjacency, typename L, typename KmerPositionType>
void swapCenterSequence(KmerPositionType *hashSeqPair, size_t splitKmerCount, SequenceWeights &seqWeights) {

    size_t prevHash = hashSeqPair[0].getKmer();
    if(TYPE == Parameters::DBTYPE_NUCLEOTIDES){
        prevHash = BIT_SET(prevHash, 63);
    }

    size_t repSeqPos = 0;
    size_t prevHashStart = 0;
    float repSeqWeight = seqWeights.getWeightById(hashSeqPair[repSeqPos].getId());
    for (size_t elementIdx = 0; elementIdx < splitKmerCount; elementIdx++) {

        size_t currKmer = hashSeqPair[elementIdx].getKmer();
        if(TYPE == Parameters::DBTYPE_NUCLEOTIDES){
            currKmer = BIT_SET(currKmer, 63);
        }
        if (prevHash != currKmer) {

            size_t repSeqEnd = repSeqPos + 1;
            while (repSeqEnd < elementIdx && hashSeqPair[repSeqEnd].getId() == hashSeqPair[repSeqPos].getId()) {
                repSeqEnd++;
            }
            std::rotate(hashSeqPair + prevHashStart, hashSeqPair + repSeqPos, hashSeqPair + repSeqEnd);

            prevHashStart = elementIdx;
            prevHash = hashSeqPair[elementIdx].getKmer();
            if(TYPE == Parameters::DBTYPE_NUCLEOTIDES){
                prevHash = BIT_SET(prevHash, 63);
            }
            repSeqPos = elementIdx;
            repSeqWeight = seqWeights.getWeightById(hashSeqPair[repSeqPos].getId());
        }
        else {
            float currWeight = seqWeights.getWeightById(hashSeqPair[elementIdx].getId());
            if (currWeight > repSeqWeight) {
                repSeqWeight = currWeight;
                repSeqPos = elementIdx;
            }
        }

        if (hashSeqPair[elementIdx].getKmer() == SIZE_T_MAX) {
            break;
        }

    }
}

struct AdjKeyCandidates {
    const std::vector<std::pair<unsigned int, size_t> > &candidates;

    template <typename Visit>
    void operator()(const Visit &visit) const {
        for (size_t i = 0; i < candidates.size(); i++) {
            visit(candidates[i].first, candidates[i].second);
        }
    }
};

template <int TYPE, typename T, bool includeAdjacency, typename L, typename KmerPositionType, typename SeqPairType>
size_t assignGroup(KmerPositionType *hashSeqPair, SeqPairType *writeSeqPair,
                    bool includeOnlyExtendable, int covMode, float covThr,
                    SequenceWeights *sequenceWeights, float weightThr, int threads,
                    std::vector<size_t> &threadOffsets,
                    AssignGroupMask assignGroupMask, unsigned char *countTable, size_t repSeqCount, size_t countTableRepSeqCount) {

    // Current assign group mode based on assignGroupMask
    const bool useAdjacentSeq = (includeAdjacency && hasFeature(assignGroupMask, AssignGroupFeature::AdjacentSeq));
    const bool useCountTable = hasFeature(assignGroupMask, AssignGroupFeature::CountTable);

    if (useAdjacentSeq) {
        Debug(Debug::INFO) << "Assign group Mode: Adjacent sequence: ";
    } else if (useCountTable) {
        Debug(Debug::INFO) << "Assign group Mode: CountTable: ";
    } else {
        Debug(Debug::INFO) << "Assign group Mode: Longest center: ";
    }

    std::vector<size_t> localWritePos;
    localWritePos.resize(threads);
    for (int thread = 0; thread < threads; thread++) {
        localWritePos[thread] = threadOffsets[thread];
    }

    struct CompareByPositionAndId {
        const KmerPositionType *hashSeqPair;

        bool operator()(size_t first, size_t second) const {
            return first < second && hashSeqPair[first].getId() != hashSeqPair[second].getId();
        }
    };

#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int thread = 0; thread < threads; thread++) {
        size_t startIdx = threadOffsets[thread];
        size_t endIdx = threadOffsets[thread + 1];
        if (startIdx >= endIdx) {
            continue;
        }

        size_t prevHash = hashSeqPair[startIdx].getKmer();
        if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
            prevHash = BIT_SET(prevHash, 63);
        }

        size_t prevHashStart = startIdx;
        size_t prevSetSize = 0;
        size_t skipByWeightCount = 0;

        std::vector<std::pair<unsigned int, size_t> > candidates;
        std::vector<size_t> repPositions;

        for (size_t elementIdx = startIdx; elementIdx <= endIdx; elementIdx++) {
            size_t currKmer = (elementIdx == endIdx) ? SIZE_T_MAX : hashSeqPair[elementIdx].getKmer();
            if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                currKmer = BIT_SET(currKmer, 63);
            }

            if (prevHash != currKmer) {

                // Phase 1: pick the reps
                repPositions.assign(1, prevHashStart);
                if (includeAdjacency && repSeqCount > 1) {
                    candidates.clear();
                    for (size_t i = prevHashStart; i < elementIdx; i++) {
                        if (i > prevHashStart && sequenceWeights != nullptr &&
                            sequenceWeights->getWeightById(hashSeqPair[i].getId()) > weightThr) {
                            continue;
                        }
                        candidates.emplace_back(hashSeqPair[i].getAdjKey(), i);
                    }
                    SORT_SERIAL(candidates.begin(), candidates.end());
                    repPositions.clear();
                    // sorted by adjKey, longer, smaller id
                    AdjKeyCandidates forEachCandidate = { candidates };
                    CompareByPositionAndId isBefore = { hashSeqPair };
                    selectGroupRepSeqs(repPositions, repSeqCount, forEachCandidate, isBefore);
                }
                size_t groupRepSeqCount = repSeqCount;
                if (useCountTable) {
                    groupRepSeqCount = repPositions.size() + countTableRepSeqCount;
                    while (repPositions.size() < groupRepSeqCount) {
                        size_t bestPos = SIZE_T_MAX;
                        int maxCount = -1;
                        L bestLen = 0;
                        for (size_t i = prevHashStart + 1; i < elementIdx; i++) {
                            if (sequenceWeights != nullptr &&
                                sequenceWeights->getWeightById(hashSeqPair[i].getId()) > weightThr) {
                                continue;
                            }
                            bool isRep = false;
                            for (size_t rep = 0; rep < repPositions.size() && isRep == false; rep++) {
                                isRep = (hashSeqPair[repPositions[rep]].getId() == hashSeqPair[i].getId());
                            }
                            const int count = countTable[hashSeqPair[i].getId()];
                            const L seqLen = hashSeqPair[i].getSeqLen();
                            if (isRep == false && (count > maxCount || (count == maxCount && seqLen > bestLen))) {
                                maxCount = count;
                                bestLen = seqLen;
                                bestPos = i;
                            }
                        }
                        if (bestPos == SIZE_T_MAX) {
                            break;
                        }
                        repPositions.push_back(bestPos);
                    }
                }
                const bool skipProcessing = repPositions.size() < groupRepSeqCount;
                const size_t repPos = repPositions.back();

                size_t repSeqId = hashSeqPair[repPos].getId();
                bool repIsReverse = false;
                if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                    repIsReverse = (BIT_CHECK(hashSeqPair[repPos].getKmer(), 63) == false);
                    repSeqId = (repIsReverse) ? BIT_CLEAR(repSeqId, 63) : BIT_SET(repSeqId, 63);
                }
                const T queryLen = hashSeqPair[repPos].getSeqLen();
                const T repSeq_i_pos = hashSeqPair[repPos].getPos();

                // Phase 2: assign group members to representative
                if (skipProcessing == false) {
                    for (size_t i = prevHashStart; i < elementIdx; i++) {
                        if (i != repPos && sequenceWeights != nullptr &&
                            sequenceWeights->getWeightById(hashSeqPair[i].getId()) > weightThr) {
                            continue;
                        }

                        size_t kmer = hashSeqPair[i].getKmer();
                        if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                            kmer = BIT_SET(hashSeqPair[i].getKmer(), 63);
                        }

                        size_t rId = (kmer != SIZE_T_MAX) ? ((prevSetSize - skipByWeightCount == 1) ? SIZE_T_MAX : repSeqId) : SIZE_T_MAX;

                        if (rId != SIZE_T_MAX) {
                            int diagonal = repSeq_i_pos - static_cast<T>(hashSeqPair[i].getPos());
                            if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                                bool targetIsReverse = (BIT_CHECK(hashSeqPair[i].getKmer(), 63) == false);
                                bool queryNeedsToBeRev = false;

                                T queryPos = 0;
                                T targetPos = 0;
                                T targetLen = hashSeqPair[i].getSeqLen();

                                if (repIsReverse == true && targetIsReverse == false) {
                                    queryPos = repSeq_i_pos;
                                    targetPos = hashSeqPair[i].getPos();
                                    queryNeedsToBeRev = true;
                                } else if (repIsReverse == true && targetIsReverse == true) {
                                    queryPos = (queryLen - 1) - repSeq_i_pos;
                                    targetPos = (targetLen - 1) - hashSeqPair[i].getPos();
                                    queryNeedsToBeRev = false;
                                } else if (repIsReverse == false && targetIsReverse == true) {
                                    queryPos = (queryLen - 1) - repSeq_i_pos;
                                    targetPos = (targetLen - 1) - hashSeqPair[i].getPos();
                                    queryNeedsToBeRev = true;
                                } else {
                                    queryPos = repSeq_i_pos;
                                    targetPos = hashSeqPair[i].getPos();
                                    queryNeedsToBeRev = false;
                                }

                                diagonal = queryPos - targetPos;
                                rId = (queryNeedsToBeRev) ? BIT_CLEAR(rId, 63) : BIT_SET(rId, 63);
                            }

                            T targetLen = hashSeqPair[i].getSeqLen();
                            bool canBeExtended = (diagonal < 0) || (diagonal > (queryLen - targetLen));
                            bool canBeCovered = Util::canBeCovered(covThr, covMode, static_cast<float>(queryLen), static_cast<float>(targetLen));
                            bool canBeCoveredOnDiagonal = diagCovScale <= 0.0f
                                || Util::canBeCoveredOnDiagonal(diagCovScale * covThr, covMode, static_cast<int>(queryLen), static_cast<int>(targetLen), diagonal);

                            if ((includeOnlyExtendable == false && canBeCovered && canBeCoveredOnDiagonal) ||
                                (canBeExtended && includeOnlyExtendable == true)) {
                                writeSeqPair[localWritePos[thread]].setRepSequenceAndIdAndDiag(rId, hashSeqPair[i].getId(), diagonal);
                                localWritePos[thread]++;
                            }
                        }
                    }
                }

                if (elementIdx == endIdx || hashSeqPair[elementIdx].getKmer() == SIZE_T_MAX) {
                    break;
                }

                prevSetSize = 0;
                skipByWeightCount = 0;
                prevHash = currKmer;
                prevHashStart = elementIdx;
            }

            if (hashSeqPair[elementIdx].getKmer() == SIZE_T_MAX) {
                break;
            }

            prevSetSize++;
            if (prevSetSize > 1 && sequenceWeights != nullptr &&
                sequenceWeights->getWeightById(hashSeqPair[elementIdx].getId()) > weightThr) {
                skipByWeightCount++;
            }
        }
    }

    size_t writePos = localWritePos[0];
    for (int thread = 1; thread < threads; thread++) {
        size_t startIdx = threadOffsets[thread];
        size_t endIdx = localWritePos[thread];

        for (size_t cpid = startIdx; cpid < endIdx; cpid++) {
            writeSeqPair[writePos++] = writeSeqPair[cpid];
        }
    }
    memset(writeSeqPair + writePos, 0xFF, sizeof(SeqPairType));
    return writePos;
}

template <typename T, typename L>
static void sortSeqPairsByRepSequence(KmerPosition<T, false, L> *writeSeqPair, size_t pairCount, bool isNucleotide) {
    if (isNucleotide) {
        SORT_PARALLEL(
            writeSeqPair, writeSeqPair + pairCount,
            KmerPosition<T, false, L>::compareRepSequenceAndIdAndDiagReverse);
    } else {
        SORT_PARALLEL(
            writeSeqPair, writeSeqPair + pairCount,
            KmerPosition<T, false, L>::compareRepSequenceAndIdAndDiag);
    }
}

template <typename T, typename Upper>
static void sortSeqPairsByRepSequence(PackedSeqPair<T, Upper> *writeSeqPair, size_t pairCount, bool) {
    SORT_PARALLEL(writeSeqPair, writeSeqPair + pairCount);
}

static std::vector<size_t> getThreadKeyOffsets(DBReader<DBKeyType> &seqDbr, int threads) {
    std::vector<size_t> threadKeyOffsets(threads, static_cast<size_t>(seqDbr.getLastKey()) + 1);
    threadKeyOffsets[0] = 0;
    const DBReader<DBKeyType>::Index *index = seqDbr.getIndex();
    size_t dataSize = 0;
    for (size_t id = 0, thread = 1; id < seqDbr.getSize() && thread < static_cast<size_t>(threads); id++) {
        while (thread < static_cast<size_t>(threads) && dataSize * threads >= thread * seqDbr.getDataSize()) {
            threadKeyOffsets[thread] = std::max(threadKeyOffsets[thread - 1], static_cast<size_t>(index[id].id));
            thread++;
        }
        dataSize += index[id].length;
    }
    return threadKeyOffsets;
}

template <typename T, bool includeAdjacency, typename L, typename KmerPositionType, typename SeqPairType>
static void runIteration(
    AssignGroupMask mask, int &iteration, size_t &writePos,
    size_t hashEndRange, const std::string &splitFile,
    KmerPositionType *hashSeqPair,
    SeqPairType *writeSeqPair,
    DBReader<DBKeyType> &seqDbr, Parameters &par,
    unsigned char *countTable,
    SequenceWeights *sequenceWeights,
    std::vector<size_t> &threadOffsets, const std::vector<size_t> &threadKeyOffsets, Timer &timer) {

    timer.reset();
    // count table reps come after the adjacency reps
    const size_t maxRepSeqCount = 1 + (includeAdjacency ? par.adjIteration : 0);
    const bool isCountTableRound = hasFeature(mask, AssignGroupFeature::CountTable);
    const size_t repSeqCount = isCountTableRound ? maxRepSeqCount : iteration + 1;
    const size_t countTableRepSeqCount = isCountTableRound ? iteration + 1 - maxRepSeqCount : 0;
    if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
        writePos = assignGroup<Parameters::DBTYPE_NUCLEOTIDES, T, includeAdjacency, L>(
            hashSeqPair, writeSeqPair,
            par.includeOnlyExtendable, par.covMode, par.covThr,
            sequenceWeights, par.weightThr,
            par.threads, threadOffsets,
            mask, countTable, repSeqCount, countTableRepSeqCount);
    } else {
        writePos = assignGroup<Parameters::DBTYPE_AMINO_ACIDS, T, includeAdjacency, L>(
            hashSeqPair, writeSeqPair,
            par.includeOnlyExtendable, par.covMode, par.covThr,
            sequenceWeights, par.weightThr,
            par.threads, threadOffsets,
            mask, countTable, repSeqCount, countTableRepSeqCount);
    }
    Debug(Debug::INFO) << "Time for assign: " << timer.lap() << "\n";

    Debug(Debug::INFO) << "Sort by rep. sequence ";
    timer.reset();
    sortSeqPairsByRepSequence(writeSeqPair, writePos, Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES));
    Debug(Debug::INFO) << timer.lap() << "\n";

    if (hashEndRange != SIZE_T_MAX || par.needWriteBuffer) {
        std::vector<size_t> threadQueryOffsets(par.threads + 1);
        threadQueryOffsets[0] = 0;

        const bool isNucleotide =
            Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES);
#pragma omp parallel for schedule(dynamic, 1) num_threads(par.threads)
        for (int thread = 1; thread < par.threads; thread++) {
            SeqPairType *it = std::lower_bound(
                writeSeqPair, writeSeqPair + writePos, threadKeyOffsets[thread],
                [isNucleotide](const SeqPairType &elem, size_t k) {
                    return (isNucleotide ? BIT_CLEAR(elem.getKmer(), 63) : elem.getKmer()) < k;
                });
            threadQueryOffsets[thread] = it - writeSeqPair;
        }
        threadQueryOffsets[par.threads] = writePos;

        timer.reset();
        if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
            writeKmersToDisk<Parameters::DBTYPE_NUCLEOTIDES, KmerEntryRev<T>, T>(
                splitFile, writeSeqPair, writePos + 1,
                par.threads, &threadQueryOffsets, iteration);
        } else {
            writeKmersToDisk<Parameters::DBTYPE_AMINO_ACIDS, KmerEntry<T>, T>(
                splitFile, writeSeqPair, writePos + 1,
                par.threads, &threadQueryOffsets, iteration);
        }
        Debug(Debug::INFO) << "Time for write: " << timer.lap() << "\n";
    }

    iteration++;
}

static void sortKmersByRepSequence(PackedDiagonalKmerPosition *hashSeqPair, size_t kmerCount, bool) {
    SORT_PARALLEL(hashSeqPair, hashSeqPair + kmerCount);
}

template <typename T, bool includeAdjacency, typename L>
static void sortKmersByRepSequence(KmerPosition<T, includeAdjacency, L> *hashSeqPair, size_t kmerCount, bool isNucleotide) {
    if (isNucleotide) {
        SORT_PARALLEL(
            hashSeqPair, hashSeqPair + kmerCount,
            KmerPosition<T, includeAdjacency, L>::compareRepSequenceAndIdAndPosReverse);
    } else {
        SORT_PARALLEL(
            hashSeqPair, hashSeqPair + kmerCount,
            KmerPosition<T, includeAdjacency, L>::compareRepSequenceAndIdAndPos);
    }
}

template <typename KmerPositionType>
static KmerPositionType *initWriteSeqPairMemory(KmerPositionType *hashSeqPair, KmerPositionType *, size_t size, bool needWriteBuffer) {
    return needWriteBuffer ? initKmerPositionArray<KmerPositionType>(size) : hashSeqPair;
}

template <typename KmerPositionType, typename SeqPairType>
static SeqPairType *initWriteSeqPairMemory(KmerPositionType *, SeqPairType *, size_t size, bool) {
    return initKmerPositionArray<SeqPairType>(size);
}

template <typename KmerPositionType, typename T, bool includeAdjacency, typename L, typename SeqPairType = KmerPosition<T, false, L>>
SeqPairType *doComputation(
    size_t totalKmers, size_t hashStartRange, size_t hashEndRange,
    const std::string &splitFile, AssignGroupMask assignGroupMask,
    ComputationPhase phase, DBReader<DBKeyType> &seqDbr,
    Parameters &par, BaseMatrix *subMat, unsigned char *countTable) {

    KmerPositionType *hashSeqPair = initKmerPositionArray<KmerPositionType>(totalKmers);

    SeqPairType *writeSeqPair = NULL;

    size_t elementsToSort;
    Timer timer;
    if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
        std::pair<size_t, size_t> ret =
            fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, T, includeAdjacency, L>(
                hashSeqPair, totalKmers, seqDbr, par,
                subMat, true, hashStartRange, hashEndRange, NULL, phase == ComputationPhase::SetupCountTable);
        elementsToSort = ret.first;
        Debug(Debug::INFO) << "\nAdjusted k-mer length " << ret.second << "\n";
    } else {
        std::pair<size_t, size_t> ret =
            fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, T, includeAdjacency, L>(
                hashSeqPair, totalKmers, seqDbr, par,
                subMat, true, hashStartRange, hashEndRange, NULL, phase == ComputationPhase::SetupCountTable);
        elementsToSort = ret.first;
    }

    if (hashEndRange == SIZE_T_MAX) {
        seqDbr.unmapData();
    }

    Debug(Debug::INFO) << "Sort kmer ";
    timer.reset();
    sortKmersByRepSequence(hashSeqPair, elementsToSort, Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES));
    Debug(Debug::INFO) << timer.lap() << "\n";

    if (countTable != NULL && (phase == ComputationPhase::SetupCountTable || hashEndRange == SIZE_T_MAX)) {
        if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
            fillCountTable<Parameters::DBTYPE_NUCLEOTIDES>(hashSeqPair, elementsToSort, countTable, par);
        } else {
            fillCountTable<Parameters::DBTYPE_AMINO_ACIDS>(hashSeqPair, elementsToSort, countTable, par);
        }
    }
    if (phase == ComputationPhase::SetupCountTable) {
        delete[] hashSeqPair;
        return NULL;
    }

    SequenceWeights *sequenceWeights = NULL;
    if (par.PARAM_WEIGHT_FILE.wasSet) {
        sequenceWeights = new SequenceWeights(par.weightFile.c_str());
        if (sequenceWeights != NULL) {
            if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
                swapCenterSequence<Parameters::DBTYPE_NUCLEOTIDES, T, includeAdjacency, L>(
                    hashSeqPair, totalKmers, *sequenceWeights);
            } else {
                swapCenterSequence<Parameters::DBTYPE_AMINO_ACIDS, T, includeAdjacency, L>(
                    hashSeqPair, totalKmers, *sequenceWeights);
            }
        }
    }

    std::vector<size_t> threadOffsets;
    size_t splitSize = elementsToSort / par.threads;

    threadOffsets.push_back(0);
    for (int thread = 1; thread < par.threads; thread++) {
        if (!par.useParallelism) {
            threadOffsets.push_back(elementsToSort);
            continue;
        }

        size_t prevHash = hashSeqPair[thread * splitSize].getKmer();
        if (prevHash == SIZE_T_MAX) {
            for (int i = thread; i < par.threads; i++) {
                threadOffsets.push_back(elementsToSort);
            }
            break;
        }

        if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
            prevHash = BIT_SET(prevHash, 63);
        }

        bool wasSet = false;
        for (size_t pos = thread * splitSize; pos < elementsToSort; pos++) {
            size_t currKmer = hashSeqPair[pos].getKmer();
            if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
                currKmer = BIT_SET(currKmer, 63);
            }
            if (prevHash != currKmer) {
                wasSet = true;
                threadOffsets.push_back(pos);
                break;
            }
        }

        if (wasSet == false) {
            for (int i = thread; i < par.threads; i++) {
                threadOffsets.push_back(elementsToSort);
            }
            break;
        }
    }
    threadOffsets.push_back(elementsToSort);

    writeSeqPair = initWriteSeqPairMemory(hashSeqPair, writeSeqPair, totalKmers, par.needWriteBuffer);

    int iteration = 0;
    size_t writePos = 0;
    std::vector<size_t> threadKeyOffsets;
    if (hashEndRange != SIZE_T_MAX || par.needWriteBuffer) {
        threadKeyOffsets = getThreadKeyOffsets(seqDbr, par.threads);
    }

    runIteration<T, includeAdjacency, L>(
        AssignGroupFeature::Default, iteration, writePos,
        hashEndRange, splitFile, hashSeqPair, writeSeqPair,
        seqDbr, par, countTable,
        sequenceWeights, threadOffsets, threadKeyOffsets, timer);

    if (hasFeature(assignGroupMask, AssignGroupFeature::AdjacentSeq)) {
        for (int iter = 0; iter < par.adjIteration; iter++) {
            runIteration<T, includeAdjacency, L>(
                AssignGroupFeature::AdjacentSeq, iteration, writePos,
                hashEndRange, splitFile, hashSeqPair, writeSeqPair,
                seqDbr, par, countTable,
                sequenceWeights, threadOffsets, threadKeyOffsets, timer);
        }
    }

    if (hasFeature(assignGroupMask, AssignGroupFeature::CountTable)) {
        for (int iter = 0; iter < par.countTableIteration; iter++) {
            runIteration<T, includeAdjacency, L>(
                AssignGroupFeature::CountTable, iteration, writePos,
                hashEndRange, splitFile, hashSeqPair, writeSeqPair,
                seqDbr, par, countTable,
                sequenceWeights, threadOffsets, threadKeyOffsets, timer);
        }
    }

    delete sequenceWeights;
    if (par.needWriteBuffer) {
        delete[] writeSeqPair;
    }
    if (hashEndRange != SIZE_T_MAX || par.needWriteBuffer) {
        std::string splitDone = splitFile + ".done";
        FILE *done = FileUtil::openFileOrDie(splitDone.c_str(), "w", false);
        if (fclose(done) != 0) {
            Debug(Debug::ERROR) << "Cannot close file " << splitDone << "\n";
            EXIT(EXIT_FAILURE);
        }
        delete[] hashSeqPair;
        return NULL;
    }

    return writeSeqPair;
}

static void sortKmers(PackedKmerPosition *hashSeqPair, size_t kmerCount) {
    SORT_PARALLEL(hashSeqPair, hashSeqPair + kmerCount);
}

static void sortKmers(WidePackedKmerPosition *hashSeqPair, size_t kmerCount) {
    SORT_PARALLEL(hashSeqPair, hashSeqPair + kmerCount);
}

template <typename KmerPositionType>
static void sortKmers(KmerPositionType *hashSeqPair, size_t kmerCount) {
    SORT_PARALLEL(hashSeqPair, hashSeqPair + kmerCount, KmerPositionType::compareKmer);
}

static void sortKmerGroup(PackedKmerPosition *, PackedKmerPosition *) {
}

static void sortKmerGroup(WidePackedKmerPosition *, WidePackedKmerPosition *) {
}

template <typename KmerPositionType>
static void sortKmerGroup(KmerPositionType *groupStart, KmerPositionType *groupEnd) {
    SORT_SERIAL(groupStart, groupEnd, KmerPositionType::compareKmerAndAdjKeyAndSeqLenAndIdAndPos);
}

struct __attribute__((__packed__)) KmerGroupRepSeq {
    uint64_t repSeqId : 48;
    uint64_t groupStart : 48;

    static bool compareRepSequence(const KmerGroupRepSeq &first, const KmerGroupRepSeq &second) {
        return first.repSeqId < second.repSeqId;
    }
};

template <typename KmerPositionType>
struct KmerGroupCandidates {
    const KmerPositionType *hashSeqPair;
    size_t groupStart;
    size_t groupEnd;

    template <typename Visit>
    void operator()(const Visit &visit) const {
        for (size_t i = groupStart; i < groupEnd; i++) {
            visit(hashSeqPair[i].getAdjKey(), i);
        }
    }
};

template <typename KmerPositionType>
struct CompareByLengthAndId {
    const KmerPositionType *hashSeqPair;

    bool operator()(size_t first, size_t second) const {
        return hashSeqPair[first].getSeqLen() > hashSeqPair[second].getSeqLen()
               || (hashSeqPair[first].getSeqLen() == hashSeqPair[second].getSeqLen() && hashSeqPair[first].getId() < hashSeqPair[second].getId());
    }
};

template <typename KmerPositionType>
static size_t assignGroupWithoutDiagonal(KmerPositionType *hashSeqPair, int maxRepSeqCount, int threads, std::vector<size_t> &threadOffsets,
                                         KmerGroupRepSeq *groupRepSeqs, const unsigned char *countTable, int countTableRepSeqCount) {
    std::vector<size_t> localWritePos(threads);
    const size_t pageElements = Util::getPageSize() / sizeof(KmerGroupRepSeq);

#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int thread = 0; thread < threads; thread++) {
        std::vector<size_t> repPositions;
        size_t writePos = threadOffsets[thread];
        size_t touchedEnd = threadOffsets[thread];
        size_t groupStart = threadOffsets[thread];
        while (groupStart < threadOffsets[thread + 1]) {
            size_t groupEnd = groupStart + 1;
            while (groupEnd < threadOffsets[thread + 1] && hashSeqPair[groupEnd].getKmer() == hashSeqPair[groupStart].getKmer()) {
                groupEnd++;
            }
            if (groupEnd - groupStart == 1) {
                groupStart = groupEnd;
                continue;
            }
            sortKmerGroup(hashSeqPair + groupStart, hashSeqPair + groupEnd);

            repPositions.clear();
            // whole sequence records have no adjacent residues
            int groupMaxRepSeqCount = hashSeqPair[groupStart].isWholeSequence() ? 1 : maxRepSeqCount;
            int groupCountTableRepSeqCount = (countTable == NULL || hashSeqPair[groupStart].isWholeSequence()) ? 0 : countTableRepSeqCount;
            CompareByLengthAndId<KmerPositionType> isBefore = { hashSeqPair };
            // sorted by adjKey, longer, smaller id
            KmerGroupCandidates<KmerPositionType> forEachCandidate = { hashSeqPair, groupStart, groupEnd };
            selectGroupRepSeqs(repPositions, groupMaxRepSeqCount, forEachCandidate, isBefore);
            // add count table reps
            for (int iter = 0; iter < groupCountTableRepSeqCount; iter++) {
                size_t bestPos = SIZE_T_MAX;
                int maxCount = -1;
                for (size_t i = groupStart; i < groupEnd; i++) {
                    bool isRep = false;
                    for (size_t rep = 0; rep < repPositions.size() && isRep == false; rep++) {
                        isRep = (hashSeqPair[repPositions[rep]].getId() == hashSeqPair[i].getId());
                    }
                    int count = countTable[hashSeqPair[i].getId()];
                    if (isRep == false && (count > maxCount || (count == maxCount && isBefore(i, bestPos)))) {
                        maxCount = count;
                        bestPos = i;
                    }
                }
                if (bestPos == SIZE_T_MAX) {
                    break;
                }
                repPositions.push_back(bestPos);
            }

            // bit field stores read the page first, so touch it by writing
            if (writePos + repPositions.size() > touchedEnd) {
                size_t touchEnd = std::min(threadOffsets[thread + 1], std::max(writePos + repPositions.size(), touchedEnd + pageElements));
                memset(groupRepSeqs + touchedEnd, 0, (touchEnd - touchedEnd) * sizeof(KmerGroupRepSeq));
                touchedEnd = touchEnd;
            }
            for (size_t rep = 0; rep < repPositions.size(); rep++) {
                if (repPositions[rep] != groupStart + rep) {
                    std::swap(hashSeqPair[repPositions[rep]], hashSeqPair[groupStart + rep]);
                    for (size_t nextRep = rep + 1; nextRep < repPositions.size(); nextRep++) {
                        if (repPositions[nextRep] == groupStart + rep) {
                            repPositions[nextRep] = repPositions[rep];
                        }
                    }
                }
                groupRepSeqs[writePos].repSeqId = hashSeqPair[groupStart + rep].getId();
                groupRepSeqs[writePos].groupStart = groupStart;
                writePos++;
            }
            groupStart = groupEnd;
        }
        localWritePos[thread] = writePos;
    }

    size_t writePos = localWritePos[0];
    for (int thread = 1; thread < threads; thread++) {
        KmerGroupRepSeq *threadRepSeqs = groupRepSeqs + threadOffsets[thread];
        size_t threadRepSeqCount = localWritePos[thread] - threadOffsets[thread];
        if (writePos + threadRepSeqCount <= threadOffsets[thread]) {
            // source and target do not overlap
#pragma omp parallel for schedule(static) num_threads(threads)
            for (int part = 0; part < threads; part++) {
                size_t from = threadRepSeqCount * part / threads;
                size_t to = threadRepSeqCount * (part + 1) / threads;
                memcpy(groupRepSeqs + writePos + from, threadRepSeqs + from, sizeof(KmerGroupRepSeq) * (to - from));
            }
        } else {
            memmove(groupRepSeqs + writePos, threadRepSeqs, sizeof(KmerGroupRepSeq) * threadRepSeqCount);
        }
        writePos += threadRepSeqCount;
    }
    return writePos;
}

template <int TYPE, typename KmerPositionType>
static size_t getTargetIdsWithoutDiagonal(const KmerPositionType *hashSeqPair, size_t kmerCount, const KmerGroupRepSeq *groupRepSeqs, size_t repSeqStart, size_t repSeqLimit,
                                          int covMode, float covThr, std::vector<size_t> &targetIds) {
    size_t repSeqEnd = repSeqStart + 1;
    while (repSeqEnd < repSeqLimit && groupRepSeqs[repSeqEnd].repSeqId == groupRepSeqs[repSeqStart].repSeqId) {
        repSeqEnd++;
    }
    for (size_t i = repSeqStart + 64; i < std::min(repSeqEnd + 64, repSeqLimit); i++) {
        __builtin_prefetch(hashSeqPair + groupRepSeqs[i].groupStart);
    }
    targetIds.clear();
    for (size_t repSeqIdx = repSeqStart; repSeqIdx < repSeqEnd; repSeqIdx++) {
        size_t groupStart = groupRepSeqs[repSeqIdx].groupStart;
        DBKeyType repSeqId = groupRepSeqs[repSeqIdx].repSeqId;
        size_t repElementIdx = groupStart;
        while (hashSeqPair[repElementIdx].getId() != repSeqId) {
            repElementIdx++;
        }
        size_t repLen = hashSeqPair[repElementIdx].getSeqLen();
        int repPos = static_cast<int>(hashSeqPair[repElementIdx].getPos());
        bool repHasPos = hashSeqPair[repElementIdx].hasPos();
        size_t groupTargetStart = targetIds.size();
        unsigned int repStrands = 0;
        const typename KmerPositionType::KmerType groupKmer = hashSeqPair[groupStart].getKmer();
        for (size_t i = groupStart; i < kmerCount && hashSeqPair[i].getKmer() == groupKmer; i++) {
            DBKeyType id = hashSeqPair[i].getId();
            size_t seqLen = hashSeqPair[i].getSeqLen();
            if (id == repSeqId) {
                repStrands |= hashSeqPair[i].getStrands();
                continue;
            }
            if (Util::canBeCovered(covThr, covMode, static_cast<float>(repLen), static_cast<float>(seqLen)) == false) {
                continue;
            }
            if (diagCovScale > 0.0f && repHasPos && hashSeqPair[i].hasPos()
                && Util::canBeCoveredOnDiagonal(diagCovScale * covThr, covMode, static_cast<int>(repLen), static_cast<int>(seqLen), repPos - static_cast<int>(hashSeqPair[i].getPos())) == false) {
                continue;
            }
            targetIds.push_back((TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? ((static_cast<size_t>(id) << STRAND_BITS) | hashSeqPair[i].getStrands()) : id);
        }
        for (size_t i = groupTargetStart; TYPE == Parameters::DBTYPE_NUCLEOTIDES && i < targetIds.size(); i++) {
            targetIds[i] = ((targetIds[i] >> STRAND_BITS) << STRAND_BITS) | getStrandMask(repStrands, targetIds[i] & (FORWARD_STRAND | REVERSE_STRAND));
        }
    }
    SORT_SERIAL(targetIds.begin(), targetIds.end());
    return repSeqEnd;
}

static void appendStrandHits(std::string &prefResultsOutString, hit_t &h, int score, unsigned int strandMask) {
    char buffer[100];
    if (strandMask & FORWARD_STRAND) {
        h.prefScore = score;
        prefResultsOutString.append(buffer, QueryMatcher::prefilterHitToBuffer(buffer, h));
    }
    if (strandMask & REVERSE_STRAND) {
        h.prefScore = -score;
        prefResultsOutString.append(buffer, QueryMatcher::prefilterHitToBuffer(buffer, h));
    }
}

template <int TYPE, typename KmerPositionType>
static void writeKmerMatcherResultWithoutDiagonal(DBWriter &dbw, const KmerPositionType *hashSeqPair, size_t kmerCount, const KmerGroupRepSeq *groupRepSeqs, size_t groupRepSeqCount,
                                                  int covMode, float covThr, std::vector<char> &repSequence, size_t threads) {
    const unsigned int strandBits = (TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? STRAND_BITS : 0;
#pragma omp parallel num_threads(threads)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        std::string prefResultsOutString;
        char buffer[100];
        std::vector<size_t> targetIds;
#pragma omp for schedule(dynamic, 1024)
        for (size_t repSeqStart = 0; repSeqStart < groupRepSeqCount; repSeqStart++) {
            DBKeyType repSeqId = groupRepSeqs[repSeqStart].repSeqId;
            if (repSeqStart > 0 && groupRepSeqs[repSeqStart - 1].repSeqId == repSeqId) {
                continue;
            }
            getTargetIdsWithoutDiagonal<TYPE>(hashSeqPair, kmerCount, groupRepSeqs, repSeqStart, groupRepSeqCount, covMode, covThr, targetIds);
            if (targetIds.empty()) {
                continue;
            }
            prefResultsOutString.clear();
            hit_t h;
            h.seqId = repSeqId;
            h.prefScore = 0;
            h.diagonal = 0;
            int len = QueryMatcher::prefilterHitToBuffer(buffer, h);
            prefResultsOutString.append(buffer, len);
            size_t targetPos = 0;
            while (targetPos < targetIds.size()) {
                DBKeyType targetId = targetIds[targetPos] >> strandBits;
                int topScore = 0;
                unsigned int strandMask = 0;
                while (targetPos < targetIds.size() && (targetIds[targetPos] >> strandBits) == targetId) {
                    strandMask |= targetIds[targetPos] & ((1u << strandBits) - 1);
                    targetPos++;
                    topScore++;
                }
                h.seqId = targetId;
                appendStrandHits(prefResultsOutString, h, topScore, (TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? strandMask : FORWARD_STRAND);
            }
            repSequence[repSeqId] = true;
            dbw.writeData(prefResultsOutString.c_str(), prefResultsOutString.length(), repSeqId, thread_idx);
        }
    }
}

// varint key deltas, score 0 ends a rep
template <int TYPE, typename KmerPositionType>
static void writeKmersToDiskWithoutDiagonal(const std::string &tmpFile, const KmerPositionType *hashSeqPair, size_t kmerCount, const KmerGroupRepSeq *groupRepSeqs,
                                            int covMode, float covThr, int numThreads, const std::vector<size_t> &threadQueryOffsets) {
    const size_t BUFFER_SIZE = 2048;
    // rep end, next rep, first target
    const size_t maxEntrySize = 2 * Util::getVarintSize(DB_KEY_INVALID) + 4;
    const unsigned int strandBits = (TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? STRAND_BITS : 0;

#pragma omp parallel num_threads(numThreads)
    {
        int tid = 0;
#ifdef OPENMP
        tid = omp_get_thread_num();
#endif
        size_t startIdx = threadQueryOffsets[tid];
        size_t endIdx = threadQueryOffsets[tid + 1];
        std::string tmpFileThread = tmpFile + "_iter_0_thread_" + std::to_string(tid);
        FILE *filePtr = NULL;
        char writeBuffer[BUFFER_SIZE];
        size_t bufferPos = 0;
        DBKeyType prevRepSeqId = DB_KEY_INVALID;
        std::vector<size_t> targetIds;
        size_t repSeqEnd = startIdx;
        for (size_t repSeqStart = startIdx; repSeqStart < endIdx; repSeqStart = repSeqEnd) {
            DBKeyType repSeqId = groupRepSeqs[repSeqStart].repSeqId;
            repSeqEnd = getTargetIdsWithoutDiagonal<TYPE>(hashSeqPair, kmerCount, groupRepSeqs, repSeqStart, endIdx, covMode, covThr, targetIds);
            if (targetIds.empty()) {
                continue;
            }
            if (filePtr == NULL) {
                filePtr = fopen(tmpFileThread.c_str(), "wb");
                if (filePtr == NULL) {
                    Debug(Debug::ERROR) << "Cannot open " << tmpFileThread << ": " << strerror(errno) << "\n";
                    EXIT(EXIT_FAILURE);
                }
            }
            bufferPos += Util::putVarint(writeBuffer + bufferPos, repSeqId - prevRepSeqId);
            prevRepSeqId = repSeqId;
            DBKeyType prevTargetId = DB_KEY_INVALID;
            size_t targetPos = 0;
            while (targetPos < targetIds.size()) {
                DBKeyType targetId = targetIds[targetPos] >> strandBits;
                unsigned char diagonalScore = 0;
                unsigned int strandMask = 0;
                while (diagonalScore < UCHAR_MAX && targetPos < targetIds.size() && (targetIds[targetPos] >> strandBits) == targetId) {
                    strandMask |= targetIds[targetPos] & ((1u << strandBits) - 1);
                    targetPos++;
                    diagonalScore++;
                }
                bufferPos += Util::putVarint(writeBuffer + bufferPos, targetId - prevTargetId);
                prevTargetId = targetId;
                writeBuffer[bufferPos++] = static_cast<char>(diagonalScore);
                if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                    writeBuffer[bufferPos++] = static_cast<char>(strandMask);
                }
                if (bufferPos + maxEntrySize > BUFFER_SIZE) {
                    fwrite(writeBuffer, 1, bufferPos, filePtr);
                    bufferPos = 0;
                }
            }
            writeBuffer[bufferPos++] = 0;
            writeBuffer[bufferPos++] = 0;
        }
        if (filePtr != NULL) {
            fwrite(writeBuffer, 1, bufferPos, filePtr);
            if (ferror(filePtr) != 0 || fclose(filePtr) != 0) {
                Debug(Debug::ERROR) << "Cannot write file " << tmpFileThread << ". Please check the free disk space\n";
                EXIT(EXIT_FAILURE);
            }
        }
    }
}

struct CompareRepSeqIdToKey {
    bool operator()(const KmerGroupRepSeq &elem, size_t k) const {
        return elem.repSeqId < k;
    }
};

template <typename KmerPositionType, typename T, bool includeAdjacency, typename L>
static KmerPositionType *doComputationWithoutDiagonal(size_t totalKmers, size_t hashStartRange, size_t hashEndRange,
                                           const std::string &splitFile, ComputationPhase phase, DBReader<DBKeyType> &seqDbr,
                                           Parameters &par, BaseMatrix *subMat, unsigned char *countTable, const std::vector<size_t> &threadKeyOffsets,
                                           size_t &kmerCount, KmerGroupRepSeq *&groupRepSeqs, size_t &groupRepSeqCount) {
    KmerPositionType *hashSeqPair = new(std::nothrow) KmerPositionType[totalKmers];
    Util::checkAllocation(hashSeqPair, "Can not allocate hashSeqPair memory in doComputationWithoutDiagonal");
    Util::adviseHugePages(hashSeqPair, totalKmers * sizeof(KmerPositionType));
    Timer timer;
    size_t elementsToSort;
    if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
        elementsToSort = fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, T, includeAdjacency, L>(
            hashSeqPair, totalKmers, seqDbr, par, subMat, true, hashStartRange, hashEndRange, NULL, phase == ComputationPhase::SetupCountTable).first;
    } else {
        elementsToSort = fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, T, includeAdjacency, L>(
            hashSeqPair, totalKmers, seqDbr, par, subMat, true, hashStartRange, hashEndRange, NULL, phase == ComputationPhase::SetupCountTable).first;
    }
    if (hashEndRange == SIZE_T_MAX) {
        seqDbr.unmapData();
    }

    Debug(Debug::INFO) << "Sort kmer ";
    timer.reset();
    sortKmers(hashSeqPair, elementsToSort);
    Debug(Debug::INFO) << timer.lap() << "\n";

    if (countTable != NULL && (phase == ComputationPhase::SetupCountTable || hashEndRange == SIZE_T_MAX)) {
        if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
            fillCountTable<Parameters::DBTYPE_NUCLEOTIDES>(hashSeqPair, elementsToSort, countTable, par);
        } else {
            fillCountTable<Parameters::DBTYPE_AMINO_ACIDS>(hashSeqPair, elementsToSort, countTable, par);
        }
    }
    if (phase == ComputationPhase::SetupCountTable) {
        Util::releasePages(hashSeqPair, totalKmers * sizeof(KmerPositionType));
        delete[] hashSeqPair;
        return NULL;
    }
    kmerCount = elementsToSort;

    std::vector<size_t> threadOffsets(par.threads + 1, elementsToSort);
    threadOffsets[0] = 0;
    for (int thread = 1; thread < par.threads; thread++) {
        size_t pos = std::max(threadOffsets[thread - 1], thread * (elementsToSort / par.threads));
        while (pos > 0 && pos < elementsToSort && hashSeqPair[pos].getKmer() == hashSeqPair[pos - 1].getKmer()) {
            pos++;
        }
        threadOffsets[thread] = pos;
    }

    timer.reset();
    int maxRepSeqCount = 1 + (includeAdjacency ? par.adjIteration : 0);
    groupRepSeqs = new(std::nothrow) KmerGroupRepSeq[elementsToSort];
    Util::checkAllocation(groupRepSeqs, "Can not allocate groupRepSeqs memory in doComputationWithoutDiagonal");
    Util::adviseHugePages(groupRepSeqs, elementsToSort * sizeof(KmerGroupRepSeq));
    groupRepSeqCount = assignGroupWithoutDiagonal(hashSeqPair, maxRepSeqCount, par.threads, threadOffsets, groupRepSeqs, countTable, par.countTableIteration);
    Debug(Debug::INFO) << "Time for assign: " << timer.lap() << "\n";

    Debug(Debug::INFO) << "Sort by rep. sequence ";
    timer.reset();
    SORT_PARALLEL(groupRepSeqs, groupRepSeqs + groupRepSeqCount, KmerGroupRepSeq::compareRepSequence);
    Debug(Debug::INFO) << timer.lap() << "\n";

    if (hashEndRange != SIZE_T_MAX) {
        std::vector<size_t> threadQueryOffsets(par.threads + 1);
        for (int thread = 1; thread < par.threads; thread++) {
            KmerGroupRepSeq *it = std::lower_bound(
                groupRepSeqs, groupRepSeqs + groupRepSeqCount, threadKeyOffsets[thread], CompareRepSeqIdToKey());
            threadQueryOffsets[thread] = it - groupRepSeqs;
        }
        threadQueryOffsets[par.threads] = groupRepSeqCount;

        timer.reset();
        if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
            writeKmersToDiskWithoutDiagonal<Parameters::DBTYPE_NUCLEOTIDES>(splitFile, hashSeqPair, kmerCount, groupRepSeqs, par.covMode, par.covThr, par.threads, threadQueryOffsets);
        } else {
            writeKmersToDiskWithoutDiagonal<Parameters::DBTYPE_AMINO_ACIDS>(splitFile, hashSeqPair, kmerCount, groupRepSeqs, par.covMode, par.covThr, par.threads, threadQueryOffsets);
        }
        Debug(Debug::INFO) << "Time for write: " << timer.lap() << "\n";
        Util::releasePages(hashSeqPair, totalKmers * sizeof(KmerPositionType));
        delete[] hashSeqPair;
        hashSeqPair = NULL;
        Util::releasePages(groupRepSeqs, kmerCount * sizeof(KmerGroupRepSeq));
        kmerCount = 0;
        delete[] groupRepSeqs;
        groupRepSeqs = NULL;
        groupRepSeqCount = 0;
        std::string splitDone = splitFile + ".done";
        FILE *done = FileUtil::openFileOrDie(splitDone.c_str(), "w", false);
        if (fclose(done) != 0) {
            Debug(Debug::ERROR) << "Cannot close file " << splitDone << "\n";
            EXIT(EXIT_FAILURE);
        }
    }

    return hashSeqPair;
}

void setLinearFilterDefault(Parameters *p) {
    p->covThr = 0.8;
    p->maskMode = 0;
    p->spacedKmer = 0;
    p->kmerSize = Parameters::CLUST_LINEAR_DEFAULT_K;
    p->alphabetSize = MultiParam<NuclAA<int>>(NuclAA<int>(Parameters::CLUST_LINEAR_DEFAULT_ALPH_SIZE, 5));
    p->kmersPerSequence = Parameters::CLUST_LINEAR_KMER_PER_SEQ;
}

size_t computeKmerCount(DBReader<DBKeyType> &reader, size_t KMER_SIZE, size_t chooseTopKmer, float chooseTopKmerScale) {
    size_t totalKmers = 0;
    for(size_t id = 0; id < reader.getSize(); id++ ){
        int seqLen = static_cast<int>(reader.getSeqLen(id));
        totalKmers += computeSeqKmerCount(seqLen, KMER_SIZE, chooseTopKmer, chooseTopKmerScale);
    }
    return totalKmers;
}

template <typename T, bool includeAdjacency, typename L>
size_t computeMemoryNeededLinearfilter(size_t totalKmer) {
    return sizeof(KmerPosition<T, includeAdjacency, L>) * totalKmer;
}

template <typename T, bool includeAdjacency, typename L>
static size_t *fillHashDistribution(Parameters &par, BaseMatrix *subMat, DBReader<DBKeyType> &seqDbr) {
    size_t *hashDist = new(std::nothrow) size_t[HASH_DIST_SIZE];
    Util::checkAllocation(hashDist, "Can not allocate hashDist memory");
    memset(hashDist, 0, sizeof(size_t) * HASH_DIST_SIZE);
    if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
        fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, T, includeAdjacency, L>((KmerPosition<T, includeAdjacency, L> *) NULL, SIZE_T_MAX, seqDbr, par, subMat, true, 0, SIZE_T_MAX, hashDist);
    } else {
        fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, T, includeAdjacency, L>((KmerPosition<T, includeAdjacency, L> *) NULL, SIZE_T_MAX, seqDbr, par, subMat, true, 0, SIZE_T_MAX, hashDist);
    }
    seqDbr.releaseDataPages();
    return hashDist;
}

template <typename KmerEntryType, typename KmerEntryRevType, typename T>
static void mergeKmerSplitFiles(Parameters &par, DBReader<DBKeyType> &seqDbr, DBWriter &dbw, const std::vector<std::string> &splitFiles, std::vector<char> &repSequence, int maxIter,
                                bool hasStrandMask) {
    seqDbr.unmapData();
    if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
        mergeKmerFilesAndOutput<Parameters::DBTYPE_NUCLEOTIDES, KmerEntryRevType, T>(dbw, splitFiles, repSequence, par.threads, maxIter, hasStrandMask);
    } else {
        mergeKmerFilesAndOutput<Parameters::DBTYPE_AMINO_ACIDS, KmerEntryType, T>(dbw, splitFiles, repSequence, par.threads, maxIter);
    }

    for (int iter = 0; iter < maxIter; ++iter) {
        for (size_t i = 0; i < splitFiles.size(); ++i) {
            std::string doneFilePath = splitFiles[i] + "_iter_" + std::to_string(iter) + ".done";
            if (FileUtil::fileExists(doneFilePath.c_str())) {
                FileUtil::remove(doneFilePath.c_str());
            }
        }
    }

    for (size_t i = 0; i < splitFiles.size(); ++i) {
        std::string splitDone = splitFiles[i] + ".done";
        if (FileUtil::fileExists(splitDone.c_str())) {
            FileUtil::remove(splitDone.c_str());
        }
    }
}

static void writeSingletonEntries(DBReader<DBKeyType> &seqDbr, DBWriter &dbw, std::vector<char> &repSequence, int threads) {
#pragma omp parallel num_threads(threads)
    {
        unsigned int thread_idx = 0;
#ifdef OPENMP
        thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
        char buffer[100];
#pragma omp for schedule(static)
        for (size_t id = 0; id < seqDbr.getSize(); id++) {
            DBKeyType dbKey = seqDbr.getDbKey(id);
            if (repSequence[dbKey] == false) {
                hit_t h;
                h.prefScore = 0;
                h.diagonal = 0;
                h.seqId = dbKey;
                int len = QueryMatcher::prefilterHitToBuffer(buffer, h);
                dbw.writeData(buffer, len, dbKey, thread_idx);
            }
        }
    }
}

static void setupReadChunks(DBReader<DBKeyType> &seqDbr, size_t freeMemory, size_t threads) {
    // two read buffers take at most half
    size_t readChunkSize = std::min(BatchReader::MAX_INFLIGHT_READ_SIZE, freeMemory / 4);
    // longest entry, one block per thread
    size_t minChunkSize = std::max(seqDbr.getMaxSeqLen(), threads * 100 * (seqDbr.getTotalDataSize() / seqDbr.getSize()));
    if (seqDbr.isSortedByOffset() == false || seqDbr.hasPlainEntries() == false || readChunkSize < minChunkSize) {
        Debug(Debug::WARNING) << "Cannot read the sequences in batches, every split reads them through the page cache\n";
        return;
    }
    seqDbr.openBatchReader();
    splitReadChunkOffsets = seqDbr.getSplitKeyOffsets(0, seqDbr.getSize(), readChunkSize, 0);
}

template <typename KmerPositionType, typename T, bool includeAdjacency, typename L>
static void kmermatcherWithoutDiagonalInner(Parameters &par, DBReader<DBKeyType> &seqDbr, BaseMatrix *subMat, size_t memoryLimit, size_t totalKmers) {
#ifdef HAVE_MPI
    // splits are not distributed
    if (MMseqsMPI::rank != 0) {
        return;
    }
#endif
    size_t kmerMemory = sizeof(KmerPositionType) + sizeof(KmerGroupRepSeq);
    size_t totalSizeNeeded = kmerMemory * totalKmers;
    size_t countTableMemory = par.includeCountTable ? (seqDbr.getLastKey() + 1) * sizeof(unsigned char) : 0;
    if (countTableMemory >= memoryLimit) {
        Debug(Debug::ERROR) << "Not enough memory to run the kmermatcher. Memory limit: " << memoryLimit
                            << " bytes, the resident count table needs: " << countTableMemory << " bytes.\n"
                            << "Raise --split-memory-limit.\n";
        EXIT(EXIT_FAILURE);
    }
    size_t splitMemoryLimit = static_cast<size_t>(static_cast<double>(memoryLimit - countTableMemory) * 0.95);
    size_t splits = std::max(static_cast<size_t>(1), static_cast<size_t>(std::ceil(static_cast<double>(totalSizeNeeded) / splitMemoryLimit)));
    size_t totalKmersPerSplit = std::max(static_cast<size_t>(1024 + 1), static_cast<size_t>(std::min(totalSizeNeeded, splitMemoryLimit) / kmerMemory) + 1);
    size_t *hashDist = NULL;
    std::vector<size_t> threadKeyOffsets;
    if (splits > 1) {
        setupReadChunks(seqDbr, memoryLimit - countTableMemory - splitMemoryLimit, par.threads);
        hashDist = fillHashDistribution<T, includeAdjacency, L>(par, subMat, seqDbr);
        threadKeyOffsets = getThreadKeyOffsets(seqDbr, par.threads);
    }

    std::vector<std::pair<size_t, size_t>> hashRanges = setupKmerSplits<T, includeAdjacency, L>(par, subMat, seqDbr, totalKmersPerSplit, splits, kmerMemory, hashDist);
    if (splits > 1) {
        Debug(Debug::INFO) << "Process file into " << hashRanges.size() << " parts\n";
    }
    std::vector<std::string> splitFiles;
    KmerPositionType *hashSeqPair = NULL;
    size_t kmerCount = 0;
    KmerGroupRepSeq *groupRepSeqs = NULL;
    size_t groupRepSeqCount = 0;
    std::vector<unsigned char> countTable;
    if (par.includeCountTable) {
        countTable.assign(seqDbr.getLastKey() + 1, 0);
    }
    // count table over all splits first
    if (par.includeCountTable && splits > 1) {
        size_t countTableKmersPerSplit = splitMemoryLimit / sizeof(KmerPositionType);
        std::vector<std::pair<size_t, size_t>> countTableHashRanges = setupKmerSplits<T, includeAdjacency, L>(par, subMat, seqDbr, countTableKmersPerSplit, splits, sizeof(KmerPositionType),
                                                                                                              hashDist + USHRT_MAX + 1);
        for (size_t split = 0; split < countTableHashRanges.size(); split++) {
            Debug(Debug::INFO) << "Fill count table for " << (split + 1) << " split\n";
            doComputationWithoutDiagonal<KmerPositionType, T, includeAdjacency, L>(countTableKmersPerSplit, countTableHashRanges[split].first, countTableHashRanges[split].second,
                                                                                  std::string(), ComputationPhase::SetupCountTable, seqDbr, par, subMat, countTable.data(), threadKeyOffsets,
                                                                                  kmerCount, groupRepSeqs, groupRepSeqCount);
        }
    }
    delete[] hashDist;
    for (size_t split = 0; split < hashRanges.size(); split++) {
        std::string splitFileName = par.db2 + "_split_" + SSTR(split);
        Debug(Debug::INFO) << "Generate k-mers list for " << (split + 1) << " split\n";
        std::string splitFileNameDone = splitFileName + ".done";
        if (FileUtil::fileExists(splitFileNameDone.c_str()) == false) {
            hashSeqPair = doComputationWithoutDiagonal<KmerPositionType, T, includeAdjacency, L>(totalKmersPerSplit, hashRanges[split].first, hashRanges[split].second,
                                                                     splitFileName, ComputationPhase::Main, seqDbr, par, subMat, countTable.empty() ? NULL : countTable.data(), threadKeyOffsets,
                                                                     kmerCount, groupRepSeqs, groupRepSeqCount);
        }
        splitFiles.push_back(splitFileName);
    }

    std::vector<char> repSequence(seqDbr.getLastKey()+1);
    // one nucleotide hit per strand
    DBWriter dbw(par.db2.c_str(), par.db2Index.c_str(), par.threads, par.compressed,
                 (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) ? Parameters::DBTYPE_PREFILTER_REV_RES : Parameters::DBTYPE_PREFILTER_RES);
    dbw.open();

    Timer timer;
    if (splits > 1) {
        mergeKmerSplitFiles<char, char, short>(par, seqDbr, dbw, splitFiles, repSequence, 1, true);
    } else if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
        writeKmerMatcherResultWithoutDiagonal<Parameters::DBTYPE_NUCLEOTIDES>(dbw, hashSeqPair, kmerCount, groupRepSeqs, groupRepSeqCount, par.covMode, par.covThr, repSequence, par.threads);
    } else {
        writeKmerMatcherResultWithoutDiagonal<Parameters::DBTYPE_AMINO_ACIDS>(dbw, hashSeqPair, kmerCount, groupRepSeqs, groupRepSeqCount, par.covMode, par.covThr, repSequence, par.threads);
    }
    Debug(Debug::INFO) << "Time for fill: " << timer.lap() << "\n";
    writeSingletonEntries(seqDbr, dbw, repSequence, par.threads);
    dbw.close(false, false);
    // all threads return the pages, delete[] alone frees them on one thread
    Util::releasePages(hashSeqPair, totalKmersPerSplit * sizeof(KmerPositionType));
    delete[] hashSeqPair;
    Util::releasePages(groupRepSeqs, kmerCount * sizeof(KmerGroupRepSeq));
    delete[] groupRepSeqs;
}

template <typename T, bool includeAdjacency, typename L>
static void runKmermatcherWithoutDiagonal(Parameters &par, DBReader<DBKeyType> &seqDbr, BaseMatrix *subMat, size_t memoryLimit, size_t totalKmers) {
    bool isNucleotide = Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES);
    size_t maxSeqLen = seqDbr.getMaxSeqLen();
    unsigned int seqLenBits = getBitWidth(maxSeqLen);
    unsigned int idBits = getBitWidth(seqDbr.getLastKey());
    unsigned int kmerBits = getKmerBits(subMat, getAdjustedKmerSize(par, seqDbr.getDbtype()));
    unsigned int adjKeyBits = (includeAdjacency ? 6 : 0) * PackedKmerPosition::RESIDUE_BITS;
    unsigned int posBits = par.kmerPosFilter ? seqLenBits : 0;
    unsigned int strandBits = isNucleotide ? STRAND_BITS : 0;
    // 64-bit hash for whole sequences
    unsigned int recordBits = 1 + std::max(kmerBits + adjKeyBits, 64u) + seqLenBits + idBits + strandBits;
    const bool isPosPacked = recordBits + posBits <= 128;
    posBits = isPosPacked ? posBits : 0;
    PackedKmerPosition::setFieldBits(posBits, strandBits, idBits, seqLenBits, adjKeyBits, 0, maxSeqLen);
    if (isPosPacked) {
        kmermatcherWithoutDiagonalInner<PackedKmerPosition, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
        return;
    }
    if (recordBits <= 128 && sizeof(WidePackedKmerPosition) <= sizeof(KmerPosition<T, includeAdjacency, L>)) {
        kmermatcherWithoutDiagonalInner<WidePackedKmerPosition, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
        return;
    }
    if (isNucleotide) {
        kmermatcherWithoutDiagonalInner<KmerPositionRev<T, includeAdjacency, L>, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
    } else {
        kmermatcherWithoutDiagonalInner<KmerPosition<T, includeAdjacency, L>, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
    }
}

template <typename KmerPositionType, typename SeqPairType, typename T, bool includeAdjacency, typename L>
static void kmermatcherWithDiagonalInner(Parameters &par, DBReader<DBKeyType> &seqDbr, BaseMatrix *subMat, size_t memoryLimit, size_t totalKmers) {
    size_t dbKeySize = seqDbr.getLastKey() +1 ;
    size_t kmerMemory = sizeof(KmerPositionType) + (par.needWriteBuffer ? sizeof(SeqPairType) : 0);
    size_t totalSizeNeeded = kmerMemory * totalKmers;

    size_t countTableMemory = 0;
    if (par.includeCountTable) {
        countTableMemory = dbKeySize * sizeof(unsigned char);
    }
    if (countTableMemory >= memoryLimit) {
        Debug(Debug::ERROR) << "Not enough memory to run the kmermatcher. Memory limit: " << memoryLimit
                            << " bytes, the resident count table needs: " << countTableMemory << " bytes.\n"
                            << "Raise --split-memory-limit.\n";
        EXIT(EXIT_FAILURE);
    }
    size_t splitMemoryLimit = static_cast<size_t>(static_cast<double>(memoryLimit - countTableMemory) * 0.95);
    if (splitMemoryLimit == 0) {
        Debug(Debug::ERROR) << "Not enough memory to run the kmermatcher after reserving fixed memory\n";
        EXIT(EXIT_FAILURE);
    }

    size_t splits = std::max(static_cast<size_t>(1), static_cast<size_t>(std::ceil(static_cast<double>(totalSizeNeeded) / splitMemoryLimit)));
    size_t totalKmersPerSplit = std::max(
                                    static_cast<size_t>(1024 + 1),
                                    static_cast<size_t>(
                                        std::min(totalSizeNeeded, splitMemoryLimit) / kmerMemory
                                    ) + 1
                                );
    size_t *hashDist = NULL;
    if (splits > 1) {
        setupReadChunks(seqDbr, memoryLimit - countTableMemory - splitMemoryLimit, par.threads);
        hashDist = fillHashDistribution<T, includeAdjacency, L>(par, subMat, seqDbr);
    }

    std::vector<unsigned char> countTable;
    if (par.includeCountTable) {
        countTable.assign(dbKeySize, 0);
    }
    // count table over all splits first
    if (par.includeCountTable && splits > 1) {
        size_t countTableKmersPerSplit = splitMemoryLimit / sizeof(KmerPositionType);
        std::vector<std::pair<size_t, size_t>> countTableHashRanges = setupKmerSplits<T, includeAdjacency, L>(par, subMat, seqDbr, countTableKmersPerSplit, splits, sizeof(KmerPositionType),
                                                                                                              hashDist + USHRT_MAX + 1);
        for (size_t split = 0; split < countTableHashRanges.size(); split++) {
            Debug(Debug::INFO) << "Fill count table for " << (split + 1) << " split\n";
            doComputation<KmerPositionType, T, includeAdjacency, L, SeqPairType>(countTableKmersPerSplit, countTableHashRanges[split].first, countTableHashRanges[split].second,
                                                                                 std::string(), AssignGroupFeature::Default, ComputationPhase::SetupCountTable,
                                                                                 seqDbr, par, subMat, countTable.data());
        }
    }
    // set assigngroup matching mode
    AssignGroupMask assignGroupMask = AssignGroupFeature::Default;
    if (par.includeAdjacency) {
        assignGroupMask |= AssignGroupFeature::AdjacentSeq;
    }
    if (par.includeCountTable) {
        assignGroupMask |= AssignGroupFeature::CountTable;
    }

    std::vector<std::pair<size_t, size_t>> hashRanges = setupKmerSplits<T, includeAdjacency, L>(par, subMat, seqDbr, totalKmersPerSplit, splits, kmerMemory, hashDist);
    delete[] hashDist;
    if(splits > 1){
        Debug(Debug::INFO) << "Process file into " << hashRanges.size() << " parts\n";
    }
    std::vector<std::string> splitFiles;
    SeqPairType *hashSeqPair = NULL;

    size_t mpiRank = 0;
#ifdef HAVE_MPI
    splits = hashRanges.size();
    size_t fromSplit = 0;
    size_t splitCount = 1;
    mpiRank = MMseqsMPI::rank;
    unsigned int * splitCntPerProc = new unsigned int[MMseqsMPI::numProc];
    memset(splitCntPerProc, 0, sizeof(unsigned int) * MMseqsMPI::numProc);
    for(size_t i = 0; i < splits; i++){
        splitCntPerProc[i % MMseqsMPI::numProc] += 1;
    }
    for(int i = 0; i < MMseqsMPI::rank; i++){
        fromSplit += splitCntPerProc[i];
    }
    splitCount = splitCntPerProc[MMseqsMPI::rank];
    delete[] splitCntPerProc;

    for(size_t split = fromSplit; split < fromSplit+splitCount; split++) {
        std::string splitFileName = par.db2 + "_split_" +SSTR(split);
        hashSeqPair = doComputation<KmerPositionType, T, includeAdjacency, L, SeqPairType>(
                        totalKmers, hashRanges[split].first, hashRanges[split].second, splitFileName,
                        assignGroupMask, ComputationPhase::Main,
                        seqDbr, par, subMat, countTable.empty() ? NULL : countTable.data());
    }

    MPI_Barrier(MPI_COMM_WORLD);
    if(mpiRank == 0){
        for(size_t split = 0; split < splits; split++) {
            std::string splitFileName = par.db2 + "_split_" +SSTR(split);
            splitFiles.push_back(splitFileName);
        }
    }
#else
    for(size_t split = 0; split < hashRanges.size(); split++) {
        std::string splitFileName = par.db2 + "_split_" +SSTR(split);
        Debug(Debug::INFO) << "Generate k-mers list for " << (split+1) <<" split\n";

        std::string splitFileNameDone = splitFileName + ".done";
        if(FileUtil::fileExists(splitFileNameDone.c_str()) == false){
            hashSeqPair = doComputation<KmerPositionType, T, includeAdjacency, L, SeqPairType>(
                        totalKmersPerSplit, hashRanges[split].first, hashRanges[split].second, splitFileName,
                        assignGroupMask, ComputationPhase::Main,
                        seqDbr, par, subMat, countTable.empty() ? NULL : countTable.data());
        }

        splitFiles.push_back(splitFileName);
    }
#endif
    if(mpiRank == 0){
        int maxIter = 1;
        if (par.includeAdjacency) {
            maxIter += par.adjIteration;
        }
        if (par.includeCountTable) {
            maxIter += par.countTableIteration;
        }
        std::vector<char> repSequence(seqDbr.getLastKey()+1);
        std::fill(repSequence.begin(), repSequence.end(), false);
        DBWriter dbw(par.db2.c_str(), par.db2Index.c_str(), par.threads, par.compressed,
                     (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) ? Parameters::DBTYPE_PREFILTER_REV_RES : Parameters::DBTYPE_PREFILTER_RES );
        dbw.open();

        Timer timer;
        if (splits > 1 || par.needWriteBuffer) {
            mergeKmerSplitFiles<KmerEntry<T>, KmerEntryRev<T>, T>(par, seqDbr, dbw, splitFiles, repSequence, maxIter, false);
        } else if (Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES)) {
            writeKmerMatcherResult<Parameters::DBTYPE_NUCLEOTIDES, T>(dbw, hashSeqPair, totalKmersPerSplit, repSequence, 1);
        } else {
            writeKmerMatcherResult<Parameters::DBTYPE_AMINO_ACIDS, T>(dbw, hashSeqPair, totalKmersPerSplit, repSequence, 1);
        }
        Debug(Debug::INFO) << "Time for fill: " << timer.lap() << "\n";
        writeSingletonEntries(seqDbr, dbw, repSequence, 1);
        dbw.close(false, false);
    }
    if(hashSeqPair){
        delete [] hashSeqPair;
    }
}

template <typename T, bool includeAdjacency, typename L>
static void runKmermatcherWithDiagonal(Parameters &par, DBReader<DBKeyType> &seqDbr, BaseMatrix *subMat, size_t memoryLimit, size_t totalKmers) {
    size_t maxSeqLen = seqDbr.getMaxSeqLen();
    unsigned int seqLenBits = getBitWidth(maxSeqLen);
    unsigned int idBits = getBitWidth(seqDbr.getLastKey());
    unsigned int kmerBits = getKmerBits(subMat, getAdjustedKmerSize(par, seqDbr.getDbtype()));
    unsigned int adjKeyBits = (includeAdjacency ? 6 : 0) * PackedKmerPosition::RESIDUE_BITS;
    unsigned int posBits = seqLenBits;
    unsigned int kmerPositionBits = 1 + kmerBits + seqLenBits + idBits + posBits + adjKeyBits + 1;
    unsigned int wholeSequencePositionBits = 1 + 64 + seqLenBits + idBits + 1;
    PackedDiagonalKmerPosition::posShift = PackedDiagonalKmerPosition::ADJ_KEY_SHIFT + adjKeyBits;
    PackedDiagonalKmerPosition::idShift = PackedDiagonalKmerPosition::posShift + posBits;
    PackedDiagonalKmerPosition::seqLenShift = PackedDiagonalKmerPosition::idShift + idBits;
    PackedDiagonalKmerPosition::kmerShift = PackedDiagonalKmerPosition::seqLenShift + seqLenBits;
    PackedDiagonalKmerPosition::maxSeqLen = maxSeqLen;
    // nucleotide k-mers keep their strand outside the packed order
    if (par.needWriteBuffer && Parameters::isEqualDbtype(seqDbr.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES) == false
        && std::max(kmerPositionBits, wholeSequencePositionBits) <= 128) {
        unsigned int seqPairBits = PackedSeqPair<T, uint32_t>::ID_SHIFT + idBits + idBits + 1;
        PackedSeqPair<T, uint32_t>::repShift = PackedSeqPair<T, uint32_t>::ID_SHIFT + idBits;
        PackedSeqPair<T, uint64_t>::repShift = PackedSeqPair<T, uint64_t>::ID_SHIFT + idBits;
        if (seqPairBits <= PackedSeqPair<T, uint32_t>::BITS) {
            kmermatcherWithDiagonalInner<PackedDiagonalKmerPosition, PackedSeqPair<T, uint32_t>, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
        } else if (seqPairBits <= PackedSeqPair<T, uint64_t>::BITS) {
            kmermatcherWithDiagonalInner<PackedDiagonalKmerPosition, PackedSeqPair<T, uint64_t>, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
        } else {
            kmermatcherWithDiagonalInner<PackedDiagonalKmerPosition, KmerPosition<T, false, L>, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
        }
        return;
    }
    kmermatcherWithDiagonalInner<KmerPosition<T, includeAdjacency, L>, KmerPosition<T, false, L>, T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
}

template <typename T, bool includeAdjacency, typename L>
int kmermatcherInner(Parameters& par, DBReader<DBKeyType>& seqDbr) {
    int querySeqType = seqDbr.getDbtype();
    BaseMatrix *subMat;
    if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)) {
        subMat = new NucleotideMatrix(par.scoringMatrixFile.values.nucleotide().c_str(), 1.0, 0.0);
    }else {
        if (par.alphabetSize.values.aminoacid() == 21) {
            subMat = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, 0.0);
        } else {
            SubstitutionMatrix sMat(par.scoringMatrixFile.values.aminoacid().c_str(), 8.0, -0.2f);
            subMat = new ReducedMatrix(sMat.probMatrix, sMat.subMatrixPseudoCounts, sMat.aa2num, sMat.num2aa, sMat.alphabetSize, par.alphabetSize.values.aminoacid(), 2.0);
        }
    }

    adjSubMat = subMat;
    if (par.includeAdjacency
        && Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES) == false
        && par.alphabetSize.values.aminoacid() != 21) {
        adjSubMat = new SubstitutionMatrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, 0.0);
    }
    diagCovScale = (par.linclustVersion == Parameters::LINCLUST_VERSION2 && par.kmerPosFilter)
                   ? Parameters::CLUST_LINEAR_DIAG_COV_SCALE : 0.0f;

    const bool isLinfinity = DBReader<DBKeyType>::getExtendedDbtype(querySeqType) & Parameters::DBTYPE_EXTENDED_LINFINITY;
    strandlessKmers = isLinfinity || par.diagonalMode != Parameters::DIAGONAL_MODE_KMER;
    size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
    memoryLimit -= seedMembers.capacity() * sizeof(SeedMember) + seedMemberDataSize;

    Debug(Debug::INFO) << "\n";
    float kmersPerSequenceScale = (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES)) ?
                                        par.kmersPerSequenceScale.values.nucleotide() : par.kmersPerSequenceScale.values.aminoacid();
    if (isLinfinity) {
        kmermatcherLinfinity<T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, kmersPerSequenceScale);
    } else {
        size_t totalKmers = computeKmerCount(seqDbr, par.kmerSize, par.kmersPerSequence, kmersPerSequenceScale);
        for (size_t i = 0; i < seedMembers.size(); i++) {
            totalKmers += computeSeqKmerCount(static_cast<int>(seedMembers[i].seqLen), par.kmerSize, par.kmersPerSequence, kmersPerSequenceScale);
        }
        if (par.diagonalMode != Parameters::DIAGONAL_MODE_KMER) {
            runKmermatcherWithoutDiagonal<T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
        } else {
            runKmermatcherWithDiagonal<T, includeAdjacency, L>(par, seqDbr, subMat, memoryLimit, totalKmers);
        }
    }
    if (adjSubMat != subMat) {
        delete adjSubMat;
    }
    adjSubMat = NULL;
    delete subMat;
    return EXIT_SUCCESS;
}

template <typename T, bool includeAdjacency, typename L>
std::vector<std::pair<size_t, size_t>> setupKmerSplits(Parameters &par, BaseMatrix * subMat, DBReader<DBKeyType> &seqDbr, size_t totalKmers, size_t splits, size_t kmerMemory,
                                                       size_t *filledHashDist){
    std::vector<std::pair<size_t, size_t>> hashRanges;
    if (splits > 1) {
        Debug(Debug::INFO) << "Not enough memory to process at once need to split\n";
        size_t * hashDist = filledHashDist;
        if (hashDist == NULL) {
            hashDist = fillHashDistribution<T, includeAdjacency, L>(par, subMat, seqDbr);
        }
        size_t maxBucketSize = 0;
        for(size_t i = 0; i < (USHRT_MAX+1); i++) {
            if(maxBucketSize < hashDist[i]){
                maxBucketSize = hashDist[i];
            }
        }
        if(maxBucketSize > totalKmers){
            Debug(Debug::INFO) << "Not enough memory to run the kmermatcher. Minimum is at least " << maxBucketSize * kmerMemory << " bytes\n";
            EXIT(EXIT_FAILURE);
        }
        size_t currBucketSize = 0;
        size_t currBucketStart = 0;
        for(size_t i = 0; i < (USHRT_MAX+1); i++){
            if(currBucketSize+hashDist[i] >= totalKmers){
                hashRanges.emplace_back(currBucketStart, i - 1);
                currBucketSize = 0;
                currBucketStart = i;
            }
            currBucketSize+=hashDist[i];
        }
        hashRanges.emplace_back(currBucketStart, (USHRT_MAX+1));
        if (filledHashDist == NULL) {
            delete [] hashDist;
        }
    }else{
        hashRanges.emplace_back(0, SIZE_T_MAX);
    }
    return hashRanges;
}

template <typename T, typename L>
int kmermatcherByAdjacency(Parameters &par, DBReader<DBKeyType> &seqDbr) {
    if (par.includeAdjacency) {
        return kmermatcherInner<T, true, L>(par, seqDbr);
    }
    return kmermatcherInner<T, false, L>(par, seqDbr);
}


static DBReader<DBKeyType> *openReaderWithMappedIndex(Parameters &par, MemoryMapped &indexMap,
                                                     const std::string &binIndex) {
    MemoryMapped textIndex(par.db1Index, MemoryMapped::WholeFile, MemoryMapped::SequentialScan);
    if (textIndex.isValid() == false) {
        Debug(Debug::ERROR) << "Cannot open index file " << par.db1Index << "\n";
        EXIT(EXIT_FAILURE);
    }
    char *data = (char *) textIndex.getData();
    size_t textSize = textIndex.size();
    if (textSize > 0 && data[textSize - 1] != '\n') {
        Debug(Debug::ERROR) << "Index file " << par.db1Index << " has a trailing line without a newline\n";
        EXIT(EXIT_FAILURE);
    }
    // whole lines per thread
    const size_t threads = static_cast<size_t>(par.threads);
    std::vector<size_t> textOffsets(threads + 1, textSize);
    textOffsets[0] = 0;
    for (size_t thread = 1; thread < threads; thread++) {
        size_t pos = std::max(textOffsets[thread - 1], textSize * thread / threads);
        while (pos > 0 && pos < textSize && data[pos - 1] != '\n') {
            pos++;
        }
        textOffsets[thread] = pos;
    }
    std::vector<size_t> entryOffsets(threads + 1, 0);
#pragma omp parallel for schedule(static, 1) num_threads(par.threads)
    for (size_t thread = 0; thread < threads; thread++) {
        entryOffsets[thread + 1] = std::count(data + textOffsets[thread], data + textOffsets[thread + 1], '\n');
    }
    for (size_t thread = 0; thread < threads; thread++) {
        entryOffsets[thread + 1] += entryOffsets[thread];
    }
    size_t size = entryOffsets[threads];

    FILE *out = FileUtil::openAndDelete(binIndex.c_str(), "w");

    const size_t stageEntries = 65536;
    size_t dataSize = 0;
    size_t maxSeqLen = 0;
    DBKeyType lastKey = 0;
    bool sortedByOffset = true;
#pragma omp parallel for schedule(static, 1) num_threads(par.threads) reduction(+: dataSize) reduction(max: maxSeqLen, lastKey) reduction(&&: sortedByOffset)
    for (size_t thread = 0; thread < threads; thread++) {
        DBReader<DBKeyType>::Index *indexBuffer = new(std::nothrow) DBReader<DBKeyType>::Index[stageEntries];
        Util::checkAllocation(indexBuffer, "Can not allocate indexBuffer memory in openReaderWithMappedIndex");
        const char *cols[3];
        char *pos = data + textOffsets[thread];
        size_t prevOffset = 0;
        for (size_t written = entryOffsets[thread]; written < entryOffsets[thread + 1]; ) {
            size_t chunk = std::min(stageEntries, entryOffsets[thread + 1] - written);
            for (size_t i = 0; i < chunk; i++) {
                Util::getWordsOfLine(pos, cols, 3);
                indexBuffer[i].id = Util::fast_atoi<DBKeyType>(cols[0]);
                indexBuffer[i].offset = Util::fast_atoi<size_t>(cols[1]);
                indexBuffer[i].length = Util::fast_atoi<size_t>(cols[2]);
                lastKey = std::max(lastKey, indexBuffer[i].id);
                dataSize += indexBuffer[i].length;
                maxSeqLen = std::max(maxSeqLen, indexBuffer[i].length);
                sortedByOffset = sortedByOffset && indexBuffer[i].offset >= prevOffset;
                prevOffset = indexBuffer[i].offset;
                pos = Util::skipLine(pos);
            }
            FileUtil::pwriteAll(fileno(out), binIndex.c_str(), (const char *) indexBuffer, chunk * sizeof(DBReader<DBKeyType>::Index),
                                written * sizeof(DBReader<DBKeyType>::Index));
            written += chunk;
        }
        delete[] indexBuffer;
    }
    if (fclose(out) != 0) {
        Debug(Debug::ERROR) << "Cannot close binary index " << binIndex << "\n";
        EXIT(EXIT_FAILURE);
    }
    textIndex.close();

    if (indexMap.open(binIndex, MemoryMapped::WholeFile, MemoryMapped::SequentialScan) == false) {
        Debug(Debug::ERROR) << "Cannot map binary index " << binIndex << "\n";
        EXIT(EXIT_FAILURE);
    }
    FileUtil::remove(binIndex.c_str());
    // the threads do not compare the offsets at the share boundaries
    const DBReader<DBKeyType>::Index *index = (const DBReader<DBKeyType>::Index *) indexMap.getData();
    for (size_t thread = 1; thread < threads; thread++) {
        size_t id = entryOffsets[thread];
        sortedByOffset = sortedByOffset && (id == 0 || id == size || index[id].offset >= index[id - 1].offset);
    }

    DBReader<DBKeyType> *reader = new DBReader<DBKeyType>(
        (DBReader<DBKeyType>::Index *) indexMap.getData(), size, dataSize, lastKey,
        FileUtil::parseDbType(par.db1.c_str()), maxSeqLen, par.threads);
    reader->setDataFile(par.db1.c_str());
    reader->open(DBReader<DBKeyType>::NOSORT);
    reader->setSortedByOffset(sortedByOffset);
    return reader;
}

struct CompareMemberLengthAndId {
    bool operator()(const std::pair<size_t, size_t> &first, const std::pair<size_t, size_t> &second) const {
        return first.first > second.first || (first.first == second.first && first.second < second.second);
    }
};

struct CompareSeedMemberId {
    bool operator()(const SeedMember &first, const SeedMember &second) const {
        return first.memberId < second.memberId;
    }
};

int kmermatcher(int argc, const char **argv, const Command &command) {
    MMseqsMPI::init(argc, argv);
    MMseqsNode::init();

    Parameters &par = Parameters::getInstance();
    setLinearFilterDefault(&par);
    par.parseParameters(argc, argv, command, true, 0, MMseqsParameter::COMMAND_CLUSTLINEAR);

    MemoryMapped indexMap;
    const bool isLinfinity = DBReader<DBKeyType>::getExtendedDbtype(FileUtil::parseDbType(par.db1.c_str())) & Parameters::DBTYPE_EXTENDED_LINFINITY;
    DBReader<DBKeyType> *seqDbrPtr;
    if (isLinfinity) {
        seqDbrPtr = new DBReader<DBKeyType>(par.db1.c_str(), par.db1Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_LINFINITY);
        seqDbrPtr->open(DBReader<DBKeyType>::NOSORT);
    } else {
        seqDbrPtr = openReaderWithMappedIndex(par, indexMap,
                                              par.db2 + "_index_" + SSTR(MMseqsMPI::rank));
    }
    DBReader<DBKeyType> &seqDbr = *seqDbrPtr;
    if (isLinfinity == false && seqDbr.isSortedByOffset()) {
        seqDbr.setSequentialAdvice();
    }
    int querySeqType = seqDbr.getDbtype();

    size_t aminoAcidDBSize = seqDbr.getAminoAcidDBSize();
    if (isLinfinity) {
        // residues of clusthashfast representatives only
        const DBReader<DBKeyType>::Index *index = seqDbr.getIndex();
        aminoAcidDBSize = 0;
        for (size_t range = 0; range < seqDbr.getIndexSize(); range++) {
            aminoAcidDBSize += seqDbr.getRangeRepresentativeCount(range) * (index[range].length - 2);
        }
    }
    bool autoKmerSize = (par.kmerSize == 0);
    setKmerLengthAndAlphabet(par, aminoAcidDBSize, querySeqType);
    if (autoKmerSize && par.linclustVersion == Parameters::LINCLUST_VERSION2
        && Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES) == false
        && par.seqIdThr < 0.5) {
        par.alphabetSize = 11;
    }
    if (isLinfinity) {
        Debug(Debug::INFO) << "K-mer length " << par.kmerSize
                           << ", alphabet size " << ((Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES))
                                                     ? par.alphabetSize.values.nucleotide()
                                                     : par.alphabetSize.values.aminoacid())
                           << ", k-mers per sequence " << par.kmersPerSequence << "\n";
    } else {
        std::vector<MMseqsParameter *> *params = command.params;
        par.printParameters(command.cmd, argc, argv, *params);
        if (par.s3Tmp.empty() == false) {
            Debug(Debug::WARNING) << "--s3-tmp is ignored without a linfinity database (--createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << ")\n";
        }
    }
    Debug(Debug::INFO) << "Database size: " << seqDbr.getSize() << " type: " << seqDbr.getDbTypeName() << "\n";

    
    if (par.includeCountTable || par.includeAdjacency) {
        par.needWriteBuffer = true;
        par.useParallelism = true;
    } else {
        // if user turns on parallelism, it lead to using writebuffer with extra memory usage
        // linclust 1 setting: useParallelism = false
        par.needWriteBuffer = par.useParallelism;
    }

    if (par.linclustVersion == 1) {
        par.needWriteBuffer = false;
        par.includeCountTable = false;
        par.includeAdjacency = false;
        par.adjIteration = 0;
        par.countTableIteration = 0;
    } else if (par.linclustVersion == 2){
        if (par.includeAdjacency && par.adjIteration == 0) {
            Debug(Debug::ERROR) << "Adjacent Iteration must be greater than 0 when include Adjacent is true\n";
            EXIT(EXIT_FAILURE);
        }
        if (par.includeCountTable && par.countTableIteration == 0) {
            Debug(Debug::ERROR) << "CountTable Iteration must be greater than 0 when include CountTable is true\n";
            EXIT(EXIT_FAILURE);
        }
    }
    
    if (isLinfinity) {
        if (par.includeCountTable && par.PARAM_INCLUDE_COUNTTABLE.wasSet && MMseqsNode::isMaster()) {
            Debug(Debug::WARNING) << "--include-count-table cannot be combined with linfinity databases (--createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << ")\n";
            Debug(Debug::WARNING) << "We recompute with --include-count-table 0\n";
        }
        par.includeCountTable = false;
        par.countTableIteration = 0;
        par.kmerPosFilter = false;
        if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES) && par.kmerSize > 31) {
            Debug(Debug::ERROR) << "The k-mer size " << par.kmerSize << " is not valid for nucleotide linfinity databases, use -k 31 or less\n";
            EXIT(EXIT_FAILURE);
        }
        // amino acid linfinity k-mer matches have no diagonal
        if (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES) == false) {
            par.diagonalMode = Parameters::DIAGONAL_MODE_UNGAPPED;
        }
    } else if (par.linclustVersion != Parameters::LINCLUST_VERSION2
               || (Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_AMINO_ACIDS) == false && Parameters::isEqualDbtype(querySeqType, Parameters::DBTYPE_NUCLEOTIDES) == false)) {
        // linclust 1 and profiles need k-mer diagonals
        par.diagonalMode = Parameters::DIAGONAL_MODE_KMER;
    }

    const bool withoutDiagonal = par.diagonalMode != Parameters::DIAGONAL_MODE_KMER;
    if (withoutDiagonal) {
        if (par.includeOnlyExtendable && par.PARAM_INCLUDE_ONLY_EXTENDABLE.wasSet && MMseqsNode::isMaster()) {
            Debug(Debug::WARNING) << "--include-only-extendable cannot be combined with --linclust-version 2 or linfinity databases\n";
            Debug(Debug::WARNING) << "We recompute with --include-only-extendable 0\n";
        }
        par.includeOnlyExtendable = false;
        if (par.PARAM_WEIGHT_FILE.wasSet && MMseqsNode::isMaster()) {
            Debug(Debug::WARNING) << "--weights cannot be combined with --linclust-version 2 or linfinity databases and is ignored\n";
        }
        par.needWriteBuffer = false;
    }

    // seed members have no k-mer positions
    if (par.filterCluDBFile.empty() == false && withoutDiagonal && isLinfinity == false) {
        DBReader<DBKeyType> cluSeqDbr(par.filterSeqDBFile.c_str(), (par.filterSeqDBFile + ".index").c_str(), par.threads,
                                      DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        cluSeqDbr.open(DBReader<DBKeyType>::NOSORT);
        DBReader<DBKeyType> cluDbr(par.filterCluDBFile.c_str(), (par.filterCluDBFile + ".index").c_str(), par.threads,
                                   DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        cluDbr.open(DBReader<DBKeyType>::NOSORT);
        const size_t seedMembersPerRep = static_cast<size_t>(par.seedMembersPerRep);
        std::vector<size_t> threadSeedMemberOffsets(par.threads + 1, 0);
#pragma omp parallel num_threads(par.threads)
        {
            unsigned int thread_idx = 0;
#ifdef OPENMP
            thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
            char buffer[1024];
            std::vector<std::pair<size_t, size_t> > members;
            std::vector<SeedMember> threadSeedMembers;
#pragma omp for schedule(dynamic, 1000)
            for (size_t i = 0; i < cluDbr.getSize(); i++) {
                DBKeyType repKey = cluDbr.getDbKey(i);
                members.clear();
                for (char *data = cluDbr.getData(i, thread_idx); *data != '\0'; data = Util::skipLine(data)) {
                    Util::parseKey(data, buffer);
                    DBKeyType key = Util::fast_atoi<DBKeyType>(buffer);
                    if (key != repKey) {
                        size_t id = cluSeqDbr.getId(key);
                        members.emplace_back(cluSeqDbr.getSeqLen(id), id);
                    }
                }
                size_t repLen = cluSeqDbr.getSeqLen(cluSeqDbr.getId(repKey));
                // longest first, then smaller id
                size_t memberCount = Util::pickSeedMembers(members, seedMembersPerRep, CompareMemberLengthAndId());
                for (size_t m = 0; m < memberCount; m++) {
                    SeedMember seedMember;
                    seedMember.memberId = members[m].second;
                    seedMember.repKey = repKey;
                    seedMember.repLen = repLen;
                    seedMember.seqData = NULL;
                    seedMember.seqLen = members[m].first;
                    threadSeedMembers.push_back(seedMember);
                }
            }
            threadSeedMemberOffsets[thread_idx + 1] = threadSeedMembers.size();
#pragma omp barrier
#pragma omp single
            {
                for (int thread = 0; thread < par.threads; thread++) {
                    threadSeedMemberOffsets[thread + 1] += threadSeedMemberOffsets[thread];
                }
                seedMembers.resize(threadSeedMemberOffsets[par.threads]);
            }
            std::copy(threadSeedMembers.begin(), threadSeedMembers.end(), seedMembers.begin() + threadSeedMemberOffsets[thread_idx]);
        }

        size_t seedMemberCount = seedMembers.size();
        cluDbr.close();

        // read members in file order
        SORT_PARALLEL(seedMembers.begin(), seedMembers.end(), CompareSeedMemberId());
        for (size_t i = 0; i < seedMemberCount; i++) {
            seedMemberDataSize += seedMembers[i].seqLen;
        }
        size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
        size_t seedMemberMemory = seedMembers.capacity() * sizeof(SeedMember) + seedMemberDataSize;
        if (seedMemberMemory >= memoryLimit) {
            Debug(Debug::ERROR) << "Not enough memory to run the kmermatcher. Memory limit: " << memoryLimit
                                << " bytes, the cluster members adding k-mers need: " << seedMemberMemory << " bytes.\n"
                                << "Raise --split-memory-limit or lower --seed-member-per-rep.\n";
            EXIT(EXIT_FAILURE);
        }
        seedMemberData = new(std::nothrow) char[seedMemberDataSize];
        Util::checkAllocation(seedMemberData, "Can not allocate seedMemberData memory in kmermatcher");
        char *seqData = seedMemberData;
        for (size_t i = 0; i < seedMemberCount; i++) {
            seedMembers[i].seqData = seqData;
            seqData += seedMembers[i].seqLen;
        }
        if (cluSeqDbr.hasPlainEntries()) {
            cluSeqDbr.openBatchReader();
        }
        std::vector<DBKeyType> memberIds;
        for (size_t windowBegin = 0, windowEnd = 0; windowBegin < seedMemberCount; windowBegin = windowEnd) {
            memberIds.clear();
            for (size_t windowSize = 0; windowEnd < seedMemberCount && windowSize < BatchReader::MAX_INFLIGHT_READ_SIZE; windowEnd++) {
                memberIds.push_back(seedMembers[windowEnd].memberId);
                // page alignment adds up to two pages per entry
                windowSize += seedMembers[windowEnd].seqLen + 2 + 2 * Util::getPageSize();
            }
            cluSeqDbr.loadData(memberIds);
#pragma omp parallel num_threads(par.threads)
            {
                unsigned int thread_idx = 0;
#ifdef OPENMP
                thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
#pragma omp for schedule(static)
                for (size_t i = windowBegin; i < windowEnd; i++) {
                    memcpy((char *) seedMembers[i].seqData, cluSeqDbr.getData(seedMembers[i].memberId, thread_idx), seedMembers[i].seqLen);
                }
            }
        }
        cluSeqDbr.close();
    }

    if (seqDbr.getMaxSeqLen() < SHRT_MAX) {
        kmermatcherByAdjacency<short, unsigned short>(par, seqDbr);
    }
    else if (seqDbr.getMaxSeqLen() < USHRT_MAX) {
        kmermatcherByAdjacency<int, unsigned short>(par, seqDbr);
    }
    else {
        kmermatcherByAdjacency<int, int>(par, seqDbr);
    }

    delete[] seedMemberData;
    seqDbr.close();
    delete seqDbrPtr;
    indexMap.close();

    return EXIT_SUCCESS;
}

template <int TYPE, typename T, typename KmerPositionType>
void writeKmerMatcherResult(DBWriter & dbw,
                            KmerPositionType *hashSeqPair, size_t totalKmers,
                            std::vector<char> &repSequence, size_t threads) {
    std::vector<size_t> threadOffsets;
    size_t splitSize = totalKmers/threads;
    threadOffsets.push_back(0);
    for(size_t thread = 1; thread < threads; thread++){
        size_t kmer = hashSeqPair[thread*splitSize].getKmer();
        size_t repSeqId = static_cast<size_t>(kmer);
        repSeqId=BIT_SET(repSeqId, 63);
        bool wasSet = false;
        for(size_t pos = thread*splitSize; pos < totalKmers; pos++){
            size_t currSeqId = hashSeqPair[pos].getKmer();
            currSeqId=BIT_SET(currSeqId, 63);
            if(repSeqId != currSeqId){
                wasSet = true;
                threadOffsets.push_back(pos);
                break;
            }
        }
        if(wasSet == false){
            threadOffsets.push_back(totalKmers - 1 );
        }
    }
    threadOffsets.push_back(totalKmers);
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for(size_t thread = 0; thread < threads; thread++){
        std::string prefResultsOutString;
        prefResultsOutString.reserve(100000000);
        char buffer[100];
        size_t lastTargetId = SIZE_T_MAX;
        unsigned int writeSets = 0;
        size_t kmerPos=0;
        size_t repSeqId = SIZE_T_MAX;
        for(kmerPos = threadOffsets[thread]; kmerPos < threadOffsets[thread+1] && hashSeqPair[kmerPos].getKmer() != SIZE_T_MAX; kmerPos++){
            size_t currKmer = hashSeqPair[kmerPos].getKmer();
            int reverMask = 0;
            if(TYPE == Parameters::DBTYPE_NUCLEOTIDES){
                reverMask  = BIT_CHECK(currKmer, 63)==false;
                currKmer = BIT_CLEAR(currKmer, 63);
            }
            if(repSeqId != currKmer) {
                if (writeSets > 0) {
                    repSequence[repSeqId] = true;
                    dbw.writeData(prefResultsOutString.c_str(), prefResultsOutString.length(), repSeqId, thread);
                }else{
                    if(repSeqId != SIZE_T_MAX) {
                        repSequence[repSeqId] = false;
                    }
                }
                lastTargetId = SIZE_T_MAX;
                prefResultsOutString.clear();
                repSeqId = currKmer;
                hit_t h;
                h.seqId = repSeqId;
                h.prefScore = 0;
                h.diagonal = 0;
                int len = QueryMatcher::prefilterHitToBuffer(buffer, h);
                prefResultsOutString.append(buffer, len);
            }
            DBKeyType targetId = hashSeqPair[kmerPos].getId();
            T diagonal = static_cast<T>(hashSeqPair[kmerPos].getPos());
            size_t kmerOffset = 0;
            T prevDiagonal = diagonal;
            size_t maxDiagonal = 0;
            size_t diagonalCnt = 0;
            size_t topScore =0;
            int bestReverMask = reverMask;
            while(lastTargetId != targetId
                  && kmerPos+kmerOffset < threadOffsets[thread+1]
                  && (TYPE == Parameters::DBTYPE_NUCLEOTIDES
                          ? BIT_CLEAR(hashSeqPair[kmerPos+kmerOffset].getKmer(), 63)
                          : hashSeqPair[kmerPos+kmerOffset].getKmer()) == repSeqId
                  && hashSeqPair[kmerPos+kmerOffset].getId() == targetId){
                if(prevDiagonal == static_cast<T>(hashSeqPair[kmerPos+kmerOffset].getPos())){
                    diagonalCnt++;
                }else{
                    diagonalCnt = 1;
                }
                if(diagonalCnt >= maxDiagonal){
                    diagonal = static_cast<T>(hashSeqPair[kmerPos+kmerOffset].getPos());
                    maxDiagonal = diagonalCnt;
                    if(TYPE == Parameters::DBTYPE_NUCLEOTIDES){
                        bestReverMask = BIT_CHECK(hashSeqPair[kmerPos+kmerOffset].getKmer(), 63) == false;
                    }
                }
                prevDiagonal = static_cast<T>(hashSeqPair[kmerPos+kmerOffset].getPos());
                kmerOffset++;
                topScore++;
            }
            if(targetId != repSeqId && lastTargetId != targetId ){
                ;
            }else{
                lastTargetId = targetId;
                continue;
            }
            hit_t h;
            h.seqId = targetId;
            h.prefScore = (bestReverMask) ? -topScore : topScore;
            h.diagonal = diagonal;
            int len = QueryMatcher::prefilterHitToBuffer(buffer, h);
            prefResultsOutString.append(buffer, len);
            lastTargetId = targetId;
            writeSets++;
        }
        if (writeSets > 0) {
            repSequence[repSeqId] = true;
            dbw.writeData(prefResultsOutString.c_str(), prefResultsOutString.length(), repSeqId, thread);
        }else{
            if(repSeqId != SIZE_T_MAX) {
                repSequence[repSeqId] = false;
            }
        }
    }
}

template <int TYPE, typename T, typename posType>
static bool queueNextEntryStreaming(KmerPositionQueue<posType> &queue, int file, size_t &offsetPos,
                                    T *entries, size_t entrySize, DBKeyType &repSeqId, DBKeyType &) {
    while (offsetPos < entrySize) {
        if (entries[offsetPos].seqId == DB_KEY_INVALID) {
            repSeqId = DB_KEY_INVALID;
            offsetPos++;
            continue;
        }
        if (repSeqId == DB_KEY_INVALID) {
            repSeqId = entries[offsetPos].seqId;
            offsetPos++;
            continue;
        }
        if(TYPE == Parameters::DBTYPE_NUCLEOTIDES){
            queue.push(FileKmerPosition<posType>(repSeqId, entries[offsetPos].seqId, entries[offsetPos].diagonal,
                                        entries[offsetPos].score, entries[offsetPos].getRev(), file));
        }else{
            queue.push(FileKmerPosition<posType>(repSeqId, entries[offsetPos].seqId, entries[offsetPos].diagonal,
                                        entries[offsetPos].score, file));
        }
        offsetPos++;
        return true;
    }
    return false;
}

template <int TYPE, typename posType>
static bool queueNextEntryStreaming(KmerPositionQueue<posType> &queue, int file, size_t &offsetPos,
                                    char *entries, size_t entrySize, DBKeyType &repSeqId, DBKeyType &targetId) {
    const char *data = entries + offsetPos;
    const char *dataEnd = entries + entrySize;
    while (data < dataEnd) {
        if (targetId == DB_KEY_INVALID) {
            repSeqId += static_cast<DBKeyType>(Util::getVarint(data));
        }
        targetId += static_cast<DBKeyType>(Util::getVarint(data));
        unsigned char score = static_cast<unsigned char>(*data++);
        if (score == 0) {
            targetId = DB_KEY_INVALID;
            continue;
        }
        char reverse = (TYPE == Parameters::DBTYPE_NUCLEOTIDES) ? *data++ : 0;
        queue.push(FileKmerPosition<posType>(repSeqId, targetId, 0, score, reverse, file));
        offsetPos = data - entries;
        return true;
    }
    offsetPos = entrySize;
    return false;
}

template <int TYPE, typename T, typename posType>
void mergeKmerFilesAndOutput(DBWriter &dbw,
                             std::vector<std::string> tmpFiles,
                             std::vector<char> &repSequence,
                             int numThreads, int maxIter, bool hasStrandMask) {
    Debug(Debug::INFO) << "Merge splits ... ";
    Timer timer;

    std::vector<std::vector<std::string>> threadedFiles;
    threadedFiles.resize(numThreads);

    for (int threadIdx = 0; threadIdx < numThreads; threadIdx++) {
        for (int iter = 0; iter < maxIter; iter++) {
            for (size_t i = 0; i < tmpFiles.size(); ++i) {
                std::string splitFileName = tmpFiles[i] + "_iter_" + std::to_string(iter) + "_thread_" + std::to_string(threadIdx);
                if (FileUtil::fileExists(splitFileName.c_str())) {
                    threadedFiles[threadIdx].push_back(splitFileName);
                }
            }
        }
    }

#pragma omp parallel for num_threads(numThreads)
    for (int threadIdx = 0; threadIdx < numThreads; threadIdx++) {
        const int fileCnt = threadedFiles[threadIdx].size();
        if (fileCnt == 0) {
            continue;
        }

        T **entries        = new T *[fileCnt];
        size_t *entrySizes = new size_t[fileCnt];
        size_t *offsetPos  = new size_t[fileCnt];
        size_t *dataSizes  = new size_t[fileCnt];
        DBKeyType *repSeqIds = new DBKeyType[fileCnt];
        DBKeyType *targetIds = new DBKeyType[fileCnt];

        for (size_t file = 0; file < threadedFiles[threadIdx].size(); file++) {
            FILE *dataFile = FileUtil::openFileOrDie(threadedFiles[threadIdx][file].c_str(), "r", true);
            size_t dataSize = 0;
            struct stat sb;

            if (fstat(fileno(dataFile), &sb) == 0 && sb.st_size > 0) {
                entries[file] = (T *)FileUtil::mmapFile(dataFile, &dataSize);
                Util::madviseLogged(entries[file], dataSize, POSIX_MADV_SEQUENTIAL,
                                    threadedFiles[threadIdx][file].c_str());
            } else {
                entries[file] = nullptr;
                dataSize = 0;
            }
            if (fclose(dataFile) != 0) {
                Debug(Debug::ERROR) << "Cannot close file " << threadedFiles[threadIdx][file] << "\n";
                EXIT(EXIT_FAILURE);
            }

            dataSizes[file]  = dataSize;
            entrySizes[file] = dataSize / sizeof(T);
            offsetPos[file]  = 0;
            repSeqIds[file]  = DB_KEY_INVALID;
            targetIds[file]  = DB_KEY_INVALID;
        }

        KmerPositionQueue<posType> queue;
        for (int file = 0; file < fileCnt; file++) {
            queueNextEntryStreaming<TYPE>(queue, file, offsetPos[file], entries[file], entrySizes[file], repSeqIds[file], targetIds[file]);
        }

        std::string prefResultsOutString;
        prefResultsOutString.reserve(100000000);
        char buffer[1024];
        bool hasRepSeq = (repSequence.size() > 0);
        DBKeyType currRepSeq = DB_KEY_INVALID;
        // entries of one hit in diagonal order
        std::vector<FileKmerPosition<posType>> hitEntries;

        const auto flushHit = [&]() {
            if (hitEntries.empty()) {
                return;
            }
            int bestDiagonalScore = 0;
            posType bestDiagonal = 0;
            bool bestIsReverse = false;
            unsigned int strandMask = 0;
            int topScore = 0;
            for (size_t i = 0; i < hitEntries.size();) {
                posType diagonal = hitEntries[i].pos;
                int diagonalScore = 0;
                int reverseScore = 0;
                for (; i < hitEntries.size() && hitEntries[i].pos == diagonal; i++) {
                    diagonalScore += hitEntries[i].score;
                    reverseScore += (hitEntries[i].reverse != 0) ? hitEntries[i].score : 0;
                    strandMask |= hitEntries[i].reverse;
                }
                topScore += diagonalScore;
                if (diagonalScore >= bestDiagonalScore) {
                    bestDiagonalScore = diagonalScore;
                    bestDiagonal = diagonal;
                    bestIsReverse = (2 * reverseScore > diagonalScore);
                }
            }
            hit_t h;
            h.seqId = hitEntries[0].id;
            h.diagonal = bestDiagonal;
            appendStrandHits(prefResultsOutString, h, topScore, hasStrandMask ? strandMask : (bestIsReverse ? REVERSE_STRAND : FORWARD_STRAND));
            hitEntries.clear();
        };

        const auto flushRepSeq = [&]() {
            if(currRepSeq == DB_KEY_INVALID){
                return;
            }
            flushHit();
            dbw.writeData(prefResultsOutString.c_str(), prefResultsOutString.length(), currRepSeq, threadIdx);
            if (hasRepSeq) {
                repSequence[currRepSeq] = true;
            }
            prefResultsOutString.clear();
        };

        const auto startRepSeq = [&](DBKeyType repSeq) {
            flushRepSeq();
            currRepSeq = repSeq;
            if (hasRepSeq) {
                hit_t h;
                h.seqId = currRepSeq;
                h.prefScore = 0;
                h.diagonal = 0;
                int len = QueryMatcher::prefilterHitToBuffer(buffer, h);
                prefResultsOutString.append(buffer, len);
            }
        };

        while (queue.empty() == false) {
            FileKmerPosition<posType> res = queue.top();
            queue.pop();

            if (currRepSeq != res.repSeq) {
                startRepSeq(res.repSeq);
            }

            bool hitIsRepSeq = (currRepSeq == res.id);
            if (hitIsRepSeq) {
                queueNextEntryStreaming<TYPE>(queue, res.file, offsetPos[res.file],
                                              entries[res.file], entrySizes[res.file], repSeqIds[res.file], targetIds[res.file]);
                continue;
            }

            if (hitEntries.empty() == false && hitEntries[0].id != res.id) {
                flushHit();
            }
            hitEntries.push_back(res);

            queueNextEntryStreaming<TYPE>(queue, res.file, offsetPos[res.file],
                                          entries[res.file], entrySizes[res.file], repSeqIds[res.file], targetIds[res.file]);
        }

        if(currRepSeq != DB_KEY_INVALID){
            flushRepSeq();
        }

        for (size_t file = 0; file < threadedFiles[threadIdx].size(); file++) {
            if (dataSizes[file] > 0 && munmap((void *)entries[file], dataSizes[file]) < 0) {
                Debug(Debug::ERROR) << "Failed to munmap memory dataSize=" << dataSizes[file] << "\n";
                EXIT(EXIT_FAILURE);
            }
        }

        delete[] dataSizes;
        delete[] offsetPos;
        delete[] entries;
        delete[] entrySizes;
        delete[] repSeqIds;
        delete[] targetIds;
    }

    for (int tid = 0; tid < numThreads; ++tid) {
        for (std::string file : threadedFiles[tid]) {
            FileUtil::remove(file.c_str());
        }
    }
    Debug(Debug::INFO) << timer.lap() << "\n";
}

template <int TYPE, typename T, typename posType, typename KmerPositionType>
void writeKmersToDisk(std::string tmpFile, KmerPositionType *hashSeqPair, size_t totalKmers,
                      int numThreads, std::vector<size_t> *threadQueryOffsets, int iteration) {
    const size_t BUFFER_SIZE = 2048;

#pragma omp parallel num_threads(numThreads)
    {
        int tid = 0;
#ifdef OPENMP
        tid = omp_get_thread_num();
#endif
        size_t startIdx, endIdx;

        if (threadQueryOffsets == nullptr) {
            startIdx = 0;
            endIdx = totalKmers;
        } else {
            startIdx = (*threadQueryOffsets)[tid];
            endIdx = (*threadQueryOffsets)[tid + 1];
        }
        
        std::string tmpFileThread = tmpFile + "_iter_" + std::to_string(iteration) + "_thread_" + std::to_string(tid);

        if (startIdx < endIdx && hashSeqPair[startIdx].getKmer() != SIZE_T_MAX) {
            FILE *filePtr = fopen(tmpFileThread.c_str(), "wb");
            if (filePtr == nullptr) {
                perror(tmpFileThread.c_str());
                EXIT(EXIT_FAILURE);
            }

            size_t repSeqId = SIZE_T_MAX;
            size_t lastTargetId = SIZE_T_MAX;
            posType lastDiagonal = 0;
            int diagonalScore = 0;
            unsigned int writeSets = 0;
            size_t bufferPos = 0;
            size_t elementCnt = 0;

            T writeBuffer[BUFFER_SIZE];
            T nullEntry;
            nullEntry.seqId = DB_KEY_INVALID;
            nullEntry.diagonal = 0;

            for (size_t kmerPos = startIdx; kmerPos < endIdx && hashSeqPair[kmerPos].getKmer() != SIZE_T_MAX; kmerPos++) {
                size_t currKmer = hashSeqPair[kmerPos].getKmer();
                if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                    currKmer = BIT_CLEAR(currKmer, 63);
                }

                if (repSeqId != currKmer) {
                    if (writeSets > 0 && elementCnt > 0) {
                        if (bufferPos > 0) {
                            fwrite(writeBuffer, sizeof(T), bufferPos, filePtr);
                        }
                        fwrite(&nullEntry, sizeof(T), 1, filePtr);
                    }
                    lastTargetId = SIZE_T_MAX;
                    bufferPos = 0;
                    elementCnt = 0;
                    repSeqId = currKmer;
                    writeBuffer[bufferPos].seqId = repSeqId;
                    writeBuffer[bufferPos].score = 0;
                    writeBuffer[bufferPos].diagonal = 0;
                    if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                        bool isReverse = (BIT_CHECK(hashSeqPair[kmerPos].getKmer(), 63) == false);
                        writeBuffer[bufferPos].setReverse(isReverse);
                    }
                    bufferPos++;
                }

                DBKeyType targetId = hashSeqPair[kmerPos].getId();
                posType diagonal = static_cast<posType>(hashSeqPair[kmerPos].getPos());
                int forward = 0;
                int reverse = 0;

                // one strand per entry, merged across splits
                do {
                    diagonalScore += (diagonalScore == 0 || (lastTargetId == targetId && lastDiagonal == diagonal));
                    lastTargetId = hashSeqPair[kmerPos].getId();
                    lastDiagonal = static_cast<posType>(hashSeqPair[kmerPos].getPos());
                    if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                        bool isReverse = (BIT_CHECK(hashSeqPair[kmerPos].getKmer(), 63) == false);
                        forward += (isReverse == false);
                        reverse += (isReverse == true);
                    }
                    kmerPos++;
                } while (diagonalScore < UCHAR_MAX &&
                        hashSeqPair[kmerPos].getKmer() == hashSeqPair[kmerPos - 1].getKmer() &&
                        targetId == hashSeqPair[kmerPos].getId() &&
                        static_cast<posType>(hashSeqPair[kmerPos].getPos()) == diagonal &&
                        kmerPos < endIdx && hashSeqPair[kmerPos].getKmer() != SIZE_T_MAX);
                kmerPos--;

                elementCnt++;
                writeBuffer[bufferPos].seqId = targetId;
                writeBuffer[bufferPos].score = diagonalScore;
                diagonalScore = 0;
                writeBuffer[bufferPos].diagonal = diagonal;
                if (TYPE == Parameters::DBTYPE_NUCLEOTIDES) {
                    bool isReverse = (reverse > forward) ? true : false;
                    writeBuffer[bufferPos].setReverse(isReverse);
                }
                bufferPos++;

                if (bufferPos >= BUFFER_SIZE) {
                    fwrite(writeBuffer, sizeof(T), bufferPos, filePtr);
                    bufferPos = 0;
                }
                lastTargetId = targetId;
                writeSets++;
            }

            if (writeSets > 0 && elementCnt > 0) {
                if (bufferPos > 0) {
                    fwrite(writeBuffer, sizeof(T), bufferPos, filePtr);
                }
                fwrite(&nullEntry, sizeof(T), 1, filePtr);
            }

            if (ferror(filePtr) != 0 || fclose(filePtr) != 0) {
                Debug(Debug::ERROR) << "Cannot write file " << tmpFileThread << ". Please check the free disk space\n";
                EXIT(EXIT_FAILURE);
            }
        }
    }
    
    std::string fileName = tmpFile + "_iter_" + std::to_string(iteration) + ".done";
    FILE *done = FileUtil::openFileOrDie(fileName.c_str(), "w", false);
    if (fclose(done) != 0) {
        Debug(Debug::ERROR) << "Cannot close file " << fileName << "\n";
        EXIT(EXIT_FAILURE);
    }
}

void setKmerLengthAndAlphabet(Parameters &parameters, size_t aaDbSize, int seqTyp) {
    if(Parameters::isEqualDbtype(seqTyp, Parameters::DBTYPE_NUCLEOTIDES)){
        if(parameters.kmerSize == 0) {
            parameters.kmerSize = std::max(17, static_cast<int>(log(static_cast<float>(aaDbSize))/log(4)));
            parameters.spacedKmerPattern = "";
            parameters.alphabetSize = 5;
        }
        if(parameters.kmersPerSequence == 0){
            parameters.kmersPerSequence = 60;
        }
    }else{
        if(parameters.kmerSize == 0){
            if((parameters.seqIdThr+0.001)>=0.99){
                parameters.kmerSize = 14;
                parameters.alphabetSize = 21;
            }else if((parameters.seqIdThr+0.001)>=0.9){
                parameters.kmerSize = 14;
                parameters.alphabetSize = 13;
            }else{
                parameters.kmerSize = std::max(10, static_cast<int>(log(static_cast<float>(aaDbSize))/log(8.7)));
                parameters.alphabetSize = 13;
            }
            parameters.spacedKmerPattern = "";
        }
        if(parameters.kmersPerSequence == 0){
            parameters.kmersPerSequence = 20;
        }
    }
}

template std::pair<size_t, size_t> fillKmerPositionArray<0, short, false, short>(KmerPosition<short, false> *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<1, short, false, short>(KmerPosition<short, false> *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<2, short, false, short>(KmerPosition<short, false> *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, bool);

template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, short, true, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, short, false, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, int, true, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, int, false, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, int, true, int, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_AMINO_ACIDS, int, false, int, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, short, true, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, short, false, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, int, true, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, int, false, unsigned short, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, int, true, int, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);
template std::pair<size_t, size_t> fillKmerPositionArray<Parameters::DBTYPE_NUCLEOTIDES, int, false, int, PackedKmerPosition>(PackedKmerPosition *, size_t, DBReader<DBKeyType> &, Parameters &, BaseMatrix *, bool, size_t, size_t, size_t *, const std::vector<size_t> &, const KmerSource &, bool);

template KmerPosition<short, false> *initKmerPositionMemory(size_t size);
template size_t computeMemoryNeededLinearfilter<short, false, short>(size_t totalKmer);
template std::vector<std::pair<size_t, size_t>> setupKmerSplits<short, false, short>(Parameters &, BaseMatrix *, DBReader<DBKeyType> &, size_t, size_t, size_t, size_t *);
template void writeKmersToDisk<Parameters::DBTYPE_NUCLEOTIDES, KmerEntryRev<short>, short>(std::string, KmerPosition<short, false> *, size_t, int, std::vector<size_t> *, int);
template void writeKmersToDisk<Parameters::DBTYPE_AMINO_ACIDS, KmerEntry<short>, short>(std::string, KmerPosition<short, false> *, size_t, int, std::vector<size_t> *, int);
template void mergeKmerFilesAndOutput<Parameters::DBTYPE_NUCLEOTIDES, KmerEntryRev<short>, short>(DBWriter &, std::vector<std::string>, std::vector<char> &, int, int, bool);
template void mergeKmerFilesAndOutput<Parameters::DBTYPE_AMINO_ACIDS, KmerEntry<short>, short>(DBWriter &, std::vector<std::string>, std::vector<char> &, int, int, bool);

#undef SIZE_T_MAX

