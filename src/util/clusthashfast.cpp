#include "DBReader.h"
#include "DBWriter.h"
#include "Debug.h"
#include "DistanceCalculator.h"
#include "FastSort.h"
#include "FileUtil.h"
#include "MMseqsNode.h"
#include "Orf.h"
#include "Parameters.h"
#include "ReducedMatrix.h"
#include "SubstitutionMatrix.h"
#include "Util.h"
#include "itoa.h"

#include <algorithm>

#ifdef OPENMP
#include <omp.h>
#endif

struct HashRecord {
    uint64_t hash;
    DBKeyType id;

    bool operator<(const HashRecord &other) const {
        return hash < other.hash || (hash == other.hash && id < other.id);
    }
};

static const char *getSequence(DBReader<DBKeyType> &reader, size_t id, unsigned int thread_idx, bool hasPlainEntries, size_t &seqLen) {
    const char *data = reader.getData(id, thread_idx);
    if (hasPlainEntries) {
        seqLen = reader.getSeqLen(id);
        return data;
    }
    seqLen = strlen(data);
    if (seqLen > 0 && data[seqLen - 1] == '\n') {
        seqLen--;
    }
    return data;
}

static size_t findRep(const char **repSeqs, const size_t *repLens, size_t repCount, const char *seq, size_t seqLen, float seqIdThr) {
    for (size_t i = 0; i < repCount; i++) {
        if (repLens[i] != seqLen) {
            continue;
        }
        unsigned int distance = DistanceCalculator::computeInverseHammingDistance(repSeqs[i], seq, seqLen);
        if (static_cast<float>(distance) / static_cast<float>(seqLen) >= seqIdThr) {
            return i;
        }
    }
    return repCount;
}

static void clusterGroup(DBReader<DBKeyType> &reader, HashRecord *group, size_t size, float seqIdThr, bool hasPlainEntries,
                         std::vector<size_t> &unassigned, unsigned int thread_idx, int threads) {
    unassigned.resize(size);
    for (size_t i = 0; i < size; i++) {
        unassigned[i] = i;
    }
    DBKeyType repIds[64];
    const char *repSeqs[64];
    size_t repLens[64];
    std::vector<std::string> repCopies(hasPlainEntries ? 0 : 64);
    while (unassigned.empty() == false) {
        size_t candidates = std::min(unassigned.size(), static_cast<size_t>(64));
        size_t repCount = 0;
        for (size_t i = 0; i < candidates; i++) {
            size_t seqLen;
            const char *seq = getSequence(reader, group[unassigned[i]].id, thread_idx, hasPlainEntries, seqLen);
            size_t rep = findRep(repSeqs, repLens, repCount, seq, seqLen, seqIdThr);
            if (rep == repCount) {
                if (hasPlainEntries == false) {
                    repCopies[rep].assign(seq, seqLen);
                    seq = repCopies[rep].c_str();
                }
                repIds[rep] = group[unassigned[i]].id;
                repSeqs[rep] = seq;
                repLens[rep] = seqLen;
                repCount++;
            }
            group[unassigned[i]].hash = repIds[rep];
        }
        if (candidates == unassigned.size()) {
            break;
        }
#pragma omp parallel num_threads(threads)
        {
            unsigned int thrIdx = thread_idx;
#ifdef OPENMP
            if (threads > 1) {
                thrIdx = static_cast<unsigned int>(omp_get_thread_num());
            }
#endif
#pragma omp for schedule(dynamic, 100)
            for (size_t i = candidates; i < unassigned.size(); i++) {
                size_t seqLen;
                const char *seq = getSequence(reader, group[unassigned[i]].id, thrIdx, hasPlainEntries, seqLen);
                size_t rep = findRep(repSeqs, repLens, repCount, seq, seqLen, seqIdThr);
                if (rep < repCount) {
                    group[unassigned[i]].hash = repIds[rep];
                    unassigned[i] = SIZE_MAX;
                }
            }
        }
        unassigned.erase(std::remove(unassigned.begin() + candidates, unassigned.end(), SIZE_MAX), unassigned.end());
        unassigned.erase(unassigned.begin(), unassigned.begin() + candidates);
    }
}

int clusthashfast(int argc, const char **argv, const Command &command) {
    MMseqsNode::init();
    Parameters &par = Parameters::getInstance();
    par.alphabetSize = MultiParam<NuclAA<int>>(NuclAA<int>(Parameters::CLUST_HASH_DEFAULT_ALPH_SIZE, 5));
    par.seqIdThr = static_cast<float>(Parameters::CLUST_HASH_DEFAULT_MIN_SEQ_ID) / 100.0f;
    par.parseParameters(argc, argv, command, true, 0, 0);

    DBReader<DBKeyType> reader(par.db1.c_str(), par.db1Index.c_str(), par.threads,
                               DBReader<DBKeyType>::USE_DATA | DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_LINFINITY);
    reader.open(DBReader<DBKeyType>::NOSORT);
    const bool isLinfinity = DBReader<DBKeyType>::getExtendedDbtype(reader.getDbtype()) & Parameters::DBTYPE_EXTENDED_LINFINITY;
    const bool isNucl = Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_NUCLEOTIDES);
    if (isNucl == false && Parameters::isEqualDbtype(reader.getDbtype(), Parameters::DBTYPE_AMINO_ACIDS) == false) {
        Debug(Debug::ERROR) << "Only amino acid and nucleotide databases are supported\n";
        EXIT(EXIT_FAILURE);
    }
    if (isLinfinity && par.compressed) {
        Debug(Debug::WARNING) << "Compressed clusterings of linfinity databases are not supported\n";
        Debug(Debug::WARNING) << "Continuing with --compressed 0\n";
        par.compressed = 0;
    }
    const bool hasPlainEntries = reader.hasPlainEntries();
    const size_t threads = static_cast<size_t>(par.threads);
    size_t firstKey = 0;
    size_t keyCount = reader.getSize();
    if (isLinfinity) {
        std::vector<size_t> fileKeyOffsets = reader.getFileKeyOffsets(MMseqsNode::nodeCount);
        firstKey = fileKeyOffsets[MMseqsNode::rank];
        keyCount = fileKeyOffsets[MMseqsNode::rank + 1] - firstKey;
    }

    BaseMatrix *subMat = NULL;
    if (isNucl == false) {
        SubstitutionMatrix sMat(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, -0.2);
        subMat = new ReducedMatrix(sMat.probMatrix, sMat.subMatrixPseudoCounts, sMat.aa2num, sMat.num2aa, sMat.alphabetSize, par.alphabetSize.values.aminoacid(), 2.0);
    }
    char seqIdText[32];
    snprintf(seqIdText, sizeof(seqIdText), "%.3f", par.seqIdThr);
    Debug(Debug::INFO) << "Clustering sequences of the same length and the same hash in a "
                       << (isNucl ? par.alphabetSize.values.nucleotide() : par.alphabetSize.values.aminoacid()) << " letter alphabet at " << seqIdText << " sequence identity\n";

    // 76 bytes of output per key
    const size_t memoryLimit = Util::computeMemory(par.splitMemoryLimit);
    const size_t outputKeys = std::min(keyCount, std::max(threads << 20, memoryLimit / 16 / 76));
    const size_t writeSize = isLinfinity ? std::max(std::min(keyCount, threads << 20) * 76, static_cast<size_t>(1) << 20) : 0;
    if (keyCount / 8 + outputKeys * 76 + writeSize >= memoryLimit) {
        Debug(Debug::ERROR) << "Not enough memory to run clusthashfast on " << keyCount << " sequences. Increase --split-memory-limit\n";
        EXIT(EXIT_FAILURE);
    }
    const size_t splitMemory = static_cast<size_t>(0.95 * static_cast<double>(memoryLimit - keyCount / 8 - outputKeys * 76 - writeSize));
    const size_t pageSize = Util::getPageSize();

    std::vector<size_t> splitKeyOffsets(1, firstKey);
    std::vector<char> isWholeSplit;
    if (isLinfinity) {
        DBReader<DBKeyType>::Index *index = reader.getIndex();
        size_t splitSize = 0;
        size_t splitKeys = 0;
        for (size_t range = 0; range < reader.getIndexSize(); range++) {
            if (reader.getRangeDataFile(range) != MMseqsNode::rank) {
                continue;
            }
            size_t rangeKeys = reader.getRangeEndId(range) - index[range].id;
            size_t rangeSize = rangeKeys * index[range].length;
            bool isWhole = rangeSize + rangeKeys * sizeof(HashRecord) <= splitMemory;
            if (splitKeys > 0 && (isWhole == false || splitSize + rangeSize + 2 * pageSize > splitMemory / 3
                                 || (splitKeys + rangeKeys) * (sizeof(HashRecord) + 1) > splitMemory / 3)) {
                splitKeyOffsets.push_back(index[range].id);
                isWholeSplit.push_back(true);
                splitSize = 0;
                splitKeys = 0;
            }
            if (isWhole == false) {
                splitKeyOffsets.push_back(reader.getRangeEndId(range));
                isWholeSplit.push_back(false);
                continue;
            }
            splitSize += rangeSize;
            splitKeys += rangeKeys;
        }
        if (splitKeys > 0) {
            splitKeyOffsets.push_back(firstKey + keyCount);
            isWholeSplit.push_back(true);
        }
    } else if (keyCount > 0) {
        bool isWhole = reader.getTotalDataSize() + keyCount * (sizeof(HashRecord) + 1) <= splitMemory;
        if (isWhole == false && (reader.isSortedByOffset() == false || hasPlainEntries == false)) {
            Debug(Debug::WARNING) << "Cannot read the sequences in batches, they are read through the page cache\n";
            isWhole = true;
        }
        if (isWhole == false) {
            reader.openBatchReader();
        } else if (par.preloadMode != Parameters::PRELOAD_MODE_MMAP) {
            reader.readMmapedDataInMemory();
        }
        splitKeyOffsets.push_back(keyCount);
        isWholeSplit.push_back(isWhole);
    }

    const size_t bitWords = (keyCount + 63) / 64 + 1;
    uint64_t *representativeBits = new(std::nothrow) uint64_t[bitWords];
    Util::checkAllocation(representativeBits, "Cannot allocate representativeBits memory in clusthashfast");
    memset(representativeBits, 0, bitWords * sizeof(uint64_t));
    for (size_t i = 0; i < keyCount; i += 64) {
        representativeBits[i / 64] = (keyCount - i >= 64) ? ~0ULL : (1ULL << (keyCount - i)) - 1;
    }

    const std::string representativeDb = par.db2 + "_redundancy";
    const std::string dataName = par.db2 + "." + SSTR(MMseqsNode::rank);
    const std::string indexName = par.db2 + ".index." + SSTR(MMseqsNode::rank);
    FILE *dataFile = NULL;
    FILE *indexFile = NULL;
    BatchWriter *batchWriter = NULL;
    DBWriter *writer = NULL;
    DBWriter *representativeWriter = NULL;
    size_t dataSize = 0;
    size_t indexSize = 0;
    if (isLinfinity) {
        dataFile = FileUtil::openAndDelete(dataName.c_str(), "w");
        indexFile = FileUtil::openAndDelete(indexName.c_str(), "w");
        batchWriter = new BatchWriter(writeSize, par.threads, fileno(dataFile));
    } else {
        writer = new DBWriter(par.db2.c_str(), par.db2Index.c_str(), par.threads, par.compressed, Parameters::DBTYPE_CLUSTER_RES);
        writer->open();
        representativeWriter = new DBWriter(representativeDb.c_str(), (representativeDb + ".index").c_str(), par.threads, 0, Parameters::DBTYPE_OMIT_FILE);
        representativeWriter->open();
    }
    std::vector<std::string> threadBuffers(threads);
    std::vector<std::vector<uint64_t> > threadEntries(threads);
    std::vector<size_t> hashCounts;
    std::vector<size_t> intervalOffsets;
    std::vector<size_t> chunkOffsets;
    std::vector<size_t> groupOffsets;
    std::vector<std::vector<std::pair<size_t, size_t> > > threadLargeGroups(threads);
    std::vector<DBKeyType> candidateIds;
    std::vector<HashRecord> intervalPairs;
    std::vector<Sequence *> threadSeqs(threads, NULL);
    for (size_t i = 0; isNucl == false && i < threads; i++) {
        threadSeqs[i] = new Sequence(par.maxSeqLen, reader.getDbtype(), subMat, 0, false, false);
    }
    HashRecord *records = NULL;
    size_t recordsSize = 0;
    size_t clusterCount = 0;
    Debug::Progress progress(isWholeSplit.size());

    for (size_t split = 0; split < isWholeSplit.size(); split++) {
        progress.updateProgress();
        const size_t splitBegin = splitKeyOffsets[split];
        const size_t splitEnd = splitKeyOffsets[split + 1];
        const size_t splitKeys = splitEnd - splitBegin;
        const bool isWhole = isWholeSplit[split];
        const size_t readSize = std::min(BatchReader::MAX_INFLIGHT_READ_SIZE, splitMemory / (isWhole ? 4 : 8));
        // hash in read chunks, reread shared hashes
        size_t recordCapacity = splitKeys;
        size_t candidateMemory = 0;
        size_t pairMemory = 0;
        intervalOffsets.assign(1, 0);
        intervalOffsets.push_back(65536);
        if (isWhole == false) {
            // room for two read chunks
            size_t freeMemory = splitMemory - 2 * readSize;
            chunkOffsets = reader.getSplitKeyOffsets(splitBegin, splitEnd, readSize, 0);
            if (splitKeys * sizeof(HashRecord) <= freeMemory) {
                candidateMemory = splitMemory - splitKeys * sizeof(HashRecord);
            } else {
                // one hash interval at a time
                candidateMemory = 2 * readSize;
                pairMemory = (splitKeys * sizeof(HashRecord) < freeMemory / 4 * 3) ? splitKeys * sizeof(HashRecord) : freeMemory / 2;
                recordCapacity = (freeMemory - pairMemory) / sizeof(HashRecord);
                hashCounts.assign(65536, 0);
                intervalOffsets.resize(1);
            }
        }
        if (recordCapacity == 0) {
            Debug(Debug::ERROR) << "Not enough memory to hash " << splitKeys << " sequences. Increase --split-memory-limit\n";
            EXIT(EXIT_FAILURE);
        }
        if (recordCapacity > recordsSize) {
            delete[] records;
            records = new(std::nothrow) HashRecord[recordCapacity];
            Util::checkAllocation(records, "Cannot allocate records memory in clusthashfast");
            recordsSize = recordCapacity;
        }
        intervalPairs.clear();
        size_t pairCount = 0;

        // pass 0 counts the low hash bits
        for (size_t pass = (intervalOffsets.size() == 1) ? 0 : 1; pass < intervalOffsets.size(); pass++) {
            const bool isFiltered = pass == 0 || intervalOffsets.size() > 2;
            const size_t intervalBegin = (pass == 0) ? 0 : intervalOffsets[pass - 1];
            const size_t intervalEnd = (pass == 0) ? 0 : intervalOffsets[pass];
            size_t recordCount = 0;
            if (isWhole && isLinfinity) {
                reader.startLoadData(splitBegin, splitEnd, readSize);
            }
            size_t chunk = 0;
            for (size_t chunkBegin = splitBegin, chunkEnd = splitEnd; chunkBegin < splitEnd; chunkBegin = chunkEnd) {
                if (isWhole == false) {
                    chunkEnd = chunkOffsets[++chunk];
                    reader.loadData(chunkBegin, chunkEnd);
                    if (chunk + 1 < chunkOffsets.size()) {
                        reader.prefetchData(chunkEnd, chunkOffsets[chunk + 1]);
                    }
                } else if (isLinfinity) {
                    chunkEnd = reader.waitForLoadedData();
                    if (chunkEnd == splitEnd && split + 1 < isWholeSplit.size() && isWholeSplit[split + 1]
                        && reader.getPrefetchBufferSize(splitEnd, splitKeyOffsets[split + 2]) + std::max(splitKeys, splitKeyOffsets[split + 2] - splitEnd) * (sizeof(HashRecord) + 1) <= splitMemory) {
                        reader.prefetchData(splitEnd, splitKeyOffsets[split + 2]);
                    }
                }
#pragma omp parallel
                {
                    unsigned int thread_idx = 0;
#ifdef OPENMP
                    thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
                    Sequence *seq = threadSeqs[thread_idx];
                    DBReader<DBKeyType>::LoadedBufferCursor cursor;
                    size_t range = SIZE_MAX;
#pragma omp for schedule(dynamic, 100)
                    for (size_t id = chunkBegin; id < chunkEnd; id++) {
                        size_t seqLen;
                        const char *data;
                        if (isLinfinity) {
                            seqLen = reader.getSeqLenFromRange(range, id);
                            data = reader.getDataFromLoadedBuffer(id, cursor);
                        } else {
                            data = getSequence(reader, id, thread_idx, hasPlainEntries, seqLen);
                        }
                        size_t hash = 0;
                        if (isNucl) {
                            size_t reverseHash = 0;
                            for (size_t i = 0; i < seqLen; i++) {
                                hash = hash * 31 + data[i];
                                reverseHash = reverseHash * 31 + Orf::complement(data[seqLen - i - 1]);
                            }
                            hash = std::min(hash, reverseHash);
                        } else {
                            seq->mapSequence(id, id, data, seqLen);
                            hash = Util::hash(seq->numSequence, seq->L);
                        }
                        hash ^= seqLen + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
                        if (pass == 0) {
                            __sync_fetch_and_add(&hashCounts[hash & 0xFFFF], 1);
                        } else if (isFiltered == false) {
                            records[id - splitBegin].hash = hash;
                            records[id - splitBegin].id = id;
                        } else if ((hash & 0xFFFF) >= intervalBegin && (hash & 0xFFFF) < intervalEnd) {
                            size_t pos = __sync_fetch_and_add(&recordCount, 1);
                            records[pos].hash = hash;
                            records[pos].id = id;
                        }
                    }
                }
            }
            if (pass == 0) {
                size_t intervalCount = 0;
                for (size_t i = 0; i < hashCounts.size(); i++) {
                    if (hashCounts[i] > recordCapacity) {
                        Debug(Debug::ERROR) << "Not enough memory to hash " << splitKeys << " sequences. Increase --split-memory-limit\n";
                        EXIT(EXIT_FAILURE);
                    }
                    if (intervalCount + hashCounts[i] > recordCapacity) {
                        intervalOffsets.push_back(i);
                        intervalCount = 0;
                    }
                    intervalCount += hashCounts[i];
                }
                intervalOffsets.push_back(65536);
                continue;
            }
            if (isFiltered == false) {
                recordCount = splitKeys;
            }
            SORT_PARALLEL(records, records + recordCount);
            if (isWhole == false) {
                reader.releaseDataPages();
                // drop hashes of one sequence
                size_t keptCount = 0;
                for (size_t groupBegin = 0, groupEnd; groupBegin < recordCount; groupBegin = groupEnd) {
                    groupEnd = groupBegin + 1;
                    while (groupEnd < recordCount && records[groupEnd].hash == records[groupBegin].hash) {
                        groupEnd++;
                    }
                    if (groupEnd - groupBegin > 1) {
                        std::copy(records + groupBegin, records + groupEnd, records + keptCount);
                        keptCount += groupEnd - groupBegin;
                    }
                }
                recordCount = keptCount;
            }

            for (size_t batchBegin = 0, batchEnd = recordCount; batchBegin < recordCount; batchBegin = batchEnd) {
                if (isWhole == false) {
                    // whole hash groups per batch
                    size_t batchSize = 0;
                    for (batchEnd = batchBegin; batchEnd < recordCount;) {
                        size_t groupEnd = batchEnd;
                        size_t groupSize = 0;
                        do {
                            groupSize += reader.getEntryLen(records[groupEnd].id) + pageSize;
                            groupEnd++;
                        } while (groupEnd < recordCount && records[groupEnd].hash == records[batchEnd].hash);
                        if (batchEnd > batchBegin && batchSize + groupSize > candidateMemory) {
                            break;
                        }
                        if (groupSize - (groupEnd - batchEnd) * pageSize > candidateMemory) {
                            Debug(Debug::ERROR) << "Not enough memory to hash " << groupEnd - batchEnd << " sequences with the same hash. Increase --split-memory-limit\n";
                            EXIT(EXIT_FAILURE);
                        }
                        batchSize += groupSize;
                        batchEnd = groupEnd;
                    }
                    candidateIds.resize(batchEnd - batchBegin);
                    for (size_t i = batchBegin; i < batchEnd; i++) {
                        candidateIds[i - batchBegin] = records[i].id;
                    }
                    SORT_PARALLEL(candidateIds.begin(), candidateIds.end());
                    reader.loadData(candidateIds);
                }
                const size_t chunkCount = (batchEnd - batchBegin + 1023) / 1024;
                groupOffsets.resize(chunkCount + 1);
                groupOffsets[chunkCount] = batchEnd;
#pragma omp parallel
                {
                    unsigned int thread_idx = 0;
#ifdef OPENMP
                    thread_idx = static_cast<unsigned int>(omp_get_thread_num());
#endif
                    std::vector<size_t> unassigned;
#pragma omp for schedule(dynamic, 10)
                    for (size_t i = 0; i < chunkCount; i++) {
                        size_t pos = batchBegin + i * 1024;
                        if (i > 0 && records[pos].hash == records[pos - 1].hash) {
                            HashRecord last = { records[pos].hash, static_cast<DBKeyType>(-1) };
                            pos = std::upper_bound(records + pos, records + batchEnd, last) - records;
                        }
                        groupOffsets[i] = pos;
                    }
#pragma omp for schedule(dynamic, 10)
                    for (size_t i = 0; i < chunkCount; i++) {
                        for (size_t groupBegin = groupOffsets[i], groupEnd; groupBegin < groupOffsets[i + 1]; groupBegin = groupEnd) {
                            groupEnd = groupBegin + 1;
                            while (groupEnd < groupOffsets[i + 1] && records[groupEnd].hash == records[groupBegin].hash) {
                                groupEnd++;
                            }
                            if (groupEnd - groupBegin == 1) {
                                records[groupBegin].hash = records[groupBegin].id;
                            } else if (groupEnd - groupBegin > 4096) {
                                threadLargeGroups[thread_idx].push_back(std::make_pair(groupBegin, groupEnd));
                            } else {
                                clusterGroup(reader, records + groupBegin, groupEnd - groupBegin, par.seqIdThr, hasPlainEntries, unassigned, thread_idx, 1);
                            }
                        }
                    }
                }
                // large groups use all threads
                std::vector<size_t> unassigned;
                for (size_t thread = 0; thread < threads; thread++) {
                    std::vector<std::pair<size_t, size_t> > &largeGroups = threadLargeGroups[thread];
                    for (size_t i = 0; i < largeGroups.size(); i++) {
                        clusterGroup(reader, records + largeGroups[i].first, largeGroups[i].second - largeGroups[i].first, par.seqIdThr, hasPlainEntries, unassigned, 0, par.threads);
                    }
                    largeGroups.clear();
                }
            }

            // keep the (representative, member) pairs
            size_t memberCount = 0;
            for (size_t i = 0; i < recordCount; i++) {
                if (records[i].hash != records[i].id) {
                    representativeBits[(records[i].id - firstKey) / 64] &= ~(1ULL << ((records[i].id - firstKey) % 64));
                    records[memberCount++] = records[i];
                }
            }
            if (intervalOffsets.size() > 2) {
                intervalPairs.insert(intervalPairs.end(), records, records + memberCount);
                if (intervalPairs.size() * sizeof(HashRecord) > pairMemory) {
                    Debug(Debug::ERROR) << "Not enough memory to keep the cluster members of " << splitKeys << " sequences. Increase --split-memory-limit\n";
                    EXIT(EXIT_FAILURE);
                }
            }
            pairCount += memberCount;
        }
        if (isWhole == false || (isLinfinity && (split + 1 == isWholeSplit.size() || isWholeSplit[split + 1] == false))) {
            reader.releaseDataPages();
        }
        const HashRecord *pairs = (intervalOffsets.size() > 2) ? intervalPairs.data() : records;
        if (intervalOffsets.size() > 2) {
            SORT_PARALLEL(intervalPairs.begin(), intervalPairs.end());
        } else {
            SORT_PARALLEL(records, records + pairCount);
        }

        // write entries in rep order, standard thread files hold consecutive keys of the whole split
        const size_t chunkKeys = isLinfinity ? outputKeys / 2 + 1 : splitKeys;
        size_t pairBegin = 0;
        for (size_t idBegin = splitBegin, idEnd = splitEnd; idBegin < splitEnd; idBegin = idEnd) {
            idEnd = std::min(splitEnd, idBegin + chunkKeys);
            HashRecord last = { idEnd, 0 };
            size_t pairEnd = std::lower_bound(pairs + pairBegin, pairs + pairCount, last) - pairs;
            if (pairEnd - pairBegin > chunkKeys) {
                idEnd = pairs[pairBegin + chunkKeys].hash;
                if (idEnd == idBegin) {
                    Debug(Debug::ERROR) << "Not enough memory to write the cluster of representative " << reader.getDbKey(idBegin) << ". Increase --split-memory-limit\n";
                    EXIT(EXIT_FAILURE);
                }
                last.hash = idEnd;
                pairEnd = std::lower_bound(pairs + pairBegin, pairs + pairCount, last) - pairs;
            }
#pragma omp parallel reduction(+:clusterCount)
            {
                unsigned int thread_idx = 0;
                size_t teamSize = 1;
#ifdef OPENMP
                thread_idx = static_cast<unsigned int>(omp_get_thread_num());
                teamSize = static_cast<size_t>(omp_get_num_threads());
#endif
                const size_t threadEnd = idBegin + (idEnd - idBegin) * (thread_idx + 1) / teamSize;
                HashRecord first = { idBegin + (idEnd - idBegin) * thread_idx / teamSize, 0 };
                const HashRecord *pair = std::lower_bound(pairs + pairBegin, pairs + pairEnd, first);
                std::string &data = threadBuffers[thread_idx];
                char buffer[32];
                for (size_t id = first.hash; id < threadEnd; id++) {
                    if (((representativeBits[(id - firstKey) / 64] >> ((id - firstKey) % 64)) & 1) == 0) {
                        continue;
                    }
                    clusterCount++;
                    const HashRecord *members = pair;
                    while (pair < pairs + pairEnd && pair->hash == id) {
                        pair++;
                    }
                    if (isLinfinity && pair == members) {
                        continue;
                    }
                    if (isLinfinity) {
                        threadEntries[thread_idx].push_back(id);
                        threadEntries[thread_idx].push_back(data.size());
                    }
                    DBKeyType key = reader.getDbKey(id);
                    data.append(buffer, Itoa::u64toa_sse2(key, buffer) - buffer - 1);
                    data.push_back('\n');
                    for (; members < pair; members++) {
                        data.append(buffer, Itoa::u64toa_sse2(reader.getDbKey(members->id), buffer) - buffer - 1);
                        data.push_back('\n');
                    }
                    if (isLinfinity) {
                        data.push_back('\0');
                    } else {
                        writer->writeData(data.c_str(), data.size(), key, thread_idx);
                        representativeWriter->writeIndexEntry(key, reader.getOffset(id), reader.getEntryLen(id), thread_idx);
                        data.clear();
                    }
                }
            }
            if (isLinfinity) {
                MMseqsNode::writeClusterThreadEntries(*batchWriter, dataFile, dataName, indexFile, indexName, threadBuffers, threadEntries, dataSize, indexSize);
                for (size_t i = 0; i < threads; i++) {
                    threadBuffers[i].clear();
                    threadEntries[i].clear();
                }
            }
            pairBegin = pairEnd;
        }
        if (isWhole == false) {
            delete[] records;
            records = NULL;
            recordsSize = 0;
        }
    }
    delete[] records;
    for (size_t i = 0; i < threads; i++) {
        delete threadSeqs[i];
    }
    delete subMat;
    Debug(Debug::INFO) << "Size of the sequence database: " << reader.getSize() << "\n";

    if (isLinfinity) {
        delete batchWriter;
        MMseqsNode::closeClusterFiles(dataFile, dataName, indexFile, indexName, dataSize, indexSize);
        MMseqsNode::writeRepresentativeBits(representativeDb, reader, representativeBits, firstKey, keyCount);
        MMseqsNode::gatherRepresentativeIndex(representativeDb);
        if (MMseqsNode::isMaster()) {
            DBReader<DBKeyType>::softlinkDb(par.db1, representativeDb, DBFiles::DATA);
            DBWriter::writeDbtypeFile(representativeDb.c_str(), reader.getDbtype(), false);
            DBReader<DBKeyType> representativeReader(representativeDb.c_str(), (representativeDb + ".index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_LINFINITY);
            representativeReader.open(DBReader<DBKeyType>::NOSORT);
            clusterCount = 0;
            for (size_t range = 0; range < representativeReader.getIndexSize(); range++) {
                clusterCount += representativeReader.getRangeRepresentativeCount(range);
            }
            representativeReader.close();
        }
    } else {
        representativeWriter->close(true, false);
        delete representativeWriter;
        DBReader<DBKeyType>::softlinkDb(par.db1, representativeDb, DBFiles::DATA);
        DBWriter::writeDbtypeFile(representativeDb.c_str(), reader.getDbtype(), reader.isCompressed());
        DBReader<DBKeyType>::softlinkDb(par.db1, representativeDb, DBFiles::SEQUENCE_ANCILLARY);
    }
    Debug(Debug::INFO) << "Number of clusters: " << clusterCount << "\n";
    delete[] representativeBits;
    reader.close();
    if (isLinfinity == false) {
        writer->close(true, false);
        delete writer;
    } else if (MMseqsNode::isMaster()) {
        DBWriter::writeDbtypeFile(par.db2.c_str(), DBReader<DBKeyType>::setExtendedDbtype(Parameters::DBTYPE_CLUSTER_RES, Parameters::DBTYPE_EXTENDED_LINFINITY), false);
    }
    return EXIT_SUCCESS;
}
