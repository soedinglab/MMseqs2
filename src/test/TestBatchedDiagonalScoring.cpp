#include "Parameters.h"
#include "SequenceLookup.h"
#include "SubstitutionMatrix.h"
#include "UngappedAlignment.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

const char *binary_name = "test_batcheddiagonalscoring";
DEFAULT_PARAMETER_SINGLETON_INIT

// Use known deltas, including both int8_t limits, and check against the
// unclipped scalar recurrence independently of the generated profile.
static const short delta[] = {1, 127, -128, -5, 9, 0, 3, -2};

static CounterResult makeHit(unsigned int id, int d) {
    CounterResult cr;
    // Fill every byte (including auxCount when present) to verify align() only updates count.
    memset(&cr, 47, sizeof(cr));
    cr.id = id;
    cr.diagonal = (unsigned short)d;
    cr.count = 0;
    return cr;
}

static bool check(SubstitutionMatrix &matrix, unsigned int queryLen, bool packed, bool isProfile) {
    const int type = isProfile ? Parameters::DBTYPE_HMM_PROFILE : Parameters::DBTYPE_AMINO_ACIDS;
    Sequence query(queryLen + 1, type, &matrix, 6, false, false);
    if (isProfile) {
        query.L = (int)queryLen;
        for (size_t aa = 0; aa < Sequence::PROFILE_AA_SIZE; ++aa) {
            for (unsigned int pos = 0; pos < queryLen; ++pos) {
                query.profile_for_alignment[aa * queryLen + pos] = (int8_t)delta[(aa + pos) & 7];
            }
        }
    } else {
        const std::string text(queryLen, 'A');
        query.mapSequence(0, 0, text.c_str(), queryLen);
        for (unsigned int i = 0; i < 8; ++i) {
            matrix.subMatrix[query.numSequence[0]][i] = delta[i];
        }
    }

    unsigned char remap[256];
    for (int i = 0; i < 256; ++i) {
        remap[i] = (unsigned char)(i & 7);
    }
    const unsigned int lengths[] = {254, 255, 256, 2, 3, 5, 7, 8, 9, 15, 16, 17, 31, 32, 111, 279, 6};
    const size_t n = sizeof(lengths) / sizeof(lengths[0]);
    std::vector<unsigned char> data;
    std::vector<size_t> offsets(n + 1);
    for (size_t i = 0; i < n; ++i) {
        offsets[i] = data.size();
        for (unsigned int j = 0; j < lengths[i]; ++j) {
            unsigned int symbol = i < 3 ? 0 : ((j * 5 + i) & 7);
            data.push_back((unsigned char)(symbol + (packed ? 64 : 0)));
        }
    }
    offsets[n] = data.size();
    SequenceLookup lookup(n);
    lookup.initLookupByExternalData((char *)data.data(), data.size(), offsets.data());
    UngappedAlignment scorer(queryLen, &matrix, &lookup, packed ? remap : NULL);
    scorer.createProfile(&query, NULL);

    // Mix many non-positive hits, full positive batches, and sparse leftovers.
    std::vector<CounterResult> hits;
    for (unsigned int i = 0; i < 600; ++i) {
        const unsigned int id = (unsigned int)(i % n);
        const int d = i < n ? 0 : -(int)((i / n) % lengths[id]);
        hits.push_back(makeHit(id, d));
    }
    for (unsigned int i = 0; i < 65; ++i) {
        hits.push_back(makeHit((unsigned int)(i % n), 3));
    }
    for (unsigned int d = 1; d < 58; ++d) {
        hits.push_back(makeHit((unsigned int)((d * 7) % n), (int)d));
    }
    const std::vector<CounterResult> input = hits;
    scorer.align(hits.data(), hits.size());
    for (size_t i = 0; i < hits.size(); ++i) {
        const unsigned int id = input[i].id;
        const int d = (short)input[i].diagonal;
        int score = 0, peak = 0;
        for (int j = std::max(0, -d); j < (int)lengths[id] && j + d < (int)queryLen; ++j) {
            const unsigned char symbol = remap[data[offsets[id] + j]];
            const int index = isProfile ? (symbol + j + d) & 7 : symbol;
            score = std::max(0, score + delta[index]);
            peak = std::max(peak, score);
        }
        CounterResult expected = input[i];
        expected.count = (unsigned char)std::min(255, peak);
        if (memcmp(&hits[i], &expected, sizeof(CounterResult)) != 0 ||
            scorer.scoreSingelSequenceByCounterResult(hits[i]) != peak) {
            fprintf(stderr, "Failed hit %zu, query length %u, packed %d, profile %d, peak %d, byte %u\n",
                    i, queryLen, (int)packed, (int)isProfile, peak, (unsigned int)hits[i].count);
            return false;
        }
    }
    return true;
}

int main(int, const char **) {
    Parameters &par = Parameters::getInstance();
    par.initMatrices();
    SubstitutionMatrix matrix(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0, 0.0);
    const unsigned int queryLens[] = {31u, 257u, 4096u, 32768u};
    for (size_t qi = 0; qi < sizeof(queryLens) / sizeof(queryLens[0]); ++qi) {
        for (int p = 0; p < 2; ++p) {
            if (!check(matrix, queryLens[qi], p != 0, false) ||
                !check(matrix, queryLens[qi], p != 0, true)) {
                return 1;
            }
        }
    }
    return 0;
}
