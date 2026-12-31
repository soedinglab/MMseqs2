#include "KmerGenerator.h"
#include "simd.h"
#include <algorithm>    // std::reverse
#include <cstdint>
#include <limits>

KmerGenerator::KmerGenerator(size_t kmerSize, size_t alphabetSize, short threshold ){
    this->threshold = threshold;
    this->kmerSize = kmerSize;
    this->indexer = new Indexer((int) alphabetSize, (int)kmerSize);
//    calcDivideStrategy();
}

void KmerGenerator::setThreshold(short threshold){
    this->threshold = threshold;
}
KmerGenerator::~KmerGenerator(){
    delete [] this->stepMultiplicator;
    delete [] this->highestScorePerArray;
    delete [] this->possibleRest;
    delete [] this->kmerIndex;
    delete [] this->divideStep;
    delete [] this->matrixLookup;
    for(size_t i = 0 ; i < 2; i++){
        free( outputScoreArray[i] );
        free( outputIndexArray[i] );
    }
    delete [] outputScoreArray;
    delete [] outputIndexArray;
    delete indexer;
}

void KmerGenerator::setDivideStrategy(ScoreMatrix ** one){
    this->divideStepCount = kmerSize;
    this->matrixLookup = new ScoreMatrix*[divideStepCount];
    this->divideStep   = new unsigned int[divideStepCount];
    for(size_t i = 0; i < kmerSize; i++){
        this->divideStep[i] = 1;
        this->matrixLookup[i] = one[i];
    }
    initDataStructure();
    int dividerBefore = 0;
    for(size_t i = 0; i < this->divideStepCount; i++){
        this->stepMultiplicator[i] = this->indexer->powers[dividerBefore];
        dividerBefore += this->divideStep[i];
    }
}

void KmerGenerator::setDivideStrategy(ScoreMatrix * three, ScoreMatrix * two){
    const size_t threeDivideCount = this->kmerSize / 3;

    switch(kmerSize%3){
        case 0:
            this->divideStepCount=threeDivideCount;
            this->matrixLookup= new ScoreMatrix*[divideStepCount];
            this->divideStep = new unsigned int[divideStepCount];
            for(size_t i = 0; i < threeDivideCount; i++){
                this->divideStep[i] = 3;
                this->matrixLookup[i] = three;
            }
            break;
        case 1:
            this->divideStepCount=threeDivideCount+1;
            this->matrixLookup= new ScoreMatrix*[divideStepCount];
            this->divideStep = new unsigned int[divideStepCount];
            for(size_t i = 0; i < threeDivideCount-1; i++){
                this->divideStep[i] = 3;
                this->matrixLookup[i] = three;
            }
            this->divideStep[threeDivideCount-1]=2;
            this->matrixLookup[threeDivideCount-1] = two;

            this->divideStep[threeDivideCount]=2;
            this->matrixLookup[threeDivideCount] = two;

            break;
        case 2:
            this->divideStepCount=threeDivideCount+1;
            this->matrixLookup= new ScoreMatrix*[divideStepCount];
            this->divideStep = new unsigned int[divideStepCount];
            for(size_t i = 0; i < threeDivideCount; i++){
                this->divideStep[i] = 3;
                this->matrixLookup[i] = three;
            }
            this->divideStep[threeDivideCount]=2;
            this->matrixLookup[threeDivideCount] = two;

            break;
    }

    initDataStructure();
    std::reverse(this->matrixLookup, &this->matrixLookup[divideStepCount]);
    std::reverse(this->divideStep, &this->divideStep[divideStepCount]);
    int dividerBefore = 0;
    for(size_t i = 0; i < this->divideStepCount; i++){
        this->stepMultiplicator[i] = this->indexer->powers[dividerBefore];
        dividerBefore += this->divideStep[i];
    }
}


void KmerGenerator::initDataStructure(){
    this->stepMultiplicator = new size_t[divideStepCount];
    this->highestScorePerArray = new short[divideStepCount];
    // init possibleRest
    this->possibleRest = new short[divideStepCount];
    this->possibleRest[divideStepCount-1] = 0;
    this->kmerIndex = new size_t[divideStepCount];

    outputScoreArray = new short *[2];
    outputIndexArray = new size_t *[2];

    for(size_t i = 0 ; i < 2; i++){
        outputScoreArray[i] = (short *)  mem_align(ALIGN_INT, MAX_KMER_RESULT_SIZE * sizeof(short));
        outputIndexArray[i] = (size_t *) mem_align(ALIGN_INT, MAX_KMER_RESULT_SIZE * sizeof(size_t));
    }
}


std::pair<size_t *, size_t> KmerGenerator::generateKmerList(const unsigned char * int_seq, bool addIdentity){
    int dividerBefore=0;
    // pre compute phase
    // find first threshold
    for(size_t i = 0; i < this->divideStepCount; i++){
        const int divider=divideStep[i];

        const unsigned int index = this->indexer->int2index(int_seq,dividerBefore,dividerBefore+divider);
        this->kmerIndex[i] = index;

        const ScoreMatrix * scoreMatrix = this->matrixLookup[i];
        // get highest element in array for index
        const short score = scoreMatrix->score[index*scoreMatrix->rowSize];
        this->highestScorePerArray[i] = score; //highest score
        dividerBefore+=divider;

    }
    for(size_t i = this->divideStepCount -1; i >= 1 ; i--){
        this->possibleRest[i-1] = this->highestScorePerArray[i] + possibleRest[i];
    }

    // create kmer list
    short cutoff1 = this->threshold - this->possibleRest[0];
    const size_t index  = this->kmerIndex[0];
    const ScoreMatrix * inputScoreMatrix = this->matrixLookup[0];
    size_t sizeInputMatrix = inputScoreMatrix->elementSize;
    const short  * inputScoreArray = &inputScoreMatrix->score[index*inputScoreMatrix->rowSize];
    const unsigned int * inputIndexArray0 = &inputScoreMatrix->index[index*inputScoreMatrix->rowSize];
    if (this->divideStepCount == 1) {
        for(size_t pos = 0; pos < inputScoreMatrix->rowSize && inputScoreArray[pos] >= cutoff1; pos++){
            outputIndexArray[1][pos] = inputIndexArray0[pos];
        }
        if (addIdentity && sizeInputMatrix == 0) {
            outputScoreArray[0][0] = inputScoreArray[0];
            outputIndexArray[0][0] = static_cast<size_t>(inputIndexArray0[0]) * stepMultiplicator[0];
            return std::make_pair(outputIndexArray[0], 1);
        }
        return std::make_pair(outputIndexArray[1], sizeInputMatrix);
    }

    const size_t * inputIndexArray = NULL;
    size_t i;

    for(i = 0; i < this->divideStepCount-1; i++){
        const size_t nextIndex = this->kmerIndex[i+1];
        const ScoreMatrix * nextScoreMatrix = this->matrixLookup[i+1];
        const short        * nextScoreArray = &nextScoreMatrix->score[nextIndex*nextScoreMatrix->rowSize];
        const unsigned int * nextIndexArray = &nextScoreMatrix->index[nextIndex*nextScoreMatrix->rowSize];
        const bool isLastStep = (i + 1 == this->divideStepCount - 1);
        size_t lastElm;

        if (i == 0) {
            if (isLastStep) {
                lastElm = calculateArrayProduct<false, true, unsigned int>(
                    inputScoreArray, inputIndexArray0, sizeInputMatrix,
                    nextScoreArray, nextIndexArray, nextScoreMatrix->elementSize,
                    outputScoreArray[0], outputIndexArray[0],
                    cutoff1, possibleRest[1], stepMultiplicator[1]);
            } else {
                lastElm = calculateArrayProduct<true, true, unsigned int>(
                    inputScoreArray, inputIndexArray0, sizeInputMatrix,
                    nextScoreArray, nextIndexArray, nextScoreMatrix->elementSize,
                    outputScoreArray[0], outputIndexArray[0],
                    cutoff1, possibleRest[1], stepMultiplicator[1]);
            }
        } else {
            if (isLastStep) {
                lastElm = calculateArrayProduct<false, false, size_t>(
                    inputScoreArray, inputIndexArray, sizeInputMatrix,
                    nextScoreArray, nextIndexArray, nextScoreMatrix->elementSize,
                    outputScoreArray[i%2], outputIndexArray[i%2],
                    cutoff1, possibleRest[i+1], stepMultiplicator[i+1]);
            } else {
                lastElm = calculateArrayProduct<true, false, size_t>(
                    inputScoreArray, inputIndexArray, sizeInputMatrix,
                    nextScoreArray, nextIndexArray, nextScoreMatrix->elementSize,
                    outputScoreArray[i%2], outputIndexArray[i%2],
                    cutoff1, possibleRest[i+1], stepMultiplicator[i+1]);
            }
        }

        inputScoreArray = this->outputScoreArray[i%2];
        inputIndexArray = this->outputIndexArray[i%2];
        cutoff1 = -1000; //all must be inspected
        sizeInputMatrix = lastElm;
    }

    // add identity of input kmer
    if(addIdentity  && sizeInputMatrix == 0){
        outputScoreArray[0][0] = 0;
        outputIndexArray[0][0] = 0;
        // create first kmer
        for(unsigned int z = 0; z < this->divideStepCount; z++){
            const size_t index = this->kmerIndex[z];
            const ScoreMatrix * nextScoreMatrix = this->matrixLookup[z];
            const short        * nextScoreArray = &nextScoreMatrix->score[index*nextScoreMatrix->rowSize];
            const unsigned int * nextIndexArray = &nextScoreMatrix->index[index*nextScoreMatrix->rowSize];
            outputScoreArray[0][0] += nextScoreArray[0];
            outputIndexArray[0][0] += static_cast<size_t>(nextIndexArray[0]) * stepMultiplicator[z];
        }

        return std::make_pair(outputIndexArray[0], 1);
    }
    return std::make_pair(outputIndexArray[(i-1)%2], sizeInputMatrix);
}

template <bool WriteScores, bool Sorted1, typename Index1T>
size_t KmerGenerator::calculateArrayProduct(const short        * __restrict scoreArray1,
                                            const Index1T      * __restrict indexArray1,
                                            const size_t array1Size,
                                            const short        * __restrict scoreArray2,
                                            const unsigned int * __restrict indexArray2,
                                            const size_t array2Size,
                                            short              * __restrict outputScoreArray,
                                            size_t             * __restrict outputIndexArray,
                                            const short cutoff1,
                                            const short possibleRest,
                                            const size_t pow){
    if (array1Size == 0 || array2Size == 0) {
        return 0;
    }

    const size_t maxResult = MAX_KMER_RESULT_SIZE - 1;
    const short baseCutoff = static_cast<short>(this->threshold - possibleRest);
    const short maxScore2 = scoreArray2[0];
    size_t counter = 0;

#if defined(AVX512) && defined(__x86_64__) && (SIZE_MAX == UINT64_MAX)
    const __m512i vPow512 = _mm512_set1_epi64(static_cast<long long>(pow));
#elif defined(AVX2) && defined(__x86_64__) && (SIZE_MAX == UINT64_MAX)
    const bool powFits32 = (pow <= static_cast<size_t>(std::numeric_limits<uint32_t>::max()));
    const __m256i vPow256 = _mm256_set1_epi64x(static_cast<long long>(pow));
#endif

    for (size_t i = 0; i < array1Size; ++i) {
        const short score_i = scoreArray1[i];
        if (score_i < cutoff1) {
            break;
        }
        const short cutoff2 = static_cast<short>(baseCutoff - score_i);
        if (maxScore2 < cutoff2) {
            if (Sorted1) {
                break;
            }
            continue;
        }

        const size_t kmer_i = static_cast<size_t>(indexArray1[i]);
        const size_t remaining = maxResult - counter;
        const size_t jCap = (array2Size < remaining) ? array2Size : remaining;
        size_t * __restrict outIdx = outputIndexArray + counter;
        short * __restrict outScore = WriteScores ? (outputScoreArray + counter) : NULL;
        size_t j = 0;

#if defined(AVX512) && defined(__x86_64__) && (SIZE_MAX == UINT64_MAX)
        const __m512i vCutoff512 = _mm512_set1_epi16(cutoff2);
        const __m512i vKmer512 = _mm512_set1_epi64(static_cast<long long>(kmer_i));
        const __m512i vScore512 = WriteScores ? _mm512_set1_epi16(score_i) : _mm512_setzero_si512();
        while (j + 32 <= jCap) {
            __m512i sc = _mm512_loadu_si512(reinterpret_cast<const __m512i *>(scoreArray2 + j));
            __mmask32 geMask = _mm512_cmpge_epi16_mask(sc, vCutoff512);
            if (geMask == 0xFFFFFFFFU) {
                for (size_t k = 0; k < 32; k += 8) {
                    __m256i idx32 = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(indexArray2 + j + k));
                    __m512i idx64 = _mm512_cvtepu32_epi64(idx32);
                    __m512i out = _mm512_add_epi64(vKmer512, _mm512_mullo_epi64(idx64, vPow512));
                    _mm512_storeu_si512(reinterpret_cast<__m512i *>(outIdx + j + k), out);
                }
                if (WriteScores) {
                    _mm512_storeu_si512(reinterpret_cast<__m512i *>(outScore + j), _mm512_add_epi16(vScore512, sc));
                }
                j += 32;
            } else {
                const size_t valid = static_cast<size_t>(__builtin_ctz(~geMask));
                if (valid > 0) {
                    // Safe to write full 8-element SIMD chunks up to j+32 <= jCap <= remaining
                    for (size_t k = 0; k < valid; k += 8) {
                        __m256i idx32 = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(indexArray2 + j + k));
                        __m512i idx64 = _mm512_cvtepu32_epi64(idx32);
                        __m512i out = _mm512_add_epi64(vKmer512, _mm512_mullo_epi64(idx64, vPow512));
                        _mm512_storeu_si512(reinterpret_cast<__m512i *>(outIdx + j + k), out);
                    }
                    if (WriteScores) {
                        _mm512_storeu_si512(reinterpret_cast<__m512i *>(outScore + j), _mm512_add_epi16(vScore512, sc));
                    }
                }
                j += valid;
                goto row_done;
            }
        }
#elif defined(AVX2) && defined(__x86_64__) && (SIZE_MAX == UINT64_MAX)
        if (powFits32) {
            const __m256i vCutoff256 = _mm256_set1_epi16(cutoff2);
            const __m256i vKmer256 = _mm256_set1_epi64x(static_cast<long long>(kmer_i));
            const __m256i vScore256 = WriteScores ? _mm256_set1_epi16(score_i) : _mm256_setzero_si256();
            while (j + 16 <= jCap) {
                __m256i sc = _mm256_loadu_si256(reinterpret_cast<const __m256i *>(scoreArray2 + j));
                __m256i lt = _mm256_cmpgt_epi16(vCutoff256, sc);
                uint32_t ltMask = static_cast<uint32_t>(_mm256_movemask_epi8(lt));
                if (ltMask == 0) {
                    __m128i i0 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j));
                    __m128i i1 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j + 4));
                    __m128i i2 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j + 8));
                    __m128i i3 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j + 12));
                    __m256i o0 = _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i0), vPow256));
                    __m256i o1 = _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i1), vPow256));
                    __m256i o2 = _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i2), vPow256));
                    __m256i o3 = _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i3), vPow256));
                    _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j), o0);
                    _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j + 4), o1);
                    _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j + 8), o2);
                    _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j + 12), o3);
                    if (WriteScores) {
                        _mm256_storeu_si256(reinterpret_cast<__m256i *>(outScore + j), _mm256_add_epi16(vScore256, sc));
                    }
                    j += 16;
                } else {
                    const size_t valid = static_cast<size_t>(__builtin_ctz(ltMask)) >> 1;
                    if (valid > 0) {
                        // Safe to write full 4-element SIMD chunks up to j+16 <= jCap <= remaining
                        __m128i i0 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j));
                        _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j),
                            _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i0), vPow256)));
                        if (valid > 4) {
                            __m128i i1 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j + 4));
                            _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j + 4),
                                _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i1), vPow256)));
                            if (valid > 8) {
                                __m128i i2 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j + 8));
                                _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j + 8),
                                    _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i2), vPow256)));
                                if (valid > 12) {
                                    __m128i i3 = _mm_loadu_si128(reinterpret_cast<const __m128i *>(indexArray2 + j + 12));
                                    _mm256_storeu_si256(reinterpret_cast<__m256i *>(outIdx + j + 12),
                                        _mm256_add_epi64(vKmer256, _mm256_mul_epu32(_mm256_cvtepu32_epi64(i3), vPow256)));
                                }
                            }
                        }
                        if (WriteScores) {
                            _mm256_storeu_si256(reinterpret_cast<__m256i *>(outScore + j), _mm256_add_epi16(vScore256, sc));
                        }
                    }
                    j += valid;
                    goto row_done;
                }
            }
        }
#endif
        for (; j < jCap && scoreArray2[j] >= cutoff2; ++j) {
            outIdx[j] = kmer_i + static_cast<size_t>(indexArray2[j]) * pow;
            if (WriteScores) {
                outScore[j] = static_cast<short>(score_i + scoreArray2[j]);
            }
        }

#if (defined(AVX512) || defined(AVX2)) && defined(__x86_64__) && (SIZE_MAX == UINT64_MAX)
    row_done:
#endif
        counter += j;
        if (counter >= maxResult) {
            return counter;
        }
    }
    return counter;
}

