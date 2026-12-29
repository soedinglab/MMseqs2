// Gapless alignment kernel, textually included once per instruction set from
// UngappedAlignerDefault.cpp and UngappedAlignerAVX512.cpp. It is not a stand-alone
// translation unit and must not be added to the build directly.

template <typename F>
inline F hmax(const F *in, unsigned int n) {
    F current = std::numeric_limits<F>::min();
    do {
        current = std::max(current, *in++);
    } while (--n);
    return current;
}

const char *simdArchitecture() {
#if defined(AVX512)
    return "AVX512 512-bit";
#elif defined(MMSEQS_AVX512VL_MASKS)
    return "AVX512VL 256-bit";
#elif defined(AVX2)
    return "AVX2 256-bit";
#else
    return "SSE4.1 128-bit";
#endif
}

#define UNGAPPED_INLINE inline __attribute__((always_inline))

// Signed striped kernel for score(): H is stored as H - 128 and saturates at 255, the result is
// capped at 255 - bias. Each sweep processes C db columns; at step s column c handles stripe s + c.

static inline simd_int shiftInZero(simd_int x, simd_int lane0) {
    return simdi_or(simdi8_shiftl(x, 1), lane0);
}

template <int C>
struct SignedSweep {
    simd_int fifo[C];
    const simd_int *P[C];
    simd_int *H;
    simd_int smax;
    simd_int lane0;
    int W;

    template <int K>
    UNGAPPED_INLINE void step(int s) {
        simd_int n = simdi8_adds(fifo[K], simdi_load(P[0] + s));
        fifo[K] = simdi_load(H + s + C - 1);
        simd_int m = n;
        for (int c = 1; c < C; c++) {
            n = simdi8_adds(n, simdi_load(P[c] + s + c));
            m = simdi8_max(m, n);
        }
        simdi_store(H + s + C - 1, n);
        smax = simdi8_max(smax, m);
    }

    template <int K, int WR>
    UNGAPPED_INLINE void wrap() {
        const int s = W - C + 1 + WR;
        simd_int n = simdi8_adds(fifo[K], simdi_load(P[0] + s));
        simd_int m = n;
        for (int c = 1; c < C; c++) {
            if (c < C - 1 - WR) {
                n = simdi8_adds(n, simdi_load(P[c] + s + c));
            } else if (c == C - 1 - WR) {
                n = simdi8_adds(shiftInZero(n, lane0), simdi_load(P[c]));
            } else {
                n = simdi8_adds(n, simdi_load(P[c] + (c - (C - 1 - WR))));
            }
            m = simdi8_max(m, n);
        }
        simdi_store(H + WR, n);
        smax = simdi8_max(smax, m);
    }
};

template <int C, int N, int K = 0, int Left = N - K>
struct SignedSteps {
    static UNGAPPED_INLINE void run(SignedSweep<C> &sweep, int s) {
        sweep.template step<K>(s + K);
        SignedSteps<C, N, K + 1>::run(sweep, s);
    }
};
template <int C, int N, int K>
struct SignedSteps<C, N, K, 0> {
    static UNGAPPED_INLINE void run(SignedSweep<C> &, int) {}
};

template <int C, int R, int WR, int N = C - 1 - WR>
struct SignedWrapSteps {
    static UNGAPPED_INLINE void run(SignedSweep<C> &sweep) {
        sweep.template wrap<(R + WR) % C, WR>();
        SignedWrapSteps<C, R, WR + 1>::run(sweep);
    }
};
template <int C, int R, int WR>
struct SignedWrapSteps<C, R, WR, 0> {
    static UNGAPPED_INLINE void run(SignedSweep<C> &) {}
};

template <int C, int R>
static UNGAPPED_INLINE void signedSweepTail(SignedSweep<C> &sweep, int s) {
    SignedSteps<C, R>::run(sweep, s);
    SignedWrapSteps<C, R, 0>::run(sweep);
}

template <int C>
static int signedSweeps(const simd_int *profile, simd_int *H, int W, simd_int lane0, simd_int &smax,
                        const unsigned char *t, int tLen) {
    SignedSweep<C> sweep;
    sweep.W = W;
    sweep.H = H;
    sweep.lane0 = lane0;
    sweep.smax = smax;
    const int mainSteps = W - C + 1;
    int j = 0;
    for (; j + C <= tLen; j += C) {
        for (int c = 0; c < C; c++) {
            sweep.P[c] = profile + t[j + c] * W;
        }
        sweep.fifo[0] = shiftInZero(simdi_load(H + W - 1), lane0);
        for (int c = 1; c < C; c++) {
            sweep.fifo[c] = simdi_load(H + c - 1);
        }
        int s = 0;
        for (; s + C <= mainSteps; s += C) {
            SignedSteps<C, C>::run(sweep, s);
        }
        switch (mainSteps - s) {
            case 0: signedSweepTail<C, 0>(sweep, s); break;
            case 1: signedSweepTail<C, 1 % C>(sweep, s); break;
            case 2: signedSweepTail<C, 2 % C>(sweep, s); break;
            case 3: signedSweepTail<C, 3 % C>(sweep, s); break;
            case 4: signedSweepTail<C, 4 % C>(sweep, s); break;
            case 5: signedSweepTail<C, 5 % C>(sweep, s); break;
            case 6: signedSweepTail<C, 6 % C>(sweep, s); break;
            default: signedSweepTail<C, 7 % C>(sweep, s); break;
        }
    }
    smax = sweep.smax;
    return j;
}

static int signedScore(const simd_int *profile, simd_int *H, int W, const unsigned char *t, int tLen) {
    const simd_int zeroH = simdi8_set((char) 0x80);
    const simd_int lane0 = simdi_xor(zeroH, simdi8_shiftl(zeroH, 1));
    for (int i = 0; i < W; i++) {
        simdi_store(H + i, zeroH);
    }
    simd_int smax = zeroH;
    int j = (W >= 8) ? signedSweeps<8>(profile, H, W, lane0, smax, t, tLen) : 0;
    j += signedSweeps<4>(profile, H, W, lane0, smax, t + j, tLen - j);
    signedSweeps<1>(profile, H, W, lane0, smax, t + j, tLen - j);
    return simdi8_hmax(simdi_xor(smax, zeroH));
}

class Impl final : public UngappedAligner::Impl {
public:
    Impl(size_t maxSequenceLength, int aaSize, bool aaBiasCorrection, float aaBiasCorrectionScale)
        : maxSequenceLength(maxSequenceLength + 1),
          aaSize(aaSize),
          aaBiasCorrection(aaBiasCorrection),
          aaBiasCorrectionScale(aaBiasCorrectionScale),
          queryLength(0),
          isProfile(false),
          alphabetSize(0),
          maxSegLen(static_cast<int32_t>((this->maxSequenceLength + (VECSIZE_INT * 4) - 1) / (VECSIZE_INT * 4))),
          bias(0),
          profileByte(NULL),
          vHStore(NULL),
          vHLoad(NULL),
          querySequence(NULL),
          compositionBias(NULL),
          tmpCompositionBias(NULL),
          queryMat(NULL),
          signedSegLen(0),
          profileSigned(NULL),
          hSigned(NULL) {
        allocBuffers();
    }

    ~Impl() {
        freeBuffers();
    }

    void allocBuffers() {
        maxSegLen = static_cast<int32_t>((maxSequenceLength + (VECSIZE_INT * 4) - 1) / (VECSIZE_INT * 4));
        const size_t profileByteSize = static_cast<size_t>(this->aaSize) * maxSegLen * (VECSIZE_INT * 4);
        const size_t stateSize = static_cast<size_t>(maxSegLen) * sizeof(simd_int);
        profileByte = static_cast<int8_t*>(mem_align(ALIGN_INT, profileByteSize));
        vHStore = (simd_int*)mem_align(ALIGN_INT, stateSize);
        vHLoad = (simd_int*)mem_align(ALIGN_INT, stateSize);
        const int32_t maxSignedSegLen = std::max(maxSegLen, static_cast<int32_t>(4));
        const size_t signedProfileSize = static_cast<size_t>(this->aaSize) * maxSignedSegLen * (VECSIZE_INT * 4);
        profileSigned = static_cast<int8_t*>(mem_align(ALIGN_INT, signedProfileSize));
        hSigned = (simd_int*)mem_align(ALIGN_INT, static_cast<size_t>(maxSignedSegLen) * sizeof(simd_int));

        querySequence = new int8_t[this->maxSequenceLength];
        compositionBias = new int8_t[this->maxSequenceLength];
        tmpCompositionBias = new float[this->maxSequenceLength];
        queryMat = new int8_t[std::max(this->maxSequenceLength, static_cast<size_t>(this->aaSize)) * this->aaSize * 2];

        memset(querySequence, 0, this->maxSequenceLength * sizeof(int8_t));
        memset(compositionBias, 0, this->maxSequenceLength * sizeof(int8_t));
    }

    void freeBuffers() {
        free(profileByte);
        free(vHStore);
        free(vHLoad);
        free(profileSigned);
        free(hSigned);
        delete[] querySequence;
        delete[] compositionBias;
        delete[] tmpCompositionBias;
        delete[] queryMat;
    }

    void ensureCapacity(size_t queryLen) {
        if (queryLen + 1 <= maxSequenceLength) {
            return;
        }
        freeBuffers();
        maxSequenceLength = std::max(queryLen + 1, maxSequenceLength * 2);
        allocBuffers();
    }

    void initQuery(const Sequence *q, const int8_t *mat, const BaseMatrix *m) {
        ensureCapacity(static_cast<size_t>(q->L));
        isProfile = Parameters::isEqualDbtype(q->getSequenceType(), Parameters::DBTYPE_HMM_PROFILE);
        queryLength = q->L;
        alphabetSize = m->alphabetSize;

        memcpy(querySequence, q->numSequence, q->L);

        int32_t compositionBiasMin = 0;
        if (isProfile == false && aaBiasCorrection) {
            SubstitutionMatrix::calcLocalAaBiasCorrection(
                m, q->numSequence, q->L, tmpCompositionBias, aaBiasCorrectionScale
            );
            for (int i = 0; i < q->L; i++) {
                // same rounding as SmithWaterman::ssw_init, deliberately in double precision
                compositionBias[i] = static_cast<int8_t>(
                    (tmpCompositionBias[i] < 0.0) ? (tmpCompositionBias[i] - 0.5) : (tmpCompositionBias[i] + 0.5)
                );
                compositionBiasMin = std::min(compositionBiasMin, static_cast<int32_t>(compositionBias[i]));
            }
        } else {
            memset(compositionBias, 0, q->L * sizeof(int8_t));
        }

        if (isProfile) {
            memcpy(queryMat, mat, q->L * Sequence::PROFILE_AA_SIZE * sizeof(int8_t));
            memset(queryMat + ((alphabetSize - 1) * q->L), 0, q->L * sizeof(int8_t));
        } else {
            memcpy(queryMat, mat, alphabetSize * alphabetSize * sizeof(int8_t));
        }

        int32_t profileBias = 0;
        const int32_t matSize = isProfile ? (q->L * Sequence::PROFILE_AA_SIZE) : (alphabetSize * alphabetSize);
        for (int32_t i = 0; i < matSize; i++) {
            profileBias = std::min(profileBias, static_cast<int32_t>(mat[i]));
        }
        bias = static_cast<uint8_t>(abs(profileBias) + abs(compositionBiasMin));

        if (isProfile) {
            createQueryProfile<int8_t, VECSIZE_INT * 4, SmithWaterman::PROFILE>(
                profileByte, querySequence, NULL, queryMat, q->L, alphabetSize, bias, 0, q->L);
        } else {
            createQueryProfile<int8_t, VECSIZE_INT * 4, SmithWaterman::SUBSTITUTIONMATRIX>(
                profileByte, querySequence, compositionBias, queryMat, q->L, alphabetSize, bias, 0, 0);
        }

        const int elements = VECSIZE_INT * 4;
        signedSegLen = std::max((q->L + elements - 1) / elements, 4);
        int8_t *signedIt = profileSigned;
        for (int32_t nt = 0; nt < alphabetSize; nt++) {
            for (int32_t i = 0; i < signedSegLen; i++) {
                for (int32_t k = 0; k < elements; k++) {
                    const int32_t j = i + k * signedSegLen;
                    int8_t value = 0;
                    if (j < q->L) {
                        value = isProfile ? queryMat[nt * q->L + j]
                                          : static_cast<int8_t>(queryMat[nt * alphabetSize + querySequence[j]] + compositionBias[j]);
                    }
                    *signedIt++ = value;
                }
            }
        }
    }

    int score(const unsigned char *db_sequence, int32_t db_length) const {
        const int best = signedScore((const simd_int *) profileSigned, hSigned, signedSegLen, db_sequence, db_length);
        return std::min(best, 255 - static_cast<int>(bias));
    }

    int score(const unsigned char *db_sequence, int32_t db_length, int &bestDiagonal) const {
        bestDiagonal = 0;
        return scoreImpl<true>(db_sequence, db_length, bestDiagonal);
    }

    int saturationScore() const {
        return 255 - static_cast<int>(bias);
    }

    int scoreExact(const unsigned char *db_sequence, int32_t db_length, int &bestDiagonal) const {
        std::vector<int> exactPrev(queryLength + 1, 0);
        std::vector<int> exactCurr(queryLength + 1, 0);
        int best = 0;
        bestDiagonal = 0;
        for (int32_t j = 0; j < db_length; j++) {
            const int nt = db_sequence[j];
            for (int32_t i = 0; i < queryLength; i++) {
                const int subst = isProfile
                        ? queryMat[nt * queryLength + i]
                        : queryMat[nt * alphabetSize + querySequence[i]] + compositionBias[i];
                const int cell = std::max(exactPrev[i] + subst, 0);
                exactCurr[i + 1] = cell;
                if (cell > best) {
                    best = cell;
                    bestDiagonal = i - j;
                }
            }
            std::swap(exactPrev, exactCurr);
        }
        return best;
    }

private:
    // TrackDiagonal is a compile-time flag so the non-tracking path generates exactly the code
    // it would without the diagonal bookkeeping.
    template <bool TrackDiagonal>
    int scoreImpl(const unsigned char *db_sequence, int32_t db_length, int &bestDiagonalOut) const {
        int i; // position in query bands (0,..,W-1)
        int j; // position in db sequence (0,..,dbseq_length-1)
        const int element_count = (VECSIZE_INT * 4);
        // width of bands in query and score matrix = ceil(queryLength / element_count)
        const int W = (queryLength + (element_count - 1)) / element_count;

        simd_int S; // element_count unsigned bytes holding S(b*W+i,j)
        simd_int Smax = simdi_setzero();
        int trackedBest = 0;      // running max, only maintained when TrackDiagonal
        int trackedDiagonal = 0;  // diagonal (queryPos - dbPos) that produced trackedBest
        simd_int Soffset; // all scores in query profile are shifted up by Soffset to obtain pos values
        simd_int *s_prev, *s_curr; // pointers to Score(i-1,j-1) and Score(i,j), resp.
        simd_int *qji; // query profile score in row j (for residue x_j)
        simd_int *s_prev_it, *s_curr_it;
        simd_int *query_profile_it = (simd_int *) profileByte;

        // Load the score offset to all byte elements of Soffset
        Soffset = simdi8_set(bias);
        s_curr = vHStore;
        s_prev = vHLoad;

        memset(vHStore, 0, W * sizeof(simd_int));
        memset(vHLoad, 0, W * sizeof(simd_int));

        // loop over db sequence positions
        for (j = 0; j < db_length; ++j) {
            // Get address of query scores for row j
            qji = query_profile_it + db_sequence[j] * W;

            // Load the next S value
            S = simdi_load(s_curr + W - 1);
            S = simdi8_shiftl(S, 1);

            std::swap(s_prev, s_curr);
            s_curr_it = s_curr;
            s_prev_it = s_prev;

            // loop over query band positions
            for (i = 0; i < W; ++i) {
                // Saturated addition and subtraction to score S(i,j)
                // S(i,j) = S(i-1,j-1) + (q(i,x_j) + Soffset)
                S = simdui8_adds(S, *(qji++));
                // S(i,j) = max(0, S(i,j) - Soffset)
                S = simdui8_subs(S, Soffset);
                // store S to s_curr[i]
                simdi_store(s_curr_it++, S);
                // Smax(i,j) = max(Smax(i,j), S(i,j))
                Smax = simdui8_max(Smax, S);

                // Load the next S and Smax values
                S = simdi_load(s_prev_it++);
            }

            if (TrackDiagonal) {
                // Smax only ever grows, so a bigger horizontal max means this column j produced a
                // new best cell. That happens at most 255 times (byte scores), so locating it by
                // scanning the column is cheap; the per-column cost is one horizontal max.
                const int columnBest = (int) simdi8_hmax(Smax);
                if (columnBest > trackedBest) {
                    trackedBest = columnBest;
                    const unsigned char *cells = (const unsigned char *) s_curr;
                    // visit query positions in increasing order, so ties go to the smallest one
                    for (int lane = 0; lane < element_count; lane++) {
                        for (int band = 0; band < W; band++) {
                            // striped layout: query position = band + lane * W (createQueryProfile)
                            const int queryPos = band + lane * W;
                            if (queryPos >= queryLength) {
                                break;  // padded lanes, never the real maximum
                            }
                            if ((int) cells[band * element_count + lane] == columnBest) {
                                trackedDiagonal = queryPos - j;
                                lane = element_count;  // break out of both loops
                                break;
                            }
                        }
                    }
                }
            }
        }

        if (TrackDiagonal) {
            bestDiagonalOut = trackedDiagonal;
        }
        return hmax((unsigned char *) &Smax, element_count);
    }

    size_t maxSequenceLength;
    int aaSize;
    bool aaBiasCorrection;
    float aaBiasCorrectionScale;

    int32_t queryLength;
    bool isProfile;
    int32_t alphabetSize;
    int32_t maxSegLen;
    uint8_t bias;

    int8_t *profileByte;
    simd_int *vHStore;
    simd_int *vHLoad;

    int8_t *querySequence;
    int8_t *compositionBias;
    float *tmpCompositionBias;
    int8_t *queryMat;

    int32_t signedSegLen;
    int8_t *profileSigned;
    simd_int *hSigned;
};

UngappedAligner::Impl *createImpl(size_t maxSequenceLength, int aaSize,
                                  bool aaBiasCorrection, float aaBiasCorrectionScale) {
    return new Impl(maxSequenceLength, aaSize, aaBiasCorrection, aaBiasCorrectionScale);
}
