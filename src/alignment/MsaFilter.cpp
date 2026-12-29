//
// Created by mad on 2/3/16.
//

#include <Debug.h>
#include <Util.h>
#include "MsaFilter.h"
#include "simd.h"
#include "MathUtil.h"
#include "MultipleAlignment.h"

MsaFilter::MsaFilter(int maxSeqLen, int maxSetSize, SubstitutionMatrix *m, int gapOpen, int gapExtend) :
    // TODO allow changing these?
    PLTY_GAPOPEN(6.0f), PLTY_GAPEXTD(1.0f), gapOpen(gapOpen), gapExtend(gapExtend) {
    this->m = m;
    this->maxSeqLen = maxSeqLen;
    this->maxSetSize = maxSetSize;
    this->Nmax = new int[maxSeqLen + 2];       // position-dependent maximum-sequence-identity threshold for filtering? (variable used in former version was idmax)
    this->idmaxwin = new int[maxSeqLen + 2];   // minimum value of idmax[i-WFIL,i+WFIL]
    this->N = new int[maxSeqLen + 2];  // N[i] number of already accepted sequences at position i
    this->in = (char*)malloc((maxSetSize + 1) * sizeof(char));  // in[k]=1: seq k has been accepted; in[k]=0: seq k has not yet been accepted at current seqid
    this->inkk = (char*)malloc((maxSetSize + 1) * sizeof(char));  // inkk[k]=1 iff in[ksort[k]]=1 else 0;
    this->seqid_prev = (int*)malloc((maxSetSize + 1) * sizeof(int));  // maximum-sequence-identity threshold used in previous round of filtering (with lower seqid)
    this->first = (int*)malloc(maxSetSize * sizeof(int));         // first non-gap position in sequence k
    this->last = (int*)malloc(maxSetSize * sizeof(int));          // last  non-gap position in sequence k
    this->nres = (int*)malloc(maxSetSize * sizeof(int));
    this->ksort = (int*)malloc(maxSetSize * sizeof(int));
    this->display = (char*)malloc((maxSetSize + 2) * sizeof(char));
    this->keep = (char*)malloc(maxSetSize * sizeof(char));
    this->X = (const char **) malloc(maxSetSize * sizeof(char **));
    this->keep_local = (char **) malloc(maxSetSize * sizeof(char **));
}

MsaFilter::~MsaFilter() {
    delete [] Nmax;
    delete [] idmaxwin;
    delete [] N;
    free(in);
    free(inkk);
    free(seqid_prev);
    free(first);
    free(last);
    free(nres);
    free(ksort);
    free(display);
    free(keep);
    free(X);
    free(keep_local);
}

void MsaFilter::increaseSetSize(int newSetSize) {
    if (newSetSize > maxSetSize) {
        maxSetSize = std::max(newSetSize + 2, static_cast<int>(newSetSize * 1.5));
        in = (char*)realloc(in, (maxSetSize + 1) * sizeof(char));
        inkk = (char*)realloc(inkk, (maxSetSize + 1) * sizeof(char));
        seqid_prev = (int*)realloc(seqid_prev, (maxSetSize + 1) * sizeof(int));
        first = (int*)realloc(first, maxSetSize * sizeof(int));
        last = (int*)realloc(last, maxSetSize * sizeof(int));
        nres = (int*)realloc(nres, maxSetSize * sizeof(int));
        ksort = (int*)realloc(ksort, maxSetSize * sizeof(int));
        display = (char*)realloc(display, (maxSetSize + 2) * sizeof(char));
        keep = (char*)realloc(keep, maxSetSize * sizeof(char));
        X = (const char **) realloc(X, maxSetSize * sizeof(char **));
        keep_local = (char **) realloc(keep_local, maxSetSize * sizeof(char **));
    }
}

size_t MsaFilter::filter(MultipleAlignment::MSAResult &msa, std::vector<Matcher::result_t> &alnResults, int coverage, const std::vector<int> & qid_vec, float qsc, int max_seqid, int Ndiff, int filterMinEnable) {
    size_t filteredSize = filter(msa.setSize, msa.centerLength, coverage, qid_vec, qsc, max_seqid, Ndiff, filterMinEnable, (const char **) msa.msaSequence, true);
    if (!alnResults.empty()) {
        // alignmentResults does not include the query
        for (size_t i = 0, j = 0; j < msa.setSize - 1; j++) {
            if (keep[j + 1] != 0) {
                if (i < j) {
                    std::swap(alnResults[i], alnResults[j]);
                }
                i++;
            }
        }
        alnResults.resize(filteredSize - 1);
    }
    return filteredSize;
}

static inline bool isPairTooSimilar(const simd_int *XK, int firstK, int lastK, int nresK,
                                    const simd_int *XJ, int firstJ, int lastJ, float diffMinFrac,
                                    const simd_int NAAx16) {
    const int first_kj = (firstK > firstJ) ? firstK : firstJ;
    const int last_kj = (lastK < lastJ) ? lastK : lastJ;
    int cov_kj = last_kj - first_kj + 1;
    if (cov_kj <= 0) {
        return false;
    }
    const int minLen = (nresK < cov_kj) ? nresK : cov_kj;
    const int diff_suff = int(diffMinFrac * minLen + 0.999);  // nres[j]>nres[k] anyway because of sorting
    if (diff_suff <= 0) {
        return false;
    }
    int pairDiff = 0;
    constexpr int SIMD_BYTES = VECSIZE_INT * 4;
    const int first_kj_simd = first_kj / SIMD_BYTES;
    const int last_kj_simd = last_kj / SIMD_BYTES + 1;
    // coverage correction for simd
    // because we do not always hit the right start with simd.
    // This works because all sequence vector are initialized with GAPs so the sequnces is surrounded by GAPs
    cov_kj += (first_kj - first_kj_simd * SIMD_BYTES) + (last_kj_simd * SIMD_BYTES - (last_kj + 1));

    for (int s = first_kj_simd; s < last_kj_simd; ++s) {
        // None SIMD function
        // enough different residues to accept? => break
        // if (X[k][i] >= NAA || X[j][i] >= NAA)
        //    cov_kj--;
        // else if (X[k][i] != X[j][i] && ++diff >= diff_suff)
        //    break; // accept (k,j)
        const simd_int vxK = XK[s];
        const simd_int vxJ = XJ[s];
#if defined(AVX512)
        const __mmask64 noAa = _mm512_cmpgt_epi8_mask(vxK, NAAx16) | _mm512_cmpgt_epi8_mask(vxJ, NAAx16);
        cov_kj -= simd_popcount(static_cast<uint64_t>(noAa));
        pairDiff += SIMD_BYTES - simd_popcount(static_cast<uint64_t>(_mm512_cmpeq_epi8_mask(vxK, vxJ) | noAa));
#else
        const simd_int NO_AA_K = simdi8_gt(vxK, NAAx16);  // pos without amino acid in seq k
        const simd_int NO_AA_J = simdi8_gt(vxJ, NAAx16);  // pos without amino acid in seq j

        // Compute mask indicating positions with GAP, ANY or ENDGAP in seq k or j
        const simd_int NO_AA = simdi_or(NO_AA_K, NO_AA_J);
        cov_kj -= simdi8_mask_popcount(NO_AA);  // subtract positions that should not contribute to coverage

        // Count positions where k and j have different amino acids, which is equal to SIMD_BYTES minus the
        // number of positions for which either j and k are equal or which contain ANY, GAP, or ENDGAP
        pairDiff += SIMD_BYTES - simdi8_mask_popcount(simdi_or(simdi8_eq(vxK, vxJ), NO_AA));
#endif
        if (pairDiff >= diff_suff) {
            return false;
        }
    }
    return (float(pairDiff) <= diffMinFrac * cov_kj && cov_kj > 0);
}

size_t MsaFilter::filter(const int N_in_total, const int L, const int coverage, const std::vector<int> & qid_vec,
                         const float qsc, const int max_seqid, int Ndiff, int filterMinEnable, const char **X_in, const bool shuffleMsa) {

    increaseSetSize(N_in_total);
    memset(keep, 0, N_in_total*sizeof(char));
    if (qid_vec.size() > 1) {
        qSeqId.resize(N_in_total);
        const char *query = X_in[0];
        for (int k = 1; k < N_in_total; k++) {
            int nr = 0;
            int nid = 0;
            const char *seqk = X_in[k];
            for (int i = 0; i < L; ++i) {
                const bool isAa = (seqk[i] < MultipleAlignment::NAA);
                nr += isAa;
                nid += (isAa && seqk[i] == query[i]);
            }
            qSeqId[k] = (nr > 0) ? static_cast<int>(100.0f * (static_cast<float>(nid) / static_cast<float>(nr))) : INT_MIN;
        }
    }
    int N_keep_total = 0;
    for (size_t qid_idx = 0; qid_idx < qid_vec.size(); qid_idx++) {
        int n = 0;
        int N_in_bucket = 0;

        int qid;
        if(qid_vec.size() == 1){
            if(N_in_total < filterMinEnable){
                memset(keep, 1, N_in_total*sizeof(char));
                keep[0] = 2;
                N_keep_total = N_in_total - 1;
                break;
            }
            qid = qid_vec[0];
            N_in_bucket = N_in_total;
            for (int k = 0; k < N_in_total; k++) {
                X[k] = X_in[k];
                keep_local[k] = &keep[k];
            }
        }else {
            if (qid_idx == qid_vec.size() - 1) {
                break;
            }
            qid = 0;
            // add query
            X[0] = X_in[0];
            keep_local[0] = &keep[0];
            N_in_bucket++;
            const int qidLo = qid_vec[qid_idx];
            const int qidHi = qid_vec[qid_idx + 1];
            for (int k = 1; k < N_in_total; k++) {
                if (qSeqId[k] > qidLo && qSeqId[k] <= qidHi) {
                    X[N_in_bucket] = X_in[k];
                    keep_local[N_in_bucket] = &keep[k];
                    N_in_bucket++;
                }
            }
            if (N_in_bucket < filterMinEnable) {
                for(int k = 1; k < N_in_bucket; k++){
                    *keep_local[k] = 1;
                }
                *keep_local[0] = 2;
                N_keep_total += N_in_bucket - 1;
                continue;
            }
        }
        int N_in = N_in_bucket;
        int seqid1 = 20;
        // X[k][i] contains column i of sequence k in alignment (first seq=0, first char=1) (0-3: ARND ..., 20:X, 21:GAP)
//    char** X = (char **) &msaSequence;

        // In the beginnning, keep[k] is 1 for all regular amino acid sequences and 0 for all others (ss_conf, ss_pred,...)
        // In the end, keep[k] will be 1 for all regular representative sequences kept in the alignment, 0 for all others
        // Sequences with keep[k] = 2 will cannot be filtered out and will remain in the alignment.
        // If a consensus sequence exists it has k = kfirst and keep[k] = 0, since it should not enter into the profile calculation.
        const int WFIL = 25;            // see previous line

        int diffNmax = Ndiff;    // current  maximum difference of Nmax[i] and Ndiff
        int diffNmax_prev = 0;   // previous maximum difference of Nmax[i] and Ndiff
        int seqid;  // current  maximum value for the position-dependent maximum-sequence-identity thresholds in idmax[]
        int seqid_step = 0;         // previous increment of seqid

        float diff_min_frac;  // minimum fraction of differing positions between sequence j and k needed to accept sequence k
        float qdiff_max_frac = 0.9999 - 0.01 * qid;  // maximum allowable number of residues different from query sequence
        int diff = 0;  // number of differing positions between sequences j and k (counted so far)
        int qdiff_max;  // maximum number of residues required to be different from query
        int kk;                   // index for sequence from 1 to N_in
        int k, j;                 // k=ksort[kk]
        int i;                    // counts residues
        int kfirst = 0;           // index of first real sequence

        // map data to X
        for (k = 0; k < N_in; ++k) {
            // sequence 0 is the center (query)
            *keep_local[k] = (k == 0) ? 2 : 1;
        }
        // Initialize in[k]
        for (n = k = 0; k < N_in; ++k) {
            if (*keep_local[k] == 2) {
                in[k] = 2;
                n++;
            } else {
                in[k] = 0;
            }
        }
        // Determine first[k], last[k]?
        for (k = 0; k < N_in; ++k)  // do this for ALL sequences, not only those with in[k]==1 (since in[k] may be display[k])
        {
            for (i = 0; i < L; ++i)
                if (X[k][i] < MultipleAlignment::NAA)
                    break;
            first[k] = i;
            for (i = (L - 1); i > 0; i--)
                if (X[k][i] < MultipleAlignment::NAA)
                    break;
            last[k] = i;
        }

        // Determine number of residues nres[k]?
        for (k = 0;
             k < N_in; ++k)  // do this for ALL sequences, not only those with in[k]==1 (since in[k] may be display[k])
        {
            int nr = 0;
            for (i = first[k]; i <= last[k]; ++i)
                if (X[k][i] < MultipleAlignment::NAA)
                    nr++;
            this->nres[k] = nr;
//        printf("%d nres=%3i  first=%3i  last=%3i\n",k,nr,first[k],last[k]);
            if (nr == 0)
                *keep_local[k] = 0;
        }

        std::pair<int, int> *tmpSort = new std::pair<int, int>[N_in];
        // create sorted index according to length (needed for the pairwise seq. id. comparision); afterwards, nres[ksort[kk]] is sorted by size
        for (k = 0; k < N_in; ++k) {
            tmpSort[k].first = nres[k];
            tmpSort[k].second = k;
        }
        //Sort sequences after query (first sequence) in descending order
        struct sortPairDesc {
            bool operator()(const std::pair<int, int> &left, const std::pair<int, int> &right) const {
                return left.first > right.first;
            }
        };
        std::stable_sort(tmpSort + 1, tmpSort + N_in, sortPairDesc());
        for (k = 0; k < N_in; ++k) {
            ksort[k] = tmpSort[k].second;
        }
        delete[] tmpSort;

        for (kk = 0; kk < N_in; ++kk) {
            inkk[kk] = in[ksort[kk]];
        }

        // Initialize N[i], idmax[i], idprev[i]
        for (i = 0; i < first[kfirst]; ++i)
            N[i] = 0;
        for (i = first[kfirst]; i <= last[kfirst]; ++i)
            N[i] = 1;
        for (i = last[kfirst] + 1; i < L; ++i)
            N[i] = 0;
        for (i = 0; i < L; ++i) {
            Nmax[i] = 0;
            idmaxwin[i] = -1;
        }
        for (k = 0; k < N_in; ++k) {
            seqid_prev[k] = INT_MIN;
        }
        rejector.assign(N_in, -1);
        acceptedPrev.clear();
        for (kk = 0; kk < N_in; ++kk) {
            if (inkk[kk]) {
                const int ak = ksort[kk];
                acceptedPrev.emplace_back(kk, ak, first[ak], last[ak], X[ak]);
            }
        }
        if (Ndiff <= 0 || Ndiff >= N_in) {
            seqid1 = max_seqid;
            Ndiff = N_in;
            diffNmax = Ndiff;
        }

        // Check coverage and sim-to-query criteria for each sequence k
        for (k = 0; k < N_in; ++k) {
            if (*keep_local[k] == 0 || *keep_local[k] == 2)
                continue;  // seq k not regular sequence OR is marked sequence
            if (100 * nres[k] < coverage * L) {
                *keep_local[k] = 0;
                continue;
            }  // coverage too low? => reject once and for all

            float qsc_sum = 0.0;

            // Check if score-per-column with query is at least qsc
            if (qsc > -10) {
                float qsc_min = qsc * nres[k];  // minimum total score of seq k with query

                int gapq = 0, gapk = 0;  // number of consecutive gaps in query or k'th sequence at position i
                for (int i = first[k]; i <= last[k]; ++i) {
                    if (X[k][i] < 20) {
                        gapk = 0;
                        if (X[kfirst][i] < 20) {
                            gapq = 0;
                            qsc_sum += static_cast<float>(m->subMatrix[(int) X[kfirst][i]][(int) X[k][i]]);
                        } else if (X[kfirst][i] == MultipleAlignment::ANY)
                            // Treat score of X with other amino acid as 0.0
                            continue;
                        else if (gapq++)
                            qsc_sum -= PLTY_GAPEXTD;
                        else
                            qsc_sum -= PLTY_GAPOPEN;
                    } else if (X[k][i] == MultipleAlignment::ANY)
                        // Treat score of X with other amino acid as 0.0
                        continue;
                    else if (X[kfirst][i] < 20) {
                        gapq = 0;
                        if (gapk++)
                            qsc_sum -= PLTY_GAPEXTD;
                        else
                            qsc_sum -= PLTY_GAPOPEN;
                    }
                }
//        printf("k=%3i qsc=%6.2f\n",k,qsc_sum);
                if (qsc_sum < qsc_min) {
                    *keep_local[k] = 0;
                    continue;
                }  // too different from query? => reject once and for all
            }
//                  printf("  diff=%4i\n",diff);
            //Check if sequence similarity with query at least qid?
            if (qdiff_max_frac < 0.999) {

                qdiff_max = int(qdiff_max_frac * nres[k] + 0.9999);
//                  printf("k=%-4i  nres=%-4i  qdiff_max=%-4i first=%-4i last=%-4i",k,nres[k],qdiff_max,first[k],last[k]);
                diff = 0;
                for (int i = first[k]; i <= last[k]; ++i)
                    // enough different residues to reject based on minimum qid with query? => break
                    if (X[k][i] < MultipleAlignment::NAA
                        && X[k][i] != X[kfirst][i] && ++diff >= qdiff_max)
                        break;
//                  printf("  diff=%4i\n",diff);
                if (diff >= qdiff_max) {
                    *keep_local[k] = 0;
                    continue;
                }  // too different from query? => reject once and for all
            }
            // printf("%d  qsc=%6.2f  %d  %d qid=%6.2f  \n",k,qsc_sum/nres[k],nres[k], diff, 100.0*(1.0-(float)(diff)/nres[k]));
        }

        // If no sequence left, issue warning and put back first real sequence into alignment
        int nn = 0;
        for (k = 0; k < N_in; ++k) {
            if (*keep_local[k] > 0) {
                nn++;
            }
        }

        if (nn == 0) {
            for (k = 0; k < N_in; k++) {
                if (display[k] != 2) {
                    *keep_local[k] = 1;
                    break;
                }
            }
            if (*keep_local[k] == 1) {
//            Debug(Debug::WARNING) << "Warning in " << __FILE__ << ":" << __LINE__
//            << ": " << __func__ << ":" << "\n";
//            Debug(Debug::WARNING)
//            << "\tFiltering removed all sequences in alignment. Inserting back first sequence.\n";
                ;
            } else if (display[kfirst] == 2) {  // the only sequence in the alignment is the consensus sequence :-(
//            Debug(Debug::WARNING) << "Warning in " << __FILE__ << ":" << __LINE__
//            << ": " << __func__ << ":" << "\n";
//            Debug(Debug::WARNING)
//            << "\tAlignment contains no sequence except consensus sequence. Using consensus sequence for searching.\n";
                ;
            } else {
                Debug(Debug::WARNING) << "The alingment %s does not contain any sequences.\n";
            }
        }

        // If min required seqid larger than max required seqid, return here without doing pairwise seqid filtering
        if (seqid1 > max_seqid) {
            N_keep_total += nn;
            continue;
        }

        const simd_int NAAx16 = simdi8_set(MultipleAlignment::NAA - 1);

        // Successively increment idmax[i] at positons where N[i]<Ndiff
        seqid = seqid1;
        while (seqid <= max_seqid) {
            bool stop = true;
            // Update Nmax[i]
            diffNmax_prev = diffNmax;
            diffNmax = 0;
            for (i = 0; i < L; ++i) {
                int max = 0;
                for (j = std::max(0, std::min(L - 2 * WFIL + 1, i - WFIL));
                     j < std::min(L, std::max(2 * WFIL, i + WFIL)); ++j)
                    if (N[j] > max)
                        max = N[j];
                if (Nmax[i] < max)
                    Nmax[i] = max;
                if (Nmax[i] < Ndiff) {
                    stop = false;
                    idmaxwin[i] = seqid;
                    if (diffNmax < Ndiff - Nmax[i])
                        diffNmax = Ndiff - Nmax[i];
                }
            }

            if (stop) {
                break;
            }

            acceptedCur.clear();
            size_t prevEnd = 0;
            const size_t prevSize = acceptedPrev.size();

            // Loop over all candidate sequences kk (-> k)
            for (kk = 0; kk < N_in; ++kk) {
                while (prevEnd < prevSize && acceptedPrev[prevEnd].kk < kk) {
                    prevEnd++;
                }
                if (inkk[kk])
                    continue;   // seq k already accepted
                k = ksort[kk];
                if (!(*keep_local[k]))
                    continue;  // seq k is not regular aa sequence or already suppressed by coverage or qid criterion
                if (*keep_local[k] == 2) {
                    inkk[kk] = 2;
                    acceptedCur.emplace_back(kk, k, first[k], last[k], X[k]);
                    continue;
                }  // accept all marked sequences (no n++, since this has been done already)

                // Calculate max-seq-id threshold seqidk for sequence k (as maximum over idmaxwin[i])
                if (seqid >= 100) {
                    in[k] = inkk[kk] = 1;
                    n++;
                    acceptedCur.emplace_back(kk, k, first[k], last[k], X[k]);
                    continue;
                }

                int seqidk = seqid1;
                for (i = first[k]; i <= last[k]; ++i)
                    if (idmaxwin[i] > seqidk)
                        seqidk = idmaxwin[i];
                if (seqidk <= seqid_prev[k])
                    continue;  // sequence has already been rejected at this seqidk threshold => reject this time
                seqid_prev[k] = seqidk;
                diff_min_frac = 0.9999 - 0.01 *
                                         seqidk;  // min fraction of differing positions between sequence j and k needed to accept sequence k

                const simd_int *XK = (const simd_int *) X[k];
                bool rejected = false;
                const int prevRej = rejector[k];
                if (prevRej >= 0 && isPairTooSimilar(XK, first[k], last[k], nres[k],
                                                     (const simd_int *) X[prevRej], first[prevRej], last[prevRej], diff_min_frac, NAAx16)) {
                    rejected = true;
                }
                if (!rejected) {
                    for (size_t a = 0; a < prevEnd; ++a) {
                        const AcceptedEntry &ae = acceptedPrev[a];
                        if (ae.k != prevRej && isPairTooSimilar(XK, first[k], last[k], nres[k], (const simd_int *) ae.x, ae.first, ae.last, diff_min_frac, NAAx16)) {
                            rejector[k] = ae.k;
                            rejected = true;
                            break;
                        }
                    }
                }
                if (!rejected) {
                    for (size_t a = 0; a < acceptedCur.size(); ++a) {
                        const AcceptedEntry &ae = acceptedCur[a];
                        if (isPairTooSimilar(XK, first[k], last[k], nres[k], (const simd_int *) ae.x, ae.first, ae.last, diff_min_frac, NAAx16)) {
                            rejector[k] = ae.k;
                            rejected = true;
                            break;
                        }
                    }
                }

                if (!rejected)  // accept k
                {
                    in[k] = inkk[kk] = 1;
                    n++;
                    acceptedCur.emplace_back(kk, k, first[k], last[k], X[k]);
                    for (i = first[k]; i <= last[k]; ++i)
                        N[i]++;  // update number of sequences at position i
                }
            }  // End Loop over all candidate sequences kk

            if (!acceptedCur.empty()) {
                acceptedTmp.resize(acceptedPrev.size() + acceptedCur.size());
                std::merge(acceptedPrev.begin(), acceptedPrev.end(),
                           acceptedCur.begin(), acceptedCur.end(),
                           acceptedTmp.begin(),
                           AcceptedEntry::compareByKk);
                acceptedPrev.swap(acceptedTmp);
            }

            // Increment seqid
            seqid_step = std::max(
                    1, std::min(5, diffNmax / (diffNmax_prev - diffNmax + 1) * seqid_step / 2));
            seqid += seqid_step;

        }  // End Loop over seqid

//    Debug(Debug::WARNING) << n << " out of " << N_in << " sequences passed filter (";
//    if (coverage) {
//        Debug(Debug::WARNING) << coverage << "% min coverage, ";
//    }
//    if (qid) {
//        Debug(Debug::WARNING) << qid << "% min sequence identity to query, ";
//    }
//    if (qsc > -10) {
//        Debug(Debug::WARNING) << qsc << " bits min score per column to query, ";
//    }
//    if (Ndiff < N_in && Ndiff > 0) {
//        Debug(Debug::WARNING)
//        << "up to " << seqid
//        << "% position-dependent max pairwise sequence identity)\n";
//    } else {
//        Debug(Debug::WARNING) << seqid1 << "% max pairwise sequence identity)\n";
//    }

        for (k = 0; k < N_in; ++k) {
            *keep_local[k] = in[k];
        }

        // dont add per bucket query
        N_keep_total += n - 1;
    }
    if (shuffleMsa) {
        shuffleSequences(X_in, N_in_total);
    }
    // add only first query back
    return N_keep_total + 1;
}

void MsaFilter::shuffleSequences(const char ** X, size_t setSize) {
    for (size_t i = 0, j = 0; j < setSize; j++) {
        if (keep[j] != 0) {
            if (i < j) {
                const char* temp = X[i];
                X[i] = X[j];
                X[j] = temp;
            }
            i++;
        }
    }
}

void MsaFilter::getKept(bool *kept, size_t setSize) {
    for (size_t i = 0; i < setSize; i++) {
        kept[i] = keep[i] != 0;
    }
}

void MsaFilter::pruneAlignment(char ** msaSequence, int N_in, int L) {
    int   bg = 5;  // below this number of end gaps the loose HSP pruning score is used
    float bl = 0.0;   // minimum per-residue bit score with query at ends of HSP for loose end pruning
    float bs = 0.8;   // minimum per-residue bit score with query at ends of HSP for strict end pruning
    for(int seqIdx = 1; seqIdx < N_in; seqIdx++ ){
        int qfirst = 0;             // index of first query residue in pairwise alignment
        for(int i = 0; i < L; i++){
            if(msaSequence[seqIdx][i]==MultipleAlignment::GAP){
                qfirst++;
            }else{
                break;
            }
        }
        int qlast  = L - 1;         // index of last  query residue in pairwise alignment
        for(int i = qlast; i >= 0; i--){
            if(msaSequence[seqIdx][i]==MultipleAlignment::GAP){
                qlast--;
            }else{
                break;
            }
        }
        // Count gaps in template that are aligned with match residues to the left of HSP
        int gapsleft= qfirst;
        int gapsright= L - qlast;
        float bleft   = (gapsleft  >= bg) ? bs : bl;
        float bright =  (gapsright >= bg) ? bs : bl;
        int i1 = 0;
        int i2 = L;

        if( bleft > -9){
            i1 = prune(0,     L, bleft,  msaSequence[0], msaSequence[seqIdx]);
        }
        if (bright > -9)
        {
            i2 = prune(L - 1, 0, bright, msaSequence[0], msaSequence[seqIdx]);
        }
        if(i1 > 0){
            for (int i = 0; i <= i1; i++) {
                msaSequence[seqIdx][i]=MultipleAlignment::GAP;
            }
        }
        if(i2 < L - 1){
            for (int i = i2;  i< L; i++) {
                msaSequence[seqIdx][i]=MultipleAlignment::GAP;
            }
        }
    }

}


int MsaFilter::prune(int start, int end, float b, char * query, char *target) {
    float smin  = 0.0;
    float score = 0.0;
    bool gap = false;
    int i_ret = start;
    bool rev = false;
    int pos = start;
    if(end < start){
        int tmp = start;
        start = end;
        end = tmp;
        rev = true;
    }
    for(int i = start; i < end; i++) {
        if(rev == true){
            if( pos < i_ret - 20.0)
                break;
        }else{
            if( pos > i_ret + 20.0)
                break;
        }
        smin += b;
        if(query[pos] < MultipleAlignment::NAA && target[pos] < MultipleAlignment::NAA) {
            score += (static_cast<float>(m->subMatrix[(int)query[pos]][(int)target[pos]]) ) * 0.3322;
            gap = false;
        } else if(query[pos] == MultipleAlignment::GAP  || target[pos] == MultipleAlignment::GAP) {
            score -= (gap == false) ? static_cast<float>(gapOpen)* 0.3322 : static_cast<float>(gapExtend) * 0.3322;
            gap = true;
        }
        if (score < smin) {
            i_ret = pos;
            smin=0; score=0;
        }
        pos += (rev==true)? -1 : +1;
    }
    return i_ret;
}
