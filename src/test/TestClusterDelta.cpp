#include "ClusterDelta.h"
#include "PrefilteringIndexReader.h"
#include "SubstitutionMatrix.h"
#include "ReducedMatrix.h"
#include "MappingReader.h"
#include "Sequence.h"
#include "DBWriter.h"
#include "DBReader.h"
#include "Matcher.h"
#include "Parameters.h"
#include "FileUtil.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <random>
#include <string>
#include <vector>

const char *binary_name = "test_clusterdelta";
const char *index_version_compatible = "17";
DEFAULT_PARAMETER_SINGLETON_INIT

static void check(bool cond, const char *msg) {
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        std::exit(EXIT_FAILURE);
    }
}

static void writeStrDb(const std::string &path, int dbtype, const std::vector<std::string> &items, bool addNl) {
    DBWriter w(path.c_str(), (path + ".index").c_str(), 1, Parameters::WRITER_ASCII_MODE, dbtype);
    w.open();
    for (size_t i = 0; i < items.size(); ++i) {
        std::string s = addNl ? (items[i] + "\n") : items[i];
        w.writeData(s.c_str(), s.size(), static_cast<DBKeyType>(i), 0);
    }
    w.close();
}

int main() {
    Parameters &par = Parameters::getInstance();
    par.initMatrices();
    SubstitutionMatrix subMat(par.scoringMatrixFile.values.aminoacid().c_str(), 2.0f, 0.0f);
    std::string dir = "/tmp/mmseqs_test_clusterdelta_" + std::to_string(getpid());
    check(FileUtil::makeDir(dir.c_str()), "mkdir temp");

    // Build synthetic DB with:
    //  - empty cluster (0 members)
    //  - small packed clusters (1..6 members, including non-standard AAs U/O/z/a, N/C flanks, long runs >128M & >64I)
    //  - multi-cluster overlapping secondary member & secondary-only cluster (EnvDB-style)
    //  - unaligned (_clu key-only) cluster
    //  - giant cluster (360 members crossing 256-member sub-frame boundary)
    //  - taxonomy mapping file
    std::mt19937 rng(12345);
    const char *AA = "ACDEFGHIKLMNPQRSTVWY";

    const int nClusters = 37;
    std::vector<std::string> bSeqs(nClusters);
    std::vector<std::string> cSeqs;
    std::vector<std::string> cHdrs;
    std::vector<int> cTax;
    struct Edge {
        int bId;
        int cId;
        bool hasAln;
        int qStart, qEnd, tStart, tEnd, score;
        float seqId;
        double eval;
        std::string btUncomp;
    };
    std::vector<std::vector<Edge>> clusterEdges(nClusters);

    auto randSeq = [&](int len) {
        std::string s(len, 'A');
        for (int i = 0; i < len; ++i) s[i] = AA[rng() % 20];
        return s;
    };

    for (int b = 0; b < nClusters; ++b) {
        bSeqs[b] = randSeq(b == 10 ? 220 : (60 + (b % 5) * 40));
    }

    auto addMemberFromB = [&](int b, int qStart, int span, int nFlank, int cFlank,
                              double mutRate, double insRate, double delRate,
                              bool addExotic, int taxId, const std::string &hdrTag) -> int {
        const std::string &B = bSeqs[b];
        std::string C = randSeq(nFlank);
        std::string bt;
        int qp = qStart;
        int qEnd = qStart + span - 1;
        while (qp <= qEnd) {
            double r = (rng() % 10000) / 10000.0;
            if (r < insRate && qp > qStart && qp < qEnd) {
                bt.push_back('I');
                qp++;
            } else if (r < insRate + delRate && qp > qStart && qp < qEnd) {
                bt.push_back('D');
                C.push_back(addExotic && (rng() % 5 == 0) ? 'U' : AA[rng() % 20]);
            } else {
                bt.push_back('M');
                if ((rng() % 10000) / 10000.0 < mutRate) {
                    char ch = AA[rng() % 20];
                    if (addExotic && (rng() % 7 == 0)) ch = 'O';
                    if (addExotic && (rng() % 11 == 0)) ch = 'a';
                    C.push_back(ch);
                } else {
                    C.push_back(B[qp]);
                }
                qp++;
            }
        }
        int tEnd = static_cast<int>(C.size()) - 1;
        C += randSeq(cFlank);

        int cid = static_cast<int>(cSeqs.size());
        cSeqs.push_back(C);
        cHdrs.push_back("seq_" + std::to_string(cid) + "_" + hdrTag + " OS=Test OX=" + std::to_string(taxId) + "\n");
        cTax.push_back(taxId);

        Edge e{b, cid, true, qStart, qEnd, nFlank, tEnd, 100 + (cid % 500),
               0.5f + 0.45f * (1.0f - static_cast<float>(mutRate)),
               std::pow(10.0, -(cid % 250)), bt};
        clusterEdges[b].push_back(e);
        return cid;
    };

    // Cluster 0: empty
    // Cluster 1: long exact match run (>150M) + long I run (>70I) + exotic chars
    {
        bSeqs[1] = randSeq(260);
        std::string C = "PRE" + bSeqs[1].substr(0, 160) + bSeqs[1].substr(235, 25) + "POST";
        C[10] = 'U';
        C[11] = 'z';
        int cid = static_cast<int>(cSeqs.size());
        cSeqs.push_back(C);
        cHdrs.push_back("exotic_long_run_header\n");
        cTax.push_back(9606);
        Edge e{1, cid, true, 0, 259, 3, static_cast<int>(C.size()) - 5, 420, 0.98f, 1e-180,
               std::string(160, 'M') + std::string(75, 'I') + std::string(25, 'M')};
        clusterEdges[1].push_back(e);
    }

    int sharedCid = -1;
    // Small clusters 2..9 & 11..34
    for (int b = 2; b < 35; ++b) {
        if (b == 10) continue;
        int nMem = 1 + (b % 6);
        for (int m = 0; m < nMem; ++m) {
            int cid = addMemberFromB(b, m % 5, static_cast<int>(bSeqs[b].size()) - (m % 5) - 2,
                                     m * 3, (m % 2) * 5, 0.20, 0.03, 0.03, (m == 1),
                                     1000 + b * 10 + m, "small");
            if (b == 3 && m == 0) sharedCid = cid;
        }
    }

    // Secondary member in cluster 5
    {
        int span = std::min(static_cast<int>(bSeqs[5].size()), static_cast<int>(cSeqs[sharedCid].size()));
        Edge sec{5, sharedCid, true, 0, span - 1, 0, span - 1, 77, 0.35f, 1.23e-12, std::string(span, 'M')};
        clusterEdges[5].push_back(sec);
    }

    // Cluster 10: giant cluster (360 members crossing 256-member sub-frame boundary)
    for (int m = 0; m < 360; ++m) {
        addMemberFromB(10, 0, 220, m % 5, (m + 1) % 5, 0.15, 0.01, 0.01, false, 5000 + m, "giant");
    }

    // Cluster 35: unaligned (_clu key-only) members
    for (int m = 0; m < 3; ++m) {
        int cid = static_cast<int>(cSeqs.size());
        cSeqs.push_back(randSeq(80 + m * 20));
        cHdrs.push_back("unaligned_" + std::to_string(m) + "\n");
        cTax.push_back(7000 + m);
        Edge e{35, cid, false, 0, 0, 0, 0, 0, 0.0f, 0.0, ""};
        clusterEdges[35].push_back(e);
    }

    // Cluster 36: secondary-only cluster (tests trailing zero-canonical slice)
    {
        int span = std::min(static_cast<int>(bSeqs[36].size()), static_cast<int>(cSeqs[sharedCid].size()));
        Edge sec{36, sharedCid, true, 0, span - 1, 0, span - 1, 55, 0.40f, 1e-5, std::string(span, 'M')};
        clusterEdges[36].push_back(sec);
    }

    std::string bPath = dir + "/db";
    {
        writeStrDb(bPath, Parameters::DBTYPE_AMINO_ACIDS, bSeqs, true);
        writeStrDb(bPath + "_seq", Parameters::DBTYPE_AMINO_ACIDS, cSeqs, true);
        writeStrDb(bPath + "_seq_h", Parameters::DBTYPE_GENERIC_DB, cHdrs, false);

        DBWriter wa((bPath + "_aln").c_str(), (bPath + "_aln.index").c_str(), 1, Parameters::WRITER_ASCII_MODE, Parameters::DBTYPE_ALIGNMENT_RES);
        wa.open();
        for (int b = 0; b < nClusters; ++b) {
            std::string block;
            for (const Edge &e : clusterEdges[b]) {
                if (e.hasAln) {
                    std::string compBt = Matcher::compressAlignment(e.btUncomp);
                    Matcher::result_t r(static_cast<DBKeyType>(e.cId), e.score, 0.0f, 0.0f, e.seqId, e.eval, 0,
                                        e.qStart, e.qEnd, static_cast<int>(bSeqs[b].size()),
                                        e.tStart, e.tEnd, static_cast<int>(cSeqs[e.cId].size()), compBt);
                    std::string buf(compBt.size() + 256, '\0');
                    size_t len = Matcher::resultToBuffer(&buf[0], r, true, false, false);
                    block.append(buf.data(), len);
                } else {
                    block += std::to_string(e.cId) + "\n";
                }
            }
            wa.writeData(block.c_str(), block.size(), static_cast<DBKeyType>(b), 0);
        }
        wa.close();

        FILE *fm = fopen((bPath + "_mapping").c_str(), "w");
        check(fm != NULL, "open mapping");
        for (size_t c = 0; c < cTax.size(); ++c) {
            fprintf(fm, "%zu\t%d\n", c, cTax[c]);
        }
        fclose(fm);
    }

    // Build .idx with INDEX_SUBSET_CLUSTER_DELTA | NO_PREFILTER | NO_SEQUENCE_LOOKUP
    std::string idxPath = bPath + ".idx";
    {
        DBReader<DBKeyType> dbr1(bPath.c_str(), (bPath + ".index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        DBReader<DBKeyType> dbr2((bPath + "_seq").c_str(), (bPath + "_seq.index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        DBReader<DBKeyType> hdbr2((bPath + "_seq_h").c_str(), (bPath + "_seq_h.index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        DBReader<DBKeyType> alndbr((bPath + "_aln").c_str(), (bPath + "_aln.index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        dbr1.open(DBReader<DBKeyType>::NOSORT);
        dbr2.open(DBReader<DBKeyType>::NOSORT);
        hdbr2.open(DBReader<DBKeyType>::NOSORT);
        alndbr.open(DBReader<DBKeyType>::NOSORT);

        int subset = Parameters::INDEX_SUBSET_NO_PREFILTER | Parameters::INDEX_SUBSET_NO_SEQUENCE_LOOKUP | Parameters::INDEX_SUBSET_CLUSTER_DELTA;
        PrefilteringIndexReader::createIndexFile(idxPath, &dbr1, &dbr2, NULL, &hdbr2, &alndbr,
                                                 &subMat, 32000, false, "", true, subMat.alphabetSize,
                                                 0, 0, 0, 0.9f, 0, 0, 0, 1, subset,
                                                 bPath + "_mapping", idxPath + "_mapping");
        dbr1.close(); dbr2.close(); hdbr2.close(); alndbr.close();
    }

    // Reopen ONLY .idx and verify 100% lossless roundtrip
    DBReader<DBKeyType> idxDbr(idxPath.c_str(), (idxPath + ".index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
    idxDbr.open(DBReader<DBKeyType>::NOSORT);
    check(ClusterDelta::Reader::hasClusterDelta(&idxDbr), "hasClusterDelta");
    check(idxDbr.getId(PrefilteringIndexReader::DBR2DATA) == DB_ENTRY_NOT_FOUND, "no DBR2DATA");
    check(idxDbr.getId(PrefilteringIndexReader::HDR2DATA) == DB_ENTRY_NOT_FOUND, "no HDR2DATA");
    check(idxDbr.getId(PrefilteringIndexReader::ALNDATA) == DB_ENTRY_NOT_FOUND, "no ALNDATA");

    DBReader<DBKeyType> *bDbr = PrefilteringIndexReader::openNewReader(&idxDbr, PrefilteringIndexReader::DBR1DATA,
                                                                       PrefilteringIndexReader::DBR1INDEX, true, 1, false, false);
    check(bDbr != NULL, "open DBR1");

    ClusterDelta::Reader reader(&idxDbr, bDbr, 2, false);
    const ClusterDelta::Meta &meta = reader.getMeta();
    check(meta.nClusters == static_cast<uint32_t>(nClusters), "nClusters");
    check(meta.totalMembers == cSeqs.size(), "totalMembers");
    check(meta.totalEdges == cSeqs.size() + 2, "totalEdges includes secondaries");
    check(reader.hasHeaders(), "hasHeaders");

    MappingReader remappedMap(idxPath + "_mapping", false);

    // 1. Verify full cluster decode for EVERY cluster in EXACT original member order
    std::map<DBKeyType, int> newToOldMap;
    std::vector<ClusterDelta::DecodedMember> decoded;
    for (int b = 0; b < nClusters; ++b) {
        reader.decodeCluster(static_cast<size_t>(b), true, true, 0, decoded);
        check(decoded.size() == clusterEdges[b].size(), "cluster member count match");
        for (size_t i = 0; i < decoded.size(); ++i) {
            const auto &m = decoded[i];
            const Edge &e = clusterEdges[b][i];
            check(m.header == cHdrs[e.cId], "exact header in original order");
            check(m.seq == cSeqs[e.cId], "100% byte-exact sequence roundtrip");
            check(m.hasAln == e.hasAln, "hasAln match");
            check(m.tLen == static_cast<int>(cSeqs[e.cId].size()), "exact tLen");
            if (e.hasAln) {
                check(m.backtrace == e.btUncomp, "100% exact backtrace roundtrip");
                check(m.qStart == e.qStart && m.qEnd == e.qEnd, "exact q coords");
                check(m.tStart == e.tStart && m.tEnd == e.tEnd, "exact t coords");
                check(m.score == e.score, "exact score");
                check(std::fabs(m.seqId - e.seqId) < 0.001f, "exact seqId");
                check(m.evalue == e.eval, "exact evalue");
            }
            check(remappedMap.lookup(m.cKey) == static_cast<TaxID>(cTax[e.cId]), "exact remapped taxonomy");
            if (!m.isSecondary) {
                newToOldMap[m.cKey] = e.cId;
            }
        }

        // Verify decodeSeqs == false skips seq while preserving alignments
        std::vector<ClusterDelta::DecodedMember> noSeq;
        reader.decodeCluster(static_cast<size_t>(b), true, false, 0, noSeq, false);
        check(noSeq.size() == decoded.size(), "decodeSeqs=false count");
        for (size_t i = 0; i < noSeq.size(); ++i) {
            check(noSeq[i].seq.empty(), "decodeSeqs=false empty seq");
            check(noSeq[i].backtrace == decoded[i].backtrace, "decodeSeqs=false exact bt");
        }
    }
    check(newToOldMap.size() == cSeqs.size(), "every canonical cKey observed");

    // 2. Verify random-access getSequence & getHeader for EVERY cKey in shuffled order
    std::vector<DBKeyType> allKeys;
    for (DBKeyType k = 0; k < meta.totalMembers; ++k) allKeys.push_back(k);
    std::shuffle(allKeys.begin(), allKeys.end(), rng);
    for (DBKeyType k : allKeys) {
        int origId = newToOldMap[k];
        size_t sLen = 0, hLen = 0;
        const char *s = reader.getSequence(k, 1, sLen);
        const char *h = reader.getHeader(k, 1, hLen);
        check(s != NULL && h != NULL, "random access non-null");
        check(sLen == cSeqs[origId].size() && memcmp(s, cSeqs[origId].data(), sLen) == 0 && s[sLen] == '\n',
              "random access seq exact");
        check(hLen == cHdrs[origId].size() && memcmp(h, cHdrs[origId].data(), hLen) == 0,
              "random access hdr exact");
    }

    size_t dummyLen = 0;
    check(reader.getSequence(static_cast<DBKeyType>(meta.totalMembers), 0, dummyLen) == NULL, "OOB seq NULL");
    check(reader.getHeader(static_cast<DBKeyType>(meta.totalMembers + 99), 0, dummyLen) == NULL, "OOB hdr NULL");

    // 3. Verify transparent DBReader (DELTA_SEQ, DELTA_HDR, DELTA_ALN) contracts
    {
        DBReader<DBKeyType> *dSeq = PrefilteringIndexReader::openNewDeltaReader(&idxDbr, DBReader<DBKeyType>::DELTA_SEQ, 2, false);
        DBReader<DBKeyType> *dHdr = PrefilteringIndexReader::openNewDeltaReader(&idxDbr, DBReader<DBKeyType>::DELTA_HDR, 2, false);
        DBReader<DBKeyType> *dAln = PrefilteringIndexReader::openNewDeltaReader(&idxDbr, DBReader<DBKeyType>::DELTA_ALN, 2, false);
        check(dSeq != NULL && dHdr != NULL && dAln != NULL, "open delta DBReaders");
        check(!dSeq->isCompressed(), "DELTA_SEQ not compressed");
        check(dSeq->getSize() == cSeqs.size() && dHdr->getSize() == cSeqs.size(), "delta seq/hdr size");
        check(dAln->getSize() == static_cast<size_t>(nClusters), "delta aln size");

        for (DBKeyType k : allKeys) {
            int origId = newToOldMap[k];
            check(dSeq->getId(k) == k && dSeq->getDbKey(k) == k, "DELTA_SEQ id/key");
            check(dSeq->getSeqLen(k) == cSeqs[origId].size(), "DELTA_SEQ getSeqLen");
            check(dSeq->getEntryLen(k) == cSeqs[origId].size() + 2, "DELTA_SEQ getEntryLen");
            const char *sd = dSeq->getData(k, 0);
            check(memcmp(sd, cSeqs[origId].data(), cSeqs[origId].size()) == 0 && sd[cSeqs[origId].size()] == '\n', "DELTA_SEQ getData");

            // DELTA_HDR: getSeqLen must exclude trailing '\n' (matching standard DBReader contract)
            const std::string &hdr = cHdrs[origId];
            check(dHdr->getSeqLen(k) == hdr.size() - 1, "DELTA_HDR getSeqLen excludes newline");
            check(dHdr->getEntryLen(k) == hdr.size() + 1, "DELTA_HDR getEntryLen includes null");
            const char *hd = dHdr->getData(k, 0);
            check(memcmp(hd, hdr.data(), hdr.size()) == 0, "DELTA_HDR getData");
        }

        // Verify DELTA_ALN formatted block round-trips via Matcher::readAlignmentResults with valid cov & alnLen
        std::vector<Matcher::result_t> parsed;
        Matcher::readAlignmentResults(parsed, dAln->getData(1, 0), false);
        check(parsed.size() == 1, "DELTA_ALN cluster 1 count");
        check(parsed[0].qcov > 0.99f && parsed[0].dbcov > 0.95f, "DELTA_ALN valid qcov/dbcov");
        check(parsed[0].alnLength == clusterEdges[1][0].btUncomp.size(), "DELTA_ALN valid alnLength");
        check(parsed[0].backtrace == clusterEdges[1][0].btUncomp, "DELTA_ALN exact backtrace");

        dSeq->close(); delete dSeq;
        dHdr->close(); delete dHdr;
        dAln->close(); delete dAln;
    }

    bDbr->close();
    delete bDbr;
    idxDbr.close();

    // 4. Verify DBTYPE_HMM_PROFILE rep DB + ReducedMatrix (alphabetSize = 13 < 21) build & roundtrip
    {
        std::string pPath = dir + "/prof";
        std::vector<std::string> pCons = {randSeq(90), randSeq(110)};
        {
            DBWriter wp(pPath.c_str(), (pPath + ".index").c_str(), 1, Parameters::WRITER_ASCII_MODE, Parameters::DBTYPE_HMM_PROFILE);
            wp.open();
            for (size_t b = 0; b < pCons.size(); ++b) {
                std::string raw(pCons[b].size() * Sequence::PROFILE_READIN_SIZE, 0);
                for (size_t i = 0; i < pCons[b].size(); ++i) {
                    raw[i * Sequence::PROFILE_READIN_SIZE + Sequence::PROFILE_CONSENSUS] =
                        static_cast<char>(subMat.aa2num[static_cast<unsigned char>(pCons[b][i])]);
                }
                wp.writeData(raw.data(), raw.size(), static_cast<DBKeyType>(b), 0);
            }
            wp.close();
        }
        std::vector<std::string> pMem = {pCons[0], "AA" + pCons[1].substr(5, 80) + "ZZ"};
        writeStrDb(pPath + "_seq", Parameters::DBTYPE_AMINO_ACIDS, pMem, true);
        {
            DBWriter wa((pPath + "_aln").c_str(), (pPath + "_aln.index").c_str(), 1, Parameters::WRITER_ASCII_MODE, Parameters::DBTYPE_ALIGNMENT_RES);
            wa.open();
            char buf[512];
            Matcher::result_t r0(0, 300, 1.0f, 1.0f, 1.0f, 1e-50, 90, 0, 89, 90, 0, 89, 90, "90M");
            wa.writeData(buf, Matcher::resultToBuffer(buf, r0, true, false, false), 0, 0);
            Matcher::result_t r1(1, 250, 0.72f, 0.95f, 0.95f, 1e-40, 80, 5, 84, 110, 2, 81, 84, "80M");
            wa.writeData(buf, Matcher::resultToBuffer(buf, r1, true, false, false), 1, 0);
            wa.close();
        }

        ReducedMatrix redMat(subMat.probMatrix, subMat.subMatrixPseudoCounts, subMat.aa2num, subMat.num2aa,
                             subMat.alphabetSize, 13, 2.0f);
        std::string pIdxPath = pPath + ".idx";
        {
            DBReader<DBKeyType> dbr1(pPath.c_str(), (pPath + ".index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
            DBReader<DBKeyType> dbr2((pPath + "_seq").c_str(), (pPath + "_seq.index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
            DBReader<DBKeyType> alndbr((pPath + "_aln").c_str(), (pPath + "_aln.index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
            dbr1.open(DBReader<DBKeyType>::NOSORT);
            dbr2.open(DBReader<DBKeyType>::NOSORT);
            alndbr.open(DBReader<DBKeyType>::NOSORT);
            int subset = Parameters::INDEX_SUBSET_NO_PREFILTER | Parameters::INDEX_SUBSET_NO_SEQUENCE_LOOKUP |
                         Parameters::INDEX_SUBSET_NO_HEADERS | Parameters::INDEX_SUBSET_CLUSTER_DELTA;
            PrefilteringIndexReader::createIndexFile(pIdxPath, &dbr1, &dbr2, NULL, NULL, &alndbr,
                                                     &redMat, 32000, false, "", true, redMat.alphabetSize,
                                                     0, 0, 0, 0.9f, 0, 0, 0, 1, subset);
            dbr1.close(); dbr2.close(); alndbr.close();
        }

        DBReader<DBKeyType> pIdx(pIdxPath.c_str(), (pIdxPath + ".index").c_str(), 1, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
        pIdx.open(DBReader<DBKeyType>::NOSORT);
        DBReader<DBKeyType> *pBDbr = PrefilteringIndexReader::openNewReader(&pIdx, PrefilteringIndexReader::DBR1DATA,
                                                                            PrefilteringIndexReader::DBR1INDEX, true, 1, false, false);
        check(pBDbr != NULL, "profile+ReducedMatrix open DBR1");
        ClusterDelta::Reader pReader(&pIdx, pBDbr, 1, false);
        check(pReader.getMeta().totalMembers == 2, "profile+ReducedMatrix totalMembers");
        for (size_t i = 0; i < pMem.size(); ++i) {
            size_t sLen = 0;
            const char *sd = pReader.getSequence(static_cast<DBKeyType>(i), 0, sLen);
            check(sd != NULL && sLen == pMem[i].size() && memcmp(sd, pMem[i].data(), sLen) == 0,
                  "profile+ReducedMatrix exact seq");
        }
        pBDbr->close(); delete pBDbr;
        pIdx.close();
    }

    std::string rmCmd = "rm -rf " + dir;
    int rc = system(rmCmd.c_str());
    (void)rc;

    printf("TestClusterDelta: ALL PASSED (%u clusters, %llu canonical members, %llu edges, %u frames)\n",
           meta.nClusters, (unsigned long long)meta.totalMembers, (unsigned long long)meta.totalEdges, meta.nFrames);
    return 0;
}
