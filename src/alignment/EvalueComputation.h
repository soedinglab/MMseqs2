#ifndef MMSEQS_EVALUE_COMPUTATION_H
#define MMSEQS_EVALUE_COMPUTATION_H

#include "Debug.h"
#include "NucleotideMatrix.h"
#include "SubstitutionMatrix.h"
#include "Util.h"
#include "sls_alignment_evaluer.hpp"

class EvalueComputation {
public:
    EvalueComputation(size_t dbResCount, BaseMatrix *subMat) : dbResCount(dbResCount) {
        init(subMat, 0, 0, false);
    }
    EvalueComputation(size_t dbResCount, BaseMatrix *subMat, int gapOpen, int gapExtend) : dbResCount(dbResCount) {
        init(subMat, gapOpen, gapExtend, true);
    }

    inline double computeBitScore(double score) {
        return evaluer.bitScore(score, logK);
    }

    inline double computeRawScoreFromBitScore(double bitScore) {
        return (logK + bitScore * std::log(2.0)) / evaluer.parameters().lambda;
    }

    inline double getLambda() {
        return evaluer.parameters().lambda;
    }

    int minScore(double evalue, size_t qL) {
        // do log of evalue separately, to reduce the risk of overflow:
        double s = (std::log(evaluer.parameters().K * area(60, qL)) - std::log(evalue)) / evaluer.parameters().lambda;
        return std::ceil(std::max(1.0, s));
    }

    double area(double score, double seqLength){
        return evaluer.area( score, seqLength, dbResCount );
    }

    inline double computeEvalue(double score, double seqLength) {
        const double epa = evaluer.evaluePerArea( score );
        const double a = area( score, seqLength );
        return epa * a;
    }

    inline double computeLogEvalue(double score, double seqLength) {
        double eval = std::max(computeEvalue(score, seqLength), std::numeric_limits<double>::min());
        return log(eval);
    }

private:
    void init(BaseMatrix * subMat, int gapOpen, int gapExtend, bool isGapped) {
        const double lambdaTolerance = 0.01;
        const double kTolerance = 0.05;
        const double maxMegabytes = 500;
        const long randomSeed = 42; // we all know why 42
        const double maxSeconds = 60.0;
        Sls::AlignmentEvaluerParameters *par = NULL;

        const static EvalueParameters defaultParameter[] = {
                {"nucleotide.out", 7, 1, true, {1.0960171987681839, 0.33538787507026158,
                                                       2.0290734315292083, -0.46514786408422282,
                                                       2.0290734315292083, -0.46514786408422282,
                                                       5.0543294182155085, 15.130999712620039,
                                                       5.0543294182155085, 15.130999712620039,
                                                       5.0543962679167036, 15.129930117400917}},
                {"nucleotide.out", 5, 2, true, {0.62092274139392822363, 0.35177597988201619872,
                                                       0.74528059208662511548, -0.71027220445456995535,
                                                       0.74528059208662511548, -0.71027220445456995535,
                                                       1.0135243407674570104, -2.5226486486783059604,
                                                       1.0135243407674570104, -2.5226486486783059604,
                                                       1.0031949332622873694, -2.3780369436059309862 }},
                {"blosum62.out", 11, 1, true,  {0.25268120083384587593, 0.030136802276522055982,
                                                       2.1287352075023013853, -30.06352622026815169,
                                                       2.1287352075023013853, -30.06352622026815169,
                                                       56.246590827638115684, -1137.8311841582360557,
                                                       56.246590827638115684, -1137.8311841582360557,
                                                       54.748265481143981503, -1104.8680265353650611}},
                {"blosum62.out", 0,  0, false, {0.3207378152604042354,  0.13904657125294345166,
                                                       0.76221128839920349041, 0,
                                                       0.76221128839920349041, 0,
                                                       4.5269915477182944841,  0,
                                                       4.5269915477182944841,  0,
                                                       4.5269915477182944841,  0}}
        };



        for (size_t i = 0; i < ARRAY_SIZE(defaultParameter); i++) {
            if(defaultParameter[i].matrixName == subMat->getMatrixName()){
                if ((fabs(defaultParameter[i].gapOpen - ((double) gapOpen)) < 0.1) &&
                    (fabs(defaultParameter[i].gapExtend - ((double) gapExtend)) < 0.1)&&
                    defaultParameter[i].isGapped == isGapped) {
                    par = (Sls::AlignmentEvaluerParameters*) &(defaultParameter[i].par);
                    break;
                }
            }
        }

        if(par!=NULL){
            evaluer.initParameters(*par);
        }else{
            long ** tmpMat = new long *[subMat->alphabetSize];
            long * tmpMatData = new long[subMat->alphabetSize*subMat->alphabetSize];
            for(int i = 0; i < subMat->alphabetSize; i++) {
                tmpMat[i] = &tmpMatData[i * subMat->alphabetSize];
                for (int j = 0; j < subMat->alphabetSize; j++) {
                    tmpMat[i][j] = subMat->subMatrix[i][j];
                }
            }
            if(isGapped) {
                const bool isNucleotide = dynamic_cast<NucleotideMatrix*>(subMat) != NULL;
                const int alpGapOpen = isNucleotide ? gapOpen : gapOpen - gapExtend;
                //-1 to avoid X
                evaluer.initGapped(
                        subMat->alphabetSize-1, (const long *const *)tmpMat,
                        subMat->pBack, subMat->pBack,
                        alpGapOpen, gapExtend, alpGapOpen, gapExtend,
                        false, lambdaTolerance, kTolerance,
                        maxSeconds, maxMegabytes, randomSeed);
//                std::cout << std::setprecision(20) <<
//                          evaluer.parameters().lambda <<"\t" <<
//                          evaluer.parameters().K <<"\t" <<
//                          evaluer.parameters().a_J<<"\t" <<
//                          evaluer.parameters().b_J<<"\t" <<
//                          evaluer.parameters().a_I<<"\t" <<
//                          evaluer.parameters().b_I<<"\t" <<
//                          evaluer.parameters().alpha_J<<"\t" <<
//                          evaluer.parameters().beta_J<<"\t" <<
//                          evaluer.parameters().alpha_I<<"\t" <<
//                          evaluer.parameters().beta_I<<"\t" <<
//                          evaluer.parameters().sigma<<"\t" <<
//                          evaluer.parameters().tau<<"\t" << std::endl;
            }else{
                //subMat->alphabetSize-1
                evaluer.initGapless(
                        subMat->alphabetSize-1, (const long *const *)tmpMat,
                        subMat->pBack, subMat->pBack,
                        maxSeconds);
//                std::cout << std::setprecision(20) <<
//                          evaluer.parameters().lambda <<"\t" <<
//                          evaluer.parameters().K <<"\t" <<
//                          evaluer.parameters().a_J<<"\t" <<
//                          evaluer.parameters().b_J<<"\t" <<
//                          evaluer.parameters().a_I<<"\t" <<
//                          evaluer.parameters().b_I<<"\t" <<
//                          evaluer.parameters().alpha_J<<"\t" <<
//                          evaluer.parameters().beta_J<<"\t" <<
//                          evaluer.parameters().alpha_I<<"\t" <<
//                          evaluer.parameters().beta_I<<"\t" <<
//                          evaluer.parameters().sigma<<"\t" <<
//                          evaluer.parameters().tau<<"\t" << std::endl;
            }
            delete [] tmpMatData;
            delete [] tmpMat;

        }
        if(evaluer.isGood()==false){
            Debug(Debug::ERROR) << "ALP did not converge for the substitution matrix, gap open, gap extend input.\n"
                                   "Please change your input parameters. \n";
            EXIT(EXIT_FAILURE);
        }
        logK = log(evaluer.parameters().K);
    }

    Sls::AlignmentEvaluer evaluer;
    const size_t dbResCount;
    double logK;

    struct EvalueParameters {
        const std::string matrixName;
        int gapOpen;
        int gapExtend;
        bool isGapped;
        Sls::AlignmentEvaluerParameters par;
    };

};

#endif //MMSEQS_EVALUE_COMPUTATION_H
