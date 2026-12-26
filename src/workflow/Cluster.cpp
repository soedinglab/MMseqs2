#include "Parameters.h"
#include "Util.h"
#include "DBWriter.h"
#include "CommandCaller.h"
#include "Debug.h"
#include "FileUtil.h"

#include "cascaded_clustering.sh.h"
#include "nucleotide_clustering.sh.h"
#include "clustering.sh.h"

#include <cassert>

void setWorkflowDefaults(Parameters *p) {
    p->spacedKmer = true;
    p->covThr = 0.8;
    p->evalThr = 0.001;
    p->alignmentMode = Parameters::ALIGNMENT_MODE_SCORE_COV_SEQID;
    p->maxResListLen = 20;
    p->clusterVersion = Parameters::CLUSTER_VERSION1; // set cluster1 as default
}

float setAutomaticThreshold(float seqId) {
    float sens;
    if (seqId <= 0.3) {
        sens = 6;
    } else if (seqId > 0.8) {
        sens = 1.0;
    } else {
        sens = 1.0 + (1.0 * (0.7 - seqId) * 10);
    }
    return sens;
}

int setAutomaticIterations(float sens){
    if (sens <= 2.0) {
        return 1;
    } else {
        return 3;
    }
}

void setNuclClusterDefaults(Parameters *p) {
    // leave ungapped alignment untouched
    if (p->alignmentMode != Parameters::ALIGNMENT_MODE_UNGAPPED) {
        p->alignmentMode = Parameters::ALIGNMENT_MODE_SCORE_COV_SEQID;
    }
    //p->orfLongest = true;
    p->exactKmerMatching = true;
    if (p->PARAM_DIAGONAL_SCORING.wasSet == false) {
        p->diagonalScoring = 0;
    }
    if (p->PARAM_STRAND.wasSet == false) {
        p->strand = 2;
    }
    if (p->PARAM_K.wasSet == false) {
        p->kmerSize = 15;
    }
    if (p->PARAM_MAX_SEQ_LEN.wasSet == false) {
        p->maxSeqLen = 10000;
    }
}

void setClusterAutomagicParameters(Parameters& par) {
    if (par.PARAM_NO_COMP_BIAS_CORR.wasSet == false && par.seqIdThr >= 0.7) {
        par.compBiasCorrection = 0;
        par.PARAM_NO_COMP_BIAS_CORR.wasSet = true;
    }

    if (par.PARAM_MIN_DIAG_SCORE.wasSet == false && par.seqIdThr >= 0.7) {
        par.minDiagScoreThr = 60;
        par.PARAM_MIN_DIAG_SCORE.wasSet = true;
    }

    if (par.PARAM_S.wasSet == false) {
        par.sensitivity = setAutomaticThreshold(par.seqIdThr);
        par.PARAM_S.wasSet = true;
        Debug(Debug::INFO) << "Set cluster sensitivity to -s " << par.sensitivity << "\n";
    }

    const bool nonsymetric = (par.covMode == Parameters::COV_MODE_TARGET || par.covMode == Parameters::COV_MODE_QUERY);
    if (par.PARAM_CLUSTER_MODE.wasSet == false) {
        if (nonsymetric) {
            par.clusteringMode = Parameters::GREEDY_MEM;
        } else {
            par.clusteringMode = Parameters::SET_COVER;
        }
        par.PARAM_CLUSTER_MODE.wasSet = true;
        Debug(Debug::INFO) << "Set cluster mode " << ((par.clusteringMode == Parameters::GREEDY_MEM) ? "GREEDY MEM" : "SET COVER") << "\n";
    }
    if (par.PARAM_INCLUDE_COUNTTABLE.wasSet == false) {
        if (nonsymetric) {
            par.includeCountTable = false;
            par.countTableIteration = 0;
        } else {
            par.includeCountTable = true;
        }
        par.PARAM_INCLUDE_COUNTTABLE.wasSet = true;
    }
    if (par.PARAM_INCLUDE_ADJACENCY.wasSet == false && par.PARAM_NUM_ADJACENCY.wasSet == false) {
        par.adjIteration = nonsymetric ? Parameters::CLUST_LINEAR_DEFAULT_NUM_ADJACENCY
                                       : Parameters::CLUST_LINEAR_SYMMETRIC_NUM_ADJACENCY;
    }
    if (nonsymetric && par.clusteringMode != Parameters::GREEDY && par.clusteringMode != Parameters::GREEDY_MEM) {
        Debug(Debug::WARNING) << "Combining cluster mode " << par.clusteringMode
                              << " in combination with coverage mode " << par.covMode << " can produce wrong results.\n"
                              << "Please use --cov-mode 2\n";
    }
    if (par.singleStepClustering == false && par.clusteringMode == Parameters::CONNECTED_COMPONENT) {
        Debug(Debug::WARNING) << "Connected component clustering produces less clusters in a single step clustering.\n"
                              << "Please use --single-step-clustering";
    }
    if (par.PARAM_CLUSTER_STEPS.wasSet == false) {
        par.clusterSteps = setAutomaticIterations(par.sensitivity);
        par.PARAM_CLUSTER_STEPS.wasSet = true;
        Debug(Debug::INFO) << "Set cluster iterations to " << par.clusterSteps << "\n";
    }
}

int clusteringworkflow(int argc, const char **argv, const Command& command) {
    Parameters &par = Parameters::getInstance();
    setWorkflowDefaults(&par);
    par.PARAM_MAX_SEQS.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_RESCORE_MODE.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_MAX_REJECTED.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_MAX_ACCEPT.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_ZDROP.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_KMER_PER_SEQ.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_S.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_INCLUDE_ONLY_EXTENDABLE.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.parseParameters(argc, argv, command, false, 0, 0);
    const int dbType = FileUtil::parseDbType(par.db1.c_str());
    bool isNucleotideDb = (Parameters::isEqualDbtype(dbType, Parameters::DBTYPE_NUCLEOTIDES));
    if (isNucleotideDb) {
        setNuclClusterDefaults(&par);
    }
    par.printParameters(command.cmd, argc, argv, *command.params);

    const bool isUngappedMode = par.alignmentMode == Parameters::ALIGNMENT_MODE_UNGAPPED;
    if (isUngappedMode && Parameters::isEqualDbtype(dbType, Parameters::DBTYPE_HMM_PROFILE)) {
        Debug(Debug::ERROR) << "Cannot use ungapped alignment mode with profile databases\n";
        EXIT(EXIT_FAILURE);
    }
    const bool countTableWasSet = par.PARAM_INCLUDE_COUNTTABLE.wasSet;
    setClusterAutomagicParameters(par);

    // --switch-consensus-rep reuses the representative-to-member alignments produced by
    // align2clust, so it is only supported by cascaded protein cluster-version 2.
    const bool writeAlnFiles = par.PARAM_INCLUDE_ALIGN_FILES.wasSet;
    if (par.switchConsensusRep &&
        (isNucleotideDb || par.singleStepClustering || par.clusterVersion != Parameters::CLUSTER_VERSION2)) {
        Debug(Debug::WARNING) << "--switch-consensus-rep is only supported with --cluster-version 2 (cascaded protein clustering); ignoring.\n";
        par.switchConsensusRep = false;
    }
    if (par.switchConsensusRep) {
        par.includeAlignFiles = true;
        par.PARAM_INCLUDE_ALIGN_FILES.wasSet = true;
        par.addBacktrace = true;
        par.PARAM_ADD_BACKTRACE.wasSet = true;
    }

    std::string tmpDir = par.db3;
    std::string hash = SSTR(par.hashParameter(command.databases, par.filenames, par.clusterworkflow));
    if (par.reuseLatest) {
        hash = FileUtil::getHashFromSymLink(tmpDir + "/latest");
    }
    tmpDir = FileUtil::createTemporaryDirectory(tmpDir, hash);
    par.filenames.pop_back();
    par.filenames.push_back(tmpDir);

    CommandCaller cmd;
    cmd.addVariable("REMOVE_TMP", par.removeTmpFiles ? "TRUE" : NULL);
    const int originalRescoreMode = par.rescoreMode;
    par.rescoreMode = Parameters::RESCORE_MODE_ALIGNMENT;
    cmd.addVariable("ALIGN_MODULE", isUngappedMode ? "rescorediagonal" : "align");
    par.rescoreMode = originalRescoreMode;
    cmd.addVariable("RUNNER", par.runner.c_str());
    cmd.addVariable("MERGECLU_PAR", par.createParameterString(par.threadsandcompression).c_str());
    cmd.addVariable("VERBOSITY", par.createParameterString(par.onlyverbosity).c_str());

    if (par.clusterVersion == 1) {
        cmd.addVariable("CLUSTER_MODULE", "cluster1");
    } else if (par.clusterVersion == 2) {
        cmd.addVariable("CLUSTER_MODULE", "cluster2");
    }

    if (isNucleotideDb) {
        par.forwardFrames = "1";
        par.reverseFrames = "1";
        par.searchType = 3;
        cmd.addVariable("EXTRACT_FRAMES_PAR", par.createParameterString(par.extractframes).c_str());
        int oldKmer = par.kmerSize;
        par.kmerSize = 0;
        if (par.PARAM_LINCLUST_VERSION.wasSet == false) {
            par.linclustVersion = Parameters::LINCLUST_VERSION1;
        }
        cmd.addVariable("LINCLUST_PAR", par.createParameterString(par.linclustworkflow).c_str());
        par.kmerSize = oldKmer;
        if (par.PARAM_MAX_SEQS.wasSet == false) {
            par.maxResListLen = 300;
        }

        cmd.addVariable("PREFILTER_PAR", par.createParameterString(par.prefilter).c_str());
        if (isUngappedMode) {
            par.rescoreMode = Parameters::RESCORE_MODE_ALIGNMENT;
            cmd.addVariable("ALIGNMENT_PAR", par.createParameterString(par.rescorediagonal).c_str());
            par.rescoreMode = originalRescoreMode;
        } else {
            cmd.addVariable("ALIGNMENT_MODE_NOT_SET", "TRUE");
            par.rescoreMode = Parameters::RESCORE_MODE_ALIGNMENT;
            cmd.addVariable("RESCORE_ALN_PAR", par.createParameterString(par.rescorediagonal).c_str());
            cmd.addVariable("THREADSANDCOMPRESS_PAR", par.createParameterString(par.threadsandcompression).c_str());
            cmd.addVariable("ALIGNMENT_PAR", par.createParameterString(par.align).c_str());
        }
        cmd.addVariable("CLUSTER_PAR", par.createParameterString(par.clust).c_str());
        cmd.addVariable("OFFSETALIGNMENT_PAR", par.createParameterString(par.offsetalignment).c_str());
        std::string program = tmpDir + "/nucleotide_clustering.sh";
        FileUtil::writeFile(program, nucleotide_clustering_sh, nucleotide_clustering_sh_len);
        cmd.execProgram(program.c_str(), par.filenames);
    } else if (par.singleStepClustering == false) {
        if (par.clusterVersion == 1) {
            // save some values to restore them later
            float targetSensitivity = par.sensitivity;
            MultiParam<NuclAA<int>> alphabetSize = par.alphabetSize;
            par.alphabetSize = MultiParam<NuclAA<int>>(NuclAA<int>(Parameters::CLUST_LINEAR_DEFAULT_ALPH_SIZE, 5));
            int kmerSize = par.kmerSize;
            par.kmerSize = Parameters::CLUST_LINEAR_DEFAULT_K;
            int maskMode = par.maskMode;
            par.maskMode = 0;
            int diagonalMode = par.diagonalMode;
            if (par.PARAM_DIAGONAL_MODE.wasSet == false) {
                par.diagonalMode = Parameters::DIAGONAL_MODE_UNGAPPED;
            }
            cmd.addVariable("LINCLUST_PAR", par.createParameterString(par.linclustworkflow).c_str());
            par.alphabetSize = alphabetSize;
            par.kmerSize = kmerSize;
            par.maskMode = maskMode;
            par.diagonalMode = diagonalMode;
            // 1 is lowest sens
            par.sensitivity = ((par.clusterSteps - 1) == 0) ? par.sensitivity : 1;
            int minDiagScoreThr = par.minDiagScoreThr;
            par.minDiagScoreThr = 0;
            par.diagonalScoring = 0;
            par.compBiasCorrection = 0;
            cmd.addVariable("PREFILTER0_PAR", par.createParameterString(par.prefilter).c_str());
            if (isUngappedMode) {
                par.rescoreMode = Parameters::RESCORE_MODE_ALIGNMENT;
                cmd.addVariable("ALIGNMENT0_PAR", par.createParameterString(par.rescorediagonal).c_str());
                par.rescoreMode = originalRescoreMode;
            } else {
                cmd.addVariable("ALIGNMENT0_PAR", par.createParameterString(par.align).c_str());
            }
            cmd.addVariable("CLUSTER0_PAR", par.createParameterString(par.clust).c_str());
            par.diagonalScoring = 1;
            par.compBiasCorrection = 1;
            par.minDiagScoreThr = minDiagScoreThr;
            float sensStepSize = (targetSensitivity - 1) / (static_cast<float>(par.clusterSteps) - 1);
            for (int step = 1; step < par.clusterSteps; step++) {
                par.sensitivity = 1.0 + sensStepSize * step;

                cmd.addVariable(std::string("PREFILTER" + SSTR(step) + "_PAR").c_str(), par.createParameterString(par.prefilter).c_str());
                if (isUngappedMode) {
                    par.rescoreMode = Parameters::RESCORE_MODE_ALIGNMENT;
                    cmd.addVariable(std::string("ALIGNMENT" + SSTR(step) + "_PAR").c_str(), par.createParameterString(par.rescorediagonal).c_str());
                    par.rescoreMode = originalRescoreMode;
                } else {
                    cmd.addVariable(std::string("ALIGNMENT" + SSTR(step) + "_PAR").c_str(), par.createParameterString(par.align).c_str());
                }
                cmd.addVariable(std::string("CLUSTER" + SSTR(step) + "_PAR").c_str(), par.createParameterString(par.clust).c_str());
            }
            cmd.addVariable("STEPS", SSTR(par.clusterSteps).c_str());
            // correct for cascading clustering errors
            if (par.clusterReassignment) {
                cmd.addVariable("REASSIGN", "TRUE");
            }
            cmd.addVariable("THREADSANDCOMPRESS", par.createParameterString(par.threadsandcompression).c_str());
            cmd.addVariable("VERBCOMPRESS", par.createParameterString(par.verbandcompression).c_str());
            int swapedCovMode = Util::swapCoverageMode(par.covMode);
            int tmpCovMode = par.covMode;
            par.covMode = swapedCovMode;
            cmd.addVariable("PREFILTER_REASSIGN_PAR", par.createParameterString(par.prefilter).c_str());
            par.covMode = tmpCovMode;
            cmd.addVariable("ALIGNMENT_REASSIGN_PAR", par.createParameterString(par.align).c_str());
            cmd.addVariable("MERGEDBS_PAR", par.createParameterString(par.mergedbs).c_str());
        } else if (par.clusterVersion == 2) {
            if (par.seqIdThr >= 0.7) {
                par.sensitivity = 0;
            } else if (par.seqIdThr <= 0.3) {
                par.sensitivity = 3.0f + 10.0f * (0.3f - par.seqIdThr);
            } else {
                par.sensitivity = 3.0f * (0.7f - par.seqIdThr) / (0.7f - 0.3f);
            }
            // build the inner linclust parameters without propagating the rep switch,
            // so the switch happens only once on the final cascaded clustering
            bool prevSwitch = par.switchConsensusRep;
            par.switchConsensusRep = false;
            // let linclust pick its own defaults
            par.PARAM_MIN_SEQ_ID.wasSet = true;
            par.PARAM_INCLUDE_COUNTTABLE.wasSet = countTableWasSet;
            cmd.addVariable("LINCLUST_PAR", par.createParameterString(par.linclustworkflow, true).c_str());
            par.switchConsensusRep = prevSwitch;
            cmd.addVariable("PREFILTER_PAR", par.createParameterString(par.prefilter).c_str());
            int prevDiagonalMode = par.diagonalMode;
            par.diagonalMode = Parameters::DIAGONAL_MODE_KMER;
            cmd.addVariable("ALIGN2CLUST_PAR", par.createParameterString(par.align2clust).c_str());
            par.diagonalMode = prevDiagonalMode;
            cmd.addVariable("SWITCH_CONSENSUS_REP", par.switchConsensusRep ? "TRUE" : NULL);
            cmd.addVariable("KEEP_SWITCH_ALN", (par.switchConsensusRep && writeAlnFiles) ? "TRUE" : NULL);
            cmd.addVariable("PICKREP_PAR", par.createParameterString(par.pickrepprofile).c_str());
        }
        std::string program = tmpDir + "/cascaded_clustering.sh";
        FileUtil::writeFile(program, cascaded_clustering_sh, cascaded_clustering_sh_len);
        cmd.execProgram(program.c_str(), par.filenames);
    } else {
        // same as above, clusthash needs a smaller alphabetsize
        MultiParam<NuclAA<int>> alphabetSize = par.alphabetSize;
        par.alphabetSize = MultiParam<NuclAA<int>>(NuclAA<int>(Parameters::CLUST_HASH_DEFAULT_ALPH_SIZE, 5));
        float seqIdThr = par.seqIdThr;
        par.seqIdThr = (float) Parameters::CLUST_HASH_DEFAULT_MIN_SEQ_ID / 100.0f;
        cmd.addVariable("DETECTREDUNDANCY_PAR", par.createParameterString(par.clusthash).c_str());
        par.alphabetSize = alphabetSize;
        par.seqIdThr = seqIdThr;
        cmd.addVariable("PREFILTER_PAR", par.createParameterString(par.prefilter).c_str());
        if (isUngappedMode) {
            cmd.addVariable("ALIGNMENT_PAR", par.createParameterString(par.rescorediagonal).c_str());
        } else {
            cmd.addVariable("ALIGNMENT_PAR", par.createParameterString(par.align).c_str());
        }
        cmd.addVariable("CLUSTER_PAR", par.createParameterString(par.clust).c_str());
        std::string program = tmpDir + "/clustering.sh";
        FileUtil::writeFile(program, clustering_sh, clustering_sh_len);
        cmd.execProgram(program.c_str(), par.filenames);
    }

    // Unreachable
    assert(false);
    return EXIT_FAILURE;
}