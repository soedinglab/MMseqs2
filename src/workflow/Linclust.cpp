#include "Parameters.h"
#include "Util.h"
#include "DBWriter.h"
#include "CommandCaller.h"
#include "Debug.h"
#include "FileUtil.h"

#include "linclust.sh.h"

#include <cassert>

void setLinclustWorkflowDefaults(Parameters *p) {
    p->spacedKmer = false;
    p->covThr = 0.8;
    p->maskMode = 0;
    p->evalThr = 0.001;
    p->seqIdThr = 0.9;
    p->alignmentMode = Parameters::ALIGNMENT_MODE_SCORE_COV_SEQID; // set alignmentmode 3 as a default in linclust2
    p->clustHash = true;
}

void setLinclust2AutomagicParameters(Parameters &par, bool isNucleotide, bool isLinfinity) {
    const bool nonSymetric = (par.covMode == Parameters::COV_MODE_TARGET || par.covMode == Parameters::COV_MODE_QUERY);
    if (par.PARAM_KMER_PER_SEQ_SCALE.wasSet == false) {
        par.kmersPerSequenceScale.values.nucleotide(0.1f);
    }
    if (par.PARAM_INCLUDE_ADJACENCY.wasSet == false && par.PARAM_NUM_ADJACENCY.wasSet == false) {
        if (nonSymetric && isNucleotide) {
            par.adjIteration = 2;
        } else if (nonSymetric) {
            par.adjIteration = (par.seqIdThr < 0.5f) ? 7 : (par.seqIdThr < 0.9f) ? Parameters::CLUST_LINEAR2_NUM_ADJACENCY : 4;
        } else if (isNucleotide) {
            par.includeAdjacency = false;
            par.adjIteration = 0;
        } else if (isLinfinity) {
            // more adjacency to make up for no count table
            par.adjIteration = (par.seqIdThr < 0.5f) ? 5 : 4;
        } else {
            par.adjIteration = (par.seqIdThr <= 0.5f) ? 2 : Parameters::CLUST_LINEAR_SYMMETRIC_NUM_ADJACENCY;
        }
    }
    if (par.seqIdThr >= 0.7f && par.PARAM_LINCLUST_ITERATIONS.wasSet == false) {
        par.linclustIterations = 1;
    }
    if (isNucleotide && par.linclustIterations > 1) {
        if (par.PARAM_LINCLUST_ITERATIONS.wasSet) {
            Debug(Debug::WARNING) << "--linclust-iterations " << par.linclustIterations << " cannot be combined with nucleotide databases\n";
            Debug(Debug::WARNING) << "We recompute with --linclust-iterations 1\n";
        }
        par.linclustIterations = 1;
    }
    if (par.clusteringMode != Parameters::SET_COVER && par.clusteringMode != Parameters::GREEDY && par.clusteringMode != Parameters::GREEDY_MEM) {
        Debug(Debug::ERROR) << "--cluster-mode " << par.clusteringMode << " cannot be combined with --linclust-version 2 or linfinity databases. Use --cluster-mode "
                            << Parameters::SET_COVER << ", " << Parameters::GREEDY << " or " << Parameters::GREEDY_MEM << "\n";
        EXIT(EXIT_FAILURE);
    }
}

void setLinclust2SecondIterationParameters(Parameters &par) {
    par.kmersPerSequenceScale.values.first += 0.1f;
    par.kmersPerSequenceScale.values.second += 0.1f;
    if (par.seqIdThr <= 0.5f && par.PARAM_KMER_SCORE_MODE.wasSet == false) {
        par.kmerScoreMode = 1;
    }
    if (par.seqIdThr <= 0.5f && par.PARAM_SEED_MEMBER_PER_REP.wasSet == false) {
        par.seedMembersPerRep = (par.seqIdThr < 0.5f) ? 4 : 3;
    }
}

void setLinclustClusthashParameters(Parameters &par, bool isLinclust2) {
    par.seqIdThr = isLinclust2 ? std::max(0.9f, (1.0f + par.seqIdThr) / 2.0f) : std::max(0.9f, par.seqIdThr);
    par.alphabetSize = MultiParam<NuclAA<int>>(NuclAA<int>(Parameters::CLUST_HASH_DEFAULT_ALPH_SIZE, 5));
}

void setLinclustDefaultClusterMode(Parameters &par) {
    const bool nonSymetric = (par.covMode == Parameters::COV_MODE_TARGET || par.covMode == Parameters::COV_MODE_QUERY);
    if (nonSymetric) {
        par.clusteringMode = Parameters::GREEDY_MEM;
    } else {
        par.clusteringMode = Parameters::SET_COVER;
    }
}

int linclust(int argc, const char **argv, const Command& command) {
    Parameters& par = Parameters::getInstance();
    setLinclustWorkflowDefaults(&par);
    par.PARAM_ADD_BACKTRACE.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_ALT_ALIGNMENT.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_ZDROP.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_RESCORE_MODE.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_MAX_REJECTED.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_MAX_ACCEPT.addCategory(MMseqsParameter::COMMAND_EXPERT);
    par.overrideParameterDescription(par.PARAM_S, "Sensitivity will be automatically determined but can be adjusted", NULL, par.PARAM_S.category | MMseqsParameter::COMMAND_EXPERT);
    par.PARAM_INCLUDE_ONLY_EXTENDABLE.addCategory(MMseqsParameter::COMMAND_EXPERT);

    par.parseParameters(argc, argv, command, false, 0, 0);
    const int dbType = FileUtil::parseDbType(par.db1.c_str());
    const bool isNucleotide = Parameters::isEqualDbtype(dbType, Parameters::DBTYPE_NUCLEOTIDES);
    const bool isLinclust2 = par.linclustVersion == Parameters::LINCLUST_VERSION2;
    if (isNucleotide == false && isLinclust2 && par.PARAM_DIAGONAL_MODE.wasSet == false) {
        par.diagonalMode = Parameters::DIAGONAL_MODE_UNGAPPED;
    }
    std::string tmpDir = par.db3;
    std::string hash = SSTR(par.hashParameter(command.databases, par.filenames, par.linclustworkflow));
    if (par.reuseLatest) {
        hash = FileUtil::getHashFromSymLink(tmpDir + "/latest");
    }
    tmpDir = FileUtil::createTemporaryDirectory(tmpDir, hash);
    par.filenames.pop_back();
    par.filenames.push_back(tmpDir);

    if (par.PARAM_CLUST_HASH.wasSet == false) {
        par.clustHash = isLinclust2;
    }

    CommandCaller cmd;
    cmd.addVariable("REMOVE_TMP", par.removeTmpFiles ? "TRUE" : NULL);
    cmd.addVariable("RUNNER", par.runner.c_str());
    if (par.linclustVersion == 1) {
        cmd.addVariable("LINCLUST_MODULE", "linclust1");
    } else if (par.linclustVersion == 2) {
        cmd.addVariable("LINCLUST_MODULE", "linclust2");
    }

    // Optionally switch to profile-consensus representatives after clustering.
    // This reuses the representative-to-member alignments, so force their creation.
    const bool writeAlnFiles = par.PARAM_INCLUDE_ALIGN_FILES.wasSet;
    if (par.switchConsensusRep && (isLinclust2 == false || isNucleotide)) {
        Debug(Debug::WARNING) << "--switch-consensus-rep requires --linclust-version 2 on amino acid databases; ignoring.\n";
        par.switchConsensusRep = false;
    }
    if (par.alignerMode != Parameters::ALIGNER_MODE_FARRAR && isLinclust2) {
        Debug(Debug::WARNING) << "--aligner-mode applies to align, --linclust-version 2 uses --align2clust-aligner-mode; ignoring.\n";
    }
    if (par.switchConsensusRep) {
        par.includeAlignFiles = true;
        par.addBacktrace = true;
    }
    // save some values to restore them later
    MultiParam<NuclAA<int>>alphabetSize = par.alphabetSize;
    size_t kmerSize = par.kmerSize;
    bool kmerSizeWasSet = false;
    bool alphabetSizeWasSet = false;
    bool clusterModeSet = false;
    bool includeCountTableSet = false;
    for (size_t i = 0; i < par.linclustworkflow.size(); i++) {
        if (par.linclustworkflow[i]->uniqid == par.PARAM_K.uniqid && par.linclustworkflow[i]->wasSet) {
            kmerSizeWasSet = true;
        }
        if (par.linclustworkflow[i]->uniqid == par.PARAM_ALPH_SIZE.uniqid && par.linclustworkflow[i]->wasSet) {
            alphabetSizeWasSet = true;
        }
        if (par.linclustworkflow[i]->uniqid == par.PARAM_CLUSTER_MODE.uniqid && par.linclustworkflow[i]->wasSet) {
            clusterModeSet = true;
        }
        if (par.linclustworkflow[i]->uniqid == par.PARAM_INCLUDE_COUNTTABLE.uniqid && par.linclustworkflow[i]->wasSet) {
            includeCountTableSet = true;
        }
        if (par.linclustworkflow[i]->uniqid == par.PARAM_NUM_COUNTS.uniqid && par.linclustworkflow[i]->wasSet) {
            includeCountTableSet = true;
        }
        
    }

    const bool nonSymetric = (par.covMode == Parameters::COV_MODE_TARGET || par.covMode == Parameters::COV_MODE_QUERY);
    if (clusterModeSet == false){
        setLinclustDefaultClusterMode(par);
        std::string cluMode = (par.clusteringMode==Parameters::GREEDY_MEM) ? "GREEDY MEM" : "SET COVER";
        Debug(Debug::INFO) << "Set cluster mode " << cluMode << ".\n";
    }

    if (includeCountTableSet == false) {
        if (nonSymetric) {
            par.includeCountTable = false;
            par.countTableIteration = 0;
        } else {
            par.includeCountTable = true;
            par.countTableIteration = (isLinclust2 && par.seqIdThr <= 0.5f) ? 3 : Parameters::CLUST_LINEAR_DEFAULT_NUM_COUNT_TABLE;
        }
    }

    if (isLinclust2) {
        setLinclust2AutomagicParameters(par, isNucleotide, false);
    }

    if (kmerSizeWasSet == false) {
        par.kmerSize = Parameters::CLUST_LINEAR_DEFAULT_K;
    }
    if (alphabetSizeWasSet == false) {
        par.alphabetSize = MultiParam<NuclAA<int>>(NuclAA<int>(Parameters::CLUST_LINEAR_DEFAULT_ALPH_SIZE, 5));
    }
    par.printParameters(command.cmd, argc, argv, *command.params);

    const bool isUngappedMode = par.alignmentMode == Parameters::ALIGNMENT_MODE_UNGAPPED;
    if (isUngappedMode && Parameters::isEqualDbtype(dbType, Parameters::DBTYPE_HMM_PROFILE)) {
        par.printUsageMessage(command, MMseqsParameter::COMMAND_ALIGN|MMseqsParameter::COMMAND_PREFILTER);
        Debug(Debug::ERROR) << "Cannot use ungapped alignment mode with profile databases.\n";
        EXIT(EXIT_FAILURE);
    }
    
    if (DBReader<DBKeyType>::getExtendedDbtype(dbType) & Parameters::DBTYPE_EXTENDED_LINFINITY) {
        Debug(Debug::ERROR) << "Linfinity databases (--createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << ") cannot be clustered with linclust. Use lin8clust instead.\n";
        EXIT(EXIT_FAILURE);
    }

    if (isLinclust2 && Parameters::isEqualDbtype(dbType, Parameters::DBTYPE_AMINO_ACIDS) == false && isNucleotide == false) {
        Debug(Debug::ERROR) << "Linclust version 2 clusters amino acid and nucleotide databases only. "
                            << "Use --linclust-version 1 for profile input.\n";
        EXIT(EXIT_FAILURE);
    }

    if (par.linclustVersion == 1) {
        cmd.addVariable("ALIGN_MODULE", isUngappedMode ? "rescorediagonal" : "align");
        // filter by diagonal in case of AA (do not filter for nucl, profiles, ...)
        cmd.addVariable("FILTER", Parameters::isEqualDbtype(dbType, Parameters::DBTYPE_AMINO_ACIDS) ? "1" : NULL);
        cmd.addVariable("KMERMATCHER_PAR", par.createParameterString(par.kmermatcher).c_str());
        cmd.addVariable("VERBOSITY", par.createParameterString(par.onlyverbosity).c_str());
        cmd.addVariable("VERBOSITYANDCOMPRESS", par.createParameterString(par.threadsandcompression).c_str());
        
        par.alphabetSize = alphabetSize;
        par.kmerSize = kmerSize;
        // # 2. Hamming distance pre-clustering
        par.rescoreMode = Parameters::RESCORE_MODE_HAMMING;
        par.filterHits = false;
        float prevSeqId = par.seqIdThr;
        // hamming distance does not work well with seq. id < 0.5 since it does not have an e-value criteria
        par.seqIdThr = std::max(0.5f, par.seqIdThr);
        // also coverage should not be under 0.5
        float prevCov = par.covThr;
        par.covThr = std::max(0.5f, par.covThr);
        cmd.addVariable("HAMMING_PAR", par.createParameterString(par.rescorediagonal).c_str());
        // set it back to old value
        par.covThr = prevCov;
        par.seqIdThr = prevSeqId;
        par.rescoreMode = Parameters::RESCORE_MODE_SUBSTITUTION;

        // # 3. Ungapped alignment filtering
        par.filterHits = true;
        cmd.addVariable("UNGAPPED_ALN_PAR", par.createParameterString(par.rescorediagonal).c_str());

        // # 4. Local gapped sequence alignment.
        if (isUngappedMode) {
            const int originalRescoreMode = par.rescoreMode;
            par.rescoreMode = Parameters::RESCORE_MODE_ALIGNMENT;
            cmd.addVariable("ALIGNMENT_PAR", par.createParameterString(par.rescorediagonal).c_str());
            par.rescoreMode = originalRescoreMode;
        } else {
            cmd.addVariable("ALIGNMENT_PAR", par.createParameterString(par.align).c_str());
        }
        // # 5. Clustering using greedy set cover.
        cmd.addVariable("CLUSTER_PAR", par.createParameterString(par.clust).c_str());
        cmd.addVariable("MERGECLU_PAR", par.createParameterString(par.threadsandcompression).c_str());

    } else if (par.linclustVersion == 2) {
        par.kmerSize = kmerSize;
        bool prevspacedKmer = par.spacedKmer;
        bool prevmaskMode = par.maskMode;
        par.spacedKmer = false;
        par.maskMode = false;
        cmd.addVariable("KMERMATCHER_PAR", par.createParameterString(par.kmermatcher).c_str());
        
        cmd.addVariable("VERBOSITY", par.createParameterString(par.onlyverbosity).c_str());
        cmd.addVariable("ALIGN2CLUST_PAR", par.createParameterString(par.align2clust).c_str());
        cmd.addVariable("CLUSTER_PAR", par.createParameterString(par.clust).c_str());
        cmd.addVariable("MERGECLU_PAR", par.createParameterString(par.mergeclusters).c_str());
        cmd.addVariable("LINCLUST_ITERATIONS", SSTR(par.linclustIterations).c_str());

        if (par.linclustIterations > 1) {
            par.spacedKmer = true;
            setLinclust2SecondIterationParameters(par);
            cmd.addVariable("KMERMATCHER_PAR2", par.createParameterString(par.kmermatcher).c_str());
        }

        par.spacedKmer = prevspacedKmer;
        par.maskMode = prevmaskMode;
    }
    float prevSeqId = par.seqIdThr;
    // # 0. clust hash
    setLinclustClusthashParameters(par, isLinclust2);
    cmd.addVariable("CLUSTHASH", par.clustHash ? "TRUE" : NULL);
    cmd.addVariable("CLUSTHASH_PAR", par.createParameterString(par.clusthash).c_str());
    cmd.addVariable("CLUSTHASHFAST_PAR", par.createParameterString(par.clusthashfast).c_str());
    par.seqIdThr = prevSeqId;
    par.alphabetSize = alphabetSize;
    cmd.addVariable("CLUSTHASH_CLUST_PAR", par.createParameterString(par.clust).c_str());

    cmd.addVariable("SWITCH_CONSENSUS_REP", par.switchConsensusRep ? "TRUE" : NULL);
    cmd.addVariable("KEEP_SWITCH_ALN", (par.switchConsensusRep && writeAlnFiles) ? "TRUE" : NULL);
    cmd.addVariable("PICKREP_PAR", par.createParameterString(par.pickrepprofile).c_str());

    std::string program = tmpDir + "/linclust.sh";
    FileUtil::writeFile(program, linclust_sh, linclust_sh_len);
    cmd.execProgram(program.c_str(), par.filenames);

    // Unreachable
    assert(false);
    return 0;
}