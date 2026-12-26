#include "Parameters.h"
#include "Util.h"
#include "CommandCaller.h"
#include "Debug.h"
#include "FileUtil.h"
#include "DBReader.h"

#include "lin8clust.sh.h"

#include <cassert>

extern void setLinclustWorkflowDefaults(Parameters *p);
extern void setLinclust2AutomagicParameters(Parameters &par, bool isNucleotide, bool isLinfinity);
extern void setLinclust2SecondIterationParameters(Parameters &par);
extern void setLinclustClusthashParameters(Parameters &par, bool isLinclust2);
extern void setLinclustDefaultClusterMode(Parameters &par);

int lin8clust(int argc, const char **argv, const Command& command) {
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
    par.PARAM_NODE_RUNNER.removeCategory(MMseqsParameter::COMMAND_EXPERT);

    par.parseParameters(argc, argv, command, false, 0, 0);
    std::string tmpDir = par.db3;
    std::string hash = SSTR(par.hashParameter(command.databases, par.filenames, par.lin8clustworkflow));
    if (par.reuseLatest) {
        hash = FileUtil::getHashFromSymLink(tmpDir + "/latest");
    }
    tmpDir = FileUtil::createTemporaryDirectory(tmpDir, hash);
    par.filenames.pop_back();
    par.filenames.push_back(tmpDir);

    const int dbType = FileUtil::parseDbType(par.db1.c_str());
    if ((DBReader<DBKeyType>::getExtendedDbtype(dbType) & Parameters::DBTYPE_EXTENDED_LINFINITY) == 0) {
        Debug(Debug::ERROR) << "lin8clust clusters linfinity databases (--createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << ") only. "
                            << "Use createdb --createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << " or easy-lin8clust.\n";
        EXIT(EXIT_FAILURE);
    }
    if (FileUtil::fileExists((par.db1 + ".bits.0").c_str())) {
        Debug(Debug::ERROR) << "lin8clust clusters whole linfinity databases (--createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << "), not subsets such as clusthashfast or createsubdb output\n";
        EXIT(EXIT_FAILURE);
    }

    const bool isNucleotide = Parameters::isEqualDbtype(dbType, Parameters::DBTYPE_NUCLEOTIDES);
    if (par.PARAM_CLUSTER_MODE.wasSet == false) {
        setLinclustDefaultClusterMode(par);
    }
    if (par.PARAM_ALPH_SIZE.wasSet == false) {
        par.alphabetSize = MultiParam<NuclAA<int>>(NuclAA<int>(Parameters::CLUST_LINEAR_DEFAULT_ALPH_SIZE, 5));
    }
    par.includeCountTable = false;
    par.countTableIteration = 0;
    setLinclust2AutomagicParameters(par, isNucleotide, true);
    if (isNucleotide == false && par.diagonalMode == Parameters::DIAGONAL_MODE_KMER) {
        if (par.PARAM_DIAGONAL_MODE.wasSet) {
            Debug(Debug::WARNING) << "--diagonal-mode " << Parameters::DIAGONAL_MODE_KMER << " cannot be combined with amino acid linfinity databases (--createdb-mode " << Parameters::SEQUENCE_SPLIT_MODE_LINFINITY_LENGTH << ")\n";
            Debug(Debug::WARNING) << "We recompute with --diagonal-mode " << Parameters::DIAGONAL_MODE_UNGAPPED << "\n";
        }
        par.diagonalMode = Parameters::DIAGONAL_MODE_UNGAPPED;
    }
    par.printParameters(command.cmd, argc, argv, *command.params);

    CommandCaller cmd;
    cmd.addVariable("MERGECLU_PAR", par.createParameterString(par.mergeclusters).c_str());
    cmd.addVariable("REMOVE_TMP", par.removeTmpFiles ? "TRUE" : NULL);
    cmd.addVariable("RUNNER", par.nodeRunner.c_str());
    cmd.addVariable("CLUSTHASH", par.clustHash ? "TRUE" : NULL);
    cmd.addVariable("KMERMATCHER_PAR", par.createParameterString(par.kmermatcher).c_str());
    cmd.addVariable("ALIGN2CLUST_PAR", par.createParameterString(par.align2clust).c_str());
    cmd.addVariable("VERBOSITY", par.createParameterString(par.onlyverbosity).c_str());
    cmd.addVariable("RMDB_PAR", par.createParameterString(par.rmdb).c_str());
    cmd.addVariable("LINCLUST_ITERATIONS", SSTR(par.linclustIterations).c_str());
    if (par.linclustIterations > 1) {
        if (par.PARAM_SPACED_KMER_MODE.wasSet == false) {
            par.spacedKmer = true;
        }
        setLinclust2SecondIterationParameters(par);
        par.subDbMode = Parameters::SUBDB_MODE_SOFT;
        cmd.addVariable("CREATESUBDB_PAR", par.createParameterString(par.createsubdb).c_str());
        cmd.addVariable("KMERMATCHER_PAR2", par.createParameterString(par.kmermatcher).c_str());
    }

    setLinclustClusthashParameters(par, true);
    cmd.addVariable("CLUSTHASHFAST_PAR", par.createParameterString(par.clusthashfast).c_str());

    std::string program = tmpDir + "/lin8clust.sh";
    FileUtil::writeFile(program, lin8clust_sh, lin8clust_sh_len);
    cmd.execProgram(program.c_str(), par.filenames);

    // Unreachable
    assert(false);
    return 0;
}
