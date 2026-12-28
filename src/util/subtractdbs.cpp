#include "Matcher.h"
#include "DBReader.h"
#include "Debug.h"
#include "DBWriter.h"
#include "Util.h"
#include "Parameters.h"

#include <algorithm>
#include <vector>

#ifdef OPENMP
#include <omp.h>
#endif

int subtractdbs(int argc, const char **argv, const Command& command) {
    Parameters &par = Parameters::getInstance();
    par.parseParameters(argc, argv, command, false, 0, 0);
    par.evalProfile = (par.evalThr < par.evalProfile) ? par.evalThr : par.evalProfile;
    par.printParameters(command.cmd, argc, argv, *command.params);
    const double evalThreshold = par.evalProfile;

    DBReader<DBKeyType> leftDbr(par.db1.c_str(), par.db1Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
    leftDbr.open(DBReader<DBKeyType>::LINEAR_ACCCESS);

    DBReader<DBKeyType> rightDbr(par.db2.c_str(), par.db2Index.c_str(), par.threads, DBReader<DBKeyType>::USE_INDEX | DBReader<DBKeyType>::USE_DATA);
    rightDbr.open(DBReader<DBKeyType>::NOSORT);

    size_t localThreads = 1;
#ifdef OPENMP
    localThreads = std::max(std::min((size_t)par.threads, leftDbr.getSize()), (size_t)1);
#endif

    DBWriter writer(par.db3.c_str(), par.db3Index.c_str(), localThreads, par.compressed, leftDbr.getDbtype());
    writer.open();

    Debug::Progress progress(leftDbr.getSize());
#pragma omp parallel num_threads(localThreads)
    {
        int thread_idx = 0;
#ifdef OPENMP
        thread_idx = omp_get_thread_num();
#endif

        const char *entry[255];
        char key[255];
        std::string result;
        result.reserve(100000);
        std::vector<DBKeyType> excluded;
        excluded.reserve(10000);

#pragma omp  for schedule(dynamic, 10)
        for (size_t id = 0; id < leftDbr.getSize(); id++) {
            progress.updateProgress();
            excluded.clear();
            const char *leftData = leftDbr.getData(id, thread_idx);
            DBKeyType leftDbKey = leftDbr.getDbKey(id);

            char *rightData = rightDbr.getDataByDBKey(leftDbKey, thread_idx);
            if (rightData != NULL) {
                char *data = rightData;
                while (*data != '\0') {
                    Util::parseKey(data, key);
                    DBKeyType element = Util::fast_atoi<DBKeyType>(key);
                    double evalue = 0.0;
                    const size_t columns = Util::getWordsOfLine(data, entry, Matcher::ALN_RES_WITHOUT_BT_COL_CNT);
                    if (columns >= Matcher::ALN_RES_WITHOUT_BT_COL_CNT) {
                        evalue = strtod(entry[3], NULL);
                    }
                    if (evalue <= evalThreshold) {
                        excluded.push_back(element);
                    }
                    data = Util::skipLine(data);
                }
                std::sort(excluded.begin(), excluded.end());
            }

            char *data = (char *) leftData;
            while (*data != '\0') {
                char *start = data;
                data = Util::skipLine(data);
                Util::parseKey(start, key);
                DBKeyType elementIdx = Util::fast_atoi<DBKeyType>(key);
                if (std::binary_search(excluded.begin(), excluded.end(), elementIdx)) {
                    continue;
                }
                double evalue = 0.0;
                const size_t columns = Util::getWordsOfLine(start, entry, Matcher::ALN_RES_WITHOUT_BT_COL_CNT);
                if (columns >= Matcher::ALN_RES_WITHOUT_BT_COL_CNT) {
                    evalue = strtod(entry[3], NULL);
                }
                if (!(evalue <= evalThreshold)) {
                    continue;
                }
                result.append(start, data - start);
            }

            writer.writeData(result.c_str(), result.length(), leftDbKey, thread_idx);
            result.clear();
        }
    }
    writer.close();

    leftDbr.close();
    rightDbr.close();

    return EXIT_SUCCESS;
}
