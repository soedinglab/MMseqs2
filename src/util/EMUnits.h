#ifndef EM_UNITS_H
#define EM_UNITS_H

// --unit-file for `mmseqs em` and `mmseqs em-abundance`: target intervals grouped into named units (the genes of a BGC
// -> the BGC, genes -> a pathway, ...)
#include "Debug.h"
#include "EMTargetGroups.h"
#include "Matcher.h"
#include "Util.h"

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace EMUnits {

struct UnitInterval {
    int start, end;          // 0-based, half open, on the target
    uint32_t unit;
    uint32_t member;         // line of the unit file (lines on targets of the DB only)
    int reach;               // largest end of this and all earlier intervals of the target
    bool operator<(const UnitInterval &o) const { return start < o.start || (start == o.start && end < o.end); }
};

struct Units {
    std::vector<std::string> names;
    std::vector<std::vector<UnitInterval> > byKey;    // per target key, sorted by start
    std::vector<uint32_t> unitOfMember;
};

inline Units loadUnits(const std::string &file, const std::string &targetDb) {
    Units ui;
    std::ifstream in(file.c_str());
    if (!in) {
        Debug(Debug::ERROR) << "Cannot open --unit-file " << file << ".\n";
        EXIT(EXIT_FAILURE);
    }
    struct Row { std::string target; int start, end; uint32_t unit; };
    std::vector<Row> rows;
    std::unordered_map<std::string, uint32_t> unitOfName;
    std::unordered_map<std::string, unsigned int> keyOfTarget;
    std::string line;
    size_t bad = 0;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        std::istringstream ls(line);
        Row r;
        std::string name;
        long s, e;
        if (!(ls >> r.target >> s >> e >> name) || s < 1 || e < s) {
            ++bad;
            continue;
        }
        r.start = static_cast<int>(s - 1);
        r.end = static_cast<int>(e);
        std::pair<std::unordered_map<std::string, uint32_t>::iterator, bool> it =
                unitOfName.emplace(name, static_cast<uint32_t>(ui.names.size()));
        if (it.second) {
            ui.names.push_back(name);
        }
        r.unit = it.first->second;
        keyOfTarget.emplace(r.target, EMTargetGroups::NONE);
        rows.push_back(r);
    }
    unsigned int maxKey = 0;
    const bool hasLookup = EMTargetGroups::forEachLookup(targetDb, [&](unsigned int key, const std::string &name, unsigned int) {
        std::unordered_map<std::string, unsigned int>::iterator it = keyOfTarget.find(name);
        if (it != keyOfTarget.end()) {
            it->second = key;
            maxKey = std::max(maxKey, key);
        }
    });
    if (!hasLookup) {
        Debug(Debug::ERROR) << targetDb << ".lookup is missing: --unit-file needs the target names.\n";
        EXIT(EXIT_FAILURE);
    }
    ui.byKey.resize(static_cast<size_t>(maxKey) + 1);
    size_t used = 0, unknownTarget = 0;
    for (size_t j = 0; j < rows.size(); ++j) {
        const unsigned int key = keyOfTarget[rows[j].target];
        if (key == EMTargetGroups::NONE) {
            ++unknownTarget;
            continue;
        }
        const UnitInterval iv = { rows[j].start, rows[j].end, rows[j].unit, static_cast<uint32_t>(used), rows[j].end };
        ui.byKey[key].push_back(iv);
        ui.unitOfMember.push_back(rows[j].unit);
        ++used;
    }
    for (size_t k = 0; k < ui.byKey.size(); ++k) {
        std::sort(ui.byKey[k].begin(), ui.byKey[k].end());
        for (size_t i = 1; i < ui.byKey[k].size(); ++i) {
            ui.byKey[k][i].reach = std::max(ui.byKey[k][i].reach, ui.byKey[k][i - 1].reach);
        }
    }
    Debug(Debug::INFO) << "--unit-file: " << used << " intervals in " << ui.names.size() << " units";
    if (unknownTarget > 0) {
        Debug(Debug::INFO) << " (" << unknownTarget << " intervals on targets missing from the target DB skipped)";
    }
    if (bad > 0) {
        Debug(Debug::INFO) << " (" << bad << " malformed lines skipped)";
    }
    Debug(Debug::INFO) << ".\n";
    return ui;
}

// calls f(interval) for every interval of the unit file that contains the midpoint of the hit
template <typename F>
void forUnitIntervals(const Units &ui, const Matcher::result_t &r, F f) {
    if (r.dbKey >= ui.byKey.size() || ui.byKey[r.dbKey].empty()) {
        return;
    }
    const std::vector<UnitInterval> &v = ui.byKey[r.dbKey];
    const int mid = (std::min(r.dbStartPos, r.dbEndPos) + std::max(r.dbStartPos, r.dbEndPos)) / 2;
    const UnitInterval probe = { mid, std::numeric_limits<int>::max(), 0, 0, 0 };
    std::vector<UnitInterval>::const_iterator it = std::upper_bound(v.begin(), v.end(), probe);
    while (it != v.begin()) {
        --it;
        if (it->reach <= mid) {
            return;                              // no earlier interval reaches the midpoint
        }
        if (it->end > mid) {
            f(*it);
        }
    }
}

// em writes the scores of the units next to its output DB, em-abundance reads them from there.  One line per unit, the
// units with reads first, by decreasing score: UNIT_COLUMNS, tab-separated
//   unit_status: passed | not_tested (too few members)
//                | failed (q-value > --unit-fdr) | no_read (no read has its top hit on the unit): removed by em
//                | scored (--unit-fdr 0: nothing is removed)
const char *const UNIT_COLUMNS = "unit_id\tmembers\tmembers_hit\treads\tidentity\tscore\tq_value\tunit_status";

inline bool removedStatus(const std::string &unitStatus) {
    return unitStatus == "failed" || unitStatus == "no_read";
}

inline std::string scoreFile(const std::string &emDb) {
    return emDb + ".unit_scores.tsv";
}

}  // namespace EMUnits

#endif
