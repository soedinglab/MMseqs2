#!/bin/sh -e
fail() {
    echo "Error: $1"
    exit 1
}

notExists() {
    [ ! -f "$1" ]
}

notExistsBeforeRefinement() {
    notExists "$1" || return 1
    [ "$LINCLUST_ITERATIONS" -ge 2 ] || return 0
    notExists "${TMP_PATH}/clu_merged.dbtype" && notExists "${TMP_PATH}/input_rep.dbtype" \
        && notExists "${TMP_PATH}/pref_rep.dbtype" && notExists "${TMP_PATH}/clu_rep.dbtype"
}

removeFiles() {
    printf '%s\0' "$@" | xargs -0 rm -f
}

removeClusterDb() {
    removeFiles "$1" "$1.dbtype" "$1.index" "$1.index."[0-9] "$1.index."[0-9][0-9] "$1.index."[0-9][0-9][0-9] "$1."[0-9] "$1."[0-9][0-9] "$1."[0-9][0-9][0-9]
}

removeMergedClusterDb() {
    removeClusterDb "$1"
    removeFiles "$1.cluster_key_offsets" "$1.cluster_key_offsets."[0-9]* "$1.cluster_key_offsets.read."[0-9]* "$1.merged" "$1.merged."[0-9]* "$1.merged.read."[0-9]* "$1_by_member."[0-9]* "$1_by_member.index" "$1_by_member.index."[0-9]* "$1_by_rep."[0-9]* "$1_by_rep.index" "$1_by_rep.index."[0-9]* "$1_by_rep.bins" "$1_by_rep.bins."[0-9]* "$1_by_rep.bins.read."[0-9]* "$1_by_rep.bits."[0-9]*
}

removeAlignedClusterDb() {
    removeClusterDb "$1"
    removeFiles "$1.memory" "$1.memory."[0-9]* "$1.cluster_key_offsets" "$1.cluster_key_offsets."[0-9]* "$1.cluster_key_offsets.read."[0-9]* "$1.merged" "$1.merged."[0-9]* "$1.merged.read."[0-9]* "$1_accepted."[0-9]* "$1_assigned_keys" "$1_assigned_keys."[0-9]* "$1_clustered_sets."[0-9]* "$1_size_classes_"[0-9]* "$1_cluster_pairs."[0-9]* "$1_cluster_pairs.index" "$1_cluster_pairs.index."[0-9]* "$1_cluster_pairs.bins" "$1_cluster_pairs.bins."[0-9]* "$1_cluster_pairs.bins.read."[0-9]* "$1_sequence_requests."[0-9]* "$1_served_sequences."[0-9]*
    rm -rf "$1_sequence_requests" "$1_served_sequences"
}

[ "$#" -ne 3 ] && echo "Please provide <sequenceDB> <outDB> <tmp>" && exit 1;
# check if files exist
[ ! -f "$1.dbtype" ] && echo "$1.dbtype not found!" && exit 1;
[   -f "$2.dbtype" ] && echo "$2.dbtype exists already!" && exit 1;
[ ! -d "$3" ] && echo "tmp directory $3 not found!" && mkdir -p "$3";

INPUT="$1"
TMP_PATH="$3"
SOURCE="$INPUT"
PIDS=""

if [ -n "$CLUSTHASH" ] || [ "$LINCLUST_ITERATIONS" -ge 2 ]; then
    CLUDB="${TMP_PATH}/clu"
else
    CLUDB="$2"
fi
# 0. clusthash
if [ -n "$CLUSTHASH" ]; then
    if notExistsBeforeRefinement "${TMP_PATH}/input_clusthash_clust.dbtype"; then
        removeFiles "${TMP_PATH}/input_clusthash_clust"*
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" clusthashfast "$INPUT" "${TMP_PATH}/input_clusthash_clust" ${CLUSTHASHFAST_PAR} \
            || fail "clusthashfast died"
    fi

    INPUT="${TMP_PATH}/input_clusthash_clust_redundancy"
fi

# 1. k-mer matching
if { notExists "${TMP_PATH}/pref.dbtype" || notExists "${TMP_PATH}/pref.partitions"; } && notExistsBeforeRefinement "${CLUDB}.dbtype"; then
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/pref" ${RMDB_PAR} || fail "rmdb died"
    removeFiles "${TMP_PATH}/pref" "${TMP_PATH}/pref."*
    # shellcheck disable=SC2086
    $RUNNER "$MMSEQS" kmermatcher "$INPUT" "${TMP_PATH}/pref" ${KMERMATCHER_PAR} \
        || fail "kmermatcher died"
fi

# 2. Alignment + clustering
if notExistsBeforeRefinement "${CLUDB}.dbtype"; then
    removeAlignedClusterDb "${CLUDB}"
    # shellcheck disable=SC2086
    $RUNNER "$MMSEQS" align2clust "$INPUT" "${TMP_PATH}/pref" "$CLUDB" ${ALIGN2CLUST_PAR} \
        || fail "align2clust died"
    if [ -n "$REMOVE_TMP" ]; then
        # shellcheck disable=SC2086
        MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "${TMP_PATH}/pref" ${RMDB_PAR} &
        PIDS="$PIDS $!"
    fi
fi

# 2a. Merge clusthash pre-clusters with alignment clusters
if [ -n "$CLUSTHASH" ]; then
    if [ "$LINCLUST_ITERATIONS" -ge 2 ]; then
        MERGED="${TMP_PATH}/clu_merged"
    else
        MERGED="$2"
    fi
    if notExistsBeforeRefinement "${MERGED}.dbtype"; then
        removeMergedClusterDb "${MERGED}"
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" mergeclusters "$SOURCE" "$MERGED" \
            "${TMP_PATH}/input_clusthash_clust" "$CLUDB" ${MERGECLU_PAR} \
            || fail "mergeclusters died"
        if [ -n "$REMOVE_TMP" ]; then
            # shellcheck disable=SC2086
            MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "${TMP_PATH}/input_clusthash_clust" ${VERBOSITY} &
            PIDS="$PIDS $!"
            # shellcheck disable=SC2086
            MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "${TMP_PATH}/input_clusthash_clust_redundancy" ${VERBOSITY} &
            PIDS="$PIDS $!"
            # shellcheck disable=SC2086
            MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "$CLUDB" ${VERBOSITY} &
            PIDS="$PIDS $!"
        fi
    fi
    CLUDB="$MERGED"
fi

# 3. Refinement pass: re-cluster representative sequences
if [ "$LINCLUST_ITERATIONS" -ge 2 ]; then
    # kmermatcher reruns need seed member requests
    if { notExists "${TMP_PATH}/input_rep.dbtype" && notExists "${TMP_PATH}/pref_rep.dbtype" && notExists "${TMP_PATH}/clu_rep.dbtype"; } \
        || { notExists "${TMP_PATH}/pref_rep.partitions" && notExists "${TMP_PATH}/clu_rep.dbtype" && notExists "${TMP_PATH}/input_rep.seed_member_requests.0"; }; then
        removeFiles "${TMP_PATH}/input_rep" "${TMP_PATH}/input_rep."* "${TMP_PATH}/input_rep_h"*
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" createsubdb "$CLUDB" "$SOURCE" "${TMP_PATH}/input_rep" ${CREATESUBDB_PAR} \
            || fail "createsubdb (representatives) died"
    fi

    if { notExists "${TMP_PATH}/pref_rep.dbtype" || notExists "${TMP_PATH}/pref_rep.partitions"; } && notExists "${TMP_PATH}/clu_rep.dbtype"; then
        # shellcheck disable=SC2086
        "$MMSEQS" rmdb "${TMP_PATH}/pref_rep" ${RMDB_PAR} || fail "rmdb died"
        removeFiles "${TMP_PATH}/pref_rep" "${TMP_PATH}/pref_rep."*
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" kmermatcher "${TMP_PATH}/input_rep" "${TMP_PATH}/pref_rep" ${KMERMATCHER_PAR2} \
            || fail "kmermatcher (representatives) died"
        if [ -n "$REMOVE_TMP" ]; then
            removeFiles "${TMP_PATH}/input_rep.seed_member_requests."*
        fi
    fi

    if notExists "${TMP_PATH}/clu_rep.dbtype"; then
        removeAlignedClusterDb "${TMP_PATH}/clu_rep"
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" align2clust "${TMP_PATH}/input_rep" "${TMP_PATH}/pref_rep" "${TMP_PATH}/clu_rep" \
            ${ALIGN2CLUST_PAR} \
            --filter-cludb-file "$CLUDB" \
            --filter-seqdb-file "$SOURCE" \
            || fail "align2clust (representatives) died"
        if [ -n "$REMOVE_TMP" ]; then
            # shellcheck disable=SC2086
            MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "${TMP_PATH}/pref_rep" ${RMDB_PAR} &
            PIDS="$PIDS $!"
            # shellcheck disable=SC2086
            MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "${TMP_PATH}/input_rep" ${VERBOSITY} &
            PIDS="$PIDS $!"
        fi
    fi

    if notExists "$2.dbtype"; then
        removeMergedClusterDb "$2"
        # shellcheck disable=SC2086
        $RUNNER "$MMSEQS" mergeclusters "$SOURCE" "$2" \
            "$CLUDB" "${TMP_PATH}/clu_rep" ${MERGECLU_PAR} \
            || fail "mergeclusters died"
        if [ -n "$REMOVE_TMP" ]; then
            # shellcheck disable=SC2086
            MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "${TMP_PATH}/clu_rep" ${VERBOSITY} &
            PIDS="$PIDS $!"
            # shellcheck disable=SC2086
            MMSEQS_NUM_THREADS=1 "$MMSEQS" rmdb "$CLUDB" ${VERBOSITY} &
            PIDS="$PIDS $!"
        fi
    fi
fi

for PID in $PIDS; do
    wait "$PID" || fail "rmdb died"
done

if [ -n "$REMOVE_TMP" ]; then
    rm -f "${TMP_PATH}/lin8clust.sh"
fi
