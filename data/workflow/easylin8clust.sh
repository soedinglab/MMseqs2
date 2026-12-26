#!/bin/sh -e
fail() {
    echo "Error: $1"
    exit 1
}

notExists() {
   [ ! -f "$1" ]
}

removeFiles() {
    printf '%s\0' "$@" | xargs -0 rm -f
}

if notExists "${TMP_PATH}/input.dbtype"; then
    removeFiles "${TMP_PATH}/input" "${TMP_PATH}/input."* "${TMP_PATH}/input_h"* "${TMP_PATH}/input_sent_"*
    # shellcheck disable=SC2086
    $RUNNER "$MMSEQS" createdb "$@" "${TMP_PATH}/input" ${CREATEDB_PAR} \
        || fail "createdb died"
fi

if notExists "${TMP_PATH}/clu.dbtype"; then
    # shellcheck disable=SC2086
    "$MMSEQS" lin8clust "${TMP_PATH}/input" "${TMP_PATH}/clu" "${TMP_PATH}/clu_tmp" ${CLUSTER_PAR} \
        || fail "lin8clust died"
fi

# mark finished steps
if notExists "${TMP_PATH}/createtsv.done"; then
    removeFiles "${RESULTS}_cluster.tsv".[0-9] "${RESULTS}_cluster.tsv".[0-9][0-9] "${RESULTS}_cluster.tsv".[0-9][0-9][0-9] "${TMP_PATH}/clu_tsv"*
    # shellcheck disable=SC2086
    $RUNNER "$MMSEQS" createtsv "${TMP_PATH}/input" "${TMP_PATH}/input" "${TMP_PATH}/clu" "${RESULTS}_cluster.tsv" ${CREATETSV_PAR} \
        || fail "createtsv died"
    touch "${TMP_PATH}/createtsv.done"
fi

if notExists "${TMP_PATH}/result2flat.done"; then
    removeFiles "${RESULTS}_rep_seq.fasta".[0-9] "${RESULTS}_rep_seq.fasta".[0-9][0-9] "${RESULTS}_rep_seq.fasta".[0-9][0-9][0-9] "${TMP_PATH}/clu_fasta"*
    # shellcheck disable=SC2086
    $RUNNER "$MMSEQS" result2flat "${TMP_PATH}/input" "${TMP_PATH}/input" "${TMP_PATH}/clu" "${RESULTS}_rep_seq.fasta" ${RESULT2FLAT_PAR} \
        || fail "result2flat died"
    touch "${TMP_PATH}/result2flat.done"
fi

rm -f "${TMP_PATH}/createtsv.done" "${TMP_PATH}/result2flat.done"

if [ -n "${REMOVE_TMP}" ]; then
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/input" ${VERBOSITY_PAR}
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/input_h" ${VERBOSITY_PAR}
    # shellcheck disable=SC2086
    "$MMSEQS" rmdb "${TMP_PATH}/clu" ${VERBOSITY_PAR}
    rm -rf "${TMP_PATH}/clu_tmp"
    rm -f "${TMP_PATH}/easylin8clust.sh"
fi
