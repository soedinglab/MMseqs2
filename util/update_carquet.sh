#!/bin/sh -e
# Update the carquet subtree, then re-apply the MMseqs2 changes to carquet:
#   CARQUET_ENABLE_LZ4 switch (like upstream's CARQUET_ENABLE_BROTLI); MMseqs2 sets it OFF in its CMakeLists.txt,
#   so no liblz4 is looked up, fetched or linked (a system liblz4 would be linked dynamically).
#   carquet's agent folders (.agents, .claude) are removed, they are not needed in MMseqs2.
# usage: util/update_carquet.sh [--patch-only]   (--patch-only: no subtree pull, only (re)apply the changes)

set -e
cd "$(dirname "$0")/.."

if [ "$1" != "--patch-only" ]; then
    git subtree pull --prefix lib/carquet https://github.com/Vitruves/carquet main --squash
fi

CARQUET=lib/carquet

# --- agent folders: removed after every pull, not needed in MMseqs2 ---
for AGENT_DIR in .agents .claude; do
    if [ -e "$CARQUET/$AGENT_DIR" ]; then
        git rm -r -q "$CARQUET/$AGENT_DIR"
        echo "update_carquet.sh: removed $CARQUET/$AGENT_DIR"
    fi
done

# edit <file> <after|before|replace> <anchor> <text>: insert text after/before the literal anchor, or replace it;
# the anchor (multi-line allowed) must occur exactly once
edit() {
    perl -0777 -i -pe '
        BEGIN { ($mode, $anchor, $text) = splice(@ARGV, 0, 3) }
        $n = () = /\Q$anchor\E/g;
        die "update_carquet.sh: anchor found $n times in $ARGV (expected 1):\n$anchor\n" if $n != 1;
        if    ($mode eq "after")  { s/\Q$anchor\E/$anchor$text/ }
        elsif ($mode eq "before") { s/\Q$anchor\E/$text$anchor/ }
        else                      { s/\Q$anchor\E/$text/ }
    ' "$2" "$3" "$4" "$1"
}

# --- CMakeLists.txt: option, lz4 lookup/fetch only when enabled, CARQUET_HAVE_LZ4, pkg-config ---
CMAKE_FILE="$CARQUET/CMakeLists.txt"
if ! grep -q 'CARQUET_ENABLE_LZ4' "$CMAKE_FILE"; then
    CMAKE="$CMAKE_FILE.update_tmp"
    cp "$CMAKE_FILE" "$CMAKE"
    edit "$CMAKE" after \
'option(CARQUET_ENABLE_BROTLI "Build the BROTLI codec (needs libbrotli; found or fetched)" ON)
' \
'# LZ4 / LZ4_RAW (Parquet codecs 5 and 7). OFF: no liblz4 lookup, fetch or link; both codecs then report
# CARQUET_ERROR_UNSUPPORTED_CODEC (added by MMseqs2 util/update_carquet.sh).
option(CARQUET_ENABLE_LZ4 "Build the LZ4 and LZ4_RAW codecs (needs liblz4; found or fetched)" ON)
'
    edit "$CMAKE" before \
'# Try to find system lz4 first, fetch if not found
' \
'if(CARQUET_ENABLE_LZ4)
'
    edit "$CMAKE" after \
'    set(LZ4_INCLUDE_DIRS ${lz4_SOURCE_DIR}/lib)
endif()
' \
'else()
    message(STATUS "LZ4 codecs disabled (CARQUET_ENABLE_LZ4=OFF)")
    set(LZ4_LIBRARIES "")
    set(LZ4_INCLUDE_DIRS "")
    set(LZ4_FOUND FALSE)
endif()
'
    edit "$CMAKE" after \
'if(BROTLI_LIBRARIES)
    target_compile_definitions(carquet PRIVATE CARQUET_HAVE_BROTLI=1)
endif()
' \
'if(LZ4_LIBRARIES)
    target_compile_definitions(carquet PRIVATE CARQUET_HAVE_LZ4=1)
endif()
'
    edit "$CMAKE" replace \
'    set(CARQUET_PC_PRIVATE_LIBS "-lzstd -lz -llz4")
' \
'    set(CARQUET_PC_PRIVATE_LIBS "-lzstd -lz")
    if(LZ4_LIBRARIES)
        string(APPEND CARQUET_PC_PRIVATE_LIBS " -llz4")
    endif()
'
    mv "$CMAKE" "$CMAKE_FILE"
    echo "update_carquet.sh: CARQUET_ENABLE_LZ4 added to $CMAKE_FILE"
fi

# --- src/compression/lz4.c: real code only with CARQUET_HAVE_LZ4, otherwise stubs (like brotli.c) ---
LZ4C_FILE="$CARQUET/src/compression/lz4.c"
if ! grep -q 'CARQUET_HAVE_LZ4' "$LZ4C_FILE"; then
    LZ4C="$LZ4C_FILE.update_tmp"
    cp "$LZ4C_FILE" "$LZ4C"
    edit "$LZ4C" before \
'#include <lz4.h>
' \
'/* liblz4 is optional (added by MMseqs2 util/update_carquet.sh): without it (CARQUET_HAVE_LZ4 undefined,
 * i.e. -DCARQUET_ENABLE_LZ4=OFF) LZ4 (codec 5) and LZ4_RAW (codec 7) report CARQUET_ERROR_UNSUPPORTED_CODEC. */
#if defined(CARQUET_HAVE_LZ4)
'
    cat >> "$LZ4C" <<'EOF'

#else /* !CARQUET_HAVE_LZ4 */

carquet_status_t carquet_lz4_decompress(const uint8_t* src, size_t src_size, uint8_t* dst,
                                        size_t dst_capacity, size_t* dst_size) {
    (void)src; (void)src_size; (void)dst; (void)dst_capacity; (void)dst_size;
    return CARQUET_ERROR_UNSUPPORTED_CODEC;
}

carquet_status_t carquet_lz4_compress(const uint8_t* src, size_t src_size, uint8_t* dst,
                                      size_t dst_capacity, size_t* dst_size) {
    (void)src; (void)src_size; (void)dst; (void)dst_capacity; (void)dst_size;
    return CARQUET_ERROR_UNSUPPORTED_CODEC;
}

size_t carquet_lz4_compress_bound(size_t src_size) {
    (void)src_size;
    return 0;
}

size_t carquet_lz4_hadoop_compress_bound(size_t src_size) {
    (void)src_size;
    return 0;
}

carquet_status_t carquet_lz4_hadoop_compress(const uint8_t* src, size_t src_size, uint8_t* dst,
                                             size_t dst_capacity, size_t* dst_size) {
    (void)src; (void)src_size; (void)dst; (void)dst_capacity; (void)dst_size;
    return CARQUET_ERROR_UNSUPPORTED_CODEC;
}

carquet_status_t carquet_lz4_hadoop_decompress(const uint8_t* src, size_t src_size, uint8_t* dst,
                                               size_t dst_capacity, size_t* dst_size) {
    (void)src; (void)src_size; (void)dst; (void)dst_capacity; (void)dst_size;
    return CARQUET_ERROR_UNSUPPORTED_CODEC;
}

#endif /* CARQUET_HAVE_LZ4 */
EOF
    mv "$LZ4C" "$LZ4C_FILE"
    echo "update_carquet.sh: CARQUET_HAVE_LZ4 guard added to $LZ4C_FILE"
fi
