#!/bin/sh
# Loaders must reject crafted .l2b files, still load valid indexes, and survive failed allocations.
# Usage: test-load.sh [source-dir]; set CFLAGS (e.g. "-fsanitize=address -g") to change the build.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=${1:-$(CDPATH= cd -- "$SDIR/../.." && pwd)}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/l2b-load.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT HUP INT TERM
${CC:-cc} -std=gnu99 -Wall -O2 ${CFLAGS:-} -Dmalloc=l2b_test_malloc -Dcalloc=l2b_test_calloc -I"$MDIR" -c "$MDIR/l2bit.c" -o "$TMPD/l2bit.o"
${CC:-cc} -std=gnu99 -Wall -O2 ${CFLAGS:-} -I"$MDIR" "$SDIR/check-load.c" "$TMPD/l2bit.o" "$MDIR/kommon.c" -lz -lm -o "$TMPD/check-load"
"$TMPD/check-load" "$TMPD"
