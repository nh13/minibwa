#!/bin/sh
# SAM coordinates past 2^31 must not be truncated, and TLEN must be 0 if it overflows int32.
# Usage: test-pos.sh [source-dir]; set CFLAGS (e.g. "-fsanitize=undefined -fno-sanitize-recover=all -g") to change the build.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=${1:-$(CDPATH= cd -- "$SDIR/../.." && pwd)}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/sam-pos.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT HUP INT TERM
${CC:-cc} -std=gnu99 -Wall -O2 ${CFLAGS:-} -I"$MDIR" "$SDIR/check-pos.c" "$MDIR/format.c" "$MDIR/options.c" \
	"$MDIR/l2bit.c" "$MDIR/kommon.c" "$MDIR/kalloc.c" -lz -lpthread -lm -o "$TMPD/check-pos"
"$TMPD/check-pos"
