#!/bin/sh
# The direct-C Makefile is delivered by required ops tooling, not optional G1 source.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=${1:-$(CDPATH= cd -- "$SDIR/../.." && pwd)}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/l2b-trailing-ambi.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT HUP INT TERM
make -s -f "$SDIR/../l2b-bucket/Makefile" "CC=${CC:-cc}" "SOURCE_DIR=$MDIR" \
    "TEST_SOURCE=$SDIR/check-ambi.c" "TEST_BINARY=$TMPD/check-ambi" check-reference
"$TMPD/check-ambi" "$TMPD/reference.fa" "$TMPD/reference.l2b"
