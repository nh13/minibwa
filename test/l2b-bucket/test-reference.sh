#!/bin/sh
# Constructors must finalize lookup buckets, including B2 reference reconstruction.
# Set B2=1 and BWAMEM3_DIR to exercise l2b_from_bns when the candidate includes it.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=${1:-$(CDPATH= cd -- "$SDIR/../.." && pwd)}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/l2b-bucket.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT HUP INT TERM
make -s -f "$SDIR/Makefile" "CC=${CC:-cc}" "SOURCE_DIR=$MDIR" \
    "TEST_SOURCE=$SDIR/check-reference.c" "TEST_BINARY=$TMPD/check-reference" check-reference
"$TMPD/check-reference" "$TMPD/reference.fa" "$TMPD/reference.l2b"
