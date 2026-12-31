#!/bin/sh
# Alignments rarely show it when mb_lchain_dp() returns chains in the wrong order, because
# mapping sorts them again by score. So call it on random anchors and check the result.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=$(CDPATH= cd -- "$SDIR/../.." && pwd)
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/chain-order.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT HUP INT TERM
${CC:-cc} -std=gnu99 -Wall -O2 ${CFLAGS:-} -I"$MDIR" "$SDIR/check-order.c" "$MDIR/lchain.c" "$MDIR/kalloc.c" -lm -o "$TMPD/check"
"$TMPD/check"
