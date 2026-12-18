#!/bin/sh
# Allocation injection never exhausts memory: the C++ helper throws at each new.
set -eu
MINIBWA="${MINIBWA:-./minibwa}"
BWAMEM3="${BWAMEM3:-bwa-mem3}"
: "${CHECK_EXCEPTIONS:?set CHECK_EXCEPTIONS to the allocation-test executable}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# Keep ambiguous runs separated and away from contig ends, so this test does
# not depend on the separate trailing-ambiguous-run fix.
{
    printf '>ref\n'
    printf 'ACGTACGTACGTACGTACGTACGTACGTACGTNNACGTACGTACGTACGTACGTACGTACGTACGT\n'
    printf 'ACGTACGTACGTACGTACGTACGTACGTACGTRRACGTACGTACGTACGTACGTACGTACGTACGT\n'
    printf 'ACGTACGTACGTACGTACGTACGTACGTACGTNNACGTACGTACGTACGTACGTACGTACGTACGT\n'
} > "$WORK/ref.fa"
"$MINIBWA" index "$WORK/ref.fa" "$WORK/ref" > "$WORK/native.log" 2>&1 || { cat "$WORK/native.log" >&2; exit 1; }
"$BWAMEM3" index -p "$WORK/ref" "$WORK/ref.fa" > "$WORK/bwa.log" 2>&1 || { cat "$WORK/bwa.log" >&2; exit 1; }
"$CHECK_EXCEPTIONS" "$WORK/ref" "$WORK/ref.l2b" "$WORK/missing-prefix-longer-than-small-string-storage"
