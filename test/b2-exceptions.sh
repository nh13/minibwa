#!/bin/sh
# Allocation injection never exhausts memory: the C++ helper throws at each new
# and returns NULL from l2bit.c's callocs.
# Out of memory in the bwa-mem3 backend ends the process, so those cases run in
# children.
set -eu
MINIBWA="${MINIBWA:-./minibwa}"
BWAMEM3="${BWAMEM3:-bwa-mem3}"
: "${CHECK_EXCEPTIONS:?set CHECK_EXCEPTIONS to the allocation-test executable}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

# Keep ambiguous runs separated and away from contig ends, so this test does
# not depend on the separate trailing-ambiguous-run fix.
{
    printf '>ref a comment\n'
    printf 'ACGTACGTACGTACGTACGTACGTACGTACGTNNACGTACGTACGTACGTACGTACGTACGTACGT\n'
    printf 'ACGTACGTACGTACGTACGTACGTACGTACGTRRACGTACGTACGTACGTACGTACGTACGTACGT\n'
    printf 'ACGTACGTACGTACGTACGTACGTACGTACGTNNACGTACGTACGTACGTACGTACGTACGTACGT\n'
    # Not periodic, so the FM-index probe finds unique 32-mers to resolve.
    printf 'GATTCAGGCTTAACCGTGATCCTAGGAATCGTTGCACCATGTCAAGTCGGATACTTGGCGAACA\n'
} > "$WORK/ref.fa"
"$MINIBWA" index "$WORK/ref.fa" "$WORK/ref" > "$WORK/native.log" 2>&1 || { cat "$WORK/native.log" >&2; exit 1; }
"$BWAMEM3" index -p "$WORK/ref" "$WORK/ref.fa" > "$WORK/bwa.log" 2>&1 || { cat "$WORK/bwa.log" >&2; exit 1; }
"$CHECK_EXCEPTIONS" "$WORK/ref" "$WORK/ref.l2b" "$WORK/missing-prefix-longer-than-small-string-storage" "$WORK/ref.fa"
