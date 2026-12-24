#!/bin/sh
# Integration test for the runtime-tunable ALT lift tolerance (--alt-lift-tol).
#
# A near-twin lifts 15bp from the read's direct primary alignment (lift jitter).
# At the default tolerance (10) the twin is a separate group and competes, so the
# read is driven to MAPQ 0.  Widening the tolerance to 20 groups them and the
# read recovers a confident MAPQ.  This locks BOTH the knob plumbing and the
# documented semantics (the default is conservative; jittery .alt sets can widen
# it without merging genuine paralogs, which the placement guard still separates).
#
# Usage: test/altlg/test-lifttol.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"
MK="$MDIR/test/altlg/mkfixture-lifttol.sh"

TMPD=$(mktemp -d /tmp/altlg-lifttol.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

# primary MAPQ of <qname>: the record with neither 0x100 nor 0x800 set.

echo "[test-lifttol] building fixture ..."
/bin/sh "$MK" "$TMPD" 2>/dev/null
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null

run_mapq() { # <lift_tol>
    "$MINIBWA" map --outn=50 --alt-lift-tol "$1" --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null \
        > "$TMPD/t$1.raw" || fail "tol=$1: minibwa map exited nonzero"
    awk '$1 !~ /^@/' "$TMPD/t$1.raw" > "$TMPD/t$1.sam"
    [ -s "$TMPD/t$1.sam" ] || fail "tol=$1: no alignments emitted"
    primary_mapq "$TMPD/t$1.sam" r-near
}

echo "== default tolerance (10): 15bp jitter under-merged => MAPQ 0 =="
q10=$(run_mapq 10)
[ -n "$q10" ] || fail "no primary record for r-near at tol=10"
echo "  r-near primary MAPQ (tol=10) = $q10"
[ "$q10" = "0" ] || fail "expected MAPQ 0 at tol=10 (twin a separate group), got $q10"
ok "tol=10: r-near MAPQ=0 (near-twin not merged; conservative default)"

echo "== widened tolerance (20): 15bp jitter absorbed => twin groups, MAPQ>0 =="
q20=$(run_mapq 20)
[ -n "$q20" ] || fail "no primary record for r-near at tol=20"
echo "  r-near primary MAPQ (tol=20) = $q20"
[ "$q20" -gt 0 ] || fail "expected MAPQ>0 at tol=20 (twin grouped), got $q20"
ok "tol=20: r-near MAPQ=$q20 > 0 (near-twin grouped; recovered)"

echo "== malformed --alt-lift-tol is rejected by both map and mem =="
# Exit status is not asserted (see test-noalt.sh: main() drops subcommand return
# values before upstream r422); assert on the diagnostic and on empty output.
for sub in map mem; do
    for bad in 10bp abc '' -1 99999999999; do
        "$MINIBWA" "$sub" --alt-lift-tol="$bad" --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
            > "$TMPD/bad.sam" 2> "$TMPD/bad.err" || true
        grep -q 'invalid --alt-lift-tol' "$TMPD/bad.err" \
            || fail "$sub --alt-lift-tol='$bad' was accepted (stderr: $(cat "$TMPD/bad.err"))"
        [ ! -s "$TMPD/bad.sam" ] || fail "$sub --alt-lift-tol='$bad' still emitted output"
    done
    "$MINIBWA" "$sub" --alt-lift-tol=0 --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
        > "$TMPD/zero.sam" 2> "$TMPD/zero.err" || true
    ! grep -q 'invalid --alt-lift-tol' "$TMPD/zero.err" || fail "$sub rejected an explicit --alt-lift-tol=0"
    [ -s "$TMPD/zero.sam" ] || fail "$sub --alt-lift-tol=0 emitted no output"
done
ok "map and mem reject 10bp, abc, empty, -1 and an out-of-range value; accept 0"

echo "[test-lifttol] PASS"
exit 0
