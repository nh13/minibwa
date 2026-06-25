#!/bin/sh
# Integration test for l2b_set_alt / l2b_lift (Task 1: span-lift index).
# Builds a synthetic fixture, indexes it with minibwa, and verifies:
#   1. chrP_alt is flagged ALT (ex-lift-check exits 0).
#   2. lift(100) succeeds and maps to pri=100 (identity, in block 0).
#   3. lift(400) succeeds and maps to pri=395 (5bp insertion shifts by 5).
# Usage: test/altlg/test-lift.sh [<minibwa-dir>]
# <minibwa-dir> defaults to two levels above this script's directory.
set -eu

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MKFIXTURE="$MDIR/test/altlg/mkfixture.sh"
MINIBWA="$MDIR/minibwa"
EX_LIFT="$MDIR/api-test/ex-lift-check"

TMPD=$(mktemp -d /tmp/altlg-test.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

# l2b_destroy() must cope with an index whose contig table was never allocated.
"$EX_LIFT" --destroy-partial || { echo "FAIL: l2b_destroy() crashed on an index with n_ctg set and ctg NULL"; exit 1; }

echo "[test-lift] building fixture in $TMPD ..."
/bin/sh "$MKFIXTURE" "$TMPD"

echo "[test-lift] indexing with minibwa ..."
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null

echo "[test-lift] running ex-lift-check (check mode) ..."
# Check mode compares each lift against its expected primary position and exits
# nonzero on any mismatch, a hole included; it also fails if chrP_alt is not
# flagged ALT or the .alt loads no records.
"$EX_LIFT" "$TMPD/ref.fa" chrP_alt 100 100 chrP_alt 400 395 \
    || { echo "FAIL: lift(100) expected pri=100 and lift(400) expected pri=395 (5bp insertion)"; exit 1; }
# Any negative expectation means "in a hole": position 302 is inside the 5bp
# insertion, so it must pass as -1 and as -2 alike.
"$EX_LIFT" "$TMPD/ref.fa" chrP_alt 302 -1 chrP_alt 302 -2 \
    || { echo "FAIL: lift(302) should be a hole (the 5bp insertion), whatever negative value is expected"; exit 1; }
# ...and a hole expectation must fail on a position that lifts.
if "$EX_LIFT" "$TMPD/ref.fa" chrP_alt 100 -1 >/dev/null; then
    echo "FAIL: ex-lift-check accepted a hole expectation for a liftable position"; exit 1
fi

# --- Overlapping records on one ALT contig ---
# 200M and 50H50M100H both describe the same 200bp ALT, giving blocks [0,200)
# and [50,100) after the alt_st sort -- alt_en is no longer monotonic.  Position
# 150 lies only in the enclosing [0,200) block; a search that assumes monotonic
# alt_en skips past it and reports a hole.  Position 60 lies in both: the
# lower-index [0,200) block wins.
echo "[test-lift] overlapping records ..."
. "$(dirname "$0")/fixlib.sh"
OV="$TMPD/ov"; mkdir -p "$OV"
printf '>chrP\n%s\n>chrP_alt\n%s\n' "$(gen 21 600)" "$(gen 22 200)" > "$OV/ref.fa"
printf 'chrP_alt\t0\tchrP\t101\t60\t200M\t*\t0\t0\t*\t*\nchrP_alt\t0\tchrP\t401\t60\t50H50M100H\t*\t0\t0\t*\t*\n' > "$OV/ref.fa.alt"
"$MINIBWA" index "$OV/ref.fa" 2>/dev/null
"$EX_LIFT" "$OV/ref.fa" chrP_alt 150 250 chrP_alt 60 160 chrP_alt 199 299 \
    || { echo "FAIL: lift through overlapping .alt blocks"; exit 1; }

echo "[test-lift] PASS: chrP_alt flagged ALT, lift(100) ok=1 pri=100, lift(400) ok=1 pri=395, overlapping blocks resolved"
exit 0
