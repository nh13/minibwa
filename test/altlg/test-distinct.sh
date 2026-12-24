#!/bin/sh
# Distinct loci stay competitors under ALT mode, whatever the lift tolerance.
#
# Reconciliation groups an ALT hit with the primary hit it lifts onto, and
# mb_select_sub() keeps the score of a pruned hit only if it is not an
# alternate placement of a kept hit.  Both are about ALT hits; neither may
# swallow a second primary-assembly locus.
#
# Verifies:
#   1. Tandem repeat.  chrP holds a 150bp unit twice in a row, and chrP_alt a
#      copy of the first.  The read matches both copies equally, so it is a
#      coin flip (MAPQ 0, as without an ALT file).  With --alt-lift-tol 150 the
#      two primary hits start within the tolerance; they must still not be
#      grouped into one locus, which would report MAPQ 60.
#   2. Pruned competitor next to a split segment (api-test/ex-selsub-check).  A
#      hit pruned by -N 0 that starts where a kept split segment starts, but
#      covers the query bases of the best hit, is a distinct locus: its score
#      must be kept as the best hit's competitor (xsub_sc).
#   3. Pruned tandem copy beside an ALT twin (ex-selsub-check tandem).  With
#      -N 0, the second tandem copy is pruned and the ALT copy of the first is
#      kept.  The pruned copy starts within --alt-lift-tol 150 of the ALT hit's
#      lift, but reconciliation would not group two primary-assembly hits, so
#      its score must be kept as the best hit's competitor at that tolerance too.
#   4. Pruned hit beside a force-kept ALT hit (ex-selsub-check survivor).  The
#      pruned primary hit co-locates with the best ALT hit but not with a second
#      ALT hit that the survival guard keeps, so reconciliation could not group
#      all three and the pruned hit's score must be kept.  The same holds when
#      another kept ALT hit fits both of them (bridge).
#   5. Pruned hit that would join a weaker competing group (ex-selsub-check split,
#      disjoint and dpsplit).  A kept ALT split segment lifts to where the pruned hit
#      starts, but scores less, or does not overlap the best hit's query bases.
#      The group would compete for less than the pruned hit does, so its score
#      must be kept.
#   6. Pruned duplicate of the best alignment (ex-selsub-check duplicate).  Two
#      chains that extend to the same alignment are one placement: the
#      duplicate's DP score must not be kept as a competitor's.
#
# Usage: test/altlg/test-distinct.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"
. "$(dirname "$0")/fixlib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"
EX_SELSUB="$MDIR/api-test/ex-selsub-check"
[ -x "$EX_SELSUB" ] || fail "ex-selsub-check probe not built ($EX_SELSUB); run 'make -C api-test'"

TMPD=$(mktemp -d /tmp/altlg-distinct.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

# ============================================================
# 1. Tandem repeat within the lift tolerance
# ============================================================
echo "== tandem repeat within --alt-lift-tol =="
U=$(gen 32 150)
PRI="$(gen 31 300)$U$U$(gen 33 300)"
printf '>chrP\n%s\n>chrP_alt\n%s\n' "$PRI" "$(printf '%s' "$PRI" | cut -c251-500)" > "$TMPD/ref.fa"
printf 'chrP_alt\t0\tchrP\t251\t60\t250M\t*\t0\t0\t*\t*\n' > "$TMPD/ref.fa.alt"
R=$(printf '%s' "$U" | cut -c11-140)
printf '@r\n%s\n+\n%s\n' "$R" "$(printf "%${#R}s" '' | tr ' ' 'I')" > "$TMPD/reads.fq"
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null || fail "indexing the fixture failed"
for tol in 10 150; do
    "$MINIBWA" map --outn=5 --alt "$TMPD/ref.fa.alt" --alt-lift-tol "$tol" "$TMPD/ref.fa" "$TMPD/reads.fq" \
        2>/dev/null > "$TMPD/tol$tol.sam" || fail "minibwa map failed at --alt-lift-tol $tol"
    [ -n "$(mapq_of "$TMPD/tol$tol.sam" r chrP 311)" ] && [ -n "$(mapq_of "$TMPD/tol$tol.sam" r chrP 461)" ] \
        || fail "--alt-lift-tol $tol: expected hits on both tandem copies (chrP:311 and chrP:461)"
    mq=$(primary_mapq "$TMPD/tol$tol.sam" r)
    [ "$mq" = 0 ] \
        || fail "--alt-lift-tol $tol: primary MAPQ is $mq, expected 0 -- the two tandem copies were grouped as one locus"
    ok "--alt-lift-tol $tol: the tandem copies compete (primary MAPQ $mq)"
done

# ============================================================
# 2. A pruned competitor that starts where a kept split segment starts
# ============================================================
echo "== pruned competitor beside a split segment =="
out=$("$EX_SELSUB" "$TMPD/ref.fa") || fail "ex-selsub-check failed: $out"
[ "$out" = "n=2 xsub_sc=145" ] \
    || fail "ex-selsub-check printed '$out', expected 'n=2 xsub_sc=145' -- the pruned locus was taken for an alternate placement of the split segment"
ok "the pruned hit's score is kept as the best hit's competitor ($out)"

# ============================================================
# 3. A pruned tandem copy beside the ALT twin of the other copy
# ============================================================
echo "== pruned tandem copy beside an ALT twin =="
for tol in 10 150; do
    out=$("$EX_SELSUB" "$TMPD/ref.fa" tandem "$tol") || fail "ex-selsub-check tandem $tol failed: $out"
    [ "$out" = "n=2 xsub_sc=130" ] \
        || fail "ex-selsub-check tandem $tol printed '$out', expected 'n=2 xsub_sc=130' -- the pruned tandem copy was taken for an alternate placement of the ALT twin"
    ok "--alt-lift-tol $tol: the pruned tandem copy's score is kept ($out)"
done

# ============================================================
# 4. A pruned hit that a force-kept ALT hit bars from the group
# ============================================================
echo "== pruned hit beside a force-kept ALT hit =="
Q=$(gen 34 600)
printf '>chrP\n%s\n>chrQ\n%s\n>chrQ_alt\n%s\n' "$PRI" "$Q" "$Q" > "$TMPD/ref2.fa"
printf 'chrQ_alt\t0\tchrQ\t1\t60\t600M\t*\t0\t0\t*\t*\n' > "$TMPD/ref2.fa.alt"
"$MINIBWA" index "$TMPD/ref2.fa" 2>/dev/null || fail "indexing the chrQ fixture failed"
out=$("$EX_SELSUB" "$TMPD/ref2.fa" survivor) || fail "ex-selsub-check survivor failed: $out"
[ "$out" = "n=2 xsub_sc=200" ] \
    || fail "ex-selsub-check survivor printed '$out', expected 'n=2 xsub_sc=200' -- the check for the pruned hit's group ignored the force-kept ALT hit"
ok "the pruned hit's score is kept when a force-kept ALT hit bars it from the group ($out)"

out=$("$EX_SELSUB" "$TMPD/ref2.fa" bridge) || fail "ex-selsub-check bridge failed: $out"
[ "$out" = "n=3 xsub_sc=200" ] \
    || fail "ex-selsub-check bridge printed '$out', expected 'n=3 xsub_sc=200' -- the pruned hit was dropped because it fits one of two groups its parent could join"
ok "the pruned hit's score is kept when its parent may be grouped with a hit it does not fit ($out)"

# ============================================================
# 5. A pruned hit whose group competes for less than it does
# ============================================================
echo "== pruned hit beside a weaker ALT split segment =="
for mode in split disjoint; do
    out=$("$EX_SELSUB" "$TMPD/ref2.fa" "$mode") || fail "ex-selsub-check $mode failed: $out"
    [ "$out" = "n=2 xsub_sc=230" ] \
        || fail "ex-selsub-check $mode printed '$out', expected 'n=2 xsub_sc=230' -- the pruned hit's score was dropped for a group that competes for less"
    ok "$mode: the pruned hit's score is kept ($out)"
done
out=$("$EX_SELSUB" "$TMPD/ref2.fa" dpsplit) || fail "ex-selsub-check dpsplit failed: $out"
[ "$out" = "n=2 xsub_sc=230 xsub_dp=220" ] \
    || fail "ex-selsub-check dpsplit printed '$out', expected 'n=2 xsub_sc=230 xsub_dp=220' -- the pruned hit's scores were dropped for a segment that chains better but aligns worse"
ok "dpsplit: the pruned hit's scores are kept ($out)"

# ============================================================
# 6. A pruned duplicate of the best alignment
# ============================================================
echo "== pruned duplicate of the best alignment =="
out=$("$EX_SELSUB" "$TMPD/ref2.fa" duplicate) || fail "ex-selsub-check duplicate failed: $out"
[ "$out" = "n=1 xsub_sc=140 xsub_dp=0" ] \
    || fail "ex-selsub-check duplicate printed '$out', expected 'n=1 xsub_sc=140 xsub_dp=0' -- a second copy of the same alignment was counted as a competing locus"
ok "a duplicate alignment's DP score is not kept as a competitor's ($out)"

echo "[test-distinct] PASS"
exit 0
