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

echo "[test-distinct] PASS"
exit 0
