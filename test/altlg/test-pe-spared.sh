#!/bin/sh
# A split segment that the PE demotion guard spares must not be marked as
# properly paired.
#
# After pairing, pe.c demotes each other top-level hit of a read that overlaps
# the pair endpoint by more than mask_level of its own query span.  Under ALT
# liftover groups, the cross-group guard skips that demotion when the hit lifts
# to a different primary locus from the endpoint.  The spared hit stays
# top-level and is written as supplementary, but it did not form the pair, so
# it must not carry 0x2.
#
# FIXTURE (mkfixture-pe-spared.sh): R1[50,200) maps to chrP and pairs with R2;
# R1[0,145) maps to chrX.  chrP_alt is an ALT copy of the chrP locus, so R1 has
# an ALT hit and the guard is consulted.
#
# WHAT IS PROVEN:
#   (1) The guard is reached: under --alt the chrX segment is supplementary
#       (0x800).  Without the guard it would be demoted to secondary (0x100),
#       which is what the no-.alt run shows.
#   (2) The spared chrX segment does not carry 0x2.
#   (3) The pair itself is unchanged: R1 on chrP and R2 are proper-pair
#       primaries with MAPQ > 0.
#   (4) Without --alt the output matches stock (MB_STOCK) on this fixture and
#       on chrM.
#
# Usage: test/altlg/test-pe-spared.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"
. "$(dirname "$0")/lib-baseline.sh"

TMPD=$(mktemp -d /tmp/altlg-pe-spared.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

echo "[test-pe-spared] building fixture ..."
/bin/sh "$MDIR/test/altlg/mkfixture-pe-spared.sh" "$TMPD/fix" 2>/dev/null
"$MINIBWA" index "$TMPD/fix/ref.fa" 2>/dev/null

run() { # run <out.sam> [map options]: raw SAM body; fails if the mapper does
	_o="$1"; shift
	"$MINIBWA" map --outn=50 "$@" "$TMPD/fix/ref.fa" "$TMPD/fix/reads_1.fq" "$TMPD/fix/reads_2.fq" \
		2>/dev/null > "$_o.raw" || fail "minibwa map $* exited nonzero"
	sam_body "$_o.raw" > "$_o"
	[ -s "$_o" ] || fail "minibwa map $* produced no alignments"
}

run "$TMPD/alt.sam" --alt "$TMPD/fix/ref.fa.alt"
echo "----- r-spared records (--alt) -----"
awk '$1=="r-spared"{printf "%s flag=%d %s pos=%s mapq=%s cigar=%s\n",$1,$2,$3,$4,$5,$6}' "$TMPD/alt.sam"
echo "------------------------------------"

# (1) the guard spared the chrX segment: it is supplementary, not secondary
x_flag=$(flag_of "$TMPD/alt.sam" r-spared chrX 1501)
[ -n "$x_flag" ] || fail "no r-spared record on chrX:1501 (fixture broken)"
[ "$(has_bit "$x_flag" 2048)" = "1" ] && [ "$(has_bit "$x_flag" 256)" = "0" ] || \
	fail "chrX:1501 flag=$x_flag is not supplementary: the demotion guard was not reached"
ok "chrX:1501 is supplementary (flag=$x_flag): the guard spared it"

# (2) ... and is not marked properly paired
[ "$(has_bit "$x_flag" 2)" = "0" ] || \
	fail "chrX:1501 flag=$x_flag carries 0x2, but it did not form the pair"
ok "chrX:1501 does not carry 0x2"

# (3) the pair is intact
for c in "chrP 2001 64" "chrP 2291 128"; do
	set -- $c
	f=$(awk -v p="$2" -v b="$3" '$1=="r-spared" && $3=="chrP" && $4==p && int($2/b)%2==1 {print $2; exit}' "$TMPD/alt.sam")
	[ -n "$f" ] || fail "no r-spared mate-$3 record on chrP:$2"
	[ "$(has_bit "$f" 256)" = "0" ] && [ "$(has_bit "$f" 2048)" = "0" ] || fail "chrP:$2 flag=$f is not primary"
	[ "$(has_bit "$f" 2)" = "1" ] || fail "chrP:$2 flag=$f is not a proper pair"
	q=$(mapq_of "$TMPD/alt.sam" r-spared chrP "$2")
	[ "$q" -gt 0 ] || fail "chrP:$2 MAPQ=$q (expected > 0)"
	ok "chrP:$2 is a proper-pair primary, MAPQ=$q (flag=$f)"
done

# The demotion the guard skipped: without --alt the chrX hit is secondary.
run "$TMPD/noalt.sam"
nx=$(flag_of "$TMPD/noalt.sam" r-spared chrX 1501)
[ -n "$nx" ] && [ "$(has_bit "$nx" 256)" = "1" ] || \
	fail "without --alt chrX:1501 flag=${nx:-none} is not secondary; the fixture no longer contrasts the guard"
ok "without --alt chrX:1501 is secondary (flag=$nx)"

# (4) no --alt: identical to stock on this fixture and on chrM
if [ -n "${MB_STOCK:-}" ]; then
	"$MB_STOCK" map --outn=50 "$TMPD/fix/ref.fa" "$TMPD/fix/reads_1.fq" "$TMPD/fix/reads_2.fq" \
		2>/dev/null > "$TMPD/stock.raw" || fail "stock minibwa map exited nonzero"
	sam_body "$TMPD/stock.raw" > "$TMPD/stock.sam"
	cmp -s "$TMPD/stock.sam" "$TMPD/noalt.sam" || fail "without --alt the output differs from stock"
	ok "without --alt the output is identical to stock"
else
	echo "  skip: stock comparison on this fixture -- set MB_STOCK=<stock minibwa>"
fi
chrm_baseline "(BASELINE) chrM" pe --outn=5

echo "[test-pe-spared] PASS"
exit 0
