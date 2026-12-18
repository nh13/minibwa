#!/bin/sh
# Regression test for Task 7 fix round 1, Fix 3: REJECT length-changing lifted
# spans.
#
# A seed that spans an indel (or two adjacent .alt lift blocks) lifts to a primary
# span whose length differs from the seed length.  Injecting it as a contiguous
# len-bp anchor would corrupt the chain coordinates, so mb_anchor_project_alt must
# reject it (pri_en - pri_st + 1 != q->len -> continue).
#
# The fixture's ALT contig lifts to the primary with a 5bp deletion (.alt CIGAR
# 75M5D75M); the read's full-length SMEM spans that deletion, so its lifted span
# is 5bp longer than the seed.  Asserted via the MB_PROJ_TRACE probe seam:
#   * a length-preserving control (150M) DOES project the full-length seed, so
#     an inactive projection cannot pass the rejection check.  That control
#     .alt hides the deletion, so the projected span is shifted by 5bp after the
#     first 75 bases: sequence verification keeps only the exact LEFT run
#     (~75bp at the LIFT locus) and never injects the full len=150 span;
#   * the full-length spanning seed (len=150) produces NO projected anchor;
#   * the read is still recovered on the primary at the LIFT locus, with the
#     5bp deletion in its CIGAR (SAM, not the probe).
#
# Without Fix 3 the spanning seed would project (a len-150 anchor at a 155bp span);
# this is demonstrated in the task report by toggling the guard.
#
# Usage: test/altlg/test-indel.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"
MK="$MDIR/test/altlg/mkfixture-indel.sh"

TMPD=$(mktemp -d /tmp/altlg-indel.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT


echo "[test-indel] building indel fixture (.alt 75M5D75M) ..."
/bin/sh "$MK" "$TMPD" 2>/dev/null
. "$TMPD/meta.txt"
[ -n "${LIFT_POS1:-}" ] || fail "fixture did not export LIFT_POS1"
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null

"$MINIBWA" map --dbg-alt-proj -c 4 --outn=999 \
    --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/err" >"$TMPD/sam"
echo "  MB_PROJ traces:"
grep '^MB_PROJ' "$TMPD/err" | sed 's/^/    /'; grep -q '^MB_PROJ' "$TMPD/err" || echo "    (none)"

# 0) Control: the same read and contigs with a length-PRESERVING .alt (150M)
#    must project the full-length seed to the LIFT locus.  Without this, an
#    empty trace -- projection never running -- would satisfy check 1.  The
#    150M record misdescribes the 5bp deletion, so only the verified LEFT run
#    (~75bp) may be injected; a len=150 anchor would credit the 75 shifted
#    bases after it as matches.
mkdir -p "$TMPD/ctl"
cp "$TMPD"/ref.fa* "$TMPD/ctl/"
printf 'chrP_altI\t0\tchrP\t%d\t60\t150M\t*\t0\t0\t*\t*\n' "$LIFT_POS1" > "$TMPD/ctl/ref.fa.alt"
"$MINIBWA" map --dbg-alt-proj -c 4 --outn=999 \
    --alt "$TMPD/ctl/ref.fa.alt" "$TMPD/ctl/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/ctl.err" >/dev/null
# LEFT is 75bp; the first GAP bases may match the shifted primary by chance, so
# the run can be a couple of bases longer -- but never the whole read.
ctl=$(mawk -v p="$LIFT_POS1" '$1=="MB_PROJ" && $2=="chrP" && $3==p && $4=="+" { l=substr($5,5)+0; if (l>=75 && l<150) c++ } END{print c+0}' "$TMPD/ctl.err")
[ "$ctl" -ge 1 ] \
    || fail "control (150M .alt): the full-length seed did not project its verified LEFT run to chrP:$LIFT_POS1 -- projection is not running, so check 1 would pass vacuously"
ok "control (150M .alt): full-length seed projected to chrP:$LIFT_POS1 (+), verified LEFT run (75bp + chance matches)"
ctl150=$(mawk '$1=="MB_PROJ" && $5=="len=150"{c++} END{print c+0}' "$TMPD/ctl.err")
[ "$ctl150" = "0" ] \
    || fail "control (150M .alt): a len=150 anchor was injected across the hidden 5bp deletion -- projection is not verified against the primary sequence"
ok "control (150M .alt): no unverified len=150 anchor across the hidden deletion"

# 1) The full-length spanning seed (len=150) must NOT have projected.
span=$(mawk '$1=="MB_PROJ" && $5=="len=150"{print; c++} END{print "COUNT="c+0}' "$TMPD/err" | sed -n 's/^COUNT=//p')
[ "${span:-0}" = "0" ] \
    || fail "the indel-spanning seed (len=150) projected -- Fix 3 (length-changing reject) is not in effect"
ok "indel-spanning seed (len=150) NOT projected (length-changing lift rejected)"

# 2) The read is still placed on the primary via the normal .alt path: a chrP
#    record at the LIFT locus whose CIGAR carries exactly the 5bp deletion
#    (its position within the read may shift: the deletion is left-aligned).
del_rec=$(mawk -v p="$LIFT_POS1" '$1!~/^@/ && $3=="chrP" && $4==p && $6~/^[0-9]+M5D[0-9]+M$/{print "1"; exit}' "$TMPD/sam")
[ "${del_rec:-0}" = "1" ] \
    || fail "no chrP record at POS=$LIFT_POS1 with a single 5bp deletion -- the indel-spanning read was not recovered at the LIFT locus"
ok "read recovered on chrP at POS=$LIFT_POS1 across the 5bp deletion via the normal .alt path"

echo "[test-indel] PASS"
exit 0
