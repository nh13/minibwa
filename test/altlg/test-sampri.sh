#!/bin/sh
# The SAM primary of a read with an ALT hit is its best locus, not a split
# segment that happens to sort ahead of it.
#
# Without ALT, mb_set_sam_pri() takes the first representative in array order,
# which is the best hit because hits are sorted by score.  Reconciliation
# reports a liftover group on its primary-assembly member, which can score
# below its ALT twin: here the read's first 150bp match the ALT contig exactly
# and chrP with 5 mismatches, and its last 130bp match a separate chrP locus
# exactly.  Sorted by score that is ALT (300) > split (260) > chrP twin (252),
# so taking the first representative after reconciliation made the split
# segment the SAM primary and the read's best locus supplementary.
#
# Verifies:
#   1. With --alt, the primary record is the chrP twin of the ALT hit (POS 101),
#      and the split segment (POS 801) is supplementary.
#   2. -5 still picks the 5'-most representative, which is the same record.
#
# Usage: test/altlg/test-sampri.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"
. "$(dirname "$0")/fixlib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

TMPD=$(mktemp -d /tmp/altlg-sampri.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

PRI=$(gen 23 1200)
# chrP_alt = chrP[50,350) with SNPs at ALT offsets 75, 100, 125, 150 and 175.
ALT=$(printf '%s' "$PRI" | cut -c51-350 | python3 -c "
import sys
s = list(sys.stdin.read().strip())
for o in (75, 100, 125, 150, 175):
    s[o] = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[s[o]]
print(''.join(s))")
printf '>chrP\n%s\n>chrP_alt\n%s\n' "$PRI" "$ALT" > "$TMPD/ref.fa"
printf 'chrP_alt\t0\tchrP\t51\t60\t300M\t*\t0\t0\t*\t*\n' > "$TMPD/ref.fa.alt"
SEG1=$(printf '%s' "$ALT" | cut -c51-200)    # exact on chrP_alt; chrP[100,250) with 5 mismatches
SEG2=$(printf '%s' "$PRI" | cut -c801-930)   # chrP[800,930), exact
R="$SEG1$SEG2"
printf '@r\n%s\n+\n%s\n' "$R" "$(printf "%${#R}s" '' | tr ' ' 'I')" > "$TMPD/reads.fq"
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null || fail "indexing the fixture failed"

check() { # <label> <extra map flags...>
    label="$1"; shift
    "$MINIBWA" map "$@" --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/out.sam" \
        || fail "$label: minibwa map failed"
    pf=$(flag_of "$TMPD/out.sam" r chrP 101)
    sf=$(flag_of "$TMPD/out.sam" r chrP 801)
    [ -n "$pf" ] && [ -n "$sf" ] || fail "$label: expected records at chrP:101 and chrP:801 (got: $(sam_body "$TMPD/out.sam" | cut -f2-6 | tr '\n' ';'))"
    [ "$(has_bit "$pf" 2048)" = 0 ] && [ "$(has_bit "$pf" 256)" = 0 ] \
        || fail "$label: chrP:101, the read's best locus, is not the primary (FLAG $pf); the split segment at chrP:801 has FLAG $sf"
    [ "$(has_bit "$sf" 2048)" = 1 ] \
        || fail "$label: the split segment at chrP:801 is not supplementary (FLAG $sf)"
    ok "$label: primary at chrP:101 (FLAG $pf), split segment supplementary (FLAG $sf)"
}
check "default primary selection"
check "-5 primary selection" -5

echo "[test-sampri] PASS"
exit 0
