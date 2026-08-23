#!/bin/sh
# Malformed .alt records must be rejected, not half-loaded.
#
# l2b_set_alt() parses .alt lines out of a user-supplied SAM. Every coordinate it
# derives is attacker- or accident-controlled, and one of them is a SUBTRACTION:
# a reverse record's ALT span is remapped to forward as `ctg->len - alt_en`. If
# the record's CIGAR query span runs past the ALT contig it names -- a .alt built
# against a different reference revision is enough -- that wraps on uint64 to a
# near-UINT64_MAX coordinate, the block sorts to the end of lift[], and
# l2b_lift()'s binary search reads it as valid. The failure is silent and it
# inflates confidence: a garbage lift makes an ALT twin look co-located with its
# primary, and MAPQ goes UP.
#
# Verifies:
#   1. Over-long reverse record -> rejected (MAPQ not inflated by a garbage lift).
#   2. POS < 1                  -> rejected.
#   3. Unknown CIGAR operator   -> rejected.
#   4. A WELL-FORMED reverse record still loads -- the guards must reject only
#      what is actually malformed, or they would silently disable ALT support.
#   5. A rejected record does not count as a loaded ALT record.
#   6. Records that run past either contig are rejected, forward ones included.
#   7. A read error on --alt is a load failure, not an empty file.
#   8. An adjacent .alt that exists but fails to load is reported, not silently
#      treated as absent -- a dangling symlink included.
#   9. FLAG and POS must be whole numbers, and a record must add at least one
#      aligned block (no empty, all-clip or zero-length CIGAR).
#
# Usage: test/altlg/test-badalt.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"
. "$(dirname "$0")/fixlib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

TMPD=$(mktemp -d /tmp/altlg-badalt.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

# chrP (400bp primary) + chrP_alt, the reverse complement of chrP[100,250).
# A reverse .alt record is the one that exercises the subtraction.
PRI=$(gen 7 400)
ALT=$(rc "$(printf '%s' "$PRI" | cut -c101-250)")
printf '>chrP\n%s\n>chrP_alt\n%s\n' "$PRI" "$ALT" > "$TMPD/ref.fa"
printf '@r1\n%s\n+\n%s\n' \
    "$(printf '%s' "$PRI" | cut -c121-220)" "$(printf '%100s' '' | tr ' ' 'I')" > "$TMPD/reads.fq"
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null || fail "indexing the fixture failed"

# Run with the given .alt content and report the primary's MAPQ.
mapq_with() {
    printf '%s' "$1" > "$TMPD/ref.fa.alt"
    "$MINIBWA" map --outn=5 "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/out.sam" \
        || fail "minibwa map failed on .alt <$1>"
    [ -s "$TMPD/out.sam" ] || fail "empty output for .alt <$1>"
    primary_mapq "$TMPD/out.sam"
}

# ============================================================
# 4 first: establish that a well-formed reverse record DOES load.
# Without this the rejection checks below could all pass for the
# trivial reason that ALT support is broken outright.
# ============================================================
echo "== well-formed reverse record (control) =="
good=$(mapq_with 'chrP_alt	16	chrP	101	60	150M	*	0	0	*	*
')
[ "$good" = "60" ] \
    || fail "well-formed reverse .alt: primary MAPQ is '${good:-<none>}', expected 60 -- ALT support is not working, so the rejection checks below would be vacuous"
ok "well-formed reverse record loads: primary MAPQ $good"

# The same read with NO .alt at all: the baseline a rejected record must match.
rm -f "$TMPD/ref.fa.alt"
"$MINIBWA" map --outn=5 "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/none.sam"
none=$(primary_mapq "$TMPD/none.sam")
[ "$none" != "$good" ] \
    || fail "no-.alt MAPQ ($none) equals the loaded one ($good); this fixture cannot tell the two apart"
ok "no .alt at all: primary MAPQ $none (the baseline a rejected record must match)"

# ============================================================
# 1. Over-long reverse record: 300M on a 150bp ALT contig.
# ============================================================
echo "== malformed records are rejected =="
span=$(mapq_with 'chrP_alt	16	chrP	101	60	300M	*	0	0	*	*
')
[ "$span" = "$none" ] \
    || fail "over-long reverse record: primary MAPQ is '$span', expected '$none' -- the span was accepted and a wrapped coordinate lifted it"
ok "reverse record longer than its ALT contig is rejected (MAPQ $span, not inflated)"

# ============================================================
# 2. POS < 1 (a mapped record must be 1-based >= 1).
# ============================================================
pos=$(mapq_with 'chrP_alt	16	chrP	0	60	150M	*	0	0	*	*
')
[ "$pos" = "$none" ] \
    || fail "POS=0 record: primary MAPQ is '$pos', expected '$none'"
ok "POS < 1 is rejected (MAPQ $pos)"

# ============================================================
# 3. Unknown CIGAR operator.
# ============================================================
cig=$(mapq_with 'chrP_alt	16	chrP	101	60	100M50Z	*	0	0	*	*
')
[ "$cig" = "$none" ] \
    || fail "unknown CIGAR op: primary MAPQ is '$cig', expected '$none'"
ok "unknown CIGAR operator is rejected (MAPQ $cig)"

# ============================================================
# 5. A rejected record must not count as loaded.  MAPQ cannot show this (a
#    contig flagged ALT with no lift blocks is unliftable and stands alone), so
#    name the file explicitly: `map --alt` warns when zero records loaded, and a
#    rejected record that still counted would silence that warning.
# ============================================================
echo "== rejected records do not count as loaded =="
rejected_alone() {
    printf '%s' "$1" > "$TMPD/explicit.alt"
    "$MINIBWA" map --alt "$TMPD/explicit.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
        2>"$TMPD/explicit.err" >/dev/null || fail "minibwa map failed on --alt <$1>"
    grep -q 'loaded 0 usable ALT records' "$TMPD/explicit.err"
}
rejected_alone 'chrP_alt	16	chrP	101	60	150M	*	0	0	*	*
' && fail "control: a well-formed record reported 0 loaded records"
ok "control: a well-formed record counts as loaded"
rejected_alone 'chrP_alt	16	chrP	101	60	100M50Z	*	0	0	*	*
' || fail "unknown CIGAR op: the rejected record still counted as a loaded ALT record"
ok "a record rejected for its CIGAR is not counted"

# ============================================================
# 6. Every record must fit BOTH contigs, forward records included: 300M on a
#    150bp ALT, and 150M from POS 300 on the 400bp primary.
# ============================================================
rejected_alone 'chrP_alt	0	chrP	101	60	300M	*	0	0	*	*
' || fail "forward record longer than its ALT contig was accepted"
ok "forward record longer than its ALT contig is rejected"
rejected_alone 'chrP_alt	0	chrP	300	60	150M	*	0	0	*	*
' || fail "record running past the end of its primary contig was accepted"
ok "record running past the end of its primary contig is rejected"
rejected_alone 'chrP_alt	0	chrP	401	60	150M	*	0	0	*	*
' || fail "record starting past the end of its primary contig was accepted"
ok "record starting past the end of its primary contig is rejected"

# ============================================================
# 9. FLAG and POS must be plain decimal numbers: atol() read FLAG "abc" as 0
#     (a forward record) and POS "101junk" as 101, and strtol() still takes a
#     sign or leading space.  A record must also add at
#     least one aligned block: an empty CIGAR, an all-clip "150S" and a
#     zero-length "0M" lift nothing.  FLAG 0 and POS 101 stay valid.
# ============================================================
rejected_alone 'chrP_alt	0	chrP	101	60	150M	*	0	0	*	*
' && fail "control: FLAG 0, POS 101 reported 0 loaded records"
ok "control: FLAG 0, POS 101 loads"
rejected_alone 'chrP_alt	abc	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG 'abc' was accepted"
ok "non-numeric FLAG is rejected"
rejected_alone 'chrP_alt	16x	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG '16x' was accepted"
ok "FLAG with a trailing suffix is rejected"
rejected_alone 'chrP_alt	0	chrP	101junk	60	150M	*	0	0	*	*
' || fail "POS '101junk' was accepted"
ok "POS with a trailing suffix is rejected"
rejected_alone 'chrP_alt	-0	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG '-0' was accepted"
rejected_alone 'chrP_alt	 0	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG ' 0' was accepted"
ok "FLAG with a sign or leading space is rejected"
rejected_alone 'chrP_alt	0	chrP	+101	60	150M	*	0	0	*	*
' || fail "POS '+101' was accepted"
rejected_alone 'chrP_alt	0	chrP	99999999999999999999	60	150M	*	0	0	*	*
' || fail "an overflowing POS was accepted"
ok "POS with a sign, or one that overflows, is rejected"
rejected_alone 'chrP_alt	0	chrP	101	60		*	0	0	*	*
' || fail "an empty CIGAR counted as a loaded record"
ok "empty CIGAR is not counted"
rejected_alone 'chrP_alt	0	chrP	101	60	150S	*	0	0	*	*
' || fail "an all-clip CIGAR (150S) counted as a loaded record"
ok "all-clip CIGAR is not counted"
rejected_alone 'chrP_alt	0	chrP	101	60	0M	*	0	0	*	*
' || fail "a zero-length CIGAR op (0M) counted as a loaded record"
ok "zero-length CIGAR op is rejected"

# ============================================================
# 7. A read error is a load failure, not an empty file.  A directory opens for
#    reading on Linux and macOS but fails the first read.
# ============================================================
# Exit status is not asserted, for the reason test-noalt.sh gives (main() drops
# subcommand return values before upstream r422); assert on the diagnostic and
# on the absence of output.
mkdir "$TMPD/dir.alt"
"$MINIBWA" map --alt "$TMPD/dir.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/dir.err" >"$TMPD/dir.sam" || true
grep -q 'failed to load the ALT file' "$TMPD/dir.err" \
    || fail "an unreadable --alt (a directory) was not reported as a load failure: $(cat "$TMPD/dir.err")"
[ ! -s "$TMPD/dir.sam" ] \
    || fail "an unreadable --alt (a directory) still emitted alignments"
ok "a read error on --alt is reported as a load failure"

# ============================================================
# 8. The same read error on the auto-discovered <prefix>.alt is reported too:
#    ALT-aware mapping must not switch off without a word.  A missing adjacent
#    .alt stays silent (the normal case).
# ============================================================
mkdir "$TMPD/auto"
for f in "$TMPD"/ref.fa.l2b "$TMPD"/ref.fa.mbw; do cp "$f" "$TMPD/auto/"; done
"$MINIBWA" map "$TMPD/auto/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/auto.err" >/dev/null || true
! grep -q 'adjacent ALT file' "$TMPD/auto.err" \
    || fail "a missing adjacent .alt was reported: $(cat "$TMPD/auto.err")"
mkdir "$TMPD/auto/ref.fa.alt"
"$MINIBWA" map "$TMPD/auto/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/auto.err" >/dev/null || true
grep -q 'failed to load the adjacent ALT file' "$TMPD/auto.err" \
    || fail "an unreadable adjacent .alt (a directory) was not reported: $(cat "$TMPD/auto.err")"
ok "an adjacent .alt that fails to load is reported; a missing one is not"
rmdir "$TMPD/auto/ref.fa.alt"
ln -s "$TMPD/auto/moved-away.alt" "$TMPD/auto/ref.fa.alt"
"$MINIBWA" map "$TMPD/auto/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/auto.err" >/dev/null || true
grep -q 'failed to load the adjacent ALT file' "$TMPD/auto.err" \
    || fail "a dangling adjacent .alt symlink was not reported: $(cat "$TMPD/auto.err")"
ok "a dangling adjacent .alt symlink is reported"

echo "[test-badalt] PASS"
exit 0
