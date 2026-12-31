#!/bin/sh
# An @SQ line in the .alt that carries M5 must match the contig's sequence in
# the index, not just its name and length.
#
# M5 is the MD5 of the contig's sequence, uppercased, as the SAM spec defines
# it.  Two references can share every contig name and length and still differ
# in sequence (a patch release, a masked build); only M5 tells them apart.  When
# an @SQ line has M5, minibwa computes the MD5 of that contig from the index and
# refuses a file whose M5 differs.  Lines without M5 are checked on name and
# length alone, as before, so .alt files that carry no M5 keep loading.
#
# The index keeps every ambiguous base as N, so it cannot reproduce the FASTA's
# MD5 for a contig with other IUPAC codes.  A mismatch on a contig with ambiguous
# bases is therefore a warning, not a refusal.
#
# Verifies:
#   1. A matching M5 loads, and the load reports that it was checked; an M5 in
#      upper-case hex, and one for a soft-masked (lower-case) contig, match too.
#   2. A wrong M5 is refused (exit status, diagnostic, no output), as is an M5
#      that is not 32 hex digits.
#   3. @SQ lines without M5 still load, and nothing is reported as checked.
#   4. A contig with an IUPAC code: its FASTA M5 cannot match the index, so the
#      mismatch warns and the file loads; the M5 of its N form matches.
#   5. A contig that ends in ambiguous bases is no different: the M5 matches if
#      they are all N, and warns if one is another IUPAC code.
#
# Usage: test/altlg/test-m5.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"
. "$(dirname "$0")/fixlib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

TMPD=$(mktemp -d /tmp/altlg-m5.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

# MD5 of stdin as 32 lowercase hex digits: md5sum on Linux, md5 on macOS.
md5hex() {
    if command -v md5sum >/dev/null 2>&1; then md5sum | cut -c1-32
    elif command -v md5 >/dev/null 2>&1; then md5 -q
    else openssl md5 -r | cut -c1-32
    fi
}

# chrP (400 bp primary), chrP_alt (the reverse complement of chrP[100,250)),
# chrL (a soft-masked contig: lower case in the FASTA), chrI (a contig with
# one IUPAC R and an interior run of N), chrB (70 kb, longer than the 64 kb
# chunk the index is hashed in, with a run of N across the chunk boundary), chrR
# (its only ambiguous base is an R at its end) and chrE (its only ambiguous bases
# are a run of N at its end, which is also the end of the FASTA).  The contigs
# after chrP_alt do not start on a 4-base boundary of the packed index.
PRI=$(gen 7 400)
ALT=$(rc "$(printf '%s' "$PRI" | cut -c101-250)")
LOW=$(gen 11 200)
IUP=$(gen 13 200)
IUP_FA="$(printf '%s' "$IUP" | cut -c1-60)R$(printf '%s' "$IUP" | cut -c62-100)NNNNN$(printf '%s' "$IUP" | cut -c106-200)"
IUP_N=$(printf '%s' "$IUP_FA" | tr R N)
BIG=$(gen 17 70000)
BIG="$(printf '%s' "$BIG" | cut -c1-65530)NNNNNNNNNNNN$(printf '%s' "$BIG" | cut -c65543-70000)"
END_R="$(gen 19 199)R"
END_N="$(gen 23 190)NNNNNNNNNN"
printf '>chrP\n%s\n>chrP_alt\n%s\n>chrL\n%s\n>chrI\n%s\n>chrB\n%s\n>chrR\n%s\n>chrE\n%s\n' \
    "$PRI" "$ALT" "$(printf '%s' "$LOW" | tr ACGT acgt)" "$IUP_FA" "$BIG" "$END_R" "$END_N" > "$TMPD/ref.fa"
printf '@r1\n%s\n+\n%s\n' \
    "$(printf '%s' "$PRI" | cut -c121-220)" "$(printf '%100s' '' | tr ' ' 'I')" > "$TMPD/reads.fq"
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null || fail "indexing the fixture failed"

M5_P=$(printf '%s' "$PRI" | md5hex)
M5_ALT=$(printf '%s' "$ALT" | md5hex)
M5_L=$(printf '%s' "$LOW" | md5hex)        # of the upper-cased sequence
M5_I=$(printf '%s' "$IUP_FA" | md5hex)     # as samtools/Picard compute it from the FASTA
M5_IN=$(printf '%s' "$IUP_N" | md5hex)     # with the R as N, as the index holds it
BAD=0123456789abcdef0123456789abcdef
[ "$M5_I" != "$M5_IN" ] || fail "fixture: the IUPAC code does not change the MD5"

GOOD='chrP_alt	16	chrP	101	60	150M	*	0	0	*	*
'

# Baseline MAPQ with the .alt loaded, to tell a loaded .alt from a skipped one.
printf '%s' "$GOOD" > "$TMPD/plain.alt"
"$MINIBWA" map --outn=5 --alt "$TMPD/plain.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/plain.sam" \
    || fail "control: the .alt without @SQ lines did not load"
good=$(primary_mapq "$TMPD/plain.sam")
"$MINIBWA" map --outn=5 "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/none.sam"
[ "$(primary_mapq "$TMPD/none.sam")" != "$good" ] \
    || fail "control: MAPQ with and without the .alt are both $good; this fixture cannot tell a load from a skip"
ok "control: the .alt loads (primary MAPQ $good; $(primary_mapq "$TMPD/none.sam") without it)"

# loads <label> <.alt content> <expected "M5 of N ... ; K could not be checked" or "">
loads() {
    printf '%s' "$2" > "$TMPD/match.alt"
    "$MINIBWA" map --outn=5 --alt "$TMPD/match.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
        2>"$TMPD/match.err" >"$TMPD/match.sam" || fail "$1: the run failed (stderr: $(cat "$TMPD/match.err"))"
    [ "$(primary_mapq "$TMPD/match.sam")" = "$good" ] || fail "$1: primary MAPQ is not $good -- the .alt did not load"
    if [ -n "$3" ]; then
        grep -q "$3" "$TMPD/match.err" || fail "$1: stderr does not say '$3' (stderr: $(cat "$TMPD/match.err"))"
    else
        ! grep -q "M5 of" "$TMPD/match.err" || fail "$1: an M5 check was reported, but no @SQ line has M5"
    fi
    ok "$1 loads"
}

refused() { # <label> <.alt content> <expected diagnostic>
    printf '%s' "$2" > "$TMPD/mismatch.alt"
    rc=0
    "$MINIBWA" map --alt "$TMPD/mismatch.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
        2>"$TMPD/mismatch.err" >"$TMPD/mismatch.sam" || rc=$?
    [ "$rc" -ne 0 ] || fail "$1: the run exited 0"
    grep -q "does not match the index" "$TMPD/mismatch.err" \
        || fail "$1: no 'does not match the index' error (stderr: $(cat "$TMPD/mismatch.err"))"
    grep -q "$3" "$TMPD/mismatch.err" \
        || fail "$1: the error does not say '$3' (stderr: $(cat "$TMPD/mismatch.err"))"
    [ ! -s "$TMPD/mismatch.sam" ] || fail "$1: alignments were written"
    ok "$1 is refused (exit $rc, no output)"
}

# ============================================================
# 1. A matching M5 loads, and is checked.
# ============================================================
echo "== matching M5 =="
loads "@SQ lines with matching M5" "@HD	VN:1.6
@SQ	SN:chrP	LN:400	M5:$M5_P
@SQ	SN:chrP_alt	LN:150	M5:$M5_ALT
${GOOD}" "M5 of 2 @SQ contig(s) matches the index; 0 could not be checked"
loads "a matching M5 in upper-case hex" "@SQ	SN:chrP	LN:400	M5:$(printf '%s' "$M5_P" | tr a-f A-F)
${GOOD}" "M5 of 1 @SQ contig(s) matches"
loads "a matching M5 of a soft-masked contig" "@SQ	SN:chrL	LN:200	M5:$M5_L
${GOOD}" "M5 of 1 @SQ contig(s) matches"
loads "a matching M5 of a contig hashed in more than one chunk" "@SQ	SN:chrB	LN:70000	M5:$(printf '%s' "$BIG" | md5hex)
${GOOD}" "M5 of 1 @SQ contig(s) matches the index; 0 could not be checked"
loads "a matching M5 on one line and none on another" "@SQ	SN:chrP	LN:400
@SQ	SN:chrP_alt	LN:150	M5:$M5_ALT
${GOOD}" "M5 of 1 @SQ contig(s) matches"

# ============================================================
# 2. A wrong M5 is refused.
# ============================================================
echo "== wrong M5 =="
refused "@SQ with a wrong M5" "@SQ	SN:chrP	LN:400	M5:$BAD
${GOOD}" "@SQ 'chrP' has M5:$BAD, but 'chrP' has MD5 $M5_P in the index"
grep -q "if 'chrP' ends in one, rebuild the index" "$TMPD/mismatch.err" \
    || fail "the refusal does not say to rebuild an index that lacks a contig's trailing N (stderr: $(cat "$TMPD/mismatch.err"))"
ok "the refusal says to rebuild an older index for a contig that ends in ambiguous bases"
refused "@SQ with the M5 of another contig" "@SQ	SN:chrP	LN:400	M5:$M5_P
@SQ	SN:chrP_alt	LN:150	M5:$M5_P
${GOOD}" "@SQ 'chrP_alt' has M5:$M5_P"
refused "@SQ with an M5 of the lower-case sequence (not upper-cased)" "@SQ	SN:chrL	LN:200	M5:$(printf '%s' "$LOW" | tr ACGT acgt | md5hex)
${GOOD}" "@SQ 'chrL' has M5:"
refused "@SQ with an M5 that is too short" "@SQ	SN:chrP	LN:400	M5:$(printf '%s' "$M5_P" | cut -c1-31)
${GOOD}" "which is not 32 hex digits"
refused "@SQ with an M5 that is not hex" "@SQ	SN:chrP	LN:400	M5:$(printf '%s' "$M5_P" | cut -c1-31)g
${GOOD}" "which is not 32 hex digits"
# The case the check exists for: a reference rebuilt with the same contig names
# and lengths but a different sequence.  Name and length checks pass; M5 does not.
mkdir "$TMPD/rebuilt"
PRI2="$(printf '%s' "$PRI" | cut -c1-9)$(printf '%s' "$PRI" | cut -c10 | tr ACGT CATG)$(printf '%s' "$PRI" | cut -c11-400)"
printf '>chrP\n%s\n>chrP_alt\n%s\n' "$PRI2" "$ALT" > "$TMPD/rebuilt/ref.fa"
"$MINIBWA" index "$TMPD/rebuilt/ref.fa" 2>/dev/null || fail "indexing the rebuilt fixture failed"
printf '@SQ\tSN:chrP\tLN:400\tM5:%s\n%s' "$M5_P" "$GOOD" > "$TMPD/rebuilt/old.alt"
rc=0
"$MINIBWA" map --alt "$TMPD/rebuilt/old.alt" "$TMPD/rebuilt/ref.fa" "$TMPD/reads.fq" \
    2>"$TMPD/rebuilt.err" >"$TMPD/rebuilt.sam" || rc=$?
[ "$rc" -ne 0 ] && grep -q "@SQ 'chrP' has M5:$M5_P" "$TMPD/rebuilt.err" && [ ! -s "$TMPD/rebuilt.sam" ] \
    || fail "an .alt whose M5 is from a reference with one base changed was not refused (exit $rc; stderr: $(cat "$TMPD/rebuilt.err"))"
ok "an .alt from a reference that differs by one base, same names and lengths, is refused"

# ============================================================
# 3. Without M5, names and lengths are all that is checked.
# ============================================================
echo "== no M5 =="
loads "@SQ lines without M5" "@HD	VN:1.6
@SQ	SN:chrP	LN:400
@SQ	SN:chrP_alt	LN:150
${GOOD}" ""
loads "@SQ lines with other tags but no M5" "@SQ	SN:chrP	LN:400	AS:test	UR:file:ref.fa
${GOOD}" ""

# ============================================================
# 4. IUPAC codes: the index holds them as N, so the FASTA's M5 cannot match.
# ============================================================
echo "== IUPAC codes =="
loads "the FASTA M5 of a contig with an IUPAC code" "@SQ	SN:chrI	LN:200	M5:$M5_I
${GOOD}" "M5 of 0 @SQ contig(s) matches the index; 1 could not be checked"
grep -q "M5 of @SQ 'chrI' cannot be checked" "$TMPD/match.err" \
    || fail "an unverifiable M5 gave no warning (stderr: $(cat "$TMPD/match.err"))"
ok "the unverifiable M5 is named in a warning"
loads "the M5 of that contig with its IUPAC code as N" "@SQ	SN:chrI	LN:200	M5:$M5_IN
${GOOD}" "M5 of 1 @SQ contig(s) matches the index; 0 could not be checked"

# ============================================================
# 5. Ambiguous bases at the end of a contig are kept like any others.
# ============================================================
echo "== contig ends =="
loads "the M5 of a contig that ends in N" "@SQ	SN:chrE	LN:200	M5:$(printf '%s' "$END_N" | md5hex)
${GOOD}" "M5 of 1 @SQ contig(s) matches the index; 0 could not be checked"
loads "the FASTA M5 of a contig that ends in an IUPAC code" "@SQ	SN:chrR	LN:200	M5:$(printf '%s' "$END_R" | md5hex)
${GOOD}" "M5 of 0 @SQ contig(s) matches the index; 1 could not be checked"
loads "the M5 of that contig with its IUPAC code as N" "@SQ	SN:chrR	LN:200	M5:$(printf '%s' "$END_R" | tr R N | md5hex)
${GOOD}" "M5 of 1 @SQ contig(s) matches the index; 0 could not be checked"

echo "[test-m5] PASS"
exit 0
