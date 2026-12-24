#!/bin/sh
# An .alt must match the index it is used with, and malformed records must be
# rejected, not half-loaded.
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
# A file made against another reference is refused whole: the run fails with a
# non-zero exit status, says why, and writes no alignments.  The reference
# check covers the contig names and lengths the .alt implies:
#   - a mapped record's ALT contig (QNAME) and primary contig (RNAME) must be in
#     the index;
#   - its CIGAR query length must equal the ALT contig's length, longer or
#     shorter, forward or reverse;
#   - its reference span from POS must fit inside the primary contig;
#   - each @SQ header line must name an index contig with the same length.
# A file that is not a valid .alt for any reference is refused the same way: an
# @SQ line without SN or LN, or a record lifting onto another ALT contig.
# A record that is only malformed (FLAG, POS or CIGAR syntax, a clip between
# aligned blocks, or no aligned block) is skipped and the rest of the file
# still loads.
#
# Verifies:
#   1. A well-formed reverse record loads, and a forward one lifts to the right
#      coordinate (controls).
#   2. Reference mismatches are refused (exit status, diagnostic, no output).
#   3. A matching @SQ header loads; an unmapped record naming an unknown contig
#      is ignored.
#   4. Malformed records are skipped and do not count as loaded.
#   5. A read error on --alt is a load failure, not an empty file, and so is a
#      read that stops before EOF without flagging an error.
#   6. Invalid files are refused: an @SQ line without SN or LN, or with a
#      repeated SN, LN or M5 tag, and a lift onto another ALT contig, in either
#      record order.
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

EX_LIFT="$MDIR/api-test/ex-lift-check"
[ -x "$EX_LIFT" ] || fail "ex-lift-check probe not built ($EX_LIFT); run 'make -C api-test'"

# Run with the given .alt content and report the primary's MAPQ.
mapq_with() {
    printf '%s' "$1" > "$TMPD/ref.fa.alt"
    "$MINIBWA" map --outn=5 --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/out.sam" \
        || fail "minibwa map failed on .alt <$1>"
    [ -s "$TMPD/out.sam" ] || fail "empty output for .alt <$1>"
    primary_mapq "$TMPD/out.sam"
}

# ============================================================
# 1. Controls: a well-formed reverse record DOES load.  Without this the
#    checks below could all pass for the trivial reason that ALT support is
#    broken outright.
# ============================================================
echo "== well-formed reverse record (control) =="
good=$(mapq_with 'chrP_alt	16	chrP	101	60	150M	*	0	0	*	*
')
[ "$good" = "60" ] \
    || fail "well-formed reverse .alt: primary MAPQ is '${good:-<none>}', expected 60 -- ALT support is not working, so the checks below would be vacuous"
ok "well-formed reverse record loads: primary MAPQ $good"

# The same read with NO .alt at all: the baseline a skipped record must match.
"$MINIBWA" map --outn=5 "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/none.sam"
none=$(primary_mapq "$TMPD/none.sam")
[ "$none" != "$good" ] \
    || fail "no-.alt MAPQ ($none) equals the loaded one ($good); this fixture cannot tell the two apart"
ok "no .alt at all: primary MAPQ $none (the baseline a skipped record must match)"

# A forward record must load AND lift where it says: FLAG 0, POS 101, 150M maps
# chrP_alt:0 to chrP:100 and chrP_alt:149 to chrP:249.  Asserting the lifted
# coordinates, not just the absence of a warning, keeps a load error from
# passing as a successful load.
printf 'chrP_alt\t0\tchrP\t101\t60\t150M\t*\t0\t0\t*\t*\n' > "$TMPD/ref.fa.alt"
"$EX_LIFT" "$TMPD/ref.fa" chrP_alt 0 100 chrP_alt 149 249 > "$TMPD/lift.out" 2>&1 \
    || fail "forward FLAG 0 / POS 101 record did not lift to chrP:100..249: $(cat "$TMPD/lift.out")"
ok "control: forward FLAG 0 / POS 101 record loads and lifts chrP_alt:0..149 to chrP:100..249"

# ============================================================
# 2. A file that does not match the index is refused whole.
# ============================================================
echo "== reference mismatches are refused =="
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
# A good record first, so refusal is of the file, not of one record.
GOOD='chrP_alt	16	chrP	101	60	150M	*	0	0	*	*
'
refused "reverse record longer than its ALT contig" "${GOOD}chrP_alt	16	chrP	101	60	300M	*	0	0	*	*
" "covering 300 bp of 'chrP_alt', but 'chrP_alt' is 150 bp"
refused "forward record longer than its ALT contig" "${GOOD}chrP_alt	0	chrP	101	60	300M	*	0	0	*	*
" "covering 300 bp of 'chrP_alt'"
refused "record shorter than its ALT contig (an older, shorter build)" "chrP_alt	0	chrP	101	60	140M	*	0	0	*	*
${GOOD}" "covering 140 bp of 'chrP_alt'"
refused "record whose clips do not add up to the ALT contig" "chrP_alt	0	chrP	101	60	10S100M	*	0	0	*	*
" "covering 110 bp of 'chrP_alt'"
refused "record running past the end of its primary contig" "chrP_alt	0	chrP	300	60	150M	*	0	0	*	*
" "past the end of 'chrP' (400 bp"
refused "record starting past the end of its primary contig" "chrP_alt	0	chrP	401	60	150M	*	0	0	*	*
" "past the end of 'chrP'"
refused "mapped record naming an ALT contig the index lacks" "${GOOD}chrX_alt	0	chrP	101	60	150M	*	0	0	*	*
" "ALT contig 'chrX_alt' is not in the index"
refused "record naming a primary contig the index lacks" "chrP_alt	0	chrQ	101	60	150M	*	0	0	*	*
" "primary contig 'chrQ'"
refused "@SQ header with a different length" "@SQ	SN:chrP	LN:401
${GOOD}" "@SQ 'chrP' has LN:401, but 'chrP' is 400 bp"
refused "@SQ header naming a contig the index lacks" "@SQ	SN:chrZ	LN:400
${GOOD}" "@SQ 'chrZ' is not in the index"
# The case the check exists for: the index is rebuilt with an ALT contig of a
# new length, the names stay the same and every coordinate stays in bounds, and
# the .alt beside it is the old one.
mkdir "$TMPD/rebuilt"
printf '>chrP\n%s\n>chrP_alt\n%s\n' "$PRI" "$(rc "$(printf '%s' "$PRI" | cut -c101-260)")" > "$TMPD/rebuilt/ref.fa"
"$MINIBWA" index "$TMPD/rebuilt/ref.fa" 2>/dev/null || fail "indexing the rebuilt fixture failed"
printf '%s' "$GOOD" > "$TMPD/rebuilt/old.alt"
rc=0
"$MINIBWA" map --alt "$TMPD/rebuilt/old.alt" "$TMPD/rebuilt/ref.fa" "$TMPD/reads.fq" \
    2>"$TMPD/rebuilt.err" >"$TMPD/rebuilt.sam" || rc=$?
[ "$rc" -ne 0 ] && grep -q "but 'chrP_alt' is 160 bp in the index" "$TMPD/rebuilt.err" && [ ! -s "$TMPD/rebuilt.sam" ] \
    || fail "an .alt made before the index was rebuilt was not refused (exit $rc; stderr: $(cat "$TMPD/rebuilt.err"))"
ok "an .alt from before the index was rebuilt is refused"

# ============================================================
# 3. What a matching file may carry and still load.
# ============================================================
echo "== matching headers and unmapped records load =="
loads() { # <label> <.alt content>
    printf '%s' "$2" > "$TMPD/match.alt"
    "$MINIBWA" map --outn=5 --alt "$TMPD/match.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
        2>"$TMPD/match.err" >"$TMPD/match.sam" || fail "$1: the run failed (stderr: $(cat "$TMPD/match.err"))"
    [ "$(primary_mapq "$TMPD/match.sam")" = "$good" ] || fail "$1: primary MAPQ is not $good -- the .alt did not load"
    ok "$1 loads"
}
loads "@SQ headers matching the index" "@HD	VN:1.6
@SQ	SN:chrP	LN:400
@SQ	SN:chrP_alt	LN:150
${GOOD}"
loads "an unmapped record naming a contig the index lacks" "chrDecoy	4	*	0	0	*	*	0	0	*	*
${GOOD}"
# A record with clips only at its ends loads on its own: ex-lift-check fails if
# the record is skipped (chrP_alt would not be an ALT contig), and the lifts
# show the clipped bases are a hole and the aligned ones land where the CIGAR
# puts them.
lifts_alone() { # <label> <.alt record> <ctg pos expected triples...>
    label="$1"; printf '%s\n' "$2" > "$TMPD/ref.fa.alt"; shift 2
    "$EX_LIFT" "$TMPD/ref.fa" "$@" > "$TMPD/lift.out" 2>&1 \
        || fail "$label: $(cat "$TMPD/lift.out")"
    ok "$label loads on its own and lifts as its CIGAR says"
}
lifts_alone "a record with clips only at its ends (25H25S100M)" "chrP_alt	16	chrP	126	60	25H25S100M	*	0	0	*	*" \
    chrP_alt 0 224 chrP_alt 99 125 chrP_alt 100 -1
lifts_alone "a record with clips only at its ends (100M25S25H)" "chrP_alt	16	chrP	101	60	100M25S25H	*	0	0	*	*" \
    chrP_alt 49 -1 chrP_alt 50 199 chrP_alt 149 100

# ============================================================
# 4. Malformed records are skipped, and a skipped record does not count as
#    loaded.  MAPQ cannot show the second part (a contig flagged ALT with no
#    lift blocks is unliftable and stands alone), so use the zero-records
#    warning: a skipped record that still counted would silence it.
# ============================================================
echo "== malformed records are skipped =="
cig=$(mapq_with 'chrP_alt	16	chrP	101	60	100M50Z	*	0	0	*	*
')
[ "$cig" = "$none" ] \
    || fail "unknown CIGAR op: primary MAPQ is '$cig', expected '$none'"
ok "unknown CIGAR operator is skipped (MAPQ $cig)"
pos=$(mapq_with 'chrP_alt	16	chrP	0	60	150M	*	0	0	*	*
')
[ "$pos" = "$none" ] \
    || fail "POS=0 record: primary MAPQ is '$pos', expected '$none'"
ok "POS < 1 is skipped (MAPQ $pos)"
# A truncated record is reported like any other malformed one; a blank line is
# not a record.
short=$(mapq_with 'chrP_alt	16	chrP	101	60
')
[ "$short" = "$none" ] || fail "5-field record: primary MAPQ is '$short', expected '$none'"
printf 'chrP_alt\t16\tchrP\t101\t60\n\nchrP_alt\t16\tchrP\t101\t60\t150M\t*\t0\t0\t*\t*\n' > "$TMPD/short.alt"
"$MINIBWA" map --alt "$TMPD/short.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/short.err" >/dev/null \
    || fail "minibwa map failed on a file with a 5-field record"
n=$(grep -c 'fewer than 6 fields' "$TMPD/short.err" || true)
[ "$n" = 1 ] || fail "5-field record and a blank line: $n short-record warnings, expected 1 (stderr: $(cat "$TMPD/short.err"))"
ok "a record with fewer than 6 fields is skipped with a warning"

rejected_alone() {
    printf '%s' "$1" > "$TMPD/explicit.alt"
    "$MINIBWA" map --alt "$TMPD/explicit.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
        2>"$TMPD/explicit.err" >/dev/null || fail "minibwa map failed on --alt <$1> (stderr: $(cat "$TMPD/explicit.err"))"
    grep -q 'loaded 0 usable ALT records' "$TMPD/explicit.err"
}
rejected_alone "$GOOD" && fail "control: a well-formed record reported 0 loaded records"
ok "control: a well-formed record counts as loaded"
rejected_alone 'chrP_alt	16	chrP	101	60	100M50Z	*	0	0	*	*
' || fail "unknown CIGAR op: the skipped record still counted as a loaded ALT record"
ok "a record skipped for its CIGAR is not counted"

# FLAG and POS must be plain decimal numbers: atol() read FLAG "abc" as 0 (a
# forward record) and POS "101junk" as 101, and strtol() still takes a sign or
# leading space.  A record must also add at least one aligned block: an empty
# CIGAR, an all-clip "150S" and a zero-length "0M" lift nothing.
rejected_alone 'chrP_alt	abc	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG 'abc' was accepted"
ok "non-numeric FLAG is skipped"
rejected_alone 'chrP_alt	16x	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG '16x' was accepted"
ok "FLAG with a trailing suffix is skipped"
rejected_alone 'chrP_alt	0	chrP	101junk	60	150M	*	0	0	*	*
' || fail "POS '101junk' was accepted"
ok "POS with a trailing suffix is skipped"
rejected_alone 'chrP_alt	-0	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG '-0' was accepted"
rejected_alone 'chrP_alt	 0	chrP	101	60	150M	*	0	0	*	*
' || fail "FLAG ' 0' was accepted"
ok "FLAG with a sign or leading space is skipped"
rejected_alone 'chrP_alt	0	chrP	+101	60	150M	*	0	0	*	*
' || fail "POS '+101' was accepted"
rejected_alone 'chrP_alt	0	chrP	99999999999999999999	60	150M	*	0	0	*	*
' || fail "an overflowing POS was accepted"
ok "POS with a sign, or one that overflows, is skipped"
rejected_alone 'chrP_alt	0	chrP	101	60		*	0	0	*	*
' || fail "an empty CIGAR counted as a loaded record"
ok "empty CIGAR is not counted"
rejected_alone 'chrP_alt	0	chrP	101	60	150S	*	0	0	*	*
' || fail "an all-clip CIGAR (150S) counted as a loaded record"
ok "all-clip CIGAR is not counted"
# A record with no aligned block is skipped before its length is checked, so a
# 149S on a 150bp contig is skipped like a 150S, not taken for a record made
# against another reference.
rejected_alone 'chrP_alt	0	chrP	101	60	149S	*	0	0	*	*
' || fail "an all-clip CIGAR shorter than its contig (149S) counted as a loaded record"
loads "a good record after an all-clip one shorter than its contig (149S)" "chrP_alt	0	chrP	101	60	149S	*	0	0	*	*
${GOOD}"
ok "an all-clip CIGAR of any length is skipped"
rejected_alone 'chrP_alt	0	chrP	101	60	0M150M	*	0	0	*	*
' || fail "a zero-length CIGAR op (0M) counted as a loaded record"
ok "zero-length CIGAR op is skipped"
# A clip between aligned blocks adds up to the ALT length but leaves a hole in
# the lift where the ALT contig is aligned; SAM allows clips only at the ends,
# with H outermost.
for cig in 50M50S50M 50M50H50M 25S25H100M 100M25H25S 50S50M50S50M; do
	rejected_alone "chrP_alt	0	chrP	101	60	$cig	*	0	0	*	*
" || fail "a CIGAR with an internal clip ($cig) counted as a loaded record"
done
ok "a clip between aligned blocks, or H inside S, is skipped"

# ============================================================
# 5. A read error is a load failure, not an empty file.  A directory opens for
#    reading on Linux and macOS but fails the first read.
# ============================================================
mkdir "$TMPD/dir.alt"
rc=0
"$MINIBWA" map --alt "$TMPD/dir.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/dir.err" >"$TMPD/dir.sam" || rc=$?
[ "$rc" -ne 0 ] || fail "an unreadable --alt (a directory) exited 0"
grep -q 'failed to load the ALT file' "$TMPD/dir.err" \
    || fail "an unreadable --alt (a directory) was not reported as a load failure: $(cat "$TMPD/dir.err")"
[ ! -s "$TMPD/dir.sam" ] \
    || fail "an unreadable --alt (a directory) still emitted alignments"
ok "a read error on --alt is reported as a load failure (exit $rc)"

# getline() can also stop early with neither EOF nor an error flagged: glibc
# 2.27 does so when it cannot grow the line buffer.  Preload a getline() that
# fails that way on its second call, after the first record has loaded.  The
# load must fail rather than keep the one record.
cat > "$TMPD/shim.c" <<'SHIM'
#define _GNU_SOURCE
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/types.h>
static int n_call;
static int fail_at(void) { const char *s = getenv("SHIM_GETLINE_FAIL_AT"); return s? atoi(s) : 0; }
#ifdef __APPLE__
static ssize_t shim_getline(char **lp, size_t *cap, FILE *fp)
{
	if (++n_call == fail_at()) { errno = ENOMEM; return -1; }
	return getline(lp, cap, fp);
}
__attribute__((used)) static struct { const void *rep, *orig; } interpose[] __attribute__((section("__DATA,__interpose"))) = {
	{ (const void*)shim_getline, (const void*)getline }
};
#else
#include <dlfcn.h>
ssize_t getline(char **lp, size_t *cap, FILE *fp)
{
	static ssize_t (*real)(char**, size_t*, FILE*);
	if (!real) real = (ssize_t (*)(char**, size_t*, FILE*))dlsym(RTLD_NEXT, "getline");
	if (++n_call == fail_at()) { errno = ENOMEM; return -1; }
	return real(lp, cap, fp);
}
#endif
SHIM
"${CC:-cc}" -shared -fPIC -o "$TMPD/shim.so" "$TMPD/shim.c" -ldl 2>"$TMPD/shim.err" \
    || "${CC:-cc}" -shared -fPIC -o "$TMPD/shim.so" "$TMPD/shim.c" 2>"$TMPD/shim.err" \
    || fail "could not build the getline() shim: $(cat "$TMPD/shim.err")"
printf '%s%s' "$GOOD" "$GOOD" > "$TMPD/two.alt"
for n in 0 2; do
    rc=0
    # verify_asan_link_order: an ASan build otherwise refuses to start with
    # another library preloaded ahead of its runtime.
    env SHIM_GETLINE_FAIL_AT=$n DYLD_INSERT_LIBRARIES="$TMPD/shim.so" LD_PRELOAD="$TMPD/shim.so" \
        ASAN_OPTIONS="${ASAN_OPTIONS:+$ASAN_OPTIONS:}verify_asan_link_order=0" \
        "$MINIBWA" map --alt "$TMPD/two.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>"$TMPD/short.err" >"$TMPD/short.sam" || rc=$?
    if [ "$n" = 0 ]; then
        [ "$rc" -eq 0 ] && [ -s "$TMPD/short.sam" ] \
            || fail "control: the getline() shim broke a clean load (exit $rc; stderr: $(cat "$TMPD/short.err"))"
    else
        [ "$rc" -ne 0 ] && grep -q 'failed to load the ALT file' "$TMPD/short.err" && [ ! -s "$TMPD/short.sam" ] \
            || fail "a getline() that stopped short of EOF left a partial ALT table loaded (exit $rc)"
    fi
done
ok "a read that stops short of EOF without an error flag is a load failure"

# ============================================================
# 6. A file that is not a valid .alt is refused whole.
# ============================================================
echo "== invalid files are refused =="
invalid() { # <label> <.alt content> <expected diagnostic> [<index prefix>]
    printf '%s' "$2" > "$TMPD/invalid.alt"
    rc=0
    "$MINIBWA" map --alt "$TMPD/invalid.alt" "${4:-$TMPD/ref.fa}" "$TMPD/reads.fq" \
        2>"$TMPD/invalid.err" >"$TMPD/invalid.sam" || rc=$?
    [ "$rc" -ne 0 ] || fail "$1: the run exited 0"
    grep -q "is not valid" "$TMPD/invalid.err" \
        || fail "$1: no 'is not valid' error (stderr: $(cat "$TMPD/invalid.err"))"
    grep -q "$3" "$TMPD/invalid.err" \
        || fail "$1: the error does not say '$3' (stderr: $(cat "$TMPD/invalid.err"))"
    [ ! -s "$TMPD/invalid.sam" ] || fail "$1: alignments were written"
    ok "$1 is refused (exit $rc, no output)"
}
# An @SQ line without LN cannot be checked, so a wrong M5 on it must not slip by.
invalid "@SQ line without LN (carrying a wrong M5)" "@SQ	SN:chrP	M5:00000000000000000000000000000000
${GOOD}" "an @SQ line lacks LN"
invalid "@SQ line without SN" "@SQ	LN:400
${GOOD}" "an @SQ line lacks SN"
invalid "bare @SQ line" "@SQ
${GOOD}" "an @SQ line lacks SN and LN"
# A tag appears once per @SQ line.  With two, a wrong M5 followed by the right
# one would be checked against the right one only.
M5P=$(printf '%s' "$PRI" | python3 -c 'import hashlib,sys; print(hashlib.md5(sys.stdin.read().upper().encode()).hexdigest())')
invalid "@SQ line with two M5 tags, the wrong one first" "@SQ	SN:chrP	LN:400	M5:00000000000000000000000000000000	M5:$M5P
${GOOD}" "an @SQ line has more than one M5 tag"
invalid "@SQ line with two SN tags" "@SQ	SN:chrZ	SN:chrP	LN:400
${GOOD}" "an @SQ line has more than one SN tag"
invalid "@SQ line with two LN tags" "@SQ	SN:chrP	LN:401	LN:400
${GOOD}" "an @SQ line has more than one LN tag"
loads "@SQ line whose single M5 matches the index" "@SQ	SN:chrP	LN:400	M5:$M5P
${GOOD}"
# A lift must end on the primary assembly.  chrB is a copy of chrA, itself a
# copy of chrP[100,250): with chrB->chrA and chrA->chrP both loaded, a hit on
# chrB would lift onto chrA, an ALT contig.
mkdir "$TMPD/chain"
SEG=$(printf '%s' "$PRI" | cut -c101-250)
printf '>chrP\n%s\n>chrA\n%s\n>chrB\n%s\n' "$PRI" "$SEG" "$SEG" > "$TMPD/chain/ref.fa"
"$MINIBWA" index "$TMPD/chain/ref.fa" 2>/dev/null || fail "indexing the chain fixture failed"
A2P='chrA	0	chrP	101	60	150M	*	0	0	*	*
'
B2A='chrB	0	chrA	1	60	150M	*	0	0	*	*
'
B2P='chrB	0	chrP	101	60	150M	*	0	0	*	*
'
invalid "a lift onto an ALT contig (target record first)" "${A2P}${B2A}" "'chrB' lifts onto 'chrA', which is itself an ALT contig" "$TMPD/chain/ref.fa"
invalid "a lift onto an ALT contig (target record last)" "${B2A}${A2P}" "'chrB' lifts onto 'chrA', which is itself an ALT contig" "$TMPD/chain/ref.fa"
invalid "a contig lifting onto itself" "chrA	0	chrA	1	60	150M	*	0	0	*	*
" "'chrA' lifts onto 'chrA'" "$TMPD/chain/ref.fa"
printf '%s%s' "$A2P" "$B2P" > "$TMPD/chain/ok.alt"
"$MINIBWA" map --alt "$TMPD/chain/ok.alt" "$TMPD/chain/ref.fa" "$TMPD/reads.fq" \
    2>"$TMPD/chain/ok.err" >"$TMPD/chain/ok.sam" || fail "two ALT contigs lifting onto chrP were refused (stderr: $(cat "$TMPD/chain/ok.err"))"
[ -s "$TMPD/chain/ok.sam" ] || fail "two ALT contigs lifting onto chrP wrote no alignments"
# A run that loaded neither record would still write a SAM header, so check that
# both records loaded: each contig must lift onto chrP.
cp "$TMPD/chain/ok.alt" "$TMPD/chain/ref.fa.alt"
"$EX_LIFT" "$TMPD/chain/ref.fa" chrA 0 100 chrA 149 249 chrB 0 100 chrB 149 249 > "$TMPD/chain/lift.out" 2>&1 \
    || fail "two ALT contigs lifting onto chrP: $(cat "$TMPD/chain/lift.out")"
ok "control: two ALT contigs that both lift onto the primary load"

echo "[test-badalt] PASS"
exit 0
