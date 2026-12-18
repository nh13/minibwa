#!/bin/sh
# Tests for the compile-optional cp_occ backend (make B2=1): regime discovery,
# opt-in selection, the stale-index check, mode gating, the -x sr requirement,
# the --mmap warning, discovery capacity and long prefixes. Needs a B2 build of
# minibwa and the bwa-mem3 executable that matches its libbwa.a; run it with
# `make test-b2 B2=1 BWAMEM3_DIR=...`, or directly with MINIBWA and BWAMEM3 set.
# Generates all FASTA inline except the chrM fixture already in test/.
set -eu

MINIBWA="${MINIBWA:-./minibwa}"
BWAMEM3="${BWAMEM3:-bwa-mem3}"
TESTDIR="$(cd "$(dirname "$0")" && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

"$MINIBWA" map --help 2>&1 | grep -q 'cp_occ regimes' || fail "setup: '$MINIBWA' is not a B2=1 build"
command -v "$BWAMEM3" >/dev/null 2>&1 || [ -x "$BWAMEM3" ] || fail "setup: bwa-mem3 not found at '$BWAMEM3'"

R1="$TESTDIR/chrM-read_1.fa.gz"; R2="$TESTDIR/chrM-read_2.fa.gz"
gzip -dc "$TESTDIR/chrM-human.fa.gz" > "$WORK/chrM.fa"

both_index() { # <fasta for minibwa> <fasta for bwa-mem3> <prefix>
	"$MINIBWA" index "$1" "$3" >/dev/null 2>&1 || fail "setup: minibwa index $3"
	"$BWAMEM3" index -p "$3" "$2" >/dev/null 2>&1 || fail "setup: bwa-mem3 index $3"
}
selected() { # <stderr file>: the regime map reported
	sed -n "s/^\[M::regime\] selected '\([^']*\)'.*/\1/p" "$1"
}
records() { grep -vc '^@' "$1" || true; }
strip_pg() { grep -v '^@PG' "$1"; }

ok="$WORK/ok"
both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$ok"

echo "# (a) --list-regimes shows the cp_occ regime and says it is opt-in"
out="$("$MINIBWA" map --list-regimes "$ok" 2>/dev/null)"
echo "$out" | grep -q '^sa8-b2 ' || fail "(a) expected sa8-b2 in --list-regimes"
echo "$out" | grep -q 'opt-in' || fail "(a) expected the opt-in note in --list-regimes"

echo "# (b) auto-selection never picks cp_occ, with or without --mmap"
for mm in "" "--mmap"; do
	"$MINIBWA" map -a $mm "$ok" "$R1" "$R2" > "$WORK/auto.sam" 2> "$WORK/auto.err" || fail "(b) map $mm failed"
	s="$(selected "$WORK/auto.err")"
	case "$s" in
		*-b2|"") fail "(b) auto-selection ${mm:+under $mm }picked '$s'";;
	esac
done

echo "# (c) a named cp_occ regime (with -x sr) is used and agrees with native on the fixture"
"$MINIBWA" map -a -x sr "$ok" "$R1" "$R2" > "$WORK/sr.sam" 2>/dev/null || fail "(c) native -x sr map failed"
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$ok" "$R1" "$R2" > "$WORK/b2.sam" 2> "$WORK/b2.err" || fail "(c) map sa8-b2 failed"
[ "$(selected "$WORK/b2.err")" = sa8-b2 ] || fail "(c) expected sa8-b2 to be selected"
strip_pg "$WORK/sr.sam" > "$WORK/sr.nopg"; strip_pg "$WORK/b2.sam" > "$WORK/b2.nopg"
cmp -s "$WORK/sr.nopg" "$WORK/b2.nopg" || fail "(c) sa8-b2 SAM differs from native on the chrM fixture"

echo "# (d) a cp_occ-only index is not auto-selected: auto errors, a named regime works"
co="$WORK/conly"
"$BWAMEM3" index -p "$co" "$WORK/chrM.fa" >/dev/null 2>&1 || fail "setup: bwa-mem3 index $co"
if "$MINIBWA" map -a "$co" "$R1" "$R2" > "$WORK/co.sam" 2> "$WORK/co.err"; then fail "(d) auto on a cp_occ-only index should fail"; fi
grep -q 'opt-in' "$WORK/co.err" || fail "(d) expected the opt-in error, got: $(cat "$WORK/co.err")"
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$co" "$R1" "$R2" > "$WORK/co.sam" 2>/dev/null || fail "(d) named sa8-b2 on a cp_occ-only index failed"
strip_pg "$WORK/co.sam" > "$WORK/co.nopg"
cmp -s "$WORK/sr.nopg" "$WORK/co.nopg" || fail "(d) reconstructed-reference SAM differs from native"

echo "# (e) a stale bwa-mem3 index at the prefix is refused, not silently unmapped"
mawk 'NR==1{print; next} {s=s $0} END{print substr(s,5001) substr(s,1,5000)}' "$WORK/chrM.fa" > "$WORK/rot.fa"
mawk 'BEGIN{print ">decoy"; x=7; for(i=0;i<3000;i++){x=(1103515245*x+12345)%2147483648; printf "%s", substr("ACGT",(x%4)+1,1)} print ""} {print}' "$WORK/chrM.fa" > "$WORK/decoy.fa"
for kind in rot decoy; do
	both_index "$WORK/chrM.fa" "$WORK/$kind.fa" "$WORK/$kind"
	# the loader refuses through an assertion (SIGABRT); the subshell keeps the shell's "Abort trap" note quiet
	# ("; exit $?" stops the shell from exec'ing minibwa in place of the subshell, which would leak the note)
	if ( "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$WORK/$kind" "$R1" "$R2" > "$WORK/$kind.sam" 2> "$WORK/$kind.err"; exit $? ) 2>/dev/null; then
		fail "(e) $kind: map succeeded on a mismatched bwa-mem3 index ($(records "$WORK/$kind.sam") records)"
	fi
	grep -q 'does not match\|different references' "$WORK/$kind.err" || fail "(e) $kind: expected a mismatch error, got: $(cat "$WORK/$kind.err")"
done

echo "# (f) a malformed .bwt.2bit.64 is not offered as a regime"
for kind in trunc badtag; do
	p="$WORK/$kind"
	both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$p"
	sz=$(wc -c < "$p.bwt.2bit.64" | tr -d ' ')
	if [ "$kind" = trunc ]; then
		head -c $((sz - 1000)) "$p.bwt.2bit.64" > "$p.tmp"
	else # same size, but the trailing sa_compx tag says 2 instead of 3
		head -c $((sz - 8)) "$p.bwt.2bit.64" > "$p.tmp"
		printf '\002\000\000\000\000\000\000\000' >> "$p.tmp"
	fi
	mv "$p.tmp" "$p.bwt.2bit.64"
	"$MINIBWA" map --list-regimes "$p" 2>/dev/null | grep -q -- '-b2 ' && fail "(f) $kind: malformed index still listed as a cp_occ regime"
done

echo "# (g) cp_occ is short-read/paired-end only: --long, --hic and -x lr refuse it, -5 alone does not"
for flags in "-x sr --long" "-x sr --hic" "-x lr"; do
	if "$MINIBWA" map -a $flags --index-regime sa8-b2 "$ok" "$R1" > /dev/null 2> "$WORK/g.err"; then fail "(g) '$flags' accepted sa8-b2"; fi
	grep -q 'short-read/paired-end mapping only' "$WORK/g.err" || fail "(g) '$flags': expected the short-read/paired-end error, got: $(cat "$WORK/g.err")"
done
"$MINIBWA" map -a -x sr -5 --index-regime sa8-b2 "$ok" "$R1" "$R2" > /dev/null 2>&1 || fail "(g) '-5' alone rejected sa8-b2"
# --chain-only adds -P internally, but -5 with it is not Hi-C; an explicit -5 -P still is
"$MINIBWA" map -x sr -5 --chain-only --index-regime sa8-b2 "$ok" "$R1" "$R2" > /dev/null 2>&1 || fail "(g) '-5 --chain-only' rejected sa8-b2"
if "$MINIBWA" map -a -x sr -5 -P --index-regime sa8-b2 "$ok" "$R1" > /dev/null 2>&1; then fail "(g) '-5 -P' accepted sa8-b2"; fi

echo "# (h) the cp_occ RAM estimate charges the reference at ~2x .pac when no .l2b exists, not 5x"
est="$WORK/est"; mkdir -p "$est"
for ext in bwt.2bit.64 amb ann; do cp "$ok.$ext" "$est/ref.$ext"; done
dd if=/dev/zero of="$est/ref.pac" bs=1 count=0 seek=1073741824 2>/dev/null # sparse 1 GiB: discovery only stats it
gb="$("$MINIBWA" map --list-regimes "$est/ref" 2>/dev/null | mawk '$1=="sa8-b2"{print $4}')"
# --list-regimes prints GiB: 2 x 1 GiB + the 2.5 GiB margin = 4.5; the old 1x + 4x charge gave 7.5
mawk -v g="$gb" 'BEGIN{exit !(g > 4.4 && g < 4.6)}' || fail "(h) expected a ~4.5 GiB estimate, got '$gb'"
# Keep short metadata distinct from a complete header with only wrong magic.
for kind in short-header bad-magic; do
    if [ "$kind" = short-header ]; then
        printf 'XXXX' > "$est/ref.l2b"
    else
        cp "$ok.l2b" "$est/ref.l2b"
        printf 'XXXX' | dd of="$est/ref.l2b" bs=1 count=4 conv=notrunc 2>/dev/null
    fi
    gb="$("$MINIBWA" map --list-regimes "$est/ref" 2>/dev/null | mawk '$1=="sa8-b2"{print $4}')"
    mawk -v g="$gb" 'BEGIN{exit !(g > 4.4 && g < 4.6)}' || fail "(h) $kind .l2b: expected a ~4.5 GiB estimate, got '$gb'"
done

# The actual loader rejects inconsistent packed counts before allocating the
# packed reference; discovery must therefore charge its reconstruction path.
# Huge counts here are discovery-only; bounded actual-load cases live in b2-reference.
cp "$ok.l2b" "$est/ref.l2b"
gb="$("$MINIBWA" map --list-regimes "$est/ref" 2>/dev/null | mawk '$1=="sa8-b2"{print $4}')"
mawk -v g="$gb" 'BEGIN{exit !(g > 2.4 && g < 2.6)}' || fail "(h) valid .l2b: expected a ~2.5 GiB estimate, got '$gb'"
for kind in zero huge; do
    cp "$ok.l2b" "$est/ref.l2b"
    if [ "$kind" = zero ]; then
        printf '\000\000\000\000\000\000\000\000'
    else
        printf '\377\377\377\377\377\377\377\377'
    fi | dd of="$est/ref.l2b" bs=1 seek=56 count=8 conv=notrunc 2>/dev/null
    gb="$("$MINIBWA" map --list-regimes "$est/ref" 2>/dev/null | mawk '$1=="sa8-b2"{print $4}')"
    mawk -v g="$gb" 'BEGIN{exit !(g > 4.4 && g < 4.6)}' || fail "(h) $kind n_pac: expected a ~4.5 GiB estimate, got '$gb'"
done

echo "# (i) a named cp_occ regime requires -x sr: the adaptive mode is refused before mapping, -x sr runs"
for flags in "" "-x adap" "-x sr --adap=yes"; do
	if "$MINIBWA" map -a $flags --index-regime sa8-b2 "$ok" "$R1" "$R2" > "$WORK/adap.sam" 2> "$WORK/adap.err"; then
		fail "(i) '${flags:-no -x}' accepted sa8-b2"
	fi
	grep -q 'requires -x sr' "$WORK/adap.err" || fail "(i) '${flags:-no -x}': expected the -x sr error, got: $(cat "$WORK/adap.err")"
	[ "$(records "$WORK/adap.sam")" = 0 ] || fail "(i) '${flags:-no -x}': wrote alignments before refusing"
done
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$ok" "$R1" "$R2" > "$WORK/sr-b2.sam" 2>/dev/null || fail "(i) '-x sr' rejected sa8-b2"
[ "$(records "$WORK/sr-b2.sam")" -gt 0 ] || fail "(i) '-x sr' with sa8-b2 wrote no records"

echo "# (j) a .l2b that differs from the bwa-mem3 reference at any base, or in its ambiguous bases, is refused"
# offset 1 sits between the positions a sampled check would read; a full comparison catches it
for kind in edit ambig; do
	if [ "$kind" = edit ]; then b=C; else b=N; fi
	sed "2s/^\(.\)./\1$b/" "$WORK/chrM.fa" > "$WORK/$kind.fa"
	both_index "$WORK/$kind.fa" "$WORK/chrM.fa" "$WORK/$kind"
	if ( "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$WORK/$kind" "$R1" "$R2" > "$WORK/$kind.sam" 2> "$WORK/$kind.err"; exit $? ) 2>/dev/null; then
		fail "(j) $kind: map succeeded with a .l2b that differs at offset 1"
	fi
	grep -q 'does not match' "$WORK/$kind.err" || fail "(j) $kind: expected a mismatch error, got: $(cat "$WORK/$kind.err")"
done

echo "# (k) a named cp_occ regime under --mmap says the index is heap-loaded"
"$MINIBWA" map -a -x sr --mmap --index-regime sa8-b2 "$ok" "$R1" "$R2" > /dev/null 2> "$WORK/mmap.err" || fail "(k) map --mmap sa8-b2 failed"
grep -q -- '--mmap is ignored' "$WORK/mmap.err" || fail "(k) expected the --mmap warning, got: $(cat "$WORK/mmap.err")"
grep -q -- '--mmap is ignored' "$WORK/b2.err" && fail "(k) the --mmap warning appeared without --mmap"

echo "# (l) many native regimes do not crowd the cp_occ regime out of discovery"
many="$WORK/many"; other="$WORK/other"
"$MINIBWA" index -u 0,1,2,3,4,5,6,7 "$WORK/chrM.fa" "$many" >/dev/null 2>&1 || fail "setup: minibwa index -u 0-7"
# the lowest -u is bundled, so two more builds supply sidecars 9-15 and 16 (8 values per build at most)
"$MINIBWA" index -u 8,9,10,11,12,13,14,15 "$WORK/chrM.fa" "$other" >/dev/null 2>&1 || fail "setup: minibwa index -u 8-15"
"$MINIBWA" index -u 8,16 "$WORK/chrM.fa" "$other.16" >/dev/null 2>&1 || fail "setup: minibwa index -u 8,16"
for u in 9 10 11 12 13 14 15; do cp "$other.sa.u$u" "$many.sa.u$u"; done
cp "$other.16.sa.u16" "$many.sa.u16"
"$BWAMEM3" index -p "$many" "$WORK/chrM.fa" >/dev/null 2>&1 || fail "setup: bwa-mem3 index $many"
out="$("$MINIBWA" map --list-regimes "$many" 2>/dev/null)"
[ "$(echo "$out" | grep -c '^sa[0-9]* ')" -ge 16 ] || fail "(l) setup: expected 16 native regimes, got: $out"
echo "$out" | grep -q '^sa8-b2 ' || fail "(l) sa8-b2 missing from --list-regimes beside 16 native regimes"
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$many" "$R1" "$R2" > /dev/null 2>&1 || fail "(l) named sa8-b2 rejected beside 16 native regimes"

echo "# (m) a long index prefix is neither truncated in discovery nor in loading"
# Cross the old 1152-byte discovery buffer, including its longest suffix.
# Darwin PATH_MAX is smaller: still test a valid near-limit prefix and report
# that the old discovery boundary cannot be exercised on this filesystem.
pm="$(getconf PATH_MAX "$WORK" 2>/dev/null || echo 1024)"
target=1200
if [ "$pm" -gt 0 ] && [ "$target" -gt $((pm - 20)) ]; then target=$((pm - 20)); fi
if [ "$target" -le $((1152 + 12)) ]; then
    printf '# COVERAGE-LIMITED: PATH_MAX=%s; testing %s-byte prefix, not old 1152-byte discovery limit\n' "$pm" "$target"
fi
d="$(cd "$WORK" && pwd -P)" # resolved: the OS limit applies after symlinks (macOS /var -> /private/var)
while [ $(( ${#d} + 101 )) -lt "$target" ]; do d="$d/$(printf '%0100d' 0)"; done
mkdir -p "$d"
pad=$(( target - ${#d} - 1 ))
long="$d/$(printf "%0${pad}d" 0)"
both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$long"
"$MINIBWA" map --list-regimes "$long" 2>/dev/null | grep -q '^sa8-b2 ' || fail "(m) sa8-b2 missing for a ${#long}-byte prefix"
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$long" "$R1" "$R2" > "$WORK/long.sam" 2>/dev/null || fail "(m) named sa8-b2 failed for a ${#long}-byte prefix"
strip_pg "$WORK/long.sam" > "$WORK/long.nopg"
cmp -s "$WORK/sr.nopg" "$WORK/long.nopg" || fail "(m) a long prefix changed the SAM"

echo "PASS"
