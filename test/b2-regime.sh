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
# --list-regimes into $WORK/list.out; a non-zero exit fails the test, so a
# crash is not mistaken for "no cp_occ regime listed"
discover() { # <prefix> <section>
	"$MINIBWA" map --list-regimes "$1" > "$WORK/list.out" 2>/dev/null || fail "$2: --list-regimes exited non-zero"
}
est_gb() { # <prefix> <section>: the sa8-b2 RAM estimate in GiB
	discover "$1" "$2"
	awk '$1=="sa8-b2"{print $4}' "$WORK/list.out"
}

ok="$WORK/ok"
both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$ok"

echo "# (a) --list-regimes shows the cp_occ regime and says it is opt-in"
discover "$ok" "(a)"; out="$(cat "$WORK/list.out")"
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
awk 'NR==1{print; next} {s=s $0} END{print substr(s,5001) substr(s,1,5000)}' "$WORK/chrM.fa" > "$WORK/rot.fa"
awk 'BEGIN{print ">decoy"; x=7; for(i=0;i<3000;i++){x=(1103515245*x+12345)%2147483648; printf "%s", substr("ACGT",(x%4)+1,1)} print ""} {print}' "$WORK/chrM.fa" > "$WORK/decoy.fa"
for kind in rot decoy; do
	both_index "$WORK/chrM.fa" "$WORK/$kind.fa" "$WORK/$kind"
	rc=0; "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$WORK/$kind" "$R1" "$R2" > "$WORK/$kind.sam" 2> "$WORK/$kind.err" || rc=$?
	[ "$rc" -eq 1 ] || fail "(e) $kind: map exited $rc on a mismatched bwa-mem3 index, expected 1 ($(records "$WORK/$kind.sam") records)"
	grep -q 'does not match\|different references' "$WORK/$kind.err" || fail "(e) $kind: expected a mismatch error, got: $(cat "$WORK/$kind.err")"
done

echo "# (e2) a .l2b without sequence beside a real bwa-mem3 index is refused"
: > "$WORK/empty.fa"
both_index "$WORK/empty.fa" "$WORK/chrM.fa" "$WORK/mix"
rc=0; "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$WORK/mix" "$R1" "$R2" > "$WORK/mix.sam" 2> "$WORK/mix.err" || rc=$?
[ "$rc" -eq 1 ] || fail "(e2) map exited $rc, expected 1"
grep -q 'has no sequence' "$WORK/mix.err" || fail "(e2) expected the error to say that there is no sequence, got: $(cat "$WORK/mix.err")"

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
	discover "$p" "(f) $kind"
	grep -q -- '-b2 ' "$WORK/list.out" && fail "(f) $kind: malformed index still listed as a cp_occ regime"
	grep -q '^sa[0-9]* ' "$WORK/list.out" || fail "(f) $kind: the intact native index is no longer listed"
done

echo "# (f2) a FIFO at a cp_occ path is skipped, so discovery and native auto-selection do not block on it"
for ext in bwt.2bit.64 pac; do
	p="$WORK/fifo-$ext"
	both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$p"
	rm "$p.$ext"; mkfifo "$p.$ext"
	for step in map list; do
		if [ "$step" = map ]; then
			"$MINIBWA" map -a "$p" "$R1" "$R2" > "$WORK/fifo-$step.out" 2> "$WORK/fifo-$step.err" &
		else
			"$MINIBWA" map --list-regimes "$p" > "$WORK/fifo-$step.out" 2> "$WORK/fifo-$step.err" &
		fi
		pid=$!; i=0 # a blocked open never returns, so bound the wait
		while kill -0 "$pid" 2>/dev/null && [ "$i" -lt 60 ]; do sleep 1; i=$((i + 1)); done
		if kill -0 "$pid" 2>/dev/null; then kill "$pid"; wait "$pid" || true; fail "(f2) .$ext FIFO: $step blocked"; fi
		wait "$pid" || fail "(f2) .$ext FIFO: $step failed: $(cat "$WORK/fifo-$step.err")"
	done
	case "$(selected "$WORK/fifo-map.err")" in *-b2|"") fail "(f2) .$ext FIFO: expected a native regime";; esac
	grep -q -- '-b2 ' "$WORK/fifo-list.out" && fail "(f2) .$ext FIFO: still listed as a cp_occ regime"
done

echo "# (f2b) a FIFO at a native .mbw or sidecar path is skipped too, so the cp_occ regime stays usable"
for ext in mbw sa.u5; do
	p="$WORK/nfifo-$ext"
	both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$p"
	rm -f "$p.$ext"; mkfifo "$p.$ext"
	for step in map list; do
		if [ "$step" = map ]; then
			"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$p" "$R1" "$R2" > "$WORK/nfifo-$step.out" 2> "$WORK/nfifo-$step.err" &
		else
			"$MINIBWA" map --list-regimes "$p" > "$WORK/nfifo-$step.out" 2> "$WORK/nfifo-$step.err" &
		fi
		pid=$!; i=0
		while kill -0 "$pid" 2>/dev/null && [ "$i" -lt 60 ]; do sleep 1; i=$((i + 1)); done
		if kill -0 "$pid" 2>/dev/null; then kill "$pid"; wait "$pid" || true; fail "(f2b) .$ext FIFO: $step blocked"; fi
		wait "$pid" || fail "(f2b) .$ext FIFO: $step failed: $(cat "$WORK/nfifo-$step.err")"
	done
	[ "$(selected "$WORK/nfifo-map.err")" = sa8-b2 ] || fail "(f2b) .$ext FIFO: expected sa8-b2 to be selected"
	grep -q '^sa8-b2 ' "$WORK/nfifo-list.out" || fail "(f2b) .$ext FIFO: sa8-b2 not listed"
	grep -q '^sa32 ' "$WORK/nfifo-list.out" && fail "(f2b) .$ext FIFO: the FIFO is listed as a regime"
	if [ "$ext" = mbw ]; then
		grep -q '^sa[0-9]* ' "$WORK/nfifo-list.out" && fail "(f2b) .mbw FIFO: a native regime is still listed"
	else
		grep -q '^sa[0-9]* ' "$WORK/nfifo-list.out" || fail "(f2b) .$ext FIFO: the bundled native regime is no longer listed"
	fi
done

echo "# (f2c) a .l2b streamed through a named pipe still loads into a native regime"
p="$WORK/stream-l2b"
both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$p"
discover "$p" "(f2c)"
native="$(sed -n 's/^\(sa[0-9]*\) .*/\1/p' "$WORK/list.out" | head -n 1)" # the bundled density: the index default can change
[ -n "$native" ] || fail "(f2c) no native regime listed"
"$MINIBWA" map -a -x sr --index-regime "$native" "$ok" "$R1" "$R2" 2> /dev/null | strip_pg /dev/stdin > "$WORK/stream.want" || fail "(f2c) mapping with the regular .l2b failed"
[ -s "$WORK/stream.want" ] || fail "(f2c) no output with the regular .l2b"
mv "$p.l2b" "$p.src"; mkfifo "$p.l2b"
cat "$p.src" > "$p.l2b" & feeder=$!
"$MINIBWA" map -a -x sr --index-regime "$native" "$p" "$R1" "$R2" > "$WORK/stream.sam" 2> "$WORK/stream.err" &
pid=$!; i=0
while kill -0 "$pid" 2>/dev/null && [ "$i" -lt 60 ]; do sleep 1; i=$((i + 1)); done
if kill -0 "$pid" 2>/dev/null; then kill "$pid" "$feeder"; wait "$pid" || true; fail "(f2c) map blocked"; fi
rc=0; wait "$pid" || rc=$?
kill "$feeder" 2>/dev/null || true; wait "$feeder" 2>/dev/null || true
[ "$rc" = 0 ] || fail "(f2c) map failed: $(cat "$WORK/stream.err")"
strip_pg "$WORK/stream.sam" | cmp -s "$WORK/stream.want" - || fail "(f2c) the streamed .l2b changed the SAM"

echo "# (f3) a .l2b that discovery does not count as usable is not loaded: map rebuilds the reference"
p="$WORK/odd-l2b"
both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$p"
for kind in fifo trunc; do
	rm -f "$p.l2b"
	if [ "$kind" = fifo ]; then mkfifo "$p.l2b"; else head -c 1000 "$ok.l2b" > "$p.l2b"; fi
	"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$p" "$R1" "$R2" > "$WORK/odd.sam" 2> "$WORK/odd.err" &
	pid=$!; i=0
	while kill -0 "$pid" 2>/dev/null && [ "$i" -lt 60 ]; do sleep 1; i=$((i + 1)); done
	if kill -0 "$pid" 2>/dev/null; then kill "$pid"; wait "$pid" || true; fail "(f3) $kind .l2b: map blocked"; fi
	wait "$pid" || fail "(f3) $kind .l2b: map failed: $(cat "$WORK/odd.err")"
	strip_pg "$WORK/odd.sam" | cmp -s "$WORK/sr.nopg" - || fail "(f3) $kind .l2b: reconstruction changed the SAM"
done

echo "# (f4) an out-of-range sa_bit in the .mbw drops the native regimes with a warning, and keeps cp_occ"
p="$WORK/bad-sabit"
both_index "$WORK/chrM.fa" "$WORK/chrM.fa" "$p"
printf '\050\000\000\000' | dd of="$p.mbw" bs=1 seek=4 count=4 conv=notrunc 2>/dev/null # sa_bit = 40
"$MINIBWA" map --list-regimes "$p" > "$WORK/list.out" 2> "$WORK/sabit.err" || fail "(f4) --list-regimes exited non-zero"
grep -q '^sa8-b2 ' "$WORK/list.out" || fail "(f4) sa8-b2 not listed"
grep -q '^sa[0-9]* ' "$WORK/list.out" && fail "(f4) a native regime is still listed"
grep -q 'out-of-range SA density (sa_bit=40)' "$WORK/sabit.err" || fail "(f4) expected a warning, got: $(cat "$WORK/sabit.err")"

echo "# (g) cp_occ is short-read/paired-end only: --long, --hic and -x lr refuse it, -5 alone does not"
for flags in "-x sr --long" "-x sr --hic" "-x lr"; do
	if "$MINIBWA" map -a $flags --index-regime sa8-b2 "$ok" "$R1" > /dev/null 2>&1; then fail "(g) '$flags' accepted sa8-b2"; fi
done
"$MINIBWA" map -a -x sr -5 --index-regime sa8-b2 "$ok" "$R1" "$R2" > /dev/null 2>&1 || fail "(g) '-5' alone rejected sa8-b2"
# --chain-only adds -P internally, but -5 with it is not Hi-C; an explicit -5 -P still is
"$MINIBWA" map -x sr -5 --chain-only --index-regime sa8-b2 "$ok" "$R1" "$R2" > /dev/null 2>&1 || fail "(g) '-5 --chain-only' rejected sa8-b2"
if "$MINIBWA" map -a -x sr -5 -P --index-regime sa8-b2 "$ok" "$R1" > /dev/null 2>&1; then fail "(g) '-5 -P' accepted sa8-b2"; fi

echo "# (h) the cp_occ RAM estimate charges the reference at ~2x .pac when no .l2b exists, not 5x"
est="$WORK/est"; mkdir -p "$est"
for ext in bwt.2bit.64 amb ann; do cp "$ok.$ext" "$est/ref.$ext"; done
dd if=/dev/zero of="$est/ref.pac" bs=1 count=0 seek=1073741824 2>/dev/null # sparse 1 GiB: discovery only stats it
gb="$(est_gb "$est/ref" "(h) no .l2b")" || exit 1
# --list-regimes prints GiB: 2 x 1 GiB + the 2.5 GiB margin = 4.5; the old 1x + 4x charge gave 7.5
awk -v g="$gb" 'BEGIN{exit !(g > 4.4 && g < 4.6)}' || fail "(h) expected a ~4.5 GiB estimate, got '$gb'"
# Keep short metadata distinct from a complete header with only wrong magic.
for kind in short-header bad-magic; do
    if [ "$kind" = short-header ]; then
        printf 'XXXX' > "$est/ref.l2b"
    else
        cp "$ok.l2b" "$est/ref.l2b"
        printf 'XXXX' | dd of="$est/ref.l2b" bs=1 count=4 conv=notrunc 2>/dev/null
    fi
    gb="$(est_gb "$est/ref" "(h) $kind .l2b")" || exit 1
    awk -v g="$gb" 'BEGIN{exit !(g > 4.4 && g < 4.6)}' || fail "(h) $kind .l2b: expected a ~4.5 GiB estimate, got '$gb'"
done

# The actual loader rejects inconsistent packed counts before allocating the
# packed reference; discovery must therefore charge its reconstruction path.
# Huge counts here are discovery-only; bounded actual-load cases live in b2-reference.
cp "$ok.l2b" "$est/ref.l2b"
gb="$(est_gb "$est/ref" "(h) valid .l2b")" || exit 1
awk -v g="$gb" 'BEGIN{exit !(g > 2.4 && g < 2.6)}' || fail "(h) valid .l2b: expected a ~2.5 GiB estimate, got '$gb'"
for kind in zero huge; do
    cp "$ok.l2b" "$est/ref.l2b"
    if [ "$kind" = zero ]; then
        printf '\000\000\000\000\000\000\000\000'
    else
        printf '\377\377\377\377\377\377\377\377'
    fi | dd of="$est/ref.l2b" bs=1 seek=56 count=8 conv=notrunc 2>/dev/null
    gb="$(est_gb "$est/ref" "(h) $kind n_pac")" || exit 1
    awk -v g="$gb" 'BEGIN{exit !(g > 4.4 && g < 4.6)}' || fail "(h) $kind n_pac: expected a ~4.5 GiB estimate, got '$gb'"
done

# l2b_load also refuses string tables that its contigs do not consume exactly:
# here one extra NUL is stored after the comment table and counted in len_comm.
cp "$ok.l2b" "$est/ref.l2b"
len_comm=$(od -A n -t u8 -j 48 -N 8 "$est/ref.l2b" | tr -d ' ')
printf "$(awk -v v=$((len_comm + 1)) 'BEGIN{for(i=0;i<8;i++){printf "\\%03o", v%256; v=int(v/256)}}')" |
	dd of="$est/ref.l2b" bs=1 seek=48 count=8 conv=notrunc 2>/dev/null
printf '\000' >> "$est/ref.l2b"
gb="$(est_gb "$est/ref" "(h) extra string-table NUL")" || exit 1
awk -v g="$gb" 'BEGIN{exit !(g > 4.4 && g < 4.6)}' || fail "(h) extra string-table NUL: expected a ~4.5 GiB estimate, got '$gb'"
cp "$est/ref.l2b" "$ok.l2b.bad"; mv "$ok.l2b" "$ok.l2b.good"; mv "$ok.l2b.bad" "$ok.l2b"
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$ok" "$R1" "$R2" > "$WORK/strtab.sam" 2>/dev/null || fail "(h) extra string-table NUL: map did not fall back to reconstruction"
mv "$ok.l2b.good" "$ok.l2b"
strip_pg "$WORK/strtab.sam" | cmp -s "$WORK/sr.nopg" - || fail "(h) extra string-table NUL: reconstruction changed the SAM"

echo "# (i) a named cp_occ regime requires a non-adaptive short-read mode: adaptive is refused before mapping, -x sr and --adap=no run"
for flags in "" "-x adap" "-x sr --adap=yes"; do
	if "$MINIBWA" map -a $flags --index-regime sa8-b2 "$ok" "$R1" "$R2" > "$WORK/adap.sam" 2> "$WORK/adap.err"; then
		fail "(i) '${flags:-no -x}' accepted sa8-b2"
	fi
	grep -q 'requires a non-adaptive short-read mode' "$WORK/adap.err" || fail "(i) '${flags:-no -x}': expected the -x sr error, got: $(cat "$WORK/adap.err")"
	[ "$(records "$WORK/adap.sam")" = 0 ] || fail "(i) '${flags:-no -x}': wrote alignments before refusing"
done
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$ok" "$R1" "$R2" > "$WORK/sr-b2.sam" 2>/dev/null || fail "(i) '-x sr' rejected sa8-b2"
[ "$(records "$WORK/sr-b2.sam")" -gt 0 ] || fail "(i) '-x sr' with sa8-b2 wrote no records"
# eligibility follows the effective mode, not the preset name
"$MINIBWA" map -a --adap=no --index-regime sa8-b2 "$ok" "$R1" "$R2" > "$WORK/noadap-b2.sam" 2>/dev/null || fail "(i) '--adap=no' rejected sa8-b2"
[ "$(records "$WORK/noadap-b2.sam")" -gt 0 ] || fail "(i) '--adap=no' with sa8-b2 wrote no records"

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
discover "$many" "(l)"; out="$(cat "$WORK/list.out")"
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
discover "$long" "(m)"
grep -q '^sa8-b2 ' "$WORK/list.out" || fail "(m) sa8-b2 missing for a ${#long}-byte prefix"
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$long" "$R1" "$R2" > "$WORK/long.sam" 2>/dev/null || fail "(m) named sa8-b2 failed for a ${#long}-byte prefix"
strip_pg "$WORK/long.sam" > "$WORK/long.nopg"
cmp -s "$WORK/sr.nopg" "$WORK/long.nopg" || fail "(m) a long prefix changed the SAM"

echo "PASS"
