#!/bin/sh
# Check that reading the first batch while the index loads, and starting single-end input with small batches, changes
# neither the output nor how bad input is reported. One thread (no read-ahead) gives the reference: with one
# big batch for long reads, and with the same -K for pairs. If MB_STOCK is set, its paired output is another.
# Usage: test/early-batch.sh   (from the root of a built checkout)
set -eu
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
fail() { echo "FAIL: $1" >&2; exit 1; }
gzip -dc test/chrM-human.fa.gz > "$d/ref.fa"
# Integer-only Lehmer generator, so every awk makes the same reads. The insert size grows along the pairs, and
# one in 20 is 500 bases longer than its neighbours, so a different first batch changes which pairs are proper. Names end in /<digit>/<mate>, and they have a comment.
awk -v D="$d" 'function rnd(n) { seed = (seed * 16807) % 2147483647; return seed % n }
	function mut(s, d,  i, o) { o = ""; for (i = 1; i <= length(s); i += d) o = o substr(s, i, rnd(d)) b[1 + rnd(4)] substr(s, i + d / 2, d / 2); return o }
	function rc(s,  i, o) { o = ""; for (i = length(s); i > 0; --i) o = o c[substr(s, i, 1)]; return o }
	function fq(n, s,  q) { q = s; gsub(/./, "I", q); return "@p" int(r / 10) "/" r % 10 "/" n " XC:Z:c" r "\n" s "\n+\n" q }
	/^>/ { next } { g = g toupper($0) }
	END {
		seed = 7; c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"; c["N"] = "N"; split("A C G T", b, " ")
		for (r = 1; r <= 300; ++r) { L = 200 + rnd(6000); print ">l" r "\n" mut(substr(g, 1 + rnd(length(g) - L), L), 40) > (D "/lr.fa") }
		for (r = 1; r <= 3000; ++r) {
			p = 1 + rnd(length(g) - 1700); s = substr(g, p, 200 + int(r / 4) + rnd(50) + (r % 20 == 0 ? 500 : 0))
			x = fq(1, mut(substr(s, 1, 150), 50)); y = fq(2, rc(substr(s, length(s) - 149)))
			print x > (D "/r1.fq"); print y > (D "/r2.fq"); print x "\n" y > (D "/il.fq"); if (r <= 2000) print y > (D "/r2s.fq")
		}
	}' "$d/ref.fa"
./minibwa index "$d/ref.fa" "$d/ref" 2> "$d/log" || { cat "$d/log" >&2; fail index; }
run() { ${mb:-./minibwa} map "$@" 2> "$d/err" > "$d/out" || { cat "$d/err" >&2; fail "map $*"; }; grep -v '^@PG' "$d/out" || true; }
batches() { sed -n 's/.*mapped \([0-9]*\) bp in .*/\1/p' "$d/err" | tr '\n' ' '; } # sizes of the batches of the last run

for f in "" -f; do
	run -x lr -t 1 $f "$d/ref" "$d/lr.fa" > "$d/want"
	[ "$(grep -vc '^@' "$d/want")" -ge 300 ] || fail "too few long-read records"
	for K in 1 100k 500M; do for t in 1 4; do
		run -x lr -t $t -K $K $f "$d/ref" "$d/lr.fa" > "$d/got"
		cmp -s "$d/want" "$d/got" || fail "-t $t -K $K $f changed the long-read output"
	done; done
done
run -x lr -t 4 "$d/ref" - < "$d/lr.fa" > "$d/got"
run -x lr -t 1 "$d/ref" "$d/lr.fa" > "$d/want"
cmp -s "$d/want" "$d/got" || fail "reading from stdin changed the output"
# the first batches are 1/16, 1/8, 1/4 and 1/2 of -K, plus at most the end of one read
for t in 1 4; do
	run -x lr -t $t -K 400k "$d/ref" "$d/lr.fa" > /dev/null
	set -- $(batches)
	for want in 25000 50000 100000 200000 400000; do
		[ $# -gt 0 ] && [ "$1" -ge $want ] && [ "$1" -lt $((want + 7000)) ] || fail "-t $t: a batch has ${1:-no} bases; want about $want"
		shift
	done
done

# pairs: the insert size comes from each batch, so compare runs with the same -K
for in in "$d/r1.fq $d/r2.fq" "$d/il.fq" "$d/r1.fq $d/r2s.fq"; do for K in 1 200k 100M; do
	run -y -t 1 -K $K "$d/ref" $in > "$d/want"
	grep -q 'XC:Z:c7' "$d/want" || fail "no comments in the paired output"
	[ $K = 200k ] && cp "$d/want" "$d/200k"
	[ $K = 100M ] && cmp -s "$d/want" "$d/200k" && fail "-K has no effect on these pairs, so this test can't find a wrong batch"
	for t in 2 4; do
		run -y -t $t -K $K "$d/ref" $in > "$d/got"
		cmp -s "$d/want" "$d/got" || fail "-t $t -K $K changed the output for $in"
		set -- $(batches)
		[ $K != 200k ] || [ $1 -ge 200000 ] || fail "-t $t -K $K: the first batch of pairs has only $1 bases"
	done
	case "$in" in *r2s.fq) grep -q 'different number of records' "$d/err" || fail "-K $K: no warning about files of different lengths";; esac
	if [ -n "${MB_STOCK:-}" ]; then
		mb=$MB_STOCK; run -y -t 4 -K $K "$d/ref" $in > "$d/want"; mb=
		cmp -s "$d/want" "$d/got" || fail "-K $K: the output for $in differs from stock"
	fi
done; done

# a malformed record that falls at the start of a batch must not end the input
awk 'NR <= 400 { if (NR == 44) $0 = "II"; print }' "$d/r2.fq" > "$d/mal.fq" # the 11th of 100 reads has a short quality
run -x lr -t 1 -K 100M "$d/ref" "$d/mal.fq" > "$d/want" # in one batch
[ "$(grep -vc '^@' "$d/want")" -ge 98 ] || fail "reads lost after a malformed record in the middle of a batch"
for t in 1 4; do for K in 1 24k 100k; do # with 24k, the first batch has 10 reads
	run -x lr -t $t -K $K "$d/ref" "$d/mal.fq" > "$d/got"
	cmp -s "$d/want" "$d/got" || fail "-t $t -K $K: reads lost after a malformed record"
done; done
# two in a row, at the start of single-end and interleaved input; their quality is too long, so no other record is affected
awk 'NR <= 800 { if (NR == 4 || NR == 8) $0 = $0 "II"; print }' "$d/il.fq" > "$d/mal2.fq"
for t in 1 4; do for x in lr adap; do
	run -x $x -t $t "$d/ref" "$d/mal2.fq" > "$d/got"
	[ "$(grep -v '^@' "$d/got" | awk '$2 < 256' | wc -l)" -eq 198 ] || fail "-x $x -t $t: reads lost after two malformed records"
done; done

# errors are reported as without read-ahead: one in the index first, then a missing read file, then the output file
: > "$d/empty.fa"
./minibwa map -t 4 "$d/ref" "$d/empty.fa" > "$d/out" 2> "$d/err" || fail "empty input"
for t in 1 4; do
	if ./minibwa map -t $t -o "$d/none/out" "$d/ref" "$d/r1.fq" "$d/none.fq" 2> "$d/err"; then fail "-t $t: a missing file was accepted"; fi
	grep -q "failed to open file '$d/none.fq'" "$d/err" || { cat "$d/err" >&2; fail "-t $t: the missing file is not named"; }
	# a missing index aborts; a subshell keeps the shell's own message about that out of the log. mem looks for it only
	# after it has started to read.
	for cmd in map mem; do
		if (ulimit -c 0; ./minibwa $cmd -t $t "$d/noref" "$d/none.fq"; exit $?) > "$d/out" 2> "$d/err"; then fail "$cmd -t $t: a missing index was accepted"; fi
		grep -q 'index not found\|failed to load the index' "$d/err" || { cat "$d/err" >&2; fail "$cmd -t $t: the missing index is not reported"; }
		if grep -q "failed to open file" "$d/err"; then fail "$cmd -t $t: the missing read file was reported before the missing index"; fi
	done
done
# an output error is reported at once, even if no reads have arrived: here, one from opening the file, and one from writing
# a header that is larger than the file may be
mkfifo "$d/idle"
exec 3<> "$d/idle"
ended() { i=0; while kill -0 $pid 2> /dev/null; do i=$((i + 1)); [ $i -le 30 ] || return 1; sleep 1; done; } # wait for $pid to end
no_wait() { # <message> <command...>
	msg=$1; shift
	"$@" < "$d/idle" > /dev/null 2> "$d/err" & pid=$!
	ended || { kill $pid; fail "still waiting for reads after: $msg"; }
	rc=0; wait $pid || rc=$?
	[ $rc -eq 1 ] || fail "exit $rc, not 1, after: $msg"
	grep -q "$msg" "$d/err" || { cat "$d/err" >&2; fail "not reported: $msg"; }
}
no_wait "failed to open output file" ./minibwa map -t 4 -o "$d/none/out" "$d/ref" -
awk 'BEGIN { for (i = 0; i < 2000; ++i) print "@CO\tline " i }' > "$d/hdr"
no_wait "failed to write output file" sh -c 'trap "" XFSZ; ulimit -f 1; exec "$@"' sh ./minibwa map -t 4 -H "$d/hdr" -o "$d/lim.sam" "$d/ref" -
exec 3>&-
# the reads are read while the index loads: here, all of them before the index has arrived
mkfifo "$d/late.mbw" "$d/late.l2b" "$d/reads"
exec 3<> "$d/late.mbw" 4<> "$d/late.l2b"
./minibwa mem -t 4 "$d/late" "$d/reads" > /dev/null 2> "$d/err" & mb_pid=$!
cat "$d/r1.fq" > "$d/reads" & pid=$!
rc=0; ended || rc=1
kill $mb_pid 2> /dev/null || rc=2
[ $rc -ne 1 ] || kill $pid
wait $mb_pid 2> /dev/null || true
exec 3>&- 4>&-
[ $rc -eq 0 ] || { cat "$d/err" >&2; fail "the reads were not read while the index was loading"; }
echo "ok: same output for every batch size and thread count tried"
