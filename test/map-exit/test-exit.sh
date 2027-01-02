#!/bin/sh
# map and mem must exit 1 if a read file or -o can't be opened, if a gzipped read file is truncated or
# corrupt, or on write errors. They must not touch -o if a read file can't be opened.
# Usage: test-exit.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/map-exit.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
R1=$TDIR/chrM-read_1.fa.gz
R2=$TDIR/chrM-read_2.fa.gz
IDX=$TMPD/ref
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" 2> "$TMPD/err" || rc=$?
}

limited() { # a file-size limit stands in for a full disk; with SIGXFSZ ignored, write() fails
	run sh -c 'trap "" XFSZ; ulimit -f 1; exec "$@"' sh "$@"
}

missing_reads() { # <command> <read files...>
	cmd=$1; shift
	echo keep > "$TMPD/old.sam"
	run "$MINIBWA" "$cmd" -o "$TMPD/old.sam" "$IDX" "$@"
	[ $rc -eq 1 ] || fail "$cmd: exit $rc on missing reads, expected 1"
	[ "$(cat "$TMPD/old.sam")" = keep ] || fail "$cmd: overwrote -o on missing reads"
	grep -q "none.fa" "$TMPD/err" || fail "$cmd: missing read file not named"
}

bad_reads() { # <command> <read files...>; one of them is named bad-*
	cmd=$1; shift
	run "$MINIBWA" "$cmd" "$IDX" "$@" > "$TMPD/bad.sam"
	[ $rc -eq 1 ] || fail "$cmd: exit $rc on $*, expected 1"
	grep -q "^ERROR: failed to read file: .*bad-" "$TMPD/err" || fail "$cmd: read error not reported for $*"
}

"$MINIBWA" index "$TDIR/chrM-human.fa.gz" "$IDX" > /dev/null 2>&1 || { echo "FAIL setup: minibwa index"; exit 1; }
gzip -dc "$R1" > "$TMPD/r1.fa"
head -n 8 "$TMPD/r1.fa" > "$TMPD/few.fa"
size=$(wc -c < "$R1")
head -c $((size / 2)) "$R1" > "$TMPD/bad-trunc.fa.gz"
{ head -c $((size - 8)) "$R1"; printf '\000\000\000\000\000\000\000\000'; } > "$TMPD/bad-crc.fa.gz"

# valid gzip files that a reader could take for damaged ones, or stop reading too early
head -n 40 "$TMPD/r1.fa" > "$TMPD/p1.fa"
tail -n +41 "$TMPD/r1.fa" > "$TMPD/p2.fa"
gzip -c "$TMPD/p1.fa" > "$TMPD/p1.gz"
gzip -c "$TMPD/p2.fa" > "$TMPD/p2.gz"
cat "$TMPD/p1.gz" "$TMPD/p2.gz" > "$TMPD/good-members.fa.gz"
{ cat "$R1"; head -c 1000 /dev/zero; } > "$TMPD/good-padded.fa.gz"
# a size that is a multiple of zlib's buffer: gzip stores the file name, so its length sets the size
gzip -nc "$TMPD/r1.fa" > "$TMPD/n.gz"
n=$(wc -c < "$TMPD/n.gz")
pad=$(((8192 - (n + 1) % 8192) % 8192))
{ printf '\037\213\010\010'; head -c 10 "$TMPD/n.gz" | tail -c 6; head -c $pad /dev/zero | tr '\000' x; printf '\000'; tail -c +11 "$TMPD/n.gz"; } > "$TMPD/good-8k.fa.gz"
[ $(($(wc -c < "$TMPD/good-8k.fa.gz") % 8192)) -eq 0 ] || fail "setup: good-8k.fa.gz has the wrong size"
gzip -t "$TMPD/good-8k.fa.gz" || fail "setup: good-8k.fa.gz is not valid"
# truncated in the second member: at its first byte, in its header, in its data and in its trailer
n1=$(wc -c < "$TMPD/p1.gz")
n2=$(wc -c < "$TMPD/good-members.fa.gz")
head -c $((n1 + 1)) "$TMPD/good-members.fa.gz" > "$TMPD/bad-first.fa.gz"
head -c $((n1 + 5)) "$TMPD/good-members.fa.gz" > "$TMPD/bad-head.fa.gz"
head -c $((n1 + 3000)) "$TMPD/good-members.fa.gz" > "$TMPD/bad-data.fa.gz"
head -c $((n2 - 3)) "$TMPD/good-members.fa.gz" > "$TMPD/bad-tail.fa.gz"
: > "$TMPD/empty.fa"
mkdir "$TMPD/bad-dir" # it can be opened, but read() fails

run "$MINIBWA" map "$IDX" "$TMPD/r1.fa" > "$TMPD/good.sam"
[ $rc -eq 0 ] || fail "map: exit $rc on valid $TMPD/r1.fa"
grep -v '^@PG' "$TMPD/good.sam" > "$TMPD/want.sam"
for f in "$TMPD"/good-*; do
	run "$MINIBWA" map "$IDX" "$f" > "$TMPD/good.sam"
	[ $rc -eq 0 ] || fail "map: exit $rc on valid $f"
	grep -v '^@PG' "$TMPD/good.sam" | cmp -s - "$TMPD/want.sam" || fail "map: different records for $f"
	cat "$f" | "$MINIBWA" map "$IDX" - > "$TMPD/good.sam" 2> /dev/null || fail "map: failed on valid $f from a pipe"
	grep -v '^@PG' "$TMPD/good.sam" | cmp -s - "$TMPD/want.sam" || fail "map: different records for $f from a pipe"
done
for f in "$TMPD"/bad-*; do
	bad_reads map "$f"
	grep -v '^@' "$TMPD/bad.sam" > "$TMPD/${f##*/}.rec" || true
	[ -d "$f" ] && continue
	rc=0; cat "$f" | "$MINIBWA" map "$IDX" - > /dev/null 2> "$TMPD/err" || rc=$?
	[ $rc -eq 1 ] || fail "map: exit $rc on $f from a pipe, expected 1"
	grep -q "^ERROR: failed to read file: stdin: " "$TMPD/err" || fail "map: read error not reported for $f from a pipe"
done
grep -v '^@' "$TMPD/want.sam" | cmp -s - "$TMPD/bad-tail.fa.gz.rec" || fail "map: lost records before the damage"
# the read that is cut by damaged data must not be mapped. A stored block shows where the damage is: after the first
# reads and half of the next one, there is an invalid block type.
head -n 3 "$TMPD/r1.fa" > "$TMPD/half.fa"
head -n 4 "$TMPD/r1.fa" | tail -n 1 | head -c 100 >> "$TMPD/half.fa"
n=$(wc -c < "$TMPD/half.fa")
byte() { printf "\\$(printf %o "$1")"; }
{ printf '\037\213\010\000\000\000\000\000\000\003\000'; byte $((n % 256)); byte $((n / 256)); byte $((255 - n % 256)); byte $((255 - n / 256)); cat "$TMPD/half.fa"; printf '\377\377\377\377\377\377'; } > "$TMPD/bad-data2.fa.gz"
bad_reads map "$TMPD/bad-data2.fa.gz"
[ "$(grep -v '^@' "$TMPD/bad.sam" | cut -f1 | sort -u | wc -l)" -eq 1 ] || fail "map: mapped a read that is cut by damaged data"

# input that takes many read() calls and more than one call of the parser's source
i=0; while [ $i -lt 8 ]; do cat "$TMPD/r1.fa"; i=$((i + 1)); done > "$TMPD/long.fa"
gzip -1c "$TMPD/long.fa" > "$TMPD/long.fa.gz"
n=$(grep -c '>' "$TMPD/long.fa")
for f in "$TMPD/long.fa" "$TMPD/long.fa.gz"; do
	run "$MINIBWA" map "$IDX" "$f" > "$TMPD/good.sam"
	[ $rc -eq 0 ] || fail "map: exit $rc on $f"
	grep -v '^@' "$TMPD/good.sam" > "$TMPD/a" || true
	# one primary record per read; the names repeat, so they cannot be used to count
	[ "$(awk -F'\t' 'int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0' "$TMPD/a" | wc -l)" -eq $n ] || fail "map: lost reads of $f"
	cat "$f" | "$MINIBWA" map "$IDX" - > "$TMPD/good.sam" 2> /dev/null || fail "map: failed on $f from a pipe"
	grep -v '^@' "$TMPD/good.sam" | cmp -s - "$TMPD/a" || fail "map: different records for $f from a pipe"
done
run "$MINIBWA" map "$IDX" "$TMPD/empty.fa" > /dev/null
[ $rc -eq 0 ] || fail "map: exit $rc on an empty file"

for cmd in map mem; do
	run "$MINIBWA" $cmd -o "$TMPD/$cmd.sam" "$IDX" "$R1" "$R2"
	[ $rc -eq 0 ] || fail "$cmd: exit $rc on valid input"
	grep -q '^@SQ' "$TMPD/$cmd.sam" || fail "$cmd: no header with -o"
	run "$MINIBWA" $cmd "$IDX" "$R1" "$R2" > "$TMPD/$cmd.stdout.sam"
	[ $rc -eq 0 ] || fail "$cmd: exit $rc on valid input to stdout"
	grep -v '^@PG' "$TMPD/$cmd.sam" > "$TMPD/a"
	grep -v '^@PG' "$TMPD/$cmd.stdout.sam" > "$TMPD/b"
	cmp -s "$TMPD/a" "$TMPD/b" || fail "$cmd: -o and stdout differ"
	run "$MINIBWA" $cmd "$IDX" "$TMPD/r1.fa" > /dev/null
	[ $rc -eq 0 ] || fail "$cmd: exit $rc on uncompressed reads"
	run "$MINIBWA" $cmd "$IDX" - < "$R1" > /dev/null
	[ $rc -eq 0 ] || fail "$cmd: exit $rc on reads from stdin"

	missing_reads $cmd "$TMPD/none.fa"
	missing_reads $cmd "$R1" "$TMPD/none.fa"

	bad_reads $cmd "$TMPD/bad-trunc.fa.gz"
	bad_reads $cmd "$TMPD/bad-crc.fa.gz"
	bad_reads $cmd "$R1" "$TMPD/bad-trunc.fa.gz"

	run "$MINIBWA" $cmd -o "$TMPD/no-dir/out.sam" "$IDX" "$R1"
	[ $rc -eq 1 ] || fail "$cmd: exit $rc if -o can't be opened, expected 1"
	grep -q "no-dir/out.sam" "$TMPD/err" || fail "$cmd: -o not named in the error"

	limited "$MINIBWA" $cmd -o "$TMPD/lim.sam" "$IDX" "$R1"
	[ $rc -eq 1 ] || fail "$cmd: exit $rc on a write error with -o, expected 1"
	grep -q "failed to write output file" "$TMPD/err" || fail "$cmd: write error with -o not reported"
	for reads in "$R1" "$TMPD/few.fa"; do # the second fits in the stdio buffer, so only the last flush fails
		limited "$MINIBWA" $cmd "$IDX" "$reads" > "$TMPD/lim2.sam"
		[ $rc -eq 1 ] || fail "$cmd: exit $rc on a write error on stdout, expected 1"
		grep -q "failed to write output file 'stdout'" "$TMPD/err" || fail "$cmd: write error on stdout not reported"
	done
done

[ $n_fail -eq 0 ] || exit 1
echo "ok   map-exit"
