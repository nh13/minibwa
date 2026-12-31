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
