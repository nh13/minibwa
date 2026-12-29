#!/bin/sh
# fr_fastq parser checks, on a driver built from fr_fastq.c alone.
#
#   sh test/fr-fastq/test-parser.sh [minibwa-dir]
#
# 1. No copy into scratch storage that does not exist yet. A blank first
#    quality line is a zero-length field that the parser promotes to scratch
#    storage when a second line follows. On a fresh parser that storage is
#    still NULL, and memcpy with a NULL destination is undefined even for zero
#    bytes. The driver compiles fr_fastq.c with a memcpy that aborts on a NULL
#    pointer, so that copy fails the test; the parsed records must also be the
#    ones kseq returns.
# 2. A record longer than the initial 1 MiB buffer still parses, with its
#    sequence intact.
set -eu
dir=${1:-.}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/fr-fastq-test.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
CC=${CC:-cc}
if ! $CC -g -O1 -o "$tmp/drv" "$dir/test/fr-fastq/fr-fastq-driver.c" 2> "$tmp/cc.err"; then
	echo "FAIL: cannot build the driver"; cat "$tmp/cc.err"; exit 1
fi
fail=0
# check NAME INPUT EXPECTED: the driver parses INPUT (printf format) without
# aborting or writing to stderr, and prints EXPECTED
check() {
	printf "$2" > "$tmp/in.fq"
	if ! "$tmp/drv" "$tmp/in.fq" > "$tmp/out.txt" 2> "$tmp/err.txt" || [ -s "$tmp/err.txt" ]; then
		echo "FAIL $1: driver aborted"; cat "$tmp/err.txt"; fail=1
	elif [ "$(cat "$tmp/out.txt")" != "$(printf "$3")" ]; then
		echo "FAIL $1: got '$(cat "$tmp/out.txt")', expected '$(printf "$3")'"; fail=1
	else
		echo "ok   $1"
	fi
}
# kseq: seq "A", qual lines "" then "!" accumulate to "!"
check blank-qual-line '@r\nA\n+\n\n!\n' '1 r A !'
check two-blank-qual-lines '@r\nA\n+\n\n\n!\n' '1 r A !'
# kseq strips a trailing '\r' only from a field longer than one byte, so a lone
# '\r' sequence line stays in the field
check cr-seq-line '@r\n\r\nC\n+\n!!\n' '1 r \rC !!'

# One 1.2 Mb record: the buffer grows past its initial 1 MiB, and both records parse.
{ printf '>long\n'; i=0; while [ $i -lt 30000 ]; do printf 'ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT'; i=$((i + 1)); done; printf '\n>next\nACGT\n'; } > "$tmp/long.fa"
# Check both records' content, not just the count: a growth bug that truncates
# or corrupts the long sequence must fail.
if ! "$tmp/drv" "$tmp/long.fa" > "$tmp/long.out" 2> "$tmp/long.err" || [ -s "$tmp/long.err" ]; then
	echo "FAIL long-record: driver aborted"; cat "$tmp/long.err"; fail=1
elif awk 'NR == 1 { ok1 = ($1 == 1 && $2 == "long" && length($3) == 1200000 && $3 ~ /^(ACGT)+$/) }
          NR == 2 { ok2 = ($1 == 1 && $2 == "next" && $3 == "ACGT") }
          END { exit !(NR == 2 && ok1 && ok2) }' "$tmp/long.out"; then
	echo "ok   long-record"
else echo "FAIL long-record: unexpected records"; cut -c1-80 "$tmp/long.out"; fail=1; fi

[ $fail -eq 0 ] && echo "fr-fastq parser: PASS" || exit 1
