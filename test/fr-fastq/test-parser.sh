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
# 2. Reads are no larger than kseq's 16 KiB unless a record needs more, so a
#    pipe is not waited on for more input than kseq waited for.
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

# 2000 short records (~100 KiB): every read asks for 16 KiB.
i=0; : > "$tmp/short.fq"
while [ $i -lt 2000 ]; do printf '@r%d\nACGTACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n' $i; i=$((i + 1)); done > "$tmp/short.fq"
got=$("$tmp/drv" -r "$tmp/short.fq")
if [ "$got" = "2000 16384" ]; then echo "ok   short-records-read-16k"
else echo "FAIL short-records-read-16k: got '$got' (records, largest read), expected '2000 16384'"; fail=1; fi
# One 100 kb record: reads grow with the partial record, and it still parses.
{ printf '>long\n'; i=0; while [ $i -lt 2500 ]; do printf 'ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT'; i=$((i + 1)); done; printf '\n>next\nACGT\n'; } > "$tmp/long.fa"
set -- $("$tmp/drv" -r "$tmp/long.fa")
if [ "${1:-}" = 2 ] && [ "${2:-0}" -gt 16384 ]; then echo "ok   long-record-grows-read ($2)"
else echo "FAIL long-record-grows-read: got '$*', expected 2 records and a read over 16384"; fail=1; fi

[ $fail -eq 0 ] && echo "fr-fastq parser: PASS" || exit 1
