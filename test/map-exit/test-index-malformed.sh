#!/bin/sh
# index and fa2bit must exit 1 and name the file and the record if a record of the reference is malformed, and must then
# leave the files at the output prefix alone. Other references, however unusual, must still give the same index as before.
# MB_STOCK or BASELINE names a stock minibwa to compare the output of fa2bit with as well.
# Usage: test-index-malformed.sh [minibwa]
set -eu
STOCK=${MB_STOCK:-${BASELINE:-}}
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/index-malformed.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
}

same_dir() { diff -r "$1" "$2" > /dev/null; } # the same files with the same content

mkdir "$TMPD/good" "$TMPD/own" "$TMPD/bad" "$TMPD/want"

# These hold the same contigs as plain.fa, and must give the same index.
S1=ACGTTGCAACGGTCATTACG S2=TTGACCATGNNNGATTACAG S3=acgtRYKMCAgtcaCCATGA
Q1='@III+III>IIIIIIIIIII' Q2='+III@III>IIIIIIIIIII' Q3='>III@III+IIIIIIIIIII' # quality may start with any header character
printf ">c1 a comment\n$S1\n>c2\n$S2\n>empty\n>c3\n$S3\n" > "$TMPD/good/plain.fa"
printf ">c1 a comment\n$S1\n>c2\n$S2\n>empty\n>c3\n$S3" > "$TMPD/good/no-newline.fa"
printf ">c1 a comment\r\n$S1\r\n>c2\r\n$S2\r\n>empty\r\n>c3\r\n$S3\r\n" > "$TMPD/good/crlf.fa"
printf "\n\n>c1 a comment\n\n$S1\n\n>c2\n$S2\n\n\n>empty\n\n>c3\n$S3\n\n" > "$TMPD/good/blank-lines.fa"
sed 's/^\([A-Za-z]\{7\}\)\([A-Za-z]\{7\}\)/\1_\2_/' "$TMPD/good/plain.fa" | tr _ '\n' > "$TMPD/good/wrapped.fa"
printf "@c1 a comment\n$S1\n+\n$Q1\n@c2\n$S2\n+c2\n$Q2\n@empty\n\n+\n\n@c3\n$S3\n+\n$Q3\n" > "$TMPD/good/reads.fq"
printf "@c1 a comment\n$S1\n+\n$Q1\n@c2\n$S2\n+c2\n$Q2\n@empty\n\n+\n\n@c3\n$S3\n+\n$Q3" > "$TMPD/good/no-newline.fq"
printf "@c1 a comment\r\n$S1\r\n+\r\n$Q1\r\n@c2\r\n$S2\r\n+\r\n$Q2\r\n>empty\r\n@c3\r\n$S3\r\n+\r\n$Q3\r\n" > "$TMPD/good/crlf.fq"
printf "@c1 a comment\n${S1%TTACG}\nTTACG\n+\n@III+III>I\n+IIIIIIIII\n\n@c2\n$S2\n+\n$Q2\n>empty\n>c3\n$S3\n" > "$TMPD/good/mixed.fq"
# Not valid, but not reported: text before the first header and after a FASTQ record is skipped. l2bit.h lists these cases.
printf "\357\273\277; a comment\n$S3\n" | cat - "$TMPD/good/plain.fa" > "$TMPD/good/text-before.fa"
printf "@c1 a comment\n$S1\n+\n$Q1\n$S3\nIIII\n@c2\n$S2\n+\n$Q2\n$S3\n>empty\n@c3\n$S3\n+\n$Q3\n$S1\n" > "$TMPD/good/text-after.fq"

run "$MINIBWA" index "$TMPD/good/plain.fa" "$TMPD/want/ref"
[ $rc -eq 0 ] && [ -s "$TMPD/want/ref.mbw" ] || fail "index: exit $rc on plain.fa"
for f in "$TMPD"/good/*; do
	for cmd in index fa2bit; do
		if [ $cmd = index ]; then to=ref; else to=ref.l2b; fi
		for from in file stdin; do
			rm -rf "$TMPD/got"; mkdir "$TMPD/got"
			if [ $from = file ]; then run "$MINIBWA" $cmd "$f" "$TMPD/got/$to"
			else run "$MINIBWA" $cmd - "$TMPD/got/$to" < "$f"; fi
			[ $rc -eq 0 ] || fail "$cmd: exit $rc on ${f##*/} from $from"
			if [ $cmd = fa2bit ]; then cmp "$TMPD/got/ref.l2b" "$TMPD/want/ref.l2b"
			else same_dir "$TMPD/got" "$TMPD/want"; fi || fail "$cmd: different output for ${f##*/} from $from"
		done
	done
	if [ -n "$STOCK" ]; then
		"$STOCK" fa2bit "$f" "$TMPD/stock.l2b" 2> /dev/null && cmp "$TMPD/stock.l2b" "$TMPD/want/ref.l2b" || fail "stock fa2bit: failed or different output for ${f##*/}"
	fi
done

# These hold other contigs. Each must give the same output as the plain FASTA that is written here as its third argument.
own() { # <file name> <printf format> <printf format of the FASTA> [no-stock]
	printf "$2" > "$TMPD/own/$1"
	printf "$3" > "$TMPD/own.fa"
	run "$MINIBWA" fa2bit "$TMPD/own.fa" "$TMPD/own.l2b"
	[ $rc -eq 0 ] || fail "fa2bit: exit $rc on the FASTA for $1"
	run "$MINIBWA" fa2bit "$TMPD/own/$1" "$TMPD/got.l2b"
	[ $rc -eq 0 ] && cmp "$TMPD/got.l2b" "$TMPD/own.l2b" || fail "fa2bit: exit $rc or different output for $1"
	run "$MINIBWA" fa2bit - "$TMPD/got.l2b" < "$TMPD/own/$1"
	[ $rc -eq 0 ] && cmp "$TMPD/got.l2b" "$TMPD/own.l2b" || fail "fa2bit: exit $rc or different output for $1 from stdin"
	if [ -n "$STOCK" ] && [ "${4:-}" != no-stock ]; then
		"$STOCK" fa2bit "$TMPD/own/$1" "$TMPD/stock.l2b" 2> /dev/null && cmp "$TMPD/stock.l2b" "$TMPD/own.l2b" || fail "stock fa2bit: failed or different output for $1"
	fi
}
# a '+' within a line is an unknown, soft-masked base, and a '@' line starts a record
own other.fa ">c1\nACGT+ACGTACGT\n@c2\nACGTACGT\n>c3 +\nACGTACGT\n" ">c1\nACGTnACGTACGT\n>c2\nACGTACGT\n>c3 +\nACGTACGT\n"
# The FASTA parser's buffer (kseq.h) holds 16384 bytes. The first record fills it exactly, so that the search for the next
# header starts with an empty buffer.
LONG=$(head -c 16335 /dev/zero | tr '\000' x)
own refill.fq "@c1 $LONG\n$S1\n+\n$Q1\n@c2\n$S2\n+\n$Q2\n" ">c1 $LONG\n$S1\n>c2\n$S2\n"
[ $(head -n 4 "$TMPD/own/refill.fq" | wc -c) -eq 16384 ] || fail "setup: the first record of refill.fq has the wrong size"
# The parser takes the CR of an empty CRLF line for an unknown, soft-masked base. Without the empty sequence line, the
# record is malformed; see crlf-no-seq.fq below. Stock doesn't record an unknown base at the end of a contig.
own crlf-empty.fq "@c1\r\n$S1\r\n+\r\n$Q1\r\n@empty\r\n\r\n+\r\n\r\n@c3\r\n$S3\r\n+\r\n$Q3\r\n" ">c1\n$S1\n>empty\nn\n>c3\n$S3\n" no-stock

bad() { # <file name> <expected record and reason> <printf format>
	printf "$3" > "$TMPD/bad/$1"
	echo "malformed record $2" > "$TMPD/$1.want"
}
QUAL="quality is missing or not as long as the sequence"
PLUS="'+' line in a FASTA record"
bad short.fq "2, 'c2': $QUAL" "@c1\n$S1\n+\n$Q1\n@c2\n$S2\n+\nIII\n@c3\n$S3\n+\n$Q3\n"
bad long.fq "2, 'c2': $QUAL" "@c1\n$S1\n+\n$Q1\n@c2\n$S2\n+\n${Q2}I\n@c3\n$S3\n+\n$Q3\n"
bad crlf.fq "2, 'c2': $QUAL" "@c1\r\n$S1\r\n+\r\n$Q1\r\n@c2\r\n$S2\r\n+\r\nIII\r\n@c3\r\n$S3\r\n+\r\n$Q3\r\n"
bad crlf-no-seq.fq "2, 'empty': $QUAL" "@c1\r\n$S1\r\n+\r\n$Q1\r\n@empty\r\n+\r\n\r\n@c3\r\n$S3\r\n+\r\n$Q3\r\n"
bad first.fq "1, 'c1': $QUAL" "@c1 a comment\n$S1\n+\nIII\n@c2\n$S2\n+\n$Q2\n"
bad last.fq "2, 'c2': $QUAL" "@c1\n$S1\n+\n$Q1\n@c2\n$S2\n+\nIII"
bad no-qual.fq "2, 'c2': $QUAL" "@c1\n$S1\n+\n$Q1\n@c2\n$S2\n+"
bad no-qual-empty.fq "2, 'c2': $QUAL" "@c1\n$S1\n+\n$Q1\n@c2\n\n+"
bad no-name.fq "2: $QUAL" "@c1\n$S1\n+\n$Q1\n@\n$S2\n+\nIII\n"
# In a FASTA record, the lines after a '+' line are not quality, even if their length is right. Bases would be lost.
bad plus.fa "2, 'c2': $PLUS" ">c1\n$S1\n>c2\n$S2\n+\n$S1\n$S1\n$S1\n>c3\n$S3\n"
bad plus-first.fa "1, 'c1': $PLUS" ">c1\n$S1\n+\n$S1\n$S1\n>c2\n$S2\n"
bad plus-length.fa "2, 'c2': $PLUS" ">c1\n$S1\n>c2\n$S2\n+\nACG\n>c3\n$S3\n"
bad plus-base.fa "2, 'c2': $PLUS" ">c1\n$S1\n>c2\n$S2\n+${S2#?}\n$S1\n$S1\n>c3\n$S3\n"
bad plus-empty.fa "2, 'c2': $PLUS" ">c1\n$S1\n>c2\n+\n\n$S2\n>c3\n$S3\n"
bad plus-last.fa "2, 'c2': $PLUS" ">c1\n$S1\n>c2\n$S2\n+"
bad plus-after-fastq.fa "2, 'c2': $PLUS" "@c1\n$S1\n+\n$Q1\n>c2\n$S2\n+\n$Q2\n$S1\n"
# after many good records, and far from the start and the end of the file
{
	i=0; while [ $((i += 1)) -le 400 ]; do printf ">g$i\n$S1$S1$S1\n"; done
	printf ">x\n$S1\n+\n$S1\n$S2\n"
	i=0; while [ $((i += 1)) -le 400 ]; do printf ">h$i\n$S1$S1$S1\n"; done
} > "$TMPD/bad/far.fa"
echo "malformed record 401, 'x': $PLUS" > "$TMPD/far.fa.want"
gzip -nc "$TMPD/bad/far.fa" > "$TMPD/bad/far.fa.gz"
cp "$TMPD/far.fa.want" "$TMPD/far.fa.gz.want"
# if the gzip data is also damaged after the record, that is the error to report
head -c $(($(wc -c < "$TMPD/bad/far.fa.gz") - 3)) "$TMPD/bad/far.fa.gz" > "$TMPD/bad/cut.fa.gz"
echo "unexpected end of file" > "$TMPD/cut.fa.gz.want"

check_bad() { # <FASTA> <its name in the message> <what was run>; look at rc and the message
	[ $rc -eq 1 ] || fail "$3: exit $rc on ${1##*/}, expected 1"
	echo "ERROR: failed to read file: $2: $(cat "$TMPD/${1##*/}.want")" > "$TMPD/msg"
	cmp "$TMPD/err" "$TMPD/msg" > /dev/null || fail "$3: wrong message for ${1##*/}: $(head -n 1 "$TMPD/err")"
}

for f in "$TMPD"/bad/*; do
	for cmd in index fa2bit; do
		if [ $cmd = index ]; then to=ref; else to=ref.l2b; fi
		rm -rf "$TMPD/got" "$TMPD/old"; mkdir "$TMPD/got"; cp -R "$TMPD/want" "$TMPD/old"
		for out in got old; do # no files at the prefix, and an index from an earlier run
			run "$MINIBWA" $cmd "$f" "$TMPD/$out/$to"
			check_bad "$f" "$f" "$cmd"
			run "$MINIBWA" $cmd - "$TMPD/$out/$to" < "$f"
			check_bad "$f" stdin "$cmd from stdin"
		done
		[ -z "$(ls -A "$TMPD/got")" ] || fail "$cmd: left files behind for ${f##*/}"
		same_dir "$TMPD/old" "$TMPD/want" || fail "$cmd: changed the existing output for ${f##*/}"
	done
done

[ $n_fail -eq 0 ] || exit 1
echo "ok   index with malformed records"
