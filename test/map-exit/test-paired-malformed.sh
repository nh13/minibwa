#!/bin/sh
# With 2+ read files, a record that the parser rejects as malformed must end the run, whichever file it is in: the reads
# before it are mapped, then the error names the file and the record, with exit status 1. Going on can put the files out
# of step, and mates would be mapped as unpaired reads.
# Usage: test-paired-malformed.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/map-malformed.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
# absolute paths, for the cd below
TMPD=$(CDPATH= cd -- "$TMPD" && pwd)
case $MINIBWA in /*) ;; */*) MINIBWA=$PWD/$MINIBWA ;; esac
why=": quality is missing or not as long as the sequence"
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # <minibwa arguments...>; sets rc, and writes the SAM without @PG to $TMPD/got
	rc=0
	"$MINIBWA" "$@" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
	grep -v '^@PG' "$TMPD/out" > "$TMPD/got" || true
}

shorten() { # <record> <in> <out>; cut the quality of a record to two bases
	awk -v n="$1" 'NR == 4 * n { $0 = "II" } { print }' "$2" > "$3"
}

lengthen() { # <record> <in> <out>; add two bases to the quality of a record, which leaves the next record intact
	awk -v n="$1" 'NR == 4 * n { $0 = $0 "II" } { print }' "$2" > "$3"
}

mapped() { # <pairs> <arguments...>; whether $TMPD/got is the output for the first pairs of the valid files
	np=$1; shift
	want=$TMPD/want.$n_files.$np.$(echo "$*" | tr -d ' ')
	if [ ! -f "$want" ]; then
		heads=
		for j in $(seq $n_files); do
			head -n $((4 * np)) "$TMPD/$j.fq" > "$TMPD/head$j.fq"
			heads="$heads head$j.fq"
		done
		(cd "$TMPD" && "$MINIBWA" "$@" ref $heads) 2> /dev/null > "$TMPD/out" || fail "setup: no output for $np pairs"
		grep -v '^@PG' "$TMPD/out" > "$want"
		[ "$(grep -vc '^@' "$want")" -ge $((n_files * np)) ] || fail "setup: too few records for $np pairs"
	fi
	cmp -s "$want" "$TMPD/got" || fail "not the output for the first $np pairs: $what"
}

errors() { # <pattern...>; whether these are the only errors, and there is no message with another cause
	[ $rc -eq 1 ] || fail "exit $rc, expected 1: $what"
	[ "$(grep -c '^ERROR' "$TMPD/err")" -eq $# ] || fail "$(grep -c '^ERROR' "$TMPD/err") errors, expected $#: $what"
	for e; do grep -q "^ERROR: failed to read file: $e\$" "$TMPD/err" || { cat "$TMPD/err"; fail "no error '$e': $what"; }; done
	if grep -q "different number\|Continue anyway" "$TMPD/err"; then fail "a warning with another cause: $what"; fi
}

gzip -dc "$TDIR/chrM-human.fa.gz" > "$TMPD/ref.fa"
"$MINIBWA" index "$TMPD/ref.fa" "$TMPD/ref" > /dev/null 2>&1 || { echo "FAIL setup: minibwa index"; exit 1; }
# 100 pairs of 2x100 bases, and a third file with reads of other names
awk -v D="$TMPD" '
	function rc(s,  i, o) { o = ""; for (i = length(s); i > 0; --i) o = o c[substr(s, i, 1)]; return o }
	function fq(n, s,  q) { q = s; gsub(/./, "I", q); return "@" n "\n" s "\n+\n" q }
	/^>/ { next } { g = g toupper($0) }
	END {
		c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"; c["N"] = "N"
		for (i = 1; i <= 100; ++i) {
			s = substr(g, 1 + i * 150, 300 + i % 7 * 10)
			print fq("r" i "/1", substr(s, 1, 100)) > (D "/1.fq")
			print fq("r" i "/2", rc(substr(s, length(s) - 99))) > (D "/2.fq")
			print fq("s" i, substr(s, 101, 100)) > (D "/3.fq")
		}
	}' "$TMPD/ref.fa"

cd "$TMPD" # so that the errors have short file names
for n in 1 50 100; do for i in 1 2; do
	shorten $n $i.fq short$n.$i.fq
	lengthen $n $i.fq long$n.$i.fq
done; done
shorten 70 1.fq short70.1.fq
lengthen 70 1.fq long70.1.fq
shorten 50 3.fq short50.3.fq
gzip -c short50.1.fq > short50.1.fq.gz
gzip -c 2.fq > 2.fq.gz

n_files=2
for t in 1 2 4; do
	for K in 1 9800 100M; do # a batch ends after each pair, just before pairs 50 and 99, or only at the end
		for x in short long; do
			for n in 1 50 100; do
				what="-t $t -K $K, $x quality in record $n"
				run map -t $t -K $K ref $x$n.1.fq 2.fq
				errors "$x$n.1.fq: malformed record $n, 'r$n/1'$why"
				[ $n -eq 1 ] || mapped $((n - 1)) map -K $K
				run map -t $t -K $K ref 1.fq $x$n.2.fq
				errors "$x$n.2.fq: malformed record $n, 'r$n/2'$why"
				[ $n -eq 1 ] && { grep -q '^@SQ' got && ! grep -q '^[^@]' got || fail "records, or no header: $what"; }
				[ $n -eq 1 ] || mapped $((n - 1)) map -K $K
				run map -t $t -K $K ref $x$n.1.fq $x$n.2.fq
				errors "$x$n.1.fq: malformed record $n, 'r$n/1'$why" "$x$n.2.fq: malformed record $n, 'r$n/2'$why"
				[ $n -eq 1 ] || mapped $((n - 1)) map -K $K
			done
			what="-t $t -K $K, $x quality in record 50 of one file and 70 of the other"
			run map -t $t -K $K ref ${x}70.1.fq ${x}50.2.fq
			errors "${x}50.2.fq: malformed record 50, 'r50/2'$why"
			mapped 49 map -K $K
		done

		what="-t $t -K $K, valid files"
		run map -t $t -K $K ref 1.fq 2.fq
		[ $rc -eq 0 ] || fail "exit $rc, expected 0: $what"
		if grep -q 'different number' err; then fail "a warning about different lengths: $what"; fi
		mapped 100 map -K $K

		# files of different lengths: a warning, once
		what="-t $t -K $K, 100 and 60 reads"
		head -n 240 2.fq > part.fq
		run map -t $t -K $K ref 1.fq part.fq
		[ $rc -eq 0 ] || fail "exit $rc, expected 0: $what"
		[ "$(grep -c 'different number of records' err)" -eq 1 ] || fail "not one warning: $what"
		mapped 60 map -K $K
	done

	what="-t $t, gzip"
	run map -t $t ref short50.1.fq.gz 2.fq.gz
	errors "short50.1.fq.gz: malformed record 50, 'r50/1'$why"
	mapped 49 map
	what="-t $t, mem"
	run mem -t $t ref 1.fq short50.2.fq
	errors "short50.2.fq: malformed record 50, 'r50/2'$why"
	mapped 49 mem
	what="-t $t, stdin"
	run map -t $t ref - 2.fq < short50.1.fq
	errors "stdin: malformed record 50, 'r50/1'$why"
	mapped 49 map
	cat short50.2.fq | "$MINIBWA" map -t $t ref 1.fq - > out 2> err && fail "exit 0: $what, from a pipe"
	grep -q "^ERROR: .*stdin: malformed record 50, 'r50/2'$why" err || fail "no error: $what, from a pipe"
	what="-t $t, the other file ends before the malformed record"
	head -n 196 2.fq > part.fq
	run map -t $t ref short50.1.fq part.fq
	errors "short50.1.fq: malformed record 50, 'r50/1'$why"
	mapped 49 map
	what="-t $t, 3 files"
	n_files=3
	run map -t $t ref 1.fq 2.fq short50.3.fq
	errors "short50.3.fq: malformed record 50, 's50'$why"
	mapped 49 map
	n_files=2
done

# other kinds of malformed records
what="FASTA reads, with a + line in one of them"
awk 'NR % 4 == 1 { print ">" substr($0, 2) } NR % 4 == 2' 1.fq > 1.fa
awk '{ print } NR == 100 { print "+"; print "III" }' 1.fa > plus.fa
run map ref plus.fa 2.fq
errors "plus.fa: malformed record 50, 'r50/1'$why"
[ "$(grep -v '^@' got | cut -f 1 | uniq | wc -l)" -eq 49 ] || fail "not 49 pairs: $what"
what="a record without a name"
awk 'NR == 197 { $0 = "@" } NR == 200 { $0 = "II" } { print }' 1.fq > noname.fq
run map ref noname.fq 2.fq
errors "noname.fq: malformed record 50$why"
mapped 49 map
what="an input that ends in the + line"
head -n 198 1.fq > plus.fq; printf '+' >> plus.fq
run map ref plus.fq 2.fq
errors "plus.fq: malformed record 50, 'r50/1'$why"
mapped 49 map

# a truncated gzip file must be reported as such, wherever the cut is
size=$(wc -c < 2.fq.gz)
i=0
while [ $i -lt 8 ]; do
	i=$((i + 1))
	what="a gzip file cut to $((size - 8 - i * 67)) bytes"
	head -c $((size - 8 - i * 67)) 2.fq.gz > cut.fq.gz
	run map -t $((1 + i % 4)) -K $((i * 1000)) ref 1.fq cut.fq.gz
	errors "cut.fq.gz: unexpected end of file"
done
what="a gzip file cut inside a quality, which leaves a malformed record at the end"
{ head -n 199 2.fq; printf IIII; } | gzip -c > whole.fq.gz
head -c $(($(wc -c < whole.fq.gz) - 8)) whole.fq.gz > cut.fq.gz
run map ref 1.fq cut.fq.gz
errors "cut.fq.gz: unexpected end of file"
mapped 49 map
# a malformed record before the cut is why the run ended
what="a malformed record in a truncated gzip file"
size=$(wc -c < short50.1.fq.gz)
head -c $((size - 100)) short50.1.fq.gz > both.fq.gz
run map ref both.fq.gz 2.fq
errors "both.fq.gz: malformed record 50, 'r50/1'$why"
mapped 49 map

# damaged gzip files: the damage is reported, also if there is a malformed record, as it may be the cause
zero_crc() { # <in.gz> <out.gz>
	head -c $(($(wc -c < "$1") - 8)) "$1" > "$2"
	printf '\000\000\000\000\000\000\000\000' >> "$2"
}
what="a gzip file with a wrong checksum"
zero_crc 2.fq.gz crc.fq.gz
run map ref 1.fq crc.fq.gz
errors "crc.fq.gz: incorrect data check"
mapped 100 map
what="a malformed record in a gzip file with a wrong checksum"
zero_crc short50.1.fq.gz both.fq.gz
run map ref both.fq.gz 2.fq
errors "both.fq.gz: malformed record 50, 'r50/1'$why (the file is also damaged: incorrect data check)"
mapped 49 map
# one flipped bit turns the newline after a quality into \v, so the quality goes on into the next line. The data are in a
# stored block, where the place of the bit is known, and the trailer is the one of the valid file.
byte() { printf "\\$(printf %o "$1")"; }
stored() { # <in> <out.gz>
	len=$(wc -c < "$1")
	{ printf '\037\213\010\000\000\000\000\000\000\003\001'; byte $((len % 256)); byte $((len / 256)); byte $((255 - len % 256)); byte $((255 - len / 256)); cat "$1"; tail -c 8 2.fq.gz; } > "$2"
}
awk 'NR == 200 { printf "%s\013", $0; next } { print }' 2.fq > flip.fq
stored 2.fq stored.fq.gz
stored flip.fq flip.fq.gz
what="a gzip file with a stored block"
run map ref 1.fq stored.fq.gz
[ $rc -eq 0 ] || fail "exit $rc, expected 0: $what"
mapped 100 map
what="a flipped bit that makes a record malformed"
run map ref 1.fq flip.fq.gz
errors "flip.fq.gz: malformed record 50, 'r50/2'$why (the file is also damaged: incorrect data check)"
mapped 49 map

[ $n_fail -eq 0 ] || exit 1
echo "ok   map-paired-malformed"
