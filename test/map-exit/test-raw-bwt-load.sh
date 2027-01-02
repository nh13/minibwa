#!/bin/sh
# raw2bwt, gensa -r and index -l must exit 1 with one error that names the file if a raw BWT can't be
# read or is not a raw BWT. gensa and index must do so if the suffix array walk shows that a BWT is
# corrupt. Valid files of every length modulo 16, the bases in a word, must still load.
# Usage: test-raw-bwt-load.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/raw-bwt.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
IN=$TMPD/in
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

prepare() { # <minibwa arguments...>
	"$MINIBWA" "$@" > /dev/null 2> "$TMPD/err" || { cat "$TMPD/err"; echo "FAIL cannot prepare the input: $*"; exit 1; }
}

rejected() { # <label> <file named in the error> <pattern in the error> <minibwa arguments...>
	label=$1; file=$2; why=$3; shift 3
	rc=0
	"$MINIBWA" "$@" > /dev/null 2> "$TMPD/err" || rc=$?
	[ $rc -eq 1 ] || fail "$label: exit $rc, expected 1"
	grep '^ERROR' "$TMPD/err" > "$TMPD/errors" || :
	[ "$(grep -c '' "$TMPD/errors")" -eq 1 ] || fail "$label: expected one error, got: $(cat "$TMPD/errors")"
	grep -F "\"$file\"" "$TMPD/errors" | grep -q "$why" || fail "$label: no error with the file name and '$why': $(cat "$TMPD/errors")"
}

bad_raw() { # <label> <file> <pattern in the error>
	rm -f "$TMPD/out"
	rejected "raw2bwt, $1" "$2" "$3" raw2bwt "$2" "$TMPD/out"
	rejected "gensa -r, $1" "$2" "$3" gensa -r "$2" "$TMPD/out"
	[ ! -e "$TMPD/out" ] || fail "$1: wrote an output file"
}

patch() { # <in> <offset> <octal byte> <out>; a copy of <in> with one byte replaced
	cp "$1" "$4"
	printf "\\$3" | dd of="$4" bs=1 seek="$2" conv=notrunc 2> /dev/null
	[ "$(wc -c < "$4")" -eq "$(wc -c < "$1")" ] && ! cmp -s "$1" "$4" || { echo "FAIL cannot prepare $4"; exit 1; }
}

same() { # <label> <expected> <file>
	cmp -s "$2" "$3" || fail "$1: ${3##*/} differs from ${2##*/}"
}

same_as_genbwt() { # <label>; $IN.raw must give the BWT and SA that genbwt built in $TMPD/expected without a raw file
	"$MINIBWA" gensa -r -u 1 "$IN.raw" "$TMPD/sa" 2> "$TMPD/err" || fail "gensa -r, $1: $(cat "$TMPD/err")"
	cmp -s "$TMPD/expected" "$TMPD/sa" || fail "gensa -r, $1: output differs from genbwt's"
	"$MINIBWA" raw2bwt "$IN.raw" "$TMPD/bwt" 2> "$TMPD/err" || fail "raw2bwt, $1: $(cat "$TMPD/err")"
	prepare gensa -u 1 "$TMPD/bwt" "$TMPD/sa"
	cmp -s "$TMPD/expected" "$TMPD/sa" || fail "raw2bwt, $1: output differs from genbwt's"
	rm -f "$TMPD/sa" "$TMPD/bwt"
}

# A raw BWT of ACGT, written by hand because genraw can hang or crash on fewer than 20 bases: the primary
# index is 1, the cumulative counts are 1 to 4, and the bases are TACG.
printf '>s\nACGT\n' > "$IN.fa"
prepare fa2bit "$IN.fa" "$IN.l2b"
prepare genbwt -1 -u 1 "$IN.l2b" "$TMPD/expected"
{ for i in 1 1 2 3 4; do printf "\\$i\000\000\000\000\000\000\000"; done; printf '\000\000\000\306'; } > "$IN.raw"
same_as_genbwt '4 bp'

if "$MINIBWA" genraw 2>&1 | grep -q 'not compiled'; then # make gpl=0; the other cases need genraw or index -l
	[ $n_fail -eq 0 ] || exit 1
	echo "ok   raw-bwt-load (4 bp file only: this minibwa was built without genraw and index -l)"
	exit 0
fi

seq=ACGTTGCAAGTCCGATTACGGATCCATGCAAGTTTGACCAGTACGGATTAGCCATTGACCTGAA
make_raw() { # <length> <strands>; writes $IN.fa, $IN.l2b, $IN.raw and $TMPD/expected
	printf '>s\n%.*s\n' "$1" $seq > "$IN.fa"
	prepare fa2bit "$IN.fa" "$IN.l2b"
	if [ "$2" -eq 1 ]; then
		prepare fa2bit -p "$IN.fa" "$IN.pac"
		prepare genbwt -1 -u 1 "$IN.l2b" "$TMPD/expected"
	else
		prepare fa2bit -p -2 "$IN.fa" "$IN.pac"
		prepare genbwt -u 1 "$IN.l2b" "$TMPD/expected"
	fi
	prepare genraw "$IN.pac" "$IN.raw"
	same_as_genbwt "$1 bp, $2 strand(s)"
}

for len in 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35; do
	make_raw $len 1
done

# A wrong primary index in the valid range passes the loader, but the suffix array walk finds it. The
# right one is 15 here. With 16, the walk reaches it early and, if not stopped, again at its last step.
# With 128, the sequence length, it would also read past the end of the BWT.
make_raw 64 2
for primary in 16:020 128:200; do
	patch "$IN.raw" 0 ${primary#*:} "$TMPD/wrong"
	label="wrong primary index ${primary%:*}"
	rejected "gensa -r, $label" "$TMPD/wrong" 'is corrupt' gensa -r "$TMPD/wrong" "$TMPD/out"
	prepare raw2bwt "$TMPD/wrong" "$TMPD/wrong.mbw"
	rejected "gensa, $label" "$TMPD/wrong.mbw" 'is corrupt' gensa "$TMPD/wrong.mbw" "$TMPD/out"
	[ ! -e "$TMPD/out" ] || fail "$label: wrote an output file"
done

# index -u 4 reuses an existing .mbw and adds a suffix array to it
prepare index "$IN.fa" "$TMPD/reuse"
patch "$TMPD/reuse.mbw" 8 020 "$TMPD/wrong.mbw"
cp "$TMPD/wrong.mbw" "$TMPD/reuse.mbw"
rejected 'index -u 4, wrong primary index' "$TMPD/reuse.mbw" 'is corrupt' index -u 4 "$IN.fa" "$TMPD/reuse"
[ ! -e "$TMPD/reuse.sa.u4" ] || fail 'index -u 4, wrong primary index: wrote the suffix array file'

make_raw 48 2

# $IN.raw now has a header of 40 bytes, then 96 bases in 24 bytes
size=$(wc -c < "$IN.raw")
size=$((size))
[ $size -eq 64 ] || { echo "FAIL raw BWT of $size bytes, expected 64"; exit 1; }

bad_raw missing "$TMPD/none" 'No such file'
bad_raw directory "$TMPD" 'Is a directory'
: > "$TMPD/empty"
bad_raw empty "$TMPD/empty" 'shorter than the header'
head -c 39 "$IN.raw" > "$TMPD/short"
bad_raw 'short header' "$TMPD/short" 'shorter than the header'
head -c 40 "$IN.raw" > "$TMPD/header"
bad_raw 'header only' "$TMPD/header" 'size does not fit'
head -c $((size - 1)) "$IN.raw" > "$TMPD/trunc1"
bad_raw 'last byte missing' "$TMPD/trunc1" 'size does not fit'
head -c $((size - 4)) "$IN.raw" > "$TMPD/trunc4"
bad_raw 'last word missing' "$TMPD/trunc4" 'size does not fit'
{ cat "$IN.raw"; printf '\000\000\000\000'; } > "$TMPD/long"
bad_raw 'one word too long' "$TMPD/long" 'size does not fit'
head -c 1000 "$0" > "$TMPD/junk"
bad_raw junk "$TMPD/junk" 'size does not fit'
head -c 40 /dev/zero > "$TMPD/zero"
bad_raw 'sequence length 0' "$TMPD/zero" 'primary index'
# without data: the size computed from this length wraps around to 0
{ head -c 32 "$IN.raw"; printf '\377\377\377\377\377\377\377\377'; } > "$TMPD/huge"
bad_raw 'huge length' "$TMPD/huge" 'size does not fit'
patch "$IN.raw" 0 000 "$TMPD/primary0"
bad_raw 'primary index 0' "$TMPD/primary0" 'primary index'
patch "$IN.raw" 0 141 "$TMPD/primary97"
bad_raw 'primary index past the end' "$TMPD/primary97" 'primary index'
for offset in 8 16 24; do # the fourth count is the sequence length
	patch "$IN.raw" $offset 377 "$TMPD/count$offset"
	bad_raw "wrong base count at $offset" "$TMPD/count$offset" 'base counts'
done

# The shell keeps the FIFO open for reading and writing. So no open waits for the other end, also if
# opening /dev/stdin opens the FIFO again, as on Linux.
mkfifo "$TMPD/fifo"
exec 3<> "$TMPD/fifo"
cat "$IN.raw" >&3
rejected 'raw2bwt, pipe' /dev/stdin 'Illegal seek' raw2bwt /dev/stdin "$TMPD/out" < "$TMPD/fifo"
exec 3>&-

prepare index -l -u 1 "$IN.fa" "$TMPD/low"
same 'index -l' "$TMPD/expected" "$TMPD/low.mbw"
same 'index -l' "$IN.l2b" "$TMPD/low.l2b"
prepare index --meth -u 1 "$IN.fa" "$TMPD/meth"
prepare index -l --meth -u 1 "$IN.fa" "$TMPD/low-meth"
for ext in l2b mbw meth.mbw; do
	same 'index -l --meth' "$TMPD/meth.$ext" "$TMPD/low-meth.$ext"
done

# index -l reads back the file it has just written. With a link to /dev/null, the write works but the
# file reads as empty.
ln -s /dev/null "$TMPD/null.mbw"
rejected 'index -l' "$TMPD/null.mbw" 'shorter than the header' index -l "$IN.fa" "$TMPD/null"
ln -s /dev/null "$TMPD/null2.meth.mbw"
rejected 'index -l --meth' "$TMPD/null2.meth.mbw" 'shorter than the header' index -l --meth "$IN.fa" "$TMPD/null2"

[ $n_fail -eq 0 ] || exit 1
echo "ok   raw-bwt-load"
