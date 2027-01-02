#!/bin/sh
# index, genbwt, raw2bwt, gensa and genraw must exit 1 with one error, which names the file and gives the
# reason, if a BWT or SA file can't be opened for writing.
# Usage: test-bwt-open.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/bwt-open.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
FA=$TDIR/chrM-human.fa.gz
IN=$TMPD/in
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

blocked() { # <file> <minibwa arguments...>; a directory in the way of <file> can't be opened for writing, even by root
	file=$1; shift
	mkdir -p "$file"
	rc=0
	"$MINIBWA" "$@" 2> "$TMPD/err" || rc=$?
	rmdir "$file"
	name="$*, ${file##*/}"
	[ $rc -eq 1 ] || fail "$name: exit $rc, expected 1"
	# the errors from bwtgen.c do not start with ERROR
	grep -E '^ERROR|[Cc]annot open|Is a directory' "$TMPD/err" > "$TMPD/errors" || :
	[ "$(grep -c '' "$TMPD/errors")" -eq 1 ] || fail "$name: expected one error message, got: $(cat "$TMPD/errors")"
	grep -F -e "\"$file\"" -e " $file " "$TMPD/errors" | grep -q 'Is a directory' || fail "$name: no error with the file name and the reason"
}

prepare() { # <minibwa arguments...>
	"$MINIBWA" "$@" 2> "$TMPD/err" || { cat "$TMPD/err"; echo "FAIL cannot prepare the input: $1"; exit 1; }
}

prepare index "$FA" "$IN"
prepare fa2bit -p -2 "$FA" "$IN.pac"
gpl=1
if ! "$MINIBWA" genraw "$IN.pac" "$IN.raw" 2> "$TMPD/err"; then
	grep -q 'genraw not compiled' "$TMPD/err" || { cat "$TMPD/err"; echo "FAIL cannot prepare the input: genraw"; exit 1; }
	gpl=0
	echo "skipped: index -l, genraw, raw2bwt and gensa -r, as this minibwa was built with gpl=0"
fi

blocked "$TMPD/plain.mbw" index "$FA" "$TMPD/plain"
blocked "$TMPD/meth.mbw" index --meth "$FA" "$TMPD/meth"
blocked "$TMPD/meth.meth.mbw" index --meth "$FA" "$TMPD/meth"
blocked "$IN.sa.u4" index -u 4 "$FA" "$IN" # adds a sidecar to an existing index

blocked "$TMPD/out" genbwt "$IN.l2b" "$TMPD/out"
blocked "$TMPD/out" gensa "$IN.mbw" "$TMPD/out"

if [ $gpl -eq 1 ]; then
	blocked "$TMPD/out" raw2bwt "$IN.raw" "$TMPD/out"
	blocked "$TMPD/out" gensa -r "$IN.raw" "$TMPD/out"
	# In these three, bwtgen.c opens the file first and reports the error, so mb_bwt_save() is not reached.
	blocked "$TMPD/low.mbw" index -l "$FA" "$TMPD/low"
	blocked "$TMPD/low.meth.mbw" index -l --meth "$FA" "$TMPD/low"
	blocked "$TMPD/out" genraw "$IN.pac" "$TMPD/out"
fi

[ $n_fail -eq 0 ] || exit 1
echo "ok   bwt-open"
