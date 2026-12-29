#!/bin/sh
# `-t 0` (or less) means all cores for both `index` and `genbwt` (the OpenMP convention:
# omp_get_max_threads(), which OMP_NUM_THREADS caps), and the thread count
# never changes the index.
#
#   sh test/index-threads/test-thread-count.sh [<minibwa-dir>]
#
# The count used is read from the "[M::mb_bwt_libsais] building the BWT with N
# thread(s)" log line. On a build without OpenMP, -t is ignored and this skips.
set -eu

REPO="${1:-.}"
MB="$REPO/minibwa"
FA="$REPO/test/chrM-human.fa.gz"
[ -x "$MB" ] || { echo "FAIL: '$MB' not found (run make first)"; exit 1; }
[ -f "$FA" ] || { echo "FAIL: '$FA' not found"; exit 1; }
# A binary that cannot run (e.g. a missing OpenMP runtime) fails; only a
# working build whose help lacks -t skips.
if ! help=$("$MB" index --help 2>&1); then
	echo "FAIL: '$MB index --help' exited with an error"; printf '%s\n' "$help"; exit 1
fi
case $help in
*'-t INT'*) ;;
*) echo "SKIP: built without OpenMP; -t is ignored"; exit 0 ;;
esac

tmp=$(mktemp -d "${TMPDIR:-/tmp}/mb-index-threads.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
fail=0

# used LOG: the thread count from the log line, or "none"
used() {
	n=$(sed -n 's/^\[M::mb_bwt_libsais\] building the BWT with \([0-9][0-9]*\) thread(s)$/\1/p' "$1" | head -n 1)
	echo "${n:-none}"
}

# expect CMD_LABEL WANT LOG
expect() {
	got=$(used "$3")
	if [ "$got" = "$2" ]; then echo "ok   $1: $got thread(s)"
	else echo "FAIL $1: expected $2 thread(s), got $got"; fail=1
	fi
}

OMP_NUM_THREADS=3 "$MB" index -t 0 "$FA" "$tmp/t0" 2> "$tmp/t0.log"
expect "OMP_NUM_THREADS=3 index -t 0" 3 "$tmp/t0.log"
OMP_NUM_THREADS=3 "$MB" index -t -1 "$FA" "$tmp/tn" 2> "$tmp/tn.log"
expect "OMP_NUM_THREADS=3 index -t -1" 3 "$tmp/tn.log"
OMP_NUM_THREADS=3 "$MB" index -t 2 "$FA" "$tmp/t2" 2> "$tmp/t2.log"
expect "OMP_NUM_THREADS=3 index -t 2" 2 "$tmp/t2.log"
"$MB" index -t 1 "$FA" "$tmp/t1" 2> "$tmp/t1.log"
expect "index -t 1" 1 "$tmp/t1.log"

OMP_NUM_THREADS=3 "$MB" genbwt -t 0 "$tmp/t1.l2b" "$tmp/g0.mbw" 2> "$tmp/g0.log"
expect "OMP_NUM_THREADS=3 genbwt -t 0" 3 "$tmp/g0.log"
"$MB" genbwt -t 1 "$tmp/t1.l2b" "$tmp/g1.mbw" 2> "$tmp/g1.log"
expect "genbwt -t 1" 1 "$tmp/g1.log"

for f in t0.mbw t2.mbw tn.mbw t0.l2b t2.l2b tn.l2b; do
	if cmp -s "$tmp/$f" "$tmp/t1.${f#*.}"; then echo "ok   $f identical to -t 1"
	else echo "FAIL $f differs from -t 1"; fail=1
	fi
done
if cmp -s "$tmp/g0.mbw" "$tmp/g1.mbw"; then echo "ok   genbwt -t 0 identical to -t 1"
else echo "FAIL genbwt -t 0 differs from -t 1"; fail=1
fi

[ $fail -eq 0 ] && echo "test-thread-count: PASS" || { echo "test-thread-count: FAIL"; exit 1; }
