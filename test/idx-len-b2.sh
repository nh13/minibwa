#!/bin/sh
# The cp_occ loader must refuse a reference too long for the 5-byte sort keys, like the native loaders
# (test/idx-len-load.sh), whether it reads the .l2b or rebuilds the reference. The bwa-mem3 side is faked,
# so this runs in any build.
# Usage: test/idx-len-b2.sh   (from the root of a built checkout)
set -eu
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
fail() { cat "$d/out" "$d/err"; echo "FAIL: $*"; exit 1; }
: > "$d/err"
gzip -dc test/chrM-human.fa.gz > "$d/ref.fa"
./minibwa index "$d/ref.fa" "$d/ref" > "$d/out" 2>&1 || fail "index"

# chrM is 16569 bp, and a limit of 2^n allows references shorter than 2^(n-1).
for bits in 15 16; do
	for omp in -fopenmp ""; do # libminibwa.a may have been built with OpenMP
		ok=1
		${CC:-cc} -std=gnu99 -O1 -I. $omp -DMB_HAVE_B2 -DMB_COORD_BITS=$bits -Dl2b_from_bns=test_l2b_from_bns test/idx-len-b2.c map-algo.c regime.c libminibwa.a -lz -lm -lpthread -o "$d/load$bits" > "$d/out" 2>&1 && break
		ok=0
	done
	[ $ok = 1 ] || fail "compile"
done
expect() { # <bits> <prefix> <output>
	"$d/load$1" "$2" "$d/ref.l2b" > "$d/out" 2> "$d/err" || fail "load$1 exited $?"
	grep -qx "$3" "$d/out" || fail "expected '$3'"
}
expect 16 "$d/ref" ".l2b, loaded"
expect 16 "$d/none" "rebuilt, loaded"
expect 15 "$d/ref" ".l2b, refused"
grep -q 'minibwa maps at most' "$d/err" || fail "no reason given"
expect 15 "$d/none" "rebuilt, refused"
grep -q 'minibwa maps at most' "$d/err" || fail "no reason given"
echo "ok: the cp_occ loader refuses a reference that is too long"
