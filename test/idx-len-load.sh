#!/bin/sh
# The coordinate radix sorts use 5-byte keys, so an index whose reference is too long for them
# (mb_idx_len_ok() in mbpriv.h) must be refused at load, not only at build: an index built by another
# binary has not been through the builder check. A real 2^39 bp reference is out of reach, so this
# compiles the loaders with a limit near the length of chrM and tries each one on chrM indexes.
# test/idx-len-check.c checks the real limit.
# Usage: test/idx-len-load.sh   (from the root of a built checkout; for asan=1, set CFLAGS=-fsanitize=address)
set -eu
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
: > "$d/err"
fail() { cat "$d/out" "$d/err"; echo "FAIL: $*"; exit 1; }
gzip -dc test/chrM-human.fa.gz > "$d/ref.fa"
./minibwa index -u 3,4 "$d/ref.fa" "$d/ref" > "$d/out" 2>&1 || fail "index"
./minibwa index --meth "$d/ref.fa" "$d/meth" > "$d/out" 2>&1 || fail "index --meth"
${CC:-cc} ${CFLAGS:-} -I. test/idx-len-check.c -o "$d/check" > "$d/out" 2>&1 || fail "compile idx-len-check.c"
"$d/check" > "$d/out" 2>&1 || fail "the real limit is wrong"

for bits in 15 16 17; do
	for omp in -fopenmp ""; do # libminibwa.a may have been built with OpenMP
		ok=1
		${CC:-cc} -std=c99 -O1 ${CFLAGS:-} -I. $omp -DMB_COORD_BITS=$bits test/idx-len-load.c map-algo.c regime.c seed.c libminibwa.a -lz -lm -lpthread -o "$d/load$bits" > "$d/out" 2>&1 && break
		ok=0
	done
	[ $ok = 1 ] || fail "compile"
done

expect() { # <bits> <loads that succeed> <loads tried> <index> [meth]
	b=$1 want=$2 of=$3; shift 3
	"$d/load$b" "$d/$1" ${2:-} > "$d/out" 2> "$d/err" || fail "load$b $* exited with an error"
	grep -qx "$want of $of loads succeeded" "$d/out" || fail "limit 2^$b, $*: expected $want of $of loads to succeed"
	[ "$(grep -c 'minibwa maps at most' "$d/err")" -eq $((of - want)) ] || fail "limit 2^$b, $*: a refused load did not say why"
}
# chrM is 16569 bp. A limit of 2^n allows references shorter than 2^(n-1), or 2^(n-2) with --meth.
expect 15 0 6 ref
expect 16 6 6 ref
expect 16 0 4 meth meth
expect 17 4 4 meth meth
echo "ok: every load refuses a reference that is too long and accepts one that fits"
