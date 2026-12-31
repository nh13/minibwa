#!/bin/sh
# Check the AVX2 and AVX-512 ksw_extd2 kernels against the 128-bit one, call by call. A kernel that
# the CPU can't run is reported as not tested, so on arm64 this only checks that the test builds.
# Usage: test/extd2-wide/test-wide.sh   (from the root of a built checkout)
set -eu
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
${CC:-cc} -O2 -I. test/extd2-wide/check-wide.c libminibwa.a -lpthread -o "$d/check"
for isa in avx2 avx512; do
	MINIBWA_EXTD2_ISA=$isa "$d/check" > "$d/out" 2>&1 || { cat "$d/out"; echo "FAIL: $isa"; exit 1; }
	sed "s/^/$isa: /" "$d/out"
done
