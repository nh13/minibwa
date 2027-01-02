#!/bin/sh
# Check that ksw_extd2_sse gives the recorded results on random calls that need the exact maximum: score, end
# positions, Z-drop and CIGAR, and that KSW_EZ_EXTZ_BOUND keeps those an extension's caller reads. The default
# byte-identity reads reach few of these cases.
# Usage: test/extd2-exact/test-exact.sh   (from the root of a built checkout)
set -eu
# To record the checksum again, compile check-exact.c as below, but link ksw2_extd2_sse.c of lh3/minibwa before libminibwa.a.
# It then fails for KSW_EZ_EXTZ_BOUND, which that kernel lacks, but the checksum is right. This one is from 18bd00a.
want=2349a57123e22b31
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
omp=; ! nm libminibwa.a 2> /dev/null | grep -qE 'GOMP_|__kmpc_' || omp=-fopenmp # the library is built with OpenMP where the compiler has it
${CC:-cc} -O2 -I. test/extd2-exact/check-exact.c libminibwa.a -lz -lm -lpthread $omp -o "$d/check"
"$d/check" > "$d/out" || { rc=$?; cat "$d/out"; echo "FAIL: check-exact stopped with status $rc"; exit 1; }
grep -q "^$want " "$d/out" || { cat "$d/out"; echo "FAIL: want checksum $want"; exit 1; }
echo "ok: $(cut -d' ' -f2- "$d/out")"
