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
for lim in "" "-DKSW_H16_LIM=300 -DKSW_H16_BOUND=500"; do
	src=
	if [ -n "$lim" ]; then # low limits make x86 leave 16-bit scores in many calls, not only in long high-scoring ones
		[ "$(uname -m)" = x86_64 ] || continue # others always use 32 bits
		src="-msse4.2 ksw2_extd2_sse.c" # as in the Makefile
	fi
	${CC:-cc} -O2 -I. $lim test/extd2-exact/check-exact.c $src libminibwa.a -lz -lm -lpthread $omp -o "$d/check"
	"$d/check" > "$d/out" || { rc=$?; cat "$d/out"; echo "FAIL${lim:+ $lim}: check-exact stopped with status $rc"; exit 1; }
	grep -q "^$want " "$d/out" || { cat "$d/out"; echo "FAIL${lim:+ $lim}: want checksum $want"; exit 1; }
	echo "ok${lim:+ $lim}: $(cut -d' ' -f2- "$d/out")"
done
