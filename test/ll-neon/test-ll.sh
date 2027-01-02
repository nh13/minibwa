#!/bin/sh
# Check the kernels that ksw2_ll_sse.c picks on this CPU (NEON on arm64, AVX2 on x86) against its plain 128-bit loops.
# Usage: test/ll-neon/test-ll.sh [n_cases]   (from the root of a checkout)
# n_cases sizes only the first run, built with -O3 (100000 by default). The run with sanitizers always has 20000 cases.
set -eu
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
case $(uname -m) in
	x86_64) isa=-msse4.2; simd=KSW_LL_AVX2;;
	*) isa=; simd=KSW_LL_NEON;;
esac
cc="${CC:-cc} -std=c99 -Wall $isa -I."
$cc -dM -E ksw2_ll_sse.c > "$d/macros"
if ! grep -q "define $simd" "$d/macros"; then
	if [ $simd = KSW_LL_AVX2 ] && [ ! -f minibwa_dist/features/ll-avx2.toml ]; then
		echo "NOT TESTED: there is no ll-avx2, so there is only the plain loop"; exit 0
	fi
	echo "FAIL: ksw2_ll_sse.c was built without $simd"; exit 1
fi

build() # build <output> <flags>; both copies count the calls that run a CPU-specific loop
{
	out=$1; shift
	$cc "$@" -c "-DKSW_LL_ENTER(size)={extern int n_simd[3]; ++n_simd[size];}" ksw2_ll_sse.c -o "$d/new.o"
	$cc "$@" -c "-DKSW_LL_ENTER(size)={extern int n_simd[3]; ++n_simd[size];}" -DKSW_LL_NO_NEON -DKSW_LL_NO_AVX2 \
		-Dksw_ll_qinit=ref_ll_qinit -Dksw_ll_u8_core=ref_ll_u8_core -Dksw_ll_i16_core=ref_ll_i16_core -Dksw_ll_i16=ref_ll_i16 \
		ksw2_ll_sse.c -o "$d/ref.o"
	$cc "$@" test/ll-neon/check-ll.c "$d/new.o" "$d/ref.o" -o "$out"
}

build "$d/check" -O3
"$d/check" "$@"

# Sanitizers, as the result alone doesn't show an access out of bounds. 8 spare bytes are just enough to align a block from
# malloc(), so an access past the last array (Hmax), the target or the query is found. Not found: an access from one array
# of the block into the next one, and on x86 one just past the AVX2 arrays, which have their own padding.
san="-fsanitize=address,undefined -fno-sanitize-recover=all"
echo 'int main(void) { return 0; }' > "$d/empty.c"
if $cc $san "$d/empty.c" -o "$d/empty" 2> /dev/null && "$d/empty"; then
	build "$d/check-san" -O1 -g -DKSW_LL_SLACK=8 $san
	"$d/check-san" 20000
else
	echo "NOT TESTED: memory errors, as ${CC:-cc} can't build and run a program with sanitizers"
fi
