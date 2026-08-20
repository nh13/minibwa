#!/bin/sh
# The 12-mer table must not change any interval. No genome in these tests is large enough to get it.
. "$(dirname -- "$0")/run.sh"
run_check kmer -u 3,4 # with a sidecar SA for check-prelen.c

# min_occ 0 without a k-mer to load must start from one base: the same SMEMs as with min_occ 1 on a read from the genome
{ echo '>r'; sed -n 2p "$TMPD/ref.fa" | cut -c101-250; } > "$TMPD/one.fa"
for s in 0 1; do
	"$MINIBWA" fastmap -s $s -l 5 "$TMPD/ref" "$TMPD/one.fa" > "$TMPD/s$s" 2> "$TMPD/log" || { cat "$TMPD/log" >&2; echo "FAIL: fastmap -s $s" >&2; exit 1; }
done
grep -q '^EM' "$TMPD/s1" || { echo "FAIL: no SMEM" >&2; exit 1; }
cmp "$TMPD/s0" "$TMPD/s1" || { echo "FAIL: SMEMs differ between min_occ 0 and 1" >&2; exit 1; }

# the loaders themselves, with a threshold that the genome reaches (12) and one that it does not (10)
for want in 12 10; do
	min=$([ $want = 12 ] && echo 100000 || echo 10000000)
	for omp in -fopenmp ""; do # libminibwa.a may have been built with OpenMP
		ok=1
		(cd "$MDIR" && ${CC:-cc} -std=gnu99 -O2 $ARCH_FLAGS ${CFLAGS:-} -I. $omp -DMB_PRE12_MIN_LEN=$min "$SDIR/check-prelen.c" \
			map-algo.c regime.c libminibwa.a -lz -lm -lpthread -o "$TMPD/prelen") > "$TMPD/log" 2>&1 && break
		ok=0
	done
	[ $ok = 1 ] || { cat "$TMPD/log" >&2; exit 1; }
	"$TMPD/prelen" "$TMPD/ref" $want
done
echo "PASS kmer12-table: both searches agree at min_occ 0, and the loaders pick the table by genome size"
