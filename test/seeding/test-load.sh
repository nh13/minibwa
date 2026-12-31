#!/bin/sh
# Loading the index with several threads must not change it, or the alignments.
. "$(dirname -- "$0")/run.sh"
CFLAGS="${CFLAGS:-} -DKOM_FREAD_BLK=4096"
run_check load
# minibwa itself reads in 16MB blocks: a dense SA makes a small genome's index larger than that
awk 'BEGIN { srand(7); for (i = 0; i < 20000; ++i) { s = ""; for (j = 0; j < 100; ++j) s = s substr("ACGT", int(rand() * 4) + 1, 1); if (i == 0) print ">c"; print s } }' > "$TMPD/big.fa"
"$MINIBWA" index -u 0 "$TMPD/big.fa" "$TMPD/big" 2> "$TMPD/log" || { cat "$TMPD/log" >&2; exit 1; }
[ "$(wc -c < "$TMPD/big.mbw")" -gt 33000000 ] || { echo "FAIL: the index is too small to be read in parallel" >&2; exit 1; }
awk 'NR > 1 && NR % 20 == 0 { print ">r" NR; print }' "$TMPD/big.fa" > "$TMPD/reads.fa"
for t in 1 4; do
	"$MINIBWA" map -t $t "$TMPD/big" "$TMPD/reads.fa" > "$TMPD/raw" 2> "$TMPD/log" || { cat "$TMPD/log" >&2; exit 1; }
	grep -v '^@PG' "$TMPD/raw" > "$TMPD/$t.sam"
done
[ "$(grep -vc '^@' "$TMPD/1.sam")" -ge 1000 ] || { echo "FAIL: too few records" >&2; exit 1; }
cmp "$TMPD/1.sam" "$TMPD/4.sam" || { echo "FAIL: SAM differs with the number of threads" >&2; exit 1; }
echo "PASS index-load-threads: same SAM with 1 and 4 threads"
