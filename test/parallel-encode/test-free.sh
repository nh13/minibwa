#!/bin/sh
# Check that the reads of a batch are freed after they are formatted, and not before: more reads must not take
# more memory, and the comments that -y copies must be right. If MB_STOCK is set, the records must be the same as its.
# Usage: test/parallel-encode/test-free.sh   (from the root of a built checkout)
set -eu
d=$(mktemp -d "${TMPDIR:-/tmp}/parallel-encode.XXXXXX"); trap 'rm -rf "$d"' EXIT
fail() { echo "FAIL: $1"; exit 1; }
./minibwa index test/chrM-human.fa.gz "$d/ref" 2> "$d/log" || { cat "$d/log"; fail index; }
for i in 1 2; do # FASTQ with a comment that names the read
	gzip -dc test/chrM-read_$i.fa.gz | awk '/^>/ { sub(/^>/, ""); print "@" $1 " XC:Z:" $1; next } { q = $0; gsub(/./, "F", q); print $0 "\n+\n" q }' > "$d/r$i.fq"
	n=0; while [ $n -lt 40 ]; do cat "$d/r$i.fq"; n=$((n + 1)); done > "$d/x$i.fq"
	for n in 1 2 3 4 5; do cat "$d/x$i.fq"; done > "$d/y$i.fq"
done
./minibwa map -y -t 4 "$d/ref" "$d/r1.fq" "$d/r2.fq" 2> "$d/log" > "$d/out" || { cat "$d/log"; fail "map -y"; }
grep -v '^@PG' "$d/out" > "$d/got"
awk '/^@/ { next } { ++n; x = $1; sub(/\/[12]$/, "", x); c = ""; for (i = 12; i <= NF; ++i) if ($i ~ /^XC:Z:/) c = substr($i, 6)
	sub(/\/[12]$/, "", c); if (c != x) ++bad } END { print n + 0, bad + 0; exit !(n >= 1900 && bad == 0) }' "$d/got" > "$d/n" || fail "records, and those with a wrong comment: $(cat "$d/n")"
if [ -n "${MB_STOCK:-}" ]; then
	"$MB_STOCK" map -y -t 4 "$d/ref" "$d/r1.fq" "$d/r2.fq" 2> /dev/null | grep -v '^@PG' > "$d/want"
	cmp "$d/want" "$d/got" || fail "the records differ from those of stock"
fi
rss() { # peak memory in MB
	./minibwa map -t 2 -K 1M "$d/ref" "$d/$1"1.fq "$d/$1"2.fq 2> "$d/log" > /dev/null || { cat "$d/log"; fail "map"; }
	sed -n 's/.*Peak RSS: \([0-9.]*\) GB.*/\1/p' "$d/log" | awk '{ print int($1 * 1000) }'
}
x=$(rss x); y=$(rss y)
[ -n "$x" ] && [ -n "$y" ] || fail "no peak memory in the log"
[ $y -le $((x + 60)) ] || fail "5 times as many reads take $y MB, not about $x MB"
echo "ok: $x MB for 40 copies of the reads and $y MB for 200"
