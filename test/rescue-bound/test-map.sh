#!/bin/sh
# Check that map still rescues mates: read 2 matches a distant place exactly, and its true place, near read 1, with a few
# differences. The records must be the same as those of $MB_STOCK, if set.
# Usage: test/rescue-bound/test-map.sh   (from the root of a built checkout)
set -eu
d=$(mktemp -d "${TMPDIR:-/tmp}/rescue-map.XXXXXX"); trap 'rm -rf "$d"' EXIT
fail() { echo "FAIL: $1"; exit 1; }
# Integer-only Lehmer generator, so every awk makes the same reads. Each of 1000 pairs has its own 1200 bases of the
# reference; the distant copies are after all of them.
awk -v D="$d" 'function rnd(n) { seed = (seed * 16807) % 2147483647; return int(seed / 1000) % n }
	function seq(n,  o) { o = ""; while (n-- > 0) o = o b[1 + rnd(4)]; return o }
	function rc(s,  i, o) { o = ""; for (i = length(s); i > 0; --i) o = o c[substr(s, i, 1)]; return o }
	BEGIN {
		seed = 11; split("A C G T", b, " "); c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"; print ">ref" > (D "/ref.fa")
		for (r = 1; r <= 1000; ++r) {
			m = s = seq(150); n = rnd(5)
			for (j = 0; j < n; ++j) { p = 1 + rnd(150); m = substr(m, 1, p - 1) b[1 + rnd(4)] substr(m, p + 1) }
			if (rnd(3) == 0) { p = 30 + rnd(90); m = rnd(2) ? substr(m, 1, p) seq(1 + rnd(10)) substr(m, p + 1) : substr(m, 1, p) substr(m, p + 2 + rnd(10)) }
			if (r % 4 == 0) s = m # an ordinary pair
			r1 = seq(150); far = far seq(100) (r % 4 == 0 ? "" : s); print r1 seq(80 + rnd(60)) m seq(600) > (D "/ref.fa")
			print ">p" r "\n" r1 > (D "/r1.fa"); print ">p" r "\n" rc(s) > (D "/r2.fa")
		}
		print far > (D "/ref.fa")
	}'
./minibwa index "$d/ref.fa" "$d/ref" 2> "$d/log" || { cat "$d/log"; fail index; }
./minibwa map -t 2 "$d/ref" "$d/r1.fa" "$d/r2.fa" > "$d/sam" 2> "$d/log" || { cat "$d/log"; fail map; }
grep -v '^@PG' "$d/sam" > "$d/got"
n=$(awk '!/^@/ && $2 < 256 && int($2 / 2) % 2' "$d/got" | wc -l) # records in proper pairs
[ $n -ge 1600 ] || fail "only $((n)) of 2000 reads are in proper pairs"
if [ -n "${MB_STOCK:-}" ]; then
	"$MB_STOCK" map -t 2 "$d/ref" "$d/r1.fa" "$d/r2.fa" > "$d/sam" 2> /dev/null || fail "stock map"
	grep -v '^@PG' "$d/sam" > "$d/want"
	cmp "$d/want" "$d/got" || fail "the records differ from those of stock"
fi
echo "ok: $((n)) of 2000 reads are in proper pairs"
