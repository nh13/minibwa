#!/bin/sh
# Check that ksw_extd2_sse's reused per-thread buffer never changes an alignment. --kalloc=yes passes a
# memory pool to the kernel, so it allocates afresh on every call; the default reuses the buffer. The two
# must give the same SAM. The byte-identity gates cannot see a stale or overrun buffer: their reads are
# 151 bp. These are up to 15 kb, with a rearranged middle, so buffers vary in size and some exceed the cap.
# Usage: test/extd2-thread-scratch.sh   (from the root of a built checkout)
set -eu
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
gzip -dc test/chrM-human.fa.gz > "$d/ref.fa"
# Integer-only Lehmer generator, so every awk makes the same reads.
awk 'function rnd(n) { seed = (seed * 16807) % 2147483647; return seed % n }
	function rc(s,  i, o) { o = ""; for (i = length(s); i > 0; --i) o = o c[substr(s, i, 1)]; return o }
	/^>/ { next } { g = g toupper($0) }
	END {
		seed = 11; c["A"] = "T"; c["C"] = "G"; c["G"] = "C"; c["T"] = "A"; c["N"] = "N"
		G = length(g); split("A C G T", b, " ")
		for (r = 1; r <= 600; ++r) {
			L = 300 + rnd(rnd(3)? 5000 : 14700); p = 1 + rnd(G - L); s = substr(g, p, L)
			k = int(L / 4) + rnd(int(L / 4)); m = 50 + rnd(int(L / 4)); e = rnd(4)
			if (e == 0) s = substr(s, 1, k) rc(substr(s, k + 1, m)) substr(s, k + m + 1)      # inversion
			else if (e == 1) s = substr(s, 1, k) substr(g, 1 + rnd(G - m), m) substr(s, k + m + 1) # replaced middle
			else if (e == 2) s = substr(s, 1, k) substr(g, 1 + rnd(G - L), L - k)              # chimera
			o = ""
			for (i = 1; i <= length(s); i += 20) {                                             # an edit per 20 bp
				x = substr(s, i, 20); j = rnd(20); z = rnd(8)
				if (z < 4) x = substr(x, 1, j) b[1 + rnd(4)] substr(x, j + 2)
				else if (z == 4) x = substr(x, 1, j) substr(x, j + 2 + rnd(6))
				else if (z == 5) x = substr(x, 1, j) b[1 + rnd(4)] b[1 + rnd(4)] substr(x, j + 1)
				else if (z == 6 && rnd(4) == 0) x = substr(x, 1, j) "N" substr(x, j + 2)
				o = o x
			}
			print ">r" r; print o
		}
	}' "$d/ref.fa" > "$d/reads.fa"
./minibwa index "$d/ref.fa" "$d/ref" 2> "$d/log" || { cat "$d/log"; echo "FAIL: index"; exit 1; }
for o in yes no; do
	./minibwa map -t 4 -x lr -b cs --kalloc=$o "$d/ref" "$d/reads.fa" > "$d/$o.sam" 2> "$d/log" ||
		{ cat "$d/log"; echo "FAIL: map --kalloc=$o"; exit 1; }
	grep -v '^@PG' "$d/$o.sam" > "$d/$o.txt"
done
n=$(grep -vc '^@' "$d/yes.txt")
[ "$n" -ge 600 ] || { echo "FAIL: only $n records for 600 reads"; exit 1; }
cmp -s "$d/yes.txt" "$d/no.txt" || { diff "$d/yes.txt" "$d/no.txt" | cut -c1-200 | head -4; echo "FAIL: reusing the buffer changed the SAM"; exit 1; }
echo "ok: $n records identical with and without buffer reuse"
