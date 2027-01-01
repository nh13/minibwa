#!/bin/sh
# Check that `map` and `mem` reject a -c they cannot represent and apply one they can. A negative -c, or
# one that wrapped to a negative int32, used to make mb_anchor() overrun its buffers.
# Usage: test/max-occ-range.sh   (from the root of a built checkout)
set -eu
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
r=test/chrM-read_1.fa.gz
./minibwa index test/chrM-human.fa.gz "$d/ref" > "$d/err" 2>&1 || { cat "$d/err"; echo "FAIL: index"; exit 1; }

# Options are parsed before the index is loaded. Without an index, a bad value that gets past the check
# stops there instead of corrupting memory.
refused() { # <map|mem> <-c value>
	if ./minibwa "$1" -c "$2" "$d/none" $r > "$d/out" 2> "$d/err"; then echo "FAIL: $1 -c '$2' exited 0"; exit 1; fi
	grep -q '^\[ERROR\] -c must be' "$d/err"
}
for cmd in map mem; do
	for c in '' x k M 5x -1 -1k -0.4 2147483648 3g 1e30 inf nan; do
		refused $cmd "$c" || { echo "FAIL: $cmd -c '$c' was accepted"; exit 1; }
	done
	if refused $cmd 2147483647; then echo "FAIL: $cmd refused the largest valid -c"; exit 1; fi
	for c in 0 1 250 1k; do
		./minibwa $cmd -c $c "$d/ref" $r > "$d/out" 2> "$d/err" || { cat "$d/err"; echo "FAIL: $cmd -c $c was refused"; exit 1; }
		n=$(grep -v '^@' "$d/out" | cut -f3 | grep -vc '^\*$' || true)
		if [ $c = 0 ]; then [ "$n" -eq 0 ]; else [ "$n" -ge 1000 ]; fi || { echo "FAIL: $cmd -c $c mapped $n records"; exit 1; }
	done
done
echo "ok: -c is checked and applied in map and mem"
