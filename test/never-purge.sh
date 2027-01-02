#!/bin/sh
# map and mem must never give freed memory back to the OS unless the environment sets mimalloc's purge
# delay; other commands must keep mimalloc's default; and the setting must not change the SAM.
# MIMALLOC_ARENA_PURGE_MULT=0 makes mimalloc purge freed memory at once instead of after the default 1 s,
# which these runs are too short to reach. A purge delay of -1 still stops every purge, so mimalloc's purge
# count tells the two apart.
# Usage: test/never-purge.sh   (from the root of a checkout built with mimalloc)
set -eu
unset MIMALLOC_PURGE_DELAY MIMALLOC_RESET_DELAY
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
n_fail=0

fail() { echo "FAIL: $*"; n_fail=$((n_fail + 1)); }

purges() { # <none|some> <NAME=value or empty> <minibwa arguments...>; leaves the output in $d/<none|some>
	want=$1; var=$2; shift 2
	env $var MIMALLOC_SHOW_STATS=1 MIMALLOC_ARENA_PURGE_MULT=0 ./minibwa "$@" > "$d/$want" 2> "$d/log" ||
		{ cat "$d/log"; echo "FAIL: ${var:+$var }minibwa $1"; exit 1; }
	n=$(awk '$1 == "purges" { print $3 }' "$d/log") # text: mimalloc prints 1200 as "1.2 K"
	[ -n "$n" ] || { echo "FAIL: no mimalloc statistics from minibwa $1; was it built with mimalloc=0?"; exit 1; }
	if [ "$want" = none ]; then [ "$n" = 0 ] || fail "${var:+$var }minibwa $1: purged, expected no purges"
	else [ "$n" != 0 ] || fail "${var:+$var }minibwa $1: no purges"; fi
}

purges some "" index test/chrM-human.fa.gz "$d/ref"
purges some "" fastmap "$d/ref" test/chrM-read_1.fa.gz
for cmd in map mem; do
	set -- $cmd -t 2 -K 20k "$d/ref" test/chrM-read_1.fa.gz test/chrM-read_2.fa.gz
	purges some MIMALLOC_RESET_DELAY=1000 "$@" # the option's old name, which mimalloc still reads
	purges some MIMALLOC_PURGE_DELAY=1000 "$@"
	purges none MIMALLOC_PURGE_DELAY=1s "$@" # not a number, so mimalloc ignores it
	purges none "" "$@"
	if [ $cmd = map ]; then # mem ignores -K and maps everything in one batch
		n_batch=$(grep -c worker_pipeline "$d/log" || true)
		[ "$n_batch" -ge 3 ] || fail "only $n_batch batches"
	fi
	for f in none some; do grep -v '^@PG' "$d/$f" > "$d/$f.sam" || fail "$cmd: no SAM"; done
	cmp -s "$d/none.sam" "$d/some.sam" || fail "$cmd: purging changed the SAM"
done

[ $n_fail -eq 0 ] || exit 1
echo "ok   never-purge: $n_batch batches"
