#!/bin/sh
# The RAM estimate of a regime must include the 12-mer table (512 MiB rather than the 32 MiB of the 10-mer one)
# from 2^30 bases on. No genome that large is available here, so this patches the BWT length in a small index:
# --list-regimes reads only the header and the file sizes.
set -eu
MINIBWA="${MINIBWA:-./minibwa}"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

awk 'BEGIN { srand(5); printf ">c\n"; for (i = 0; i < 2000; ++i) printf "%s", substr("ACGT", int(rand() * 4) + 1, 1); printf "\n" }' > "$WORK/ref.fa"
"$MINIBWA" index -u 4 "$WORK/ref.fa" "$WORK/ref" > /dev/null 2>&1 || fail "index"

est() { # <the 8 little-endian bytes of the BWT length, which are at offset 40>
	printf "$1" | dd of="$WORK/ref.mbw" bs=1 seek=40 conv=notrunc 2> /dev/null
	"$MINIBWA" map --list-regimes "$WORK/ref" 2> /dev/null | awk '$1 == "sa16" { print $4 }'
}
below=$(est '\340\377\377\077\0\0\0\0') # 2^30 - 32
above=$(est '\0\0\0\100\0\0\0\0')       # 2^30
[ -n "$below" ] && [ -n "$above" ] || fail "sa16 is not listed"
awk -v a="$below" -v b="$above" 'BEGIN { d = b - a; exit !(d > 0.45 && d < 0.49) }' || fail "estimates of $below and $above GiB, expected a difference of 0.47"
echo "PASS: the RAM estimate includes the 12-mer table"
