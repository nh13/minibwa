#!/bin/sh
# Argument checks for `map --max-sub-occ/--min-sub-occ`, run on the chrM fixture.
#
#   sh test/submem-ablation-args.sh [path/to/minibwa]
#
# Invalid values must fail before mapping; valid ones, including explicit defaults
# and --max-sub-occ=0, must map. Explicit defaults must give the same SAM as no flags.
set -u
mb=${1:-./minibwa}
dir=$(dirname "$0")
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fail=0

"$mb" index "$dir/chrM-human.fa.gz" "$tmp/chrM" 2>/dev/null || { echo "FAIL: index"; exit 1; }
r1="$dir/chrM-read_1.fa.gz"
r2="$dir/chrM-read_2.fa.gz"

# A rejection is judged by the error message and the absence of SAM output, not the
# exit status: before upstream f0e1174 the minibwa driver exited 0 even on error.
reject() {
	"$mb" map "$@" "$tmp/chrM" "$r1" > "$tmp/out.sam" 2> "$tmp/err.txt"
	if [ -s "$tmp/out.sam" ]; then
		echo "FAIL: accepted map $*"; fail=1
	elif ! grep -q '^\[ERROR\] --m..-sub-occ' "$tmp/err.txt"; then
		echo "FAIL: no error message for map $*"; fail=1
	fi
}

accept() {
	if ! "$mb" map "$@" "$tmp/chrM" "$r1" > "$tmp/out.sam" 2> "$tmp/err.txt" || [ ! -s "$tmp/out.sam" ]; then
		echo "FAIL: rejected map $*"; cat "$tmp/err.txt"; fail=1
	fi
}

reject --max-sub-occ=typo
reject --max-sub-occ=
reject --max-sub-occ=5x
reject --max-sub-occ=-1
reject --max-sub-occ=2147483647
reject --max-sub-occ=99999999999999999999
reject --min-sub-occ=2oops
reject --min-sub-occ=-1
reject --min-sub-occ=
reject --min-sub-occ=2147483648
reject --max-sub-occ=3 --min-sub-occ=4

accept --max-sub-occ=0
accept --max-sub-occ=0 --min-sub-occ=50
accept --max-sub-occ=2147483646
accept --min-sub-occ=0
accept --min-sub-occ=2 --max-sub-occ=2

"$mb" map "$tmp/chrM" "$r1" "$r2" 2>/dev/null | grep -v '^@PG' > "$tmp/default.sam"
"$mb" map --max-sub-occ=10 --min-sub-occ=1 "$tmp/chrM" "$r1" "$r2" 2>/dev/null | grep -v '^@PG' > "$tmp/explicit.sam"
if [ ! -s "$tmp/default.sam" ] || ! cmp -s "$tmp/default.sam" "$tmp/explicit.sam"; then
	echo "FAIL: explicit defaults changed the SAM"; fail=1
fi

[ $fail -eq 0 ] && echo "submem-ablation-args: PASS"
exit $fail
