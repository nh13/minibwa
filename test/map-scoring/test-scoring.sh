#!/bin/sh
# map must reject scores that ksw2 can't represent, keep accepting those at the limits, and give the same
# alignments for gap penalties that describe the same gap cost.
# Usage: test-scoring.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/map-scoring.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
R1=$TDIR/chrM-read_1.fa.gz
R2=$TDIR/chrM-read_2.fa.gz
IDX=$TMPD/ref
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # <map options...>; sets rc
	rc=0
	"$MINIBWA" map "$@" "$IDX" "$R1" "$R2" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
}

reject() { # <option named in the error> <map options...>
	opt=$1; shift
	run "$@"
	[ $rc -eq 1 ] || fail "$*: exit $rc, expected 1"
	grep -q "^\[ERROR\] $opt " "$TMPD/err" || fail "$*: no error about $opt"
	[ ! -s "$TMPD/out" ] || fail "$*: wrote output"
}

accept() { # <map options...>
	run "$@"
	[ $rc -eq 0 ] || fail "$*: exit $rc, expected 0"
	grep -v '^@' "$TMPD/out" > "$TMPD/aln" || true
	cut -f 6 "$TMPD/aln" | grep -q '[ID]' || fail "$*: no gapped alignments"
}

same() { # <map options> <equivalent map options>
	accept $1; cp "$TMPD/aln" "$TMPD/aln1"
	accept $2; cmp -s "$TMPD/aln" "$TMPD/aln1" || fail "'$1' and '$2' differ"
}

"$MINIBWA" index "$TDIR/chrM-human.fa.gz" "$IDX" > /dev/null 2>&1 || { echo "FAIL setup: minibwa index"; exit 1; }

# divisors
reject -A -A 0
reject -A -A -1
reject -A -E 0
reject -A -E 2,0
reject -A -E 0,1
reject -A -E -1
# 8-bit scores: A+O1+E1+O2+E2 <= 127
reject -O -O -1
reject -O -O 12,-1
reject -O -O -1,23
reject -O -O 62
reject -O -E 128
reject -O -E 2147483647
reject -O -A 128
reject -O -A 2 -O 61,61 -E 2,2
accept -A 2 -O 60,62 -E 2,1
accept -O 0,0 -E 4
# B <= 2*(O+E) for both gap costs
reject -B -B -1
reject -B -B 0
reject -B -B 29
reject -B -O 23,12 -E 1,2 -B 29
accept -B 28
accept -B 1

# the defaults, given explicitly or in the other order
same "" "-A 2 -B 8 -O 12,23 -E 2,1"
same "" "-O 23,12 -E 1,2"
# one pair is never cheaper than the other
same "-O 10,70 -E 2" "-O 10 -E 2,2"
same "-O 70,10 -E 2" "-O 10 -E 2,2"
same "-O 12 -E 2,1" "-O 12 -E 1"
same "-O 12,13 -E 2,1" "-O 13,12 -E 1,2"
same "-O 61,23 -E 2,1" "-O 23 -E 1"
for x in sr lr; do accept -x $x; done

[ $n_fail -eq 0 ] || exit 1
echo "ok   map-scoring"
