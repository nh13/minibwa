#!/bin/sh
# An index without sequence, which index makes from an empty or header-only FASTA, must make each command that
# searches it exit 1 with an error, and so must an index that is missing or damaged. A reference with any sequence
# at all must still load, however short.
# Usage: test-empty-index.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/empty-index.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
}

build() { # <name>; indexes <name>.fa with a second SA density and for --meth
	run "$MINIBWA" index --meth "$TMPD/$1.fa" "$TMPD/$1"
	[ $rc -eq 0 ] || fail "index --meth: exit $rc on $1.fa"
	run "$MINIBWA" index -u 3,4 "$TMPD/$1.fa" "$TMPD/$1"
	[ $rc -eq 0 ] && [ -f "$TMPD/$1.sa.u4" ] || fail "index -u 3,4: exit $rc on $1.fa, or no second density"
}

refused() { # <text in the error> <command> <arguments...>
	text=$1; shift
	run "$MINIBWA" "$@"
	[ $rc -eq 1 ] || fail "$*: exit $rc, expected 1"
	grep -qF -- "$text" "$TMPD/err" || fail "$*: the error does not say: $text"
	[ ! -s "$TMPD/out" ] || fail "$*: wrote output"
}

mapped() { # <number of records> <command> <arguments...>
	n=$1; shift
	run "$MINIBWA" "$@"
	[ $rc -eq 0 ] || fail "$*: exit $rc, expected 0"
	[ "$(grep -vc '^@' "$TMPD/out")" -eq "$n" ] || fail "$*: expected $n records"
}

SEQ=ACGTTGCATGCCGATTACGATCGATTACGGGATCCATTTACGCGGCATTAGCCATGCAATTGGCCTAAGCTTCAGGATACCA
printf '>r1\n%s\n>r2\nA\n' "$SEQ" > "$TMPD/reads.fa"
: > "$TMPD/empty.fa"
printf '>a\n>b\n' > "$TMPD/headers.fa"
printf '>a\nA\n' > "$TMPD/one-base.fa"
printf '>a\n>b\nA\n>c\n' > "$TMPD/one-base-among-empty.fa"
printf '>a\n>b\n%s\n>c\n' "$SEQ" > "$TMPD/one-among-empty.fa"
printf '>a\nN\n' > "$TMPD/one-n.fa"
printf '>a\nNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\n>b\nNNN\n' > "$TMPD/all-n.fa"
printf '>a\nACGTTGCA\n' > "$TMPD/short.fa" # below the minimum seed length

none="has no sequence"
for ref in empty headers; do
	build $ref
	idx=$TMPD/$ref
	for opt in "" --mmap "-t 1" --meth "--meth --mmap" "--index-regime sa16"; do # sa16 has its SA in a file of its own
		refused "$none" map $opt "$idx" "$TMPD/reads.fa"
	done
	refused "$none" map "$idx" "$TMPD/reads.fa" "$TMPD/reads.fa"
	refused "$none" mem "$idx" "$TMPD/reads.fa"
	refused "$none" fastmap "$idx" "$TMPD/reads.fa"
	for type in 2a sa msa; do
		refused "$none" bench -b $type -n 10 "$idx.mbw"
	done
	echo keep > "$TMPD/old.sam"
	refused "$none" map -o "$TMPD/old.sam" "$idx" "$TMPD/reads.fa"
	[ "$(cat "$TMPD/old.sam")" = keep ] || fail "map: overwrote -o on $ref"
done

for ref in one-base one-base-among-empty one-among-empty one-n all-n short; do
	build $ref
	idx=$TMPD/$ref
	for opt in "" --mmap --meth "--meth --mmap" "--index-regime sa16"; do
		mapped 2 map $opt "$idx" "$TMPD/reads.fa"
	done
	mapped 4 map "$idx" "$TMPD/reads.fa" "$TMPD/reads.fa"
	mapped 2 mem "$idx" "$TMPD/reads.fa"
	run "$MINIBWA" fastmap "$idx" "$TMPD/reads.fa"
	[ $rc -eq 0 ] && [ "$(grep -c '^SQ' "$TMPD/out")" -eq 2 ] || fail "fastmap: exit $rc on $ref, or not 2 reads"
	for type in 2a sa msa; do
		run "$MINIBWA" bench -b $type -n 10 "$idx.mbw"
		[ $rc -eq 0 ] && grep -q "^checksum = " "$TMPD/err" || fail "bench -b $type: exit $rc on $ref, or no checksum"
	done
done
run "$MINIBWA" map "$TMPD/one-among-empty" "$TMPD/reads.fa"
grep -q "^r1	0	b	1	" "$TMPD/out" || fail "map: r1 is not at b:1 on one-among-empty"

# an empty BWT beside a .l2b that has sequence. The .meth.mbw is what is left after "index --meth empty.fa stale" and
# then "index one-among-empty.fa stale"; it is copied here so that the test does not depend on index leaving it.
run "$MINIBWA" index -u 3,4 "$TMPD/one-among-empty.fa" "$TMPD/stale"
[ $rc -eq 0 ] || fail "index -u 3,4: exit $rc"
cp "$TMPD/empty.meth.mbw" "$TMPD/stale.meth.mbw"
bad="BWT in index '$TMPD/stale' is empty"
for opt in --meth "--meth --mmap"; do # a check that the .meth.mbw fits the .l2b could word the cause differently
	refused "failed to load the index '$TMPD/stale'" map $opt "$TMPD/stale" "$TMPD/reads.fa"
done
for ext in mbw sa.u4; do cp "$TMPD/empty.$ext" "$TMPD/stale.$ext"; done
for opt in "" --mmap "--index-regime sa16"; do
	refused "$bad" map $opt "$TMPD/stale" "$TMPD/reads.fa"
done
refused "$bad" mem "$TMPD/stale" "$TMPD/reads.fa"
refused "$bad" fastmap "$TMPD/stale" "$TMPD/reads.fa"

# an index that is missing, in whole or in part, or whose .mbw header is cut short
for ext in l2b mbw; do
	cp "$TMPD/one-among-empty.$ext" "$TMPD/no-l2b.$ext"
	cp "$TMPD/one-among-empty.$ext" "$TMPD/no-mbw.$ext"
	cp "$TMPD/one-among-empty.$ext" "$TMPD/cut.$ext"
done
rm "$TMPD/no-l2b.l2b" "$TMPD/no-mbw.mbw"
for size in 2 6 40; do
	head -c $size "$TMPD/one-among-empty.mbw" > "$TMPD/cut.mbw"
	refused "index not found: '$TMPD/cut'" map "$TMPD/cut" "$TMPD/reads.fa"
	refused "failed to load the index '$TMPD/cut'" mem "$TMPD/cut" "$TMPD/reads.fa"
done
for idx in missing no-l2b no-mbw; do
	refused "index not found: '$TMPD/$idx'" map "$TMPD/$idx" "$TMPD/reads.fa"
	refused "index not found: '$TMPD/$idx'" map --list-regimes "$TMPD/$idx"
	refused "failed to load the index '$TMPD/$idx'" mem "$TMPD/$idx" "$TMPD/reads.fa"
done
refused "index not found: '$TMPD/no-mbw'" map --meth "$TMPD/no-mbw" "$TMPD/reads.fa"
refused "failed to load the index '$TMPD/missing'" fastmap "$TMPD/missing" "$TMPD/reads.fa"
refused "failed to load the BWT file '$TMPD/missing.mbw'" bench -n 10 "$TMPD/missing.mbw"
refused "failed to load the .l2b file '$TMPD/missing.l2b'" getref "$TMPD/missing.l2b"
refused "failed to load the .l2b file '$TMPD/cut.mbw'" getref "$TMPD/cut.mbw" # not a .l2b

[ $n_fail -eq 0 ] || exit 1
echo "ok   empty-index"
