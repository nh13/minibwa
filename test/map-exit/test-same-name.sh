#!/bin/sh
# With pairing on (--pe, even if -P, --hic or --chain-only skips the pairing step) or with 2+ read files, a third read in
# a row with the same name must be an error that names the read and the file, with exit status 1. The reads before it
# must be mapped as without the rest, wherever the batches end. In one file with pairing off, names may repeat.
# Usage: test-same-name.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/map-same-name.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
IDX=$TMPD/ref
hint="; use --pe=no if the reads are not paired" # the end of the error, if --pe=no would help
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

reads() { # <name...>; one read for each name, each from a different place
	i=0
	for name; do
		i=$((i + 1))
		printf '>%s\n%s\n' "$name" "$(sed -n "$((i + 1))p" "$TMPD/ref.fa")"
	done
}

run() { # <minibwa arguments...>; sets rc, and writes the names of the records to $TMPD/got
	rc=0
	(ulimit -c 0; "$MINIBWA" "$@"; exit $?) > "$TMPD/out" 2> "$TMPD/err" || rc=$?
	grep -v '^@' "$TMPD/out" | cut -f 1 > "$TMPD/got" || true
}

mapped() { # <names...>; whether these are the names in $TMPD/got
	[ "$(tr '\n' ' ' < "$TMPD/got")" = "$*${1:+ }" ]
}

rejected() { # <name> <file> <names mapped> <minibwa arguments...>
	name=$1 file=$2 names=$3; shift 3
	run "$@"
	[ $rc -eq 1 ] || fail "exit $rc, expected 1: $*"
	grep -q "^ERROR: .*$file: more than two reads in a row are named '$name'$hint\$" "$TMPD/err" || fail "no error that names $name and $file: $*"
	mapped $names || fail "mapped $(tr '\n' ' ' < "$TMPD/got"), expected $names: $*"
}

same_as() { # <minibwa arguments...>; whether the last run has the records of this one, which must succeed
	mv "$TMPD/out" "$TMPD/part"
	run "$@"
	[ $rc -eq 0 ] || fail "setup: exit $rc: $*"
	grep -v '^@' "$TMPD/part" > "$TMPD/a" || true
	grep -v '^@' "$TMPD/out" > "$TMPD/b" || true
	cmp -s "$TMPD/a" "$TMPD/b" || fail "the records before the error differ from those of: $*"
}

accepted() { # <names mapped> <minibwa arguments...>
	names=$1; shift
	run "$@"
	[ $rc -eq 0 ] || fail "exit $rc, expected 0: $*"
	mapped $names || fail "mapped $(tr '\n' ' ' < "$TMPD/got"), expected $names: $*"
}

{ echo ">chrM"; gzip -dc "$TDIR/chrM-human.fa.gz" | grep -v '^>' | tr -d '\n' | fold -w 100; echo; } > "$TMPD/ref.fa"
"$MINIBWA" index "$TMPD/ref.fa" "$IDX" > /dev/null 2>&1 || { echo "FAIL setup: minibwa index"; exit 1; }

reads q q q > "$TMPD/three.fa"
reads a b b q q q q c > "$TMPD/four.fa"
head -n 10 "$TMPD/four.fa" > "$TMPD/four-ok.fa"
reads a a q/1 q/2 q/1 c > "$TMPD/suffix.fa"
reads a a q q b b c > "$TMPD/good.fa"
reads a q q b > "$TMPD/dup.fa"     # as both files: four reads named q, in two pairs
reads a q b b > "$TMPD/mixed_1.fa" # with the next: a a, q r, b b, b c
reads a r b c > "$TMPD/mixed_2.fa"
head -n 4 "$TMPD/dup.fa" > "$TMPD/dup-ok.fa"
reads a b > "$TMPD/last_1.fa"     # with the next: a b, b b; here, the third b is in the second file
reads b b > "$TMPD/last_2.fa"
long=$(head -c 1000000 /dev/zero | tr '\000' N) # a batch may end between two reads with the same name if they are this long
for name in a q q q b; do printf '>%s\n%s\n' $name "$long"; done > "$TMPD/long.fa"

for t in 1 2 4; do
	for K in 1 250 100M; do # a batch ends after each read or pair, after three or four reads, or only at the end
		set -- map -t $t -K $K "$IDX"
		rejected q three.fa "q q" "$@" "$TMPD/three.fa"
		rejected q four.fa "a b b q q" "$@" "$TMPD/four.fa"
		same_as "$@" "$TMPD/four-ok.fa"
		rejected q suffix.fa "a a q q" "$@" "$TMPD/suffix.fa"
		rejected q long.fa "a q q" "$@" "$TMPD/long.fa"
		for o in -P --hic; do rejected q three.fa "q q" "$@" $o "$TMPD/three.fa"; done
		rejected q three.fa "q/1 q/2" "$@" --chain-only "$TMPD/three.fa" # PAF, which adds /1 and /2
		accepted "a a q q b b c" "$@" "$TMPD/good.fa"
		for o in --pe=no "-x lr"; do accepted "q q q" "$@" $o "$TMPD/three.fa"; done

		saved=$hint hint=
		for o in "" --pe=no "-x lr"; do
			rejected q dup.fa "a a q q" "$@" $o "$TMPD/dup.fa" "$TMPD/dup.fa"
			same_as "$@" $o "$TMPD/dup-ok.fa" "$TMPD/dup-ok.fa"
		done
		rejected b mixed_1.fa "a a q r b b" "$@" "$TMPD/mixed_1.fa" "$TMPD/mixed_2.fa"
		rejected b last_2.fa "a b b" "$@" "$TMPD/last_1.fa" "$TMPD/last_2.fa"
		rejected q three.fa "q q" "$@" "$TMPD/three.fa" "$TMPD/three.fa" "$TMPD/three.fa"
		hint=$saved
	done
	saved=$hint hint=
	rejected q three.fa "q q" mem -t $t "$IDX" "$TMPD/three.fa"
	rejected q dup.fa "a a q q" mem -t $t "$IDX" "$TMPD/dup.fa" "$TMPD/dup.fa"
	hint=$saved
	accepted "a a q q b b c" mem -t $t "$IDX" "$TMPD/good.fa"
done
rejected q stdin "q q" map "$IDX" - < "$TMPD/three.fa"

# A full batch must not be extended over a whole run of reads with the same name. Here, 8 MB of them come from a pipe, far
# more than it and the read buffers hold, so cat can write them all only if map reads on.
awk 'BEGIN { s = sprintf("%100s", ""); gsub(/ /, "A", s); for (i = 0; i < 80000; ++i) print ">q\n" s }' > "$TMPD/run.fa"
rc=0
{ cat "$TMPD/run.fa" 2> /dev/null && : > "$TMPD/read-all"; } | "$MINIBWA" map -K 1 "$IDX" - > /dev/null 2>&1 || rc=$?
[ $rc -eq 1 ] || fail "exit $rc, expected 1: a long run of reads with the same name"
[ ! -e "$TMPD/read-all" ] || fail "read a whole run of reads with the same name"

[ $n_fail -eq 0 ] || exit 1
echo "ok   map-same-name"
