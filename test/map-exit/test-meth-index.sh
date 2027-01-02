#!/bin/sh
# map --meth must refuse a .meth.mbw that does not match the .l2b beside it. index without --meth must remove one
# unless the old .l2b shows that it is of the same reference. A failed index must not leave a mixed pair.
# Usage: test-meth-index.sh [minibwa]   (set MB_STOCK to also check indexes made by a stock minibwa)
# Run it in a built checkout: it links test/idx-len-load.c with libminibwa.a; for asan=1, set CFLAGS=-fsanitize=address.
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/meth-index.XXXXXX")
trap 'chmod -R u+w "$TMPD"; rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
IDX=$TMPD/work/ref
ROOT=$TDIR/..
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" 2> "$TMPD/err" || rc=$?
}

setup() { # a command that must work for the test to mean anything
	"$@" > "$TMPD/log" 2>&1 || { cat "$TMPD/log"; echo "FAIL setup: $*"; exit 1; }
}

gen_fa() { # <length of chr1> <length of chr2> <seed>
	awk -v len1="$1" -v len2="$2" -v x="$3" 'BEGIN {
		for (c = 1; c <= 2; ++c) {
			printf ">chr%d\n", c
			for (i = 0; i < (c == 1? len1 : len2); ++i) { x = (x * 16807) % 2147483647; printf "%s", substr("ACGT", int(x / 1000) % 4 + 1, 1) }
			printf "\n"
		}
	}'
}

gen_reads() { # 120 bp reads with every C converted to T, named <contig>:<position>; <fasta>
	awk '/^>/ { c = substr($1, 2); next }
		{ for (i = 101; i + 120 <= length($0); i += 500) { s = substr($0, i, 120); gsub(/C/, "T", s); printf ">%s:%d\n%s\n", c, i, s } }' "$1"
}

gen_fa 9000 6000 1 > "$TMPD/a.fa"
gen_fa 9000 6000 2 > "$TMPD/same.fa" # the same lengths as a.fa
gen_fa 7000 4000 3 > "$TMPD/short.fa"
gen_fa 9000 9000 4 > "$TMPD/long.fa"
# a.fa with one changed base, which hardly changes the BWT
awk 'NR == 2 { b = substr($0, 4500, 1); $0 = substr($0, 1, 4499) (b == "A"? "C" : "A") substr($0, 4501) } { print }' "$TMPD/a.fa" > "$TMPD/snp.fa"
# a.fa with about 1% of its bases changed
awk -v x=7 '/^>/ { print; next } {
		for (i = 1; i <= length($0); ++i) {
			b = substr($0, i, 1); x = (x * 16807) % 2147483647
			if (int(x / 1000) % 100 == 0) b = substr("CGTA", index("ACGT", b), 1)
			printf "%s", b
		}
		printf "\n"
	}' "$TMPD/a.fa" > "$TMPD/pct1.fa"
# two small contigs in one order and the other, after a large one: 0.02% of the positions differ
gen_fa 2000000 260 5 > "$TMPD/big.fa"
gen_fa 230 1 6 | sed -n '1s/chr1/chr3/p;2p' > "$TMPD/chr3.fa"
cat "$TMPD/big.fa" "$TMPD/chr3.fa" > "$TMPD/order1.fa"
{ sed -n 1,2p "$TMPD/big.fa"; cat "$TMPD/chr3.fa"; sed -n 3,4p "$TMPD/big.fa"; } > "$TMPD/order2.fa"
for r in a same short long snp pct1 order1 order2; do
	case $r in
	order*) sed 1,2d "$TMPD/$r.fa" > "$TMPD/small.fa"; gen_reads "$TMPD/small.fa" > "$TMPD/$r.reads.fa";; # the small contigs only
	*) gen_reads "$TMPD/$r.fa" > "$TMPD/$r.reads.fa";;
	esac
	mkdir "$TMPD/$r"
	setup "$MINIBWA" index --meth "$TMPD/$r.fa" "$TMPD/$r/ref"
done
setup "$MINIBWA" index -u 3,4 "$TMPD/a.fa" "$TMPD/a.u4"
LOW=-l # empty if minibwa was built with gpl=0, which has no index -l
if "$MINIBWA" index -l "$TMPD/a.fa" "$TMPD/low" 2>&1 | grep -q 'not compiled'; then LOW=; fi

for omp in -fopenmp ""; do # libminibwa.a may have been built with OpenMP
	built=1
	${CC:-cc} -std=c99 -O1 ${CFLAGS:-} -I"$ROOT" $omp "$TDIR/idx-len-load.c" "$ROOT/libminibwa.a" -lz -lm -lpthread -o "$TMPD/load" > "$TMPD/log" 2>&1 && break
	built=0
done
[ $built -eq 1 ] || { cat "$TMPD/log"; echo "FAIL setup: compile idx-len-load.c"; exit 1; }

old_index() { # the --meth index of <reference> at $IDX
	rm -rf "$TMPD/work"
	cp -R "$TMPD/$1" "$TMPD/work"
}

mapped() { # <case> <reference> [map options]; every read must map to where it came from
	name=$1 r=$2; shift 2
	run "$MINIBWA" map --meth "$@" "$IDX" "$TMPD/$r.reads.fa" > "$TMPD/out.sam"
	[ $rc -eq 0 ] || fail "$name: map --meth $* exited $rc"
	awk -v n="$(grep -c '>' "$TMPD/$r.reads.fa")" '!/^@/ { ++m; if ($1 != $3 ":" $4) ++bad } END { exit !(n > 0 && m == n && !bad) }' "$TMPD/out.sam" ||
		fail "$name: map --meth $* put reads in the wrong place"
}

refused() { # <case> <reference> [map options]
	name=$1 r=$2; shift 2
	{ run "$MINIBWA" map --meth "$@" "$IDX" "$TMPD/$r.reads.fa" > "$TMPD/out.sam"; } 2> /dev/null # the shell reports that map aborted
	[ $rc -ne 0 ] || fail "$name: map --meth $* accepted the index"
	[ ! -s "$TMPD/out.sam" ] || fail "$name: map --meth $* wrote output"
}

loaders() { # <case> <number of the 4 native loads that succeed>
	"$TMPD/load" "$IDX" meth > "$TMPD/log" 2>&1 || fail "$1: the loaders exited with an error"
	grep -qx "$2 of 4 loads succeeded" "$TMPD/log" || fail "$1: expected $2 of 4 loads to succeed"
}

intact() { # <case>; the files of a's index are as they were
	for ext in l2b mbw mbw.fp meth.mbw; do
		[ -L "$IDX.$ext" ] || cmp -s "$TMPD/a/ref.$ext" "$IDX.$ext" || fail "$1: changed .$ext"
	done
}

mismatch_reported() { grep '^\[ERROR\]' "$TMPD/err" | grep -qF "$IDX.meth.mbw" || fail "$1: no error that names .meth.mbw"; }
removal_reported() { grep '^WARNING: removed' "$TMPD/err" | grep -qF "$IDX.meth.mbw" || fail "$1: did not say that .meth.mbw was removed"; }

for r in a same short long snp pct1 order1 order2; do
	old_index $r
	mapped "$r" $r
	mapped "$r" $r --mmap
	loaders "$r" 4
done

# A matching pair must pass however many suffix array samples there are: all, some, or only the sentinel's.
gen_fa 240 10 5 > "$TMPD/small.fa"
gen_reads "$TMPD/small.fa" > "$TMPD/small.reads.fa"
for u in 0 3 12; do
	rm -rf "$TMPD/work"; mkdir "$TMPD/work"
	setup "$MINIBWA" index --meth -u $u "$TMPD/small.fa" "$IDX"
	mapped "250 bp, -u $u" small
	mapped "250 bp, -u $u" small --mmap
done

# A mismatched pair that is already on disk. A difference of one base is not caught here.
for r in same short long pct1; do
	old_index $r
	cp "$TMPD/a/ref.meth.mbw" "$IDX.meth.mbw"
	for opt in "" --mmap; do
		refused "a's .meth.mbw with $r" $r $opt
		mismatch_reported "a's .meth.mbw with $r"
	done
	loaders "a's .meth.mbw with $r" 0
	run "$MINIBWA" map "$IDX" "$TMPD/$r.reads.fa" > /dev/null
	[ $rc -eq 0 ] || fail "a's .meth.mbw with $r: map without --meth exited $rc"
done
# --mmap checks fewer samples, so it can miss this one
name="small contigs in another order"
old_index order2
cp "$TMPD/order1/ref.meth.mbw" "$IDX.meth.mbw"
refused "$name" order2
mismatch_reported "$name"
run "$MINIBWA" index "$TMPD/order2.fa" "$IDX"
[ $rc -eq 0 ] || fail "$name: index exited $rc"
removal_reported "$name"

for opt in "" $LOW; do
	# another reference
	for r in same short long snp; do
		name="index $opt, a then $r"
		old_index a
		run "$MINIBWA" index $opt "$TMPD/$r.fa" "$IDX"
		[ $rc -eq 0 ] || fail "$name: exit $rc"
		removal_reported "$name"
		[ ! -e "$IDX.meth.mbw" ] || fail "$name: .meth.mbw is still there"
		refused "$name" $r
		run "$MINIBWA" index $opt --meth "$TMPD/$r.fa" "$IDX"
		[ $rc -eq 0 ] || fail "$name: index --meth exited $rc"
		mapped "$name, then --meth" $r
	done

	# the same reference; .mbw.fp is missing from an index made by a stock minibwa
	for gone in none mbw.fp "mbw mbw.fp"; do
		name="index $opt, a again without $gone"
		old_index a
		for ext in $gone; do rm -f "$IDX.$ext"; done
		run "$MINIBWA" index $opt "$TMPD/a.fa" "$IDX"
		[ $rc -eq 0 ] || fail "$name: exit $rc"
		! grep -q 'meth\.mbw' "$TMPD/err" || fail "$name: message about a good .meth.mbw"
		cmp -s "$TMPD/a/ref.meth.mbw" "$IDX.meth.mbw" || fail "$name: changed .meth.mbw"
		mapped "$name" a
	done

	# without the old .l2b, or with that of another reference, nothing shows that a .meth.mbw is good
	for l2b in missing unreadable same snp; do
		name="index $opt, a again, .l2b $l2b"
		old_index a
		case $l2b in
		missing) rm "$IDX.l2b";;
		unreadable) echo junk > "$IDX.l2b";;
		*) cp "$TMPD/$l2b/ref.l2b" "$IDX.l2b";;
		esac
		run "$MINIBWA" index $opt "$TMPD/a.fa" "$IDX"
		[ $rc -eq 0 ] || fail "$name: exit $rc"
		removal_reported "$name"
		[ ! -e "$IDX.meth.mbw" ] || fail "$name: .meth.mbw is still there"
	done

	# a symlink is removed, its target is not
	name="index $opt, symlink"
	old_index a
	ln -sf "$TMPD/a/ref.meth.mbw" "$IDX.meth.mbw"
	run "$MINIBWA" index $opt "$TMPD/same.fa" "$IDX"
	[ $rc -eq 0 ] || fail "$name: exit $rc"
	removal_reported "$name"
	[ ! -L "$IDX.meth.mbw" ] || fail "$name: the link is still there"
	[ -s "$TMPD/a/ref.meth.mbw" ] || fail "$name: removed the target"

	# a file that is not a .meth.mbw is left alone, but not silently
	name="index $opt, unreadable .meth.mbw"
	old_index a
	echo junk > "$IDX.meth.mbw"
	run "$MINIBWA" index $opt "$TMPD/a.fa" "$IDX"
	[ $rc -eq 0 ] || fail "$name: exit $rc"
	grep '^WARNING' "$TMPD/err" | grep -qF "$IDX.meth.mbw" || fail "$name: no warning"
	[ "$(cat "$IDX.meth.mbw")" = junk ] || fail "$name: changed the file"
	refused "$name" a

	# If .meth.mbw can't be removed, the old index must survive, and so must what shows that the file is stale:
	# the run is repeated, with a reference that the samples can't tell from a. Root can remove a file from a
	# read-only directory.
	if [ "$(id -u)" -ne 0 ]; then
		name="index $opt, read-only directory"
		old_index a
		cp "$TMPD/a.u4.sa.u4" "$IDX.sa.u4"
		chmod a-w "$TMPD/work"
		for i in 1 2; do
			run "$MINIBWA" index $opt "$TMPD/snp.fa" "$IDX"
			[ $rc -eq 1 ] || fail "$name: exit $rc, expected 1"
			grep '^ERROR' "$TMPD/err" | grep -qF "$IDX.meth.mbw" || fail "$name: no error that names .meth.mbw"
			! grep -q 'sa\.u4' "$TMPD/err" || fail "$name: went for .sa.u4 first"
			intact "$name"
			mapped "$name" a
		done
		chmod u+w "$TMPD/work"
		run "$MINIBWA" index $opt "$TMPD/snp.fa" "$IDX"
		[ $rc -eq 0 ] || fail "$name, writable again: exit $rc"
		removal_reported "$name, writable again"
	fi
done

# index -l --meth can't open .meth.mbw, here a link into a directory that does not exist
name="index -l --meth, .meth.mbw can't be opened"
old_index a
ln -sf "$TMPD/none/ref.meth.mbw" "$IDX.meth.mbw"
for i in ${LOW:+1 2}; do
	run "$MINIBWA" index -l --meth "$TMPD/snp.fa" "$IDX"
	[ $rc -eq 1 ] || fail "$name: exit $rc, expected 1"
	grep '^ERROR' "$TMPD/err" | grep -qF "$IDX.meth.mbw" || fail "$name: no error that names .meth.mbw"
	intact "$name"
done

# index -l --meth fails at .mbw, after it has written the new .l2b. A file-size limit of 12 or 24 kB, depending
# on the shell, stands in for a full disk: .l2b and the BWT without its suffix array fit, .mbw does not.
for r in ${LOW:+same short snp}; do
	name="failed index -l --meth, a then $r"
	old_index a
	run sh -c 'trap "" XFSZ; ulimit -f 24; exec "$@"' sh "$MINIBWA" index -l --meth "$TMPD/$r.fa" "$IDX"
	[ $rc -eq 1 ] || fail "$name: exit $rc, expected 1"
	grep '^ERROR: failed to write' "$TMPD/err" | grep -qF "\"$IDX.mbw\"" || fail "$name: did not fail at .mbw"
	cmp -s "$TMPD/$r/ref.l2b" "$IDX.l2b" || fail "$name: .l2b is not the new one, so this tests nothing"
	refused "$name" $r
done

if [ -n "${MB_STOCK:-}" ]; then
	for opt in "" $LOW; do
		rm -rf "$TMPD/work"; mkdir "$TMPD/work"
		setup "$MB_STOCK" index $opt --meth "$TMPD/a.fa" "$IDX"
		mapped "stock index $opt" a
		cp "$IDX.meth.mbw" "$TMPD/stock.meth.mbw"
		run "$MINIBWA" index "$TMPD/a.fa" "$IDX"
		[ $rc -eq 0 ] || fail "stock index $opt, again: exit $rc"
		cmp -s "$TMPD/stock.meth.mbw" "$IDX.meth.mbw" || fail "stock index $opt, again: changed .meth.mbw"
		mapped "stock index $opt, again" a
	done
fi

[ $n_fail -eq 0 ] || exit 1
if [ -n "$LOW" ]; then echo "ok   meth-index"; else echo "ok   meth-index (without index -l: this minibwa was built with gpl=0)"; fi
