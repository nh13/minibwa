#!/bin/sh
# After an index run that failed or was killed, the next one must not reuse a .mbw that is incomplete or
# belongs to another reference. A run that can't write all its files must leave the old index as it was.
# Usage: test-index-rebuild.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/index-rebuild.XXXXXX")
trap 'chmod -R u+w "$TMPD"; rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
WORK=$TMPD/work
IDX=$WORK/ref
ALL="l2b mbw mbw.fp sa.u4" # of index -u 3,4
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" 2> "$TMPD/err" || rc=$?
}

size() { echo $(($(wc -c < "$1"))); }

gen() { # <name> <seed>; writes <name>.fa and <name>.reads.fa, exact reads named by their position
	awk -v len=$LEN -v x="$2" -v reads="$TMPD/$1.reads.fa" 'BEGIN {
		for (i = 0; i < len; ++i) { x = (x * 16807) % 2147483647; s = s substr("ACGT", int(x / 1000) % 4 + 1, 1) }
		printf ">chr1\n%s\n", s
		for (i = 1001; i + 150 < len; i += 6000) printf ">%d\n%s\n", i, substr(s, i, 150) > reads
	}' > "$TMPD/$1.fa"
}

build() { # <name> <index options...>; indexes <name>.fa at $IDX
	fa=$1; shift
	run "$MINIBWA" index "$@" "$TMPD/$fa.fa" "$IDX"
}

mapped() { # <case> <name> <regimes>; the index at $IDX must place all the reads of <name>.fa
	n_reads=$(grep -c '^>' "$TMPD/$2.reads.fa")
	for regime in $3; do
		{ run "$MINIBWA" map --index-regime="$regime" "$IDX" "$TMPD/$2.reads.fa" > "$TMPD/out.sam"; } 2> /dev/null # the shell reports that map aborted
		[ $rc -eq 0 ] || fail "$1: map exits $rc on $2 with $regime"
		n_ok=$(awk '!/^@/ && $2 == 0 && $1 == $4 && $6 == "150M"' "$TMPD/out.sam" | wc -l)
		[ $((n_ok)) -eq "$n_reads" ] || fail "$1: $((n_ok)) of $n_reads reads of $2 in place with $regime"
	done
}

old_index() { # <extensions...>; these files of the index of a.fa
	rm -rf "$WORK"; mkdir "$WORK"
	for ext in "$@"; do cp "$TMPD/good_a/ref.$ext" "$IDX.$ext"; done
}

unchanged() { # <case> <extensions...>; the index has these files as they were, and no others
	what=$1; shift
	for ext in "$@"; do
		cmp -s "$TMPD/good_a/ref.$ext" "$IDX.$ext" || fail "$what: changed .$ext"
	done
	[ "$(ls -A "$WORK" | wc -l)" -eq $# ] || fail "$what: the files are now $(ls -A "$WORK" | tr '\n' ' ')"
}

reported() { # <case> <file>; the last run must have failed with one error, which names the file
	[ $rc -eq 1 ] || fail "$1: exit $rc, expected 1"
	[ "$(grep -c '^ERROR' "$TMPD/err")" -eq 1 ] || fail "$1: expected one error message"
	grep '^ERROR' "$TMPD/err" | grep -qF "\"$2\"" || fail "$1: $2 not named in the error"
	! grep -q '^WARNING: emptied' "$TMPD/err" || fail "$1: emptied a file"
}

recovers() { # <case>; indexing either reference over what is at $IDX must work as in an empty directory
	rm -rf "$TMPD/left"; mkdir "$TMPD/left"
	cp "$IDX".* "$TMPD/left"
	for next in a b; do
		rm -rf "$IDX".*; cp "$TMPD/left/ref".* "$WORK"
		build $next -u 3,4
		[ $rc -eq 0 ] || fail "$1, then $next: index exits $rc"
		for ext in $ALL; do
			cmp -s "$TMPD/good_$next/ref.$ext" "$IDX.$ext" || fail "$1, then $next: wrong .$ext"
		done
		mapped "$1, then $next" $next "sa8 sa16"
	done
}

# With this length, a limit of 30 KB lets -l write the pac data (30702 bytes) but not the raw BWT (30740 bytes).
LEN=61400
gen a 1
gen b 2
mkdir "$WORK"
for ref in a b; do
	build $ref -u 3,4
	[ $rc -eq 0 ] || { echo "FAIL index: exit $rc on $ref.fa"; exit 1; }
	mapped "fresh index" $ref "sa8 sa16"
	mkdir "$TMPD/good_$ref"; mv "$IDX".* "$TMPD/good_$ref"
	build $ref --meth
	[ $rc -eq 0 ] || { echo "FAIL index --meth: exit $rc on $ref.fa"; exit 1; }
	mkdir "$TMPD/meth_$ref"; mv "$IDX.meth.mbw" "$TMPD/meth_$ref"; rm "$IDX".*
done
cp "$TMPD/meth_a/ref.meth.mbw" "$TMPD/good_a"

# A file-size limit stands in for a full disk. ulimit counts in 512 or 1024 bytes, depending on the shell.
sh -c 'trap "" XFSZ; ulimit -f 1; head -c 4096 /dev/zero > "$1"' sh "$TMPD/unit" 2> /dev/null || :
unit=$(size "$TMPD/unit")
case $unit in 512|1024) ;; *) echo "FAIL ulimit -f has no effect"; exit 1;; esac

# .mbw has 48 bytes of header, about 61 KB of BWT data and 120 KB of suffix array.
for opt in "" -l; do
	for kb in 30 45 100; do
		[ "$opt" = -l ] || [ $kb -ne 30 ] || continue
		for how in error kill; do # with SIGXFSZ ignored, write() fails; otherwise the signal kills index
			name="index $opt, $how at $kb KB"
			case $how in error) ignore='trap "" XFSZ';; *) ignore=:;; esac
			old_index $ALL
			{ run sh -c "$ignore"'; ulimit -c 0; ulimit -f "$1"; shift; exec "$@"' sh $((kb * 1024 / unit)) \
				"$MINIBWA" index $opt "$TMPD/b.fa" "$IDX"; } 2> /dev/null
			case $how in
			error) [ $rc -eq 1 ] || fail "$name: exit $rc, expected 1";;
			*) [ $rc -gt 128 ] || fail "$name: exit $rc, expected a signal";;
			esac
			# stdio may hold back the end of what was written before the signal
			n=$(size "$IDX.mbw")
			[ "$n" -gt $((kb * 1024 - 20000)) ] && [ "$n" -le $((kb * 1024)) ] || fail "$name: .mbw has $n bytes"
			# a run stopped a moment later could have left a complete .mbw of b.fa
			! cmp -s "$TMPD/good_a/ref.mbw.fp" "$IDX.mbw.fp" || fail "$name: the fingerprint of a.fa is still there"
			recovers "$name"
		done
	done

	# A rebuild works in a directory that the user can't write to. Root can write to it anyway.
	if [ "$(id -u)" -ne 0 ]; then
		name="index $opt, read-only directory"
		old_index l2b mbw mbw.fp
		chmod a-w "$WORK"
		build b $opt
		chmod u+w "$WORK"
		[ $rc -eq 0 ] || fail "$name: exit $rc"
		for ext in l2b mbw mbw.fp; do
			cmp -s "$TMPD/good_b/ref.$ext" "$IDX.$ext" || fail "$name: wrong .$ext"
		done
		mapped "$name" b sa8
	fi
done

# Nothing may change if a file that index has to write can't be opened or created, or an old sidecar can't be
# removed. A directory in its place stops even root.
blocked() { # <extension> <reference> <index options...>; the old index is in $old
	ext1=$1; next=$2; shift 2
	what2="index $*, $next over a, blocked .$ext1"
	old_index $old
	rm -f "$IDX.$ext1"; mkdir "$IDX.$ext1"
	build $next "$@"
	reported "$what2" "$IDX.$ext1"
	rmdir "$IDX.$ext1"
	left=
	for ext in $old; do [ $ext = $ext1 ] || left="$left $ext"; done
	unchanged "$what2" $left
}
for meth in "" --meth; do
	old="$ALL${meth:+ meth.mbw}"
	for opt in "" -l; do
		for ext0 in l2b mbw mbw.fp sa.u5 ${meth:+meth.mbw}; do blocked $ext0 b $opt $meth; done
	done
	for ext0 in l2b ${meth:+meth.mbw}; do blocked $ext0 a $meth; done # reuses .mbw
done
old=$ALL
for next in a b; do
	for ext0 in l2b sa.u4 sa.u6; do blocked $ext0 $next -u 3,4,6; done
done

# A missing file that can't be created must be found as early. Root can create it anyway.
if [ "$(id -u)" -ne 0 ]; then
	for args in "b --meth" "b -l --meth" "b -u 3,4" "a --meth" "a -u 3,4"; do
		name="index, $args, read-only directory"
		old_index l2b mbw mbw.fp
		chmod a-w "$WORK"
		build $args
		chmod u+w "$WORK"
		case $args in *--meth) ext0=meth.mbw;; *) ext0=sa.u4;; esac
		reported "$name" "$IDX.$ext0"
		unchanged "$name" l2b mbw mbw.fp
		mapped "$name" a sa8
	done
fi

# A dangling symlink is not removed, nor is an empty file left where it points.
old_index l2b mbw mbw.fp
ln -s target "$IDX.meth.mbw"
mkdir "$IDX.sa.u5"
build b --meth
reported "dangling symlink" "$IDX.sa.u5"
[ -L "$IDX.meth.mbw" ] && [ ! -e "$IDX.meth.mbw" ] || fail "dangling symlink: changed"
rmdir "$IDX.sa.u5"
build b --meth
[ $rc -eq 0 ] && cmp -s "$TMPD/meth_b/ref.meth.mbw" "$WORK/target" || fail "dangling symlink: exit $rc, or wrong .meth.mbw"

# An incomplete .mbw beside a fingerprint that matches, as earlier versions and partial copies left.
# map must not use its complete BWT data with the sidecar either.
bad_mbw() { # <case>
	{ run "$MINIBWA" map --index-regime=sa16 "$IDX" "$TMPD/a.reads.fa" > "$TMPD/out.sam"; } 2> /dev/null
	[ $rc -ne 0 ] || fail "$1: map accepted it"
	[ ! -s "$TMPD/out.sam" ] || fail "$1: map wrote output"
	recovers "$1"
	rm -rf "$IDX".*; cp "$TMPD/left/ref".* "$WORK"
	build a
	grep '^WARNING' "$TMPD/err" | grep -F "\"$IDX.mbw\"" | grep -q 'sa\.u' || fail "$1: no warning about the rebuild"
	[ ! -e "$IDX.sa.u4" ] || fail "$1: kept the old sidecar"
}
n=$(size "$TMPD/good_a/ref.mbw")
for from in a b; do
	for cut in $((n - 1)) 100000 61000; do
		old_index $ALL
		head -c $cut "$TMPD/good_$from/ref.mbw" > "$IDX.mbw"
		[ "$(size "$IDX.mbw")" -eq $cut ] || fail "cannot cut .mbw of $from to $cut bytes"
		bad_mbw "$cut bytes of .mbw of $from"
	done
done

# The number of suffix array entries does not fit the reference.
n_sa=$(((LEN * 2 + 8) / 8))
old_index $ALL
printf '\1\0\0\0\0\0\0\0' | dd of="$IDX.mbw" bs=1 seek=$((n - n_sa * 8 - 8)) conv=notrunc 2> /dev/null
[ "$(size "$IDX.mbw")" -eq "$n" ] || fail "wrong n_sa: changed the size"
bad_mbw "wrong n_sa"

# A good .mbw is still reused to add a density, even if it can't be written.
old_index l2b mbw mbw.fp
touch -t 200001010000 "$IDX.mbw" "$IDX.mbw.fp"
chmod a-w "$IDX.mbw" "$IDX.mbw.fp"
build a -u 3,4
[ $rc -eq 0 ] || fail "reuse: exit $rc"
! grep -q '^WARNING' "$TMPD/err" || fail "reuse: printed a warning"
unchanged reuse $ALL
for ext in mbw mbw.fp; do
	[ -z "$(find "$IDX.$ext" -newer "$TMPD/a.fa")" ] || fail "reuse: rewrote .$ext"
done

[ $n_fail -eq 0 ] || exit 1
echo "ok   index-rebuild"
