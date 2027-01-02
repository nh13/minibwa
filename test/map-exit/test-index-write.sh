#!/bin/sh
# index and fa2bit must exit 1 and name the file if the .l2b or pac output can't be opened or written.
# A failed index must not leave a new BWT that loads with the .l2b of another reference.
# Usage: test-index-write.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/index-write.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
IDX=$TMPD/ref
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" 2> "$TMPD/err" || rc=$?
}

limited() { # <blocks> <command...>; a file-size limit stands in for a full disk; with SIGXFSZ ignored, write() fails
	blocks=$1; shift # of 512 or 1024 bytes, depending on the shell
	run sh -c 'trap "" XFSZ; ulimit -f "$1"; shift; exec "$@"' sh "$blocks" "$@"
}

reported() { # <case> <file>; the last run must have failed with one error, which names the file
	[ $rc -eq 1 ] || fail "$1: exit $rc, expected 1"
	[ "$(grep -c '^ERROR' "$TMPD/err")" -eq 1 ] || fail "$1: expected one error message"
	grep '^ERROR' "$TMPD/err" | grep -qF "\"$2\"" || fail "$1: $2 not named in the error"
}

emptied() { # <case> <extensions...>; the last run must have emptied these files of $IDX and no others, and said so
	what=$1; shift
	[ "$(grep -c '^WARNING: emptied' "$TMPD/err")" -eq $# ] || fail "$what: expected $# file(s) reported as emptied"
	for ext2 in "$@"; do
		grep -qF "WARNING: emptied \"$IDX.$ext2\"" "$TMPD/err" || fail "$what: .$ext2 not reported as emptied"
		[ -f "$IDX.$ext2" ] && [ ! -s "$IDX.$ext2" ] || fail "$what: .$ext2 not empty"
	done
}

gen_fa() { # <length> <seed> <comment length>
	awk -v len="$1" -v x="$2" -v n="$3" 'BEGIN {
		printf ">chr1 "
		for (i = 0; i < n; ++i) printf "c"
		printf "\n"
		for (i = 0; i < len; ++i) { x = (x * 16807) % 2147483647; printf "%s", substr("ACGT", int(x / 1000) % 4 + 1, 1) }
		printf "\n"
	}'
}

gen_fa 6000 1 0 > "$TMPD/a.fa"
gen_fa 6000 2 300000 > "$TMPD/b.fa" # the same length as a.fa; the comment makes .l2b the largest index file
gen_fa 60000 3 0 > "$TMPD/long.fa"
gen_fa 6001 4 0 > "$TMPD/odd.fa" # not a multiple of 4
sed -n 2p "$TMPD/a.fa" | cut -c 1001-1150 | sed 's/^/>r\
/' > "$TMPD/reads.fa"

# fa2bit. The output for a.fa fits in the stdio buffer, so only fclose() fails.
mkdir "$TMPD/dir" # can't be opened for writing, even by root
for opt in "" -p "-p -2"; do
	run "$MINIBWA" fa2bit $opt "$TMPD/a.fa" "$TMPD/dir"
	reported "fa2bit $opt, open" "$TMPD/dir"
	for fa in a long; do
		limited 1 "$MINIBWA" fa2bit $opt "$TMPD/$fa.fa" "$TMPD/out"
		reported "fa2bit $opt, write $fa" "$TMPD/out"
		limited 1 "$MINIBWA" fa2bit $opt "$TMPD/$fa.fa" - > "$TMPD/out"
		reported "fa2bit $opt, write $fa to stdout" stdout
		run "$MINIBWA" fa2bit $opt "$TMPD/$fa.fa" "$TMPD/out"
		[ $rc -eq 0 ] || fail "fa2bit $opt: exit $rc on $fa.fa"
		run "$MINIBWA" fa2bit $opt "$TMPD/$fa.fa" - > "$TMPD/out2"
		[ $rc -eq 0 ] || fail "fa2bit $opt: exit $rc on $fa.fa to stdout"
		cmp -s "$TMPD/out" "$TMPD/out2" || fail "fa2bit $opt: file and stdout differ for $fa.fa"
	done
done

# A pac file holds 4 bases a byte, an empty byte if the last one is full, then the number of bases in the last one.
for len in 6000 6001; do
	case $len in 6000) fa=a;; *) fa=odd;; esac
	for strands in 1 2; do
		case $strands in 1) opt=-p;; *) opt="-p -2";; esac
		n=$((len * strands))
		run "$MINIBWA" fa2bit $opt "$TMPD/$fa.fa" "$TMPD/out"
		[ $(($(wc -c < "$TMPD/out"))) -eq $((n / 4 + 2)) ] || fail "fa2bit $opt: wrong size for $len bp"
		[ $(($(tail -c 1 "$TMPD/out" | od -An -tu1))) -eq $((n % 4)) ] || fail "fa2bit $opt: wrong last byte for $len bp"
	done
done

# -l builds the BWT from pac files, the default from memory. The index files must be the same.
for fa in a odd; do
	rm -rf "$TMPD/mem" "$TMPD/pac"; mkdir "$TMPD/mem" "$TMPD/pac"
	run "$MINIBWA" index --meth "$TMPD/$fa.fa" "$TMPD/mem/ref"
	[ $rc -eq 0 ] || fail "index --meth: exit $rc on $fa.fa"
	run "$MINIBWA" index -l --meth "$TMPD/$fa.fa" "$TMPD/pac/ref"
	[ $rc -eq 0 ] || fail "index -l --meth: exit $rc on $fa.fa"
	for ext in l2b mbw mbw.fp meth.mbw; do
		cmp -s "$TMPD/mem/ref.$ext" "$TMPD/pac/ref.$ext" || fail "index -l --meth: .$ext differs from index --meth for $fa.fa"
	done
done

not_mapped() { # <case> <map options>
	{ run "$MINIBWA" map $2 "$IDX" "$TMPD/reads.fa" > "$TMPD/out.sam"; } 2> /dev/null # the shell reports that map aborted
	[ $rc -ne 0 ] || fail "$1: map accepted the index"
	[ ! -s "$TMPD/out.sam" ] || fail "$1: map wrote output"
}

old_index() { # an index of a.fa at $IDX
	rm -rf "$IDX".*
	cp "$TMPD/good/ref".* "$TMPD"
}

mkdir "$TMPD/good"
run "$MINIBWA" index --meth "$TMPD/a.fa" "$TMPD/good/ref"
[ $rc -eq 0 ] || fail "index: exit $rc on a.fa"
old_index
for meth in "" --meth; do
	run "$MINIBWA" map $meth "$IDX" "$TMPD/reads.fa" > "$TMPD/out.sam"
	[ $rc -eq 0 ] || fail "map $meth: exit $rc on a good index"
	grep -q '^r	' "$TMPD/out.sam" || fail "map $meth: no record with a good index"
done

# With -l --meth, the writes fail before l2b_save_pac_meth() and the second l2b_save(): a size limit
# that stops those also stops an earlier write. Only their success is tested here.
for opt in "" --meth -l "-l --meth"; do
	case $opt in *--meth) meth=--meth;; *) meth=;; esac
	case $opt in
	"") new_bwt=mbw;;
	--meth) new_bwt='mbw meth.mbw';;
	*) new_bwt=;;
	esac
	name="index $opt"

	# .l2b can't be opened. The old one, put back afterwards, is what an unwritable file leaves.
	old_index
	rm "$IDX.l2b"; mkdir "$IDX.l2b"
	run "$MINIBWA" index $opt "$TMPD/b.fa" "$IDX"
	reported "$name, open" "$IDX.l2b"
	emptied "$name, open" $new_bwt
	rmdir "$IDX.l2b"; cp "$TMPD/good/ref.l2b" "$IDX.l2b"
	case $opt in
	-l*) # the pac data goes to .l2b before anything else is written
		for ext in mbw mbw.fp meth.mbw; do
			cmp -s "$TMPD/good/ref.$ext" "$IDX.$ext" || fail "$name, open: changed .$ext"
		done;;
	*) not_mapped "$name, open" "$meth";;
	esac

	# The BWT files fit within the limit, .l2b does not.
	old_index
	limited 200 "$MINIBWA" index $opt "$TMPD/b.fa" "$IDX"
	reported "$name, write" "$IDX.l2b"
	emptied "$name, write" $new_bwt
	not_mapped "$name, write" "$meth"

	# Running it again must give the same files as in an empty directory.
	rm -rf "$TMPD/new"; mkdir "$TMPD/new"
	run "$MINIBWA" index $opt "$TMPD/b.fa" "$TMPD/new/ref"
	[ $rc -eq 0 ] || fail "$name: exit $rc on b.fa"
	run "$MINIBWA" index $opt "$TMPD/b.fa" "$IDX"
	[ $rc -eq 0 ] || fail "$name: exit $rc on b.fa after a failed run"
	for f in "$TMPD/new/ref".*; do
		cmp -s "$f" "$IDX.${f##*/ref.}" || fail "$name: .${f##*/ref.} differs after a failed run"
	done
done

# -l writes pac data to .l2b first
for opt in -l "-l --meth"; do
	old_index
	limited 1 "$MINIBWA" index $opt "$TMPD/a.fa" "$IDX"
	reported "index $opt, write pac" "$IDX.l2b"
	not_mapped "index $opt, write pac" ""
done

# A file written after .mbw can't be opened, so the run never gets to .l2b and the old one stays.
for ext in mbw.fp meth.mbw; do
	old_index
	rm "$IDX.$ext"; mkdir "$IDX.$ext"
	run "$MINIBWA" index --meth "$TMPD/b.fa" "$IDX"
	case $ext in
	mbw.fp) reported "index --meth, open .$ext" "$IDX.$ext";;
	*) [ $rc -eq 1 ] || fail "index --meth, open .$ext: exit $rc, expected 1";; # mb_bwt_save() prints nothing if it can't open the file
	esac
	emptied "index --meth, open .$ext" mbw
	cmp -s "$TMPD/good/ref.l2b" "$IDX.l2b" || fail "index --meth, open .$ext: changed .l2b"
	not_mapped "index --meth, open .$ext" ""
done

# A reused .mbw was not written by the failed run, so it must stay.
old_index
rm "$IDX.l2b"; mkdir "$IDX.l2b"
run "$MINIBWA" index "$TMPD/a.fa" "$IDX"
reported "index, reused .mbw" "$IDX.l2b"
emptied "index, reused .mbw"
cmp -s "$TMPD/good/ref.mbw" "$IDX.mbw" || fail "index: changed a reused .mbw"

[ $n_fail -eq 0 ] || exit 1
echo "ok   index-write"
