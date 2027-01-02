#!/bin/sh
# index and fa2bit must exit 1 and name the FASTA if it can't be opened, or is truncated or corrupt, and must
# then leave the files at the output prefix alone. Intact files must give the same index however they are
# compressed. MB_STOCK or BASELINE names a stock minibwa to compare the output of fa2bit with as well.
# Usage: test-index.sh [minibwa]
set -eu
STOCK=${MB_STOCK:-${BASELINE:-}}
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/index-exit.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
}

byte() { for b in "$@"; do printf "\\$(printf %o "$b")"; done; }

bgzf() { # one BGZF block holding stdin: a gzip member with the block's size in an extra field
	gzip -nc > "$TMPD/block"
	size=$(($(wc -c < "$TMPD/block") + 8 - 1))
	printf '\037\213\010\004\000\000\000\000\000\377\006\000BC\002\000'
	byte $((size % 256)) $((size / 256))
	tail -c +11 "$TMPD/block"
}

same_dir() { # <dir> <dir>; the same files with the same content
	diff -r "$1" "$2" > /dev/null
}

# three contigs; the second gzip member starts inside the second one
gzip -dc "$TDIR/chrM-human.fa.gz" > "$TMPD/m.fa"
{ cat "$TMPD/m.fa"; printf '>b a comment\n'; tail -n +100 "$TMPD/m.fa"; printf '>c\nACGTNNNNacgtACGTTGCA\n'; } > "$TMPD/ref.fa"
head -n 300 "$TMPD/ref.fa" > "$TMPD/p1.fa"
tail -n +301 "$TMPD/ref.fa" > "$TMPD/p2.fa"
gzip -nc "$TMPD/p1.fa" > "$TMPD/p1.gz"
gzip -nc "$TMPD/p2.fa" > "$TMPD/p2.gz"
gzip -nc "$TMPD/ref.fa" > "$TMPD/one.gz"
n=$(wc -c < "$TMPD/one.gz")
n1=$(wc -c < "$TMPD/p1.gz")
n2=$((n1 + $(wc -c < "$TMPD/p2.gz")))

mkdir "$TMPD/good" "$TMPD/bad"
cp "$TMPD/ref.fa" "$TMPD/good/plain.fa"
cp "$TMPD/one.gz" "$TMPD/good/one.fa.gz"
cat "$TMPD/p1.gz" "$TMPD/p2.gz" > "$TMPD/good/members.fa.gz"
{ bgzf < "$TMPD/p1.fa"; bgzf < "$TMPD/p2.fa"; bgzf < /dev/null; } > "$TMPD/good/bgzf.fa.gz"
{ cat "$TMPD/one.gz"; head -c 1000 /dev/zero; } > "$TMPD/good/padded.fa.gz"
named() { # <gzip file> <n>; the same file with an n-byte file name in its header, which makes it n + 1 bytes longer
	printf '\037\213\010\010'; head -c 10 "$1" | tail -c 6; head -c $2 /dev/zero | tr '\000' x; printf '\000'; tail -c +11 "$1"
}
# a size that is a multiple of zlib's buffer
named "$TMPD/one.gz" $((8192 - (n + 1) % 8192)) > "$TMPD/good/size-8k.fa.gz"
[ $(($(wc -c < "$TMPD/good/size-8k.fa.gz") % 8192)) -eq 0 ] || fail "setup: size-8k.fa.gz has the wrong size"
# gzin.h reads 128 KB (MB_GZ_BUF) at a time. Here the first byte of the second member is the last one of the second read,
# and has to be kept for the third.
{ named "$TMPD/p1.gz" $((262143 - n1 - 1)); cat "$TMPD/p2.gz"; } > "$TMPD/good/split.fa.gz"
[ $(wc -c < "$TMPD/good/split.fa.gz") -eq $((262143 + n2 - n1)) ] || fail "setup: split.fa.gz has the wrong size"
for f in "$TMPD"/good/*.gz; do
	[ "$f" = "$TMPD/good/padded.fa.gz" ] || gzip -t "$f" || fail "setup: $f is not valid"
done

# cut short
head -c 1 "$TMPD/one.gz" > "$TMPD/bad/cut-first.fa.gz"
head -c 5 "$TMPD/one.gz" > "$TMPD/bad/cut-head.fa.gz"
head -c $((n / 2)) "$TMPD/one.gz" > "$TMPD/bad/cut-data.fa.gz"
head -c $((n - 3)) "$TMPD/one.gz" > "$TMPD/bad/cut-tail.fa.gz"
head -c $((n1 + 1)) "$TMPD/good/members.fa.gz" > "$TMPD/bad/cut2-first.fa.gz"
head -c $((n1 + 5)) "$TMPD/good/members.fa.gz" > "$TMPD/bad/cut2-head.fa.gz"
head -c $(((n1 + n2) / 2)) "$TMPD/good/members.fa.gz" > "$TMPD/bad/cut2-data.fa.gz"
head -c $((n2 - 3)) "$TMPD/good/members.fa.gz" > "$TMPD/bad/cut2-tail.fa.gz"
# The FASTA parser stops at a malformed record, here the first one. The damage is after the 16 KB it has read by then.
{ printf '>x\nACGT\n+\nIIIIII\n'; cat "$TMPD/ref.fa"; } | gzip -nc > "$TMPD/stop.gz"
nx=$(wc -c < "$TMPD/stop.gz")
head -c $((nx - 3)) "$TMPD/stop.gz" > "$TMPD/bad/cut-stop.fa.gz"
# other data after the first member: a second member whose first byte is zero, plain text, and a member after zeros that
# take more than one read
{ cat "$TMPD/p1.gz"; printf '\000'; tail -c +2 "$TMPD/p2.gz"; } > "$TMPD/bad/after-magic.fa.gz"
cat "$TMPD/p1.gz" "$TMPD/p2.fa" > "$TMPD/bad/after-plain.fa.gz"
{ cat "$TMPD/p1.gz"; head -c 300000 /dev/zero; cat "$TMPD/p2.gz"; } > "$TMPD/bad/after-zeros.fa.gz"
# damaged
crc0() { head -c $(($(wc -c < "$1") - 8)) "$1"; printf '\000\000\000\000\000\000\000\000'; }
crc0 "$TMPD/one.gz" > "$TMPD/bad/crc.fa.gz"
crc0 "$TMPD/stop.gz" > "$TMPD/bad/crc-stop.fa.gz"
{ head -c $((n / 2)) "$TMPD/one.gz"; printf '\377\377\377\377\377\377\377\377'; tail -c +$((n / 2 + 9)) "$TMPD/one.gz"; } > "$TMPD/bad/damaged.fa.gz"
# an invalid block type after 32 KB of good data, twice the FASTA parser's buffer, so that one read returns only the
# error. There is no newline in the buffer to stop a parser that goes on after it; see the sanitizer check below.
{ printf '>a\n'; cat "$TMPD/m.fa" "$TMPD/m.fa" | grep -v '>' | tr -d '\n'; } | head -c 32768 > "$TMPD/32k"
[ $(wc -c < "$TMPD/32k") -eq 32768 ] || fail "setup: 32k has the wrong size"
{ printf '\037\213\010\000\000\000\000\000\000\003\000'; byte 0 128 255 127; cat "$TMPD/32k"; printf '\377\377\377\377\377\377'; } > "$TMPD/bad/block.fa.gz"
for f in "$TMPD"/bad/*; do
	if gzip -t "$f" 2> /dev/null; then fail "setup: $f is valid"; fi
done
mkdir "$TMPD/bad/dir" # it can be opened, but read() fails

bad_error() { # <FASTA> <its name in the message>; is the right error in $TMPD/err?
	case ${1##*/} in
		missing*) grep -qF "ERROR: failed to open file '$2': " "$TMPD/err" ;;
		cut*) grep -qxF "ERROR: failed to read file: $2: unexpected end of file" "$TMPD/err" ;;
		after*) grep -qxF "ERROR: failed to read file: $2: unexpected data after a gzip member" "$TMPD/err" ;;
		*) grep -qF "ERROR: failed to read file: $2: " "$TMPD/err" ;; # the reason is zlib's or the system's
	esac
}

check() { # <all or some of the files> <name> <output name> <command and options...>; it takes <FASTA> <output>
	which=$1 name=$2 to=$3; shift 3
	mkdir "$TMPD/$name" "$TMPD/$name/want"
	run "$MINIBWA" "$@" "$TMPD/ref.fa" "$TMPD/$name/want/$to"
	[ $rc -eq 0 ] || fail "$name: exit $rc on valid input"
	for f in "$TMPD"/good/*; do
		case $which:${f##*/} in all:*|some:members*) ;; *) continue;; esac
		for from in file pipe; do
			rm -rf "$TMPD/got"; mkdir "$TMPD/got"
			if [ $from = file ]; then run "$MINIBWA" "$@" "$f" "$TMPD/got/$to"
			else cat "$f" | { run "$MINIBWA" "$@" - "$TMPD/got/$to"; echo $rc > "$TMPD/rc"; }; rc=$(cat "$TMPD/rc"); fi
			[ $rc -eq 0 ] || fail "$name: exit $rc on valid ${f##*/} from a $from"
			same_dir "$TMPD/got" "$TMPD/$name/want" || fail "$name: different output for ${f##*/} from a $from"
		done
	done
	for f in "$TMPD"/bad/* "$TMPD/missing.fa"; do
		case $which:${f##*/} in all:*|some:cut-data.*|some:cut2-tail.*|some:missing*) ;; *) continue;; esac
		for from in file pipe; do
			rm -rf "$TMPD/got" "$TMPD/old"; mkdir "$TMPD/got"; cp -R "$TMPD/$name/want" "$TMPD/old"
			for out in got old; do # no files at the prefix, and an index from an earlier run
				if [ $from = file ]; then
					run "$MINIBWA" "$@" "$f" "$TMPD/$out/$to"
					what=$f
				else
					[ -f "$f" ] || continue
					cat "$f" | { run "$MINIBWA" "$@" - "$TMPD/$out/$to"; echo $rc > "$TMPD/rc"; }; rc=$(cat "$TMPD/rc")
					what=stdin
				fi
				[ $rc -eq 1 ] || fail "$name: exit $rc on bad ${f##*/} from a $from, expected 1"
				bad_error "$f" "$what" || fail "$name: wrong error for ${f##*/} from a $from"
			done
			[ -z "$(ls -A "$TMPD/got")" ] || fail "$name: left files behind for ${f##*/} from a $from"
			same_dir "$TMPD/old" "$TMPD/$name/want" || fail "$name: changed the existing output for ${f##*/} from a $from"
		done
	done
}

check all index ref index
check some meth ref index --meth
check some fa2bit ref.l2b fa2bit
check some pac ref.pac fa2bit -p -2
if [ -n "$STOCK" ]; then
	"$STOCK" fa2bit "$TMPD/ref.fa" "$TMPD/stock.l2b" 2> /dev/null || fail "stock fa2bit"
	"$STOCK" fa2bit -p -2 "$TMPD/ref.fa" "$TMPD/stock.pac" 2> /dev/null || fail "stock fa2bit -p -2"
	cmp "$TMPD/stock.l2b" "$TMPD/fa2bit/want/ref.l2b" || fail "fa2bit: different from stock"
	cmp "$TMPD/stock.pac" "$TMPD/pac/want/ref.pac" || fail "fa2bit -p -2: different from stock"
fi

# the first byte arrives on its own
{ head -c 1 "$TMPD/one.gz"; sleep 1; tail -c +2 "$TMPD/one.gz"; } | "$MINIBWA" fa2bit - "$TMPD/slow.l2b" 2> /dev/null || fail "slow pipe: failed"
cmp "$TMPD/slow.l2b" "$TMPD/fa2bit/want/ref.l2b" || fail "slow pipe: different output"

# without a prefix, the files go beside the FASTA
mkdir "$TMPD/beside"
cp "$TMPD/one.gz" "$TMPD/beside/good.fa.gz"
cp "$TMPD/bad/cut-data.fa.gz" "$TMPD/beside/cut.fa.gz"
run "$MINIBWA" index "$TMPD/beside/good.fa.gz"
[ $rc -eq 0 ] || fail "index without a prefix: exit $rc on valid input"
for f in "$TMPD"/index/want/ref.*; do
	cmp "$f" "$TMPD/beside/good.fa.gz.${f##*/ref.}" || fail "index without a prefix: different ${f##*/}"
done
run "$MINIBWA" index "$TMPD/beside/cut.fa.gz"
[ $rc -eq 1 ] || fail "index without a prefix: exit $rc, expected 1"
[ "$(ls "$TMPD/beside" | grep -c '^cut')" -eq 1 ] || fail "index without a prefix: left files behind"

run "$MINIBWA" fa2bit "$TMPD/one.gz" -
[ $rc -eq 0 ] && cmp "$TMPD/out" "$TMPD/fa2bit/want/ref.l2b" || fail "fa2bit to stdout: exit $rc or different output"
run "$MINIBWA" fa2bit "$TMPD/bad/cut-data.fa.gz" -
[ $rc -eq 1 ] && [ ! -s "$TMPD/out" ] || fail "fa2bit to stdout: exit $rc or some output on bad input"

# If the FASTA parser takes the -1 of a failed read for a length, only a sanitizer is sure to notice. Look at its report:
# its exit status is 1 on Linux, like that of a failed import.
cat > "$TMPD/import.c" <<'EOF'
#include "l2bit.h"
int main(int argc, char *argv[])
{
	l2b_t *l2b = argc > 1? l2b_import(argv[1], 11) : 0;
	if (l2b == 0) return 1;
	l2b_destroy(l2b);
	return 0;
}
EOF
echo 'int main(void) { return 0; }' > "$TMPD/empty.c"
if ${CC:-cc} -fsanitize=address "$TMPD/empty.c" -o "$TMPD/empty" > /dev/null 2>&1 && "$TMPD/empty" > /dev/null 2>&1; then
	export ASAN_OPTIONS=detect_leaks=0
	SRC=$TDIR/..
	${CC:-cc} -std=gnu99 -g -O1 -fsanitize=address -I"$SRC" "$TMPD/import.c" "$SRC/l2bit.c" "$SRC/kommon.c" -lz -lm -lpthread -o "$TMPD/import" || fail "sanitizer: does not build"
	run "$TMPD/import" "$TMPD/one.gz"
	[ $rc -eq 0 ] || fail "sanitizer: exit $rc on valid input"
	run "$TMPD/import" "$TMPD/bad/block.fa.gz"
	if grep -q AddressSanitizer "$TMPD/err"; then fail "sanitizer: memory error on block.fa.gz"; fi
	bad_error "$TMPD/bad/block.fa.gz" "$TMPD/bad/block.fa.gz" || fail "sanitizer: wrong error for block.fa.gz"
else echo "SKIP sanitizer check: ${CC:-cc} can't build or run with -fsanitize=address"; fi

# map and mem share the reader. They report a cut to the first byte too, but ignore other data after the last member.
gzip -nc "$TMPD/m.fa" > "$TMPD/read.gz"
head -c 1 "$TMPD/read.gz" > "$TMPD/cut-read.gz"
{ cat "$TMPD/read.gz"; echo junk; } > "$TMPD/junk.gz"
for cmd in map mem; do
	run "$MINIBWA" $cmd "$TMPD/index/want/ref" "$TMPD/cut-read.gz"
	[ $rc -eq 1 ] && bad_error "$TMPD/cut-read.gz" "$TMPD/cut-read.gz" || fail "$cmd: exit $rc or wrong error for cut-read.gz"
	for f in read junk; do
		run "$MINIBWA" $cmd "$TMPD/index/want/ref" "$TMPD/$f.gz"
		[ $rc -eq 0 ] || fail "$cmd: exit $rc on $f.gz"
		grep -v '^@' "$TMPD/out" > "$TMPD/$f.rec" || fail "$cmd: no records for $f.gz"
	done
	cmp "$TMPD/read.rec" "$TMPD/junk.rec" || fail "$cmd: different records with data after the last member"
done

# an empty file is valid and gives an index without contigs
: > "$TMPD/empty.fa"
gzip -nc "$TMPD/empty.fa" > "$TMPD/empty.fa.gz"
mkdir "$TMPD/empty1" "$TMPD/empty2"
run "$MINIBWA" index "$TMPD/empty.fa" "$TMPD/empty1/ref"
[ $rc -eq 0 ] && [ "$(wc -c < "$TMPD/empty1/ref.l2b")" -eq 64 ] || fail "empty file: exit $rc or a wrong index"
run "$MINIBWA" index "$TMPD/empty.fa.gz" "$TMPD/empty2/ref"
[ $rc -eq 0 ] && same_dir "$TMPD/empty1" "$TMPD/empty2" || fail "empty gzip file: exit $rc or a different index"

[ $n_fail -eq 0 ] || exit 1
echo "ok   index exit status"
