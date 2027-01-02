#!/bin/sh
# minibwa must give the same alignments however the reads are compressed, exit 1 on damage past the
# first gzip member, and still align the reads before the damage, whichever zlib it is linked with.
# `make ZLIBNG=` must link the library it names and refuse what can't work.
# ZLIBNG names the zlib-ng that minibwa was built with, if any: the binary must then contain it.
# MB_STOCK names a stock minibwa to compare with as well. Needs python3.
# Usage: test-zlib-ng.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/zlib-ng.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
n_fail=0

fail() { echo "FAIL $*"; n_fail=$((n_fail + 1)); }

ZNG=${ZLIBNG:-}
unset ZLIBNG # the make calls below set their own
if [ -n "$ZNG" ]; then
	grep -aq '\.zlib-ng' "$MINIBWA" || fail "no zlib-ng in $MINIBWA"
	if command -v otool > /dev/null 2>&1; then otool -L "$MINIBWA" > "$TMPD/libs"
	else ldd "$MINIBWA" > "$TMPD/libs" || fail "can't list the libraries $MINIBWA loads"; fi
	if grep 'libz[.-]' "$TMPD/libs"; then fail "also loads a shared zlib"; fi
fi

# Dry runs against empty stand-ins for an installed zlib-ng and a built bwa-mem3.
dry() { make -n -B -C "$TDIR/.." "$@" minibwa > "$TMPD/dry" 2>&1; }
refuses() { # <expected message> <make arguments...>
	want=$1; shift
	if dry "$@"; then fail "make $* was accepted"; fi
	grep -q -- "$want" "$TMPD/dry" || { fail "make $*: no '$want' in the error"; cat "$TMPD/dry"; }
}
mkdir -p "$TMPD/none" "$TMPD/b3"
touch "$TMPD/b3/libbwa.a"
dry || fail "make -n"
grep -q -- ' -o minibwa .* -lz ' "$TMPD/dry" || fail "a plain make does not link -lz"
for lib in lib lib64; do
	p=$TMPD/$lib-prefix
	mkdir -p "$p/include" "$p/$lib"
	touch "$p/include/zlib.h" "$p/$lib/libz.a"
	dry "ZLIBNG=$p" || fail "make -n with $lib/libz.a"
	grep -q -- " -o minibwa .*/$lib-prefix/$lib/libz.a " "$TMPD/dry" || fail "$lib/libz.a is not linked"
	if grep -q -- ' -lz ' "$TMPD/dry"; then fail "$lib: still links -lz"; fi
	grep -q -- "-I[^ ]*/$lib-prefix/include .*bseq\.c" "$TMPD/dry" || fail "$lib: its zlib.h is not used"
done
refuses 'needs include/zlib.h' "ZLIBNG=$TMPD/none"
refuses "can't be combined with B2=1" "ZLIBNG=$TMPD/lib-prefix" B2=1 "BWAMEM3_DIR=$TMPD/b3"

# Each read file, compressed as: one member (.one.gz), many (.many.gz) and BGZF (.bgzf.gz).
for i in 1 2; do
	gzip -dc "$TDIR/chrM-read_$i.fa.gz" > "$TMPD/r$i.fa"
	python3 -I - "$TMPD/r$i.fa" "$TMPD/r$i" <<'EOF'
import gzip, struct, sys, zlib
data = open(sys.argv[1], "rb").read()

def bgzf(block):
    z = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = z.compress(block) + z.flush()
    head = b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0" + struct.pack("<H", len(body) + 25)
    return head + body + struct.pack("<II", zlib.crc32(block), len(block))

def split(size):
    return [data[i : i + size] for i in range(0, len(data), size)]

def write(suffix, content):
    with open(sys.argv[2] + suffix, "wb") as out:
        out.write(content)

many = [gzip.compress(block) for block in split(50021)]  # members end inside records
assert len(many) > 3
write(".one.gz", gzip.compress(data))
write(".many.gz", b"".join(many))
write(".bgzf.gz", b"".join(map(bgzf, split(65280))) + bgzf(b""))
bad = bytearray(b"".join(many))
bad[-5] ^= 1  # the last member's checksum
write(".bad-crc.gz", bad)
write(".bad-trunc.gz", b"".join(many)[: -len(many[-1]) // 2])
# minibwa reads 1 MiB at a time. Member 16 starts 4 KiB before the end of the first MiB and its
# checksum, damaged here, is in the second. zlib-ng's default buffer would read that far to finish
# the first MiB, and then lose all of it.
data *= 8
late = bytearray(b"".join(map(gzip.compress, split(65280)[:17])))
late[-5] ^= 1
write(".bad-late.gz", late + gzip.compress(data[17 * 65280 :]))
EOF
done

"$MINIBWA" index "$TDIR/chrM-human.fa.gz" "$TMPD/ref" > /dev/null 2>&1 || { echo "FAIL setup: minibwa index"; exit 1; }

align() { # <minibwa> <output> <reads...>; reads standard input for "-"
	bin=$1; out=$2; shift 2
	"$bin" map -t 4 "$TMPD/ref" "$@" > "$TMPD/raw.sam" 2> "$TMPD/err" || { fail "exit $? on $*"; cat "$TMPD/err"; }
	grep -v '^@PG' "$TMPD/raw.sam" > "$out" || fail "no output for $*"
}
same() { cmp -s "$1" "$2" || fail "$3: alignments differ from those of the uncompressed reads"; }

align "$MINIBWA" "$TMPD/pe.sam" "$TMPD/r1.fa" "$TMPD/r2.fa"
align "$MINIBWA" "$TMPD/se.sam" "$TMPD/r1.fa"
[ "$(grep -vc '^@' "$TMPD/se.sam")" -gt 1000 ] || fail "too few alignments"
for z in one many bgzf; do
	align "$MINIBWA" "$TMPD/out.sam" "$TMPD/r1.$z.gz" "$TMPD/r2.$z.gz"
	same "$TMPD/out.sam" "$TMPD/pe.sam" "$z"
	align "$MINIBWA" "$TMPD/out.sam" - < "$TMPD/r1.$z.gz"
	same "$TMPD/out.sam" "$TMPD/se.sam" "$z on standard input"
done
if [ -n "${MB_STOCK:-}" ]; then
	align "$MB_STOCK" "$TMPD/out.sam" "$TMPD/r1.many.gz" "$TMPD/r2.many.gz"
	same "$TMPD/out.sam" "$TMPD/pe.sam" "stock minibwa"
fi

for z in bad-crc bad-trunc bad-late; do
	rc=0
	"$MINIBWA" map "$TMPD/ref" "$TMPD/r1.$z.gz" > "$TMPD/$z.sam" 2> "$TMPD/err" || rc=$?
	[ $rc -eq 1 ] || fail "$z: exit $rc, expected 1"
	grep -q "failed to read file: .*$z" "$TMPD/err" || fail "$z: read error not reported"
done
[ "$(grep -vc '^@' "$TMPD/bad-late.sam")" -gt 5000 ] || fail "bad-late: lost the reads before the damage"

[ $n_fail -eq 0 ] || exit 1
echo "ok   zlib-ng"
