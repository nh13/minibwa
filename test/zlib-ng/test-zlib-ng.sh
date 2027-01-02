#!/bin/sh
# 1. `make ZLIBNG=` must compile against and link the zlib-ng it names, rebuild when ZLIBNG or the
#    library changes, and refuse what can't work. This uses a stand-in compiler, so it needs no zlib-ng.
# 2. minibwa must give the same alignments for uncompressed, single-member, multi-member and BGZF reads.
# Damaged input is not tested here: the gate also runs the test/map-exit suites on the zlib-ng build.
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
	# the library's own text; "1.3.1.zlib-ng" comes from the header
	LC_ALL=C grep -aq 'zlib-ng [0-9]' "$MINIBWA" || fail "no zlib-ng in $MINIBWA"
	if command -v otool > /dev/null 2>&1; then otool -L "$MINIBWA" > "$TMPD/libs"
	else ldd "$MINIBWA" > "$TMPD/libs" || fail "can't list the libraries $MINIBWA loads"; fi
	if grep 'libz[.-]' "$TMPD/libs"; then fail "also loads a shared zlib"; fi
fi

# Build a copy of the source with a compiler that only writes its arguments to the output file, so
# that minibwa and each .o say how they were made.
TREE=$TMPD/tree
mkdir -p "$TREE" "$TMPD/b3"
cp "$TDIR"/../*.[ch] "$TDIR/../Makefile" "$TREE"
cp -R "$TDIR/../mimalloc" "$TREE"
touch "$TMPD/b3/libbwa.a"
cat > "$TMPD/cc" <<'EOF'
#!/bin/sh
args=$*
while [ "$1" != -o ]; do shift; done
echo "$args" > "$2"
EOF
printf '#!/bin/sh\ntouch "$2"\n' > "$TMPD/ar"
chmod +x "$TMPD/cc" "$TMPD/ar"

build() { # <make arguments...>; everything that exists is made equally old first, so only what this changes is newer
	find "$TREE" "$TMPD"/*prefix -type f -exec touch -t 202001010000 {} +
	[ -z "$NEWER" ] || touch "$NEWER"
	make -C "$TREE" "CC=$TMPD/cc" "AR=$TMPD/ar" "$@" minibwa < /dev/null > "$TMPD/log" 2>&1
}
NEWER=
prefix() { # <name> <zlib.h line> <library directory> <library text>; a file without its line or text is not made
	mkdir -p "$TMPD/$1-prefix/include" "$TMPD/$1-prefix/${3:-lib}"
	[ -z "$2" ] || echo "$2" > "$TMPD/$1-prefix/include/zlib.h"
	[ -z "$4" ] || echo "$4" > "$TMPD/$1-prefix/$3/libz.a"
}
refuses() { # <expected message> <make arguments...>
	want=$1; shift
	if build "$@"; then fail "make $* was accepted"; fi
	grep -q -- "$want" "$TMPD/log" || { fail "make $*: no '$want' in the error"; cat "$TMPD/log"; }
}
system_zlib() { # <when>
	grep -q -- ' -lz ' "$TREE/minibwa" || fail "$1: does not link -lz"
	if grep -q 'prefix' "$TREE/minibwa" "$TREE"/*.o; then fail "$1: still uses zlib-ng"; fi
}
ng_h='#define ZLIBNG_VERSION "2.3.3"'
ng_lib=' zlib-ng 2.3.3'
prefix lib "$ng_h" lib "$ng_lib"
prefix lib64 "$ng_h" lib64 "$ng_lib"
prefix none "" lib ""
prefix header-only "$ng_h" lib ""
prefix library-only "" lib "$ng_lib"
prefix other-header '#define ZLIB_VERSION "1.3.1"' lib "$ng_lib"
prefix other-library "$ng_h" lib ' inflate 1.3.1 Copyright 1995-2024 Mark Adler 1.3.1.zlib-ng'

build || { fail "make"; cat "$TMPD/log"; }
system_zlib "a plain make"
for lib in lib lib64; do
	p=$TMPD/$lib-prefix
	build "ZLIBNG=$p" || { fail "make with $lib/libz.a"; cat "$TMPD/log"; }
	grep -q -- "/$lib-prefix/$lib/libz.a " "$TREE/minibwa" || fail "$lib/libz.a is not linked"
	if grep -q -- ' -lz ' "$TREE/minibwa"; then fail "$lib: still links -lz"; fi
	for o in bseq fastmap l2bit main map-main; do
		grep -q -- "-I[^ ]*/$lib-prefix/include " "$TREE/$o.o" || fail "$lib: $o.c does not use its zlib.h"
	done
	build "ZLIBNG=$p" || fail "make again with $lib/libz.a"
	if grep -q -- ' -o ' "$TMPD/log"; then fail "$lib: rebuilds when nothing changed"; fi
	NEWER=$p/$lib/libz.a
	build "ZLIBNG=$p" || fail "make with a newer $lib/libz.a"
	NEWER=
	grep -q -- ' -o minibwa ' "$TMPD/log" || fail "$lib: a newer libz.a is not linked"
done
build "ZLIBNG=$TMPD/lib-prefix" "CPPFLAGS=-I$TMPD/other-header-prefix/include" || fail "make with CPPFLAGS"
grep -q -- '/lib-prefix/include .*/other-header-prefix/include' "$TREE/bseq.o" || fail "zlib-ng's zlib.h is not found first"
build || fail "make without ZLIBNG again"
system_zlib "make without ZLIBNG again"
for p in none header-only library-only; do refuses 'needs include/zlib.h and lib/libz.a' "ZLIBNG=$TMPD/$p-prefix"; done
refuses 'is not zlib-ng: its include/zlib.h' "ZLIBNG=$TMPD/other-header-prefix"
refuses 'other-library-prefix/lib/libz.a is another zlib' "ZLIBNG=$TMPD/other-library-prefix"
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

[ $n_fail -eq 0 ] || exit 1
echo "ok   zlib-ng"
