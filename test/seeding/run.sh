# Sourced by the test-*.sh scripts here: build check-<name>.c with the seeding code and run it on
# a generated genome. The code is compiled from source rather than taken from libminibwa.a, so
# the checks also work after a B2=1 build. Set CFLAGS (e.g. "-fsanitize=address -g") to change it.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=$(CDPATH= cd -- "$SDIR/../.." && pwd)
MINIBWA=${MINIBWA:-$MDIR/minibwa}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/seeding.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT HUP INT TERM
case $(uname -m) in x86_64) ARCH_FLAGS="-msse4.2 -mpopcnt" ;; *) ARCH_FLAGS= ;; esac

run_check() { # NAME [index options]
	name=$1; shift
	(cd "$MDIR" && ${CC:-cc} -std=gnu99 -Wall -O2 $ARCH_FLAGS ${CFLAGS:-} -I. "$SDIR/check-$name.c" \
		seed.c bwt.c l2bit.c kommon.c kalloc.c kthread.c -lz -lm -lpthread -o "$TMPD/check")
	"$TMPD/check" genome "$TMPD/ref.fa"
	"$MINIBWA" index "$@" "$TMPD/ref.fa" "$TMPD/ref" 2> "$TMPD/log" || { cat "$TMPD/log" >&2; exit 1; }
	"$TMPD/check" "$TMPD/ref"
}
