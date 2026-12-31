#!/bin/sh
# Usage: test/rescue-bound/test-bound.sh   (from the root of a built checkout; CC and CFLAGS are optional)
set -eu
d=$(mktemp -d "${TMPDIR:-/tmp}/rescue-bound.XXXXXX"); trap 'rm -rf "$d"' EXIT
omp=; ! nm libminibwa.a 2> /dev/null | grep -qE 'GOMP_|__kmpc_' || omp=-fopenmp # the library is built with OpenMP where the compiler has it
${CC:-cc} ${CFLAGS:--O2} -I. test/rescue-bound/check-bound.c libminibwa.a -lz -lm -lpthread $omp -o "$d/check-bound"
"$d/check-bound" > "$d/log" || { head -20 "$d/log"; tail -1 "$d/log"; exit 1; }
cat "$d/log"
