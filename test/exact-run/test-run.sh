#!/bin/sh
# Usage: test/exact-run/test-run.sh   (from the root of a built checkout; CC and CFLAGS are optional)
set -eu
d=$(mktemp -d "${TMPDIR:-/tmp}/exact-run.XXXXXX"); trap 'rm -rf "$d"' EXIT
omp=; ! nm libminibwa.a 2> /dev/null | grep -qE 'GOMP_|__kmpc_' || omp=-fopenmp # the library is built with OpenMP where the compiler has it
${CC:-cc} ${CFLAGS:--O2} -I. test/exact-run/check-run.c libminibwa.a -lz -lm -lpthread $omp -o "$d/check-run"
"$d/check-run"
