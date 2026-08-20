#!/bin/sh
# Compare the intervals and SA positions of the cp_occ and native backends on a repetitive genome. chrM,
# which test/b2-regime.sh maps to, has almost no repeats. Run by `make test-b2`, which sets the variables.
set -eu
MINIBWA="${MINIBWA:-./minibwa}"
BWAMEM3="${BWAMEM3:-bwa-mem3}"
: "${CHECK_SEEDING:?set CHECK_SEEDING to the executable built from test/seeding/check-b2.c}"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/minibwa-b2-seeding.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
"$CHECK_SEEDING" genome "$WORK/ref.fa"
"$MINIBWA" index "$WORK/ref.fa" "$WORK/ref" > "$WORK/log" 2>&1 || { cat "$WORK/log" >&2; exit 1; }
"$BWAMEM3" index -p "$WORK/ref" "$WORK/ref.fa" > "$WORK/log" 2>&1 || { cat "$WORK/log" >&2; exit 1; }
"$CHECK_SEEDING" "$WORK/ref"
