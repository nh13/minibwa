#!/bin/sh
# Public batch API regression: rescue must use the full read's scoring mode.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=${1:-$(CDPATH= cd -- "$SDIR/../.." && pwd)}
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/mate-rescue-log-gap.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT HUP INT TERM
make -s -C "$MDIR/api-test" -f "$SDIR/Makefile" "CC=${CC:-cc}" \
    "SCORE_SOURCE=$SDIR/check-score.c" "SCORE_BINARY=$TMPD/check-score" check-score
"$TMPD/check-score" fixture "$TMPD/ref.fa"
"$MDIR/minibwa" index "$TMPD/ref.fa" > "$TMPD/index.log" 2>&1 || {
    cat "$TMPD/index.log"
    exit 1
}
"$TMPD/check-score" "$TMPD/ref.fa"
