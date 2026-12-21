#!/bin/sh
# Decoder coverage must also run when the optional bucket-index feature drops.
set -eu
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
MDIR=${1:-$(CDPATH= cd -- "$SDIR/../.." && pwd)}
CPPFLAGS="${CPPFLAGS:-} -DL2B_TEST_DECODE_ONLY"
export CPPFLAGS
exec sh "$SDIR/../l2b-bucket/test-reference.sh" "$MDIR"
