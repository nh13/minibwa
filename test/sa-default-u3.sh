#!/bin/sh
# Check that `minibwa index` still defaults to `-u 3`. The default only changes speed and
# index size, never a SAM record, so the byte-identity gates cannot see it change back.
# Usage: test/sa-default-u3.sh   (from the root of a built checkout)
set -eu
shown=$(./minibwa index --help 2>&1 | sed -n 's/^ *-u .*\[\([0-9]*\)\].*/\1/p')
[ "$shown" = 3 ] || { echo "FAIL: index --help gives the -u default as '$shown', not 3"; exit 1; }
echo "ok: -u defaults to 3"
