#!/bin/sh
# Check that ksw_extd2_sse gives the recorded results on random calls that need the exact maximum: score, end
# positions, Z-drop and CIGAR. The default byte-identity reads reach few of these cases.
# Usage: test/extd2-exact/test-exact.sh   (from the root of a built checkout)
set -eu
# To record the checksum again, link check-exact.c with ksw2_extd2_sse.c and kalloc.c of lh3/minibwa; this one is from 18bd00a.
want=2349a57123e22b31
d=$(mktemp -d); trap 'rm -rf "$d"' EXIT
${CC:-cc} -O2 -I. test/extd2-exact/check-exact.c libminibwa.a -lpthread -o "$d/check"
"$d/check" > "$d/out" || { cat "$d/out"; echo "FAIL: check-exact stopped with an error"; exit 1; }
grep -q "^$want " "$d/out" || { cat "$d/out"; echo "FAIL: want checksum $want"; exit 1; }
echo "ok: $(cut -d' ' -f2- "$d/out")"
