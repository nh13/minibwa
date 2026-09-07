#!/bin/sh
# The coordinate radix sorts use 5-byte keys, so an index whose reference is too
# long for them (mb_idx_len_ok() in mbpriv.h) must be refused at load, not only at
# build: an index built by another binary has not been through the builder check.
# A real 2^39 bp reference is out of reach, so this builds a chrM index and
# rewrites its .l2b header to claim that length (the .mbw is left alone).
set -eu

MINIBWA="${MINIBWA:-./minibwa}"
TESTDIR="$(cd "$(dirname "$0")" && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
fail() { echo "FAIL: $*" >&2; exit 1; }

gzip -dc "$TESTDIR/chrM-human.fa.gz" > "$WORK/chrM.fa"
"$MINIBWA" index "$WORK/chrM.fa" "$WORK/ref" >/dev/null 2>&1 || fail "setup: minibwa index"
R1="$TESTDIR/chrM-read_1.fa.gz"

echo "# (a) the unmodified index maps"
"$MINIBWA" map "$WORK/ref" "$R1" > /dev/null 2>&1 || fail "(a) map on the intact index failed"

# .l2b header: magic[4] dummy[4] n_ctg[8] tot_len[8] ... n_pac[8] (64 bytes), then
# one 8-byte length per contig. chrM has one contig, so tot_len is at 16 and its
# length at 64; l2b_load requires the two to agree. 2^39 little-endian:
put_2p39() { # <file> <offset>
	printf '\000\000\000\000\200\000\000\000' | dd of="$1" bs=1 seek="$2" conv=notrunc 2>/dev/null
}
put_2p39 "$WORK/ref.l2b" 16
put_2p39 "$WORK/ref.l2b" 64

for mm in "" "--mmap"; do
	echo "# (b) a 2^39 bp reference is refused at load${mm:+ with $mm}"
	# map refuses through an assertion (SIGABRT); the subshell keeps the shell's "Abort trap" note quiet
	if ( "$MINIBWA" map $mm "$WORK/ref" "$R1" > "$WORK/out" 2> "$WORK/err"; exit $? ) 2>/dev/null; then
		fail "(b) map${mm:+ $mm} loaded an index too long for the 5-byte sort keys"
	fi
	grep -q 'minibwa maps at most' "$WORK/err" || fail "(b) expected the length error, got: $(tail -2 "$WORK/err")"
done

echo "PASS"
