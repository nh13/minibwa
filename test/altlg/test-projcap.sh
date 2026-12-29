#!/bin/sh
# Integration test for the two bounds on ALT-seed -> primary projection
# (mb_anchor_project_alt): the per-read placement table and the per-placement
# cap.  Both are observed through --dbg-alt-proj, which prints one MB_PROJ line
# per injected anchor and an MB_PROJ_CAP line when either bound drops one.
#
#   (table) A projection whose primary bases do not match the read injects
#       nothing, so it must not take one of the MB_PROJ_MAX_LOCI (256) table
#       slots.  The read here matches 300 ALT contigs whose .alt records lift it
#       onto unrelated primary sequence, and one more ALT contig whose lift is
#       right.  If the 300 failures filled the table, the one projection that
#       verifies would be dropped.
#   (length) The per-placement cap must not let a short seed take the slot of a
#       longer seed that ends at the same base.  Six ALT contigs carry only the
#       read's last 100bp and one carries all of it, all lifting onto the same
#       primary locus.  The six 100bp projections fill a shared slot's
#       four-copy cap before the 150bp one, which carries the read's first 50
#       bases, unless the seed length is part of the slot key.
#
# Usage: test/altlg/test-projcap.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

TMPD=$(mktemp -d /tmp/altlg-projcap.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

# -c above every seed's occurrence count, so that no ALT copy is sampled away.
proj() { # <dir> -> MB_PROJ* trace lines on stdout
    "$MINIBWA" index "$1/ref.fa" 2>/dev/null
    "$MINIBWA" map -c 400 --dbg-alt-proj --alt "$1/ref.fa.alt" "$1/ref.fa" "$1/reads.fq" 2>"$1/map.err" >/dev/null \
        || fail "minibwa map exited nonzero on $1 (stderr: $(cat "$1/map.err"))"
    awk '$1 ~ /^MB_PROJ/' "$1/map.err"
}

# =========================================================================
echo "== (table) failed projections do not use up the placement table =="
mkdir "$TMPD/table"
python3 - "$TMPD/table" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(91)
g = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
R = g(150)
N = 300
# chrP: N unrelated 200bp blocks, then a block holding R at offset 25.
pri = ''.join(g(200) for _ in range(N)) + g(25) + R + g(25)
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{pri}\n")
    for i in range(N): f.write(f">alt{i:03d}\n{R}\n")
    f.write(f">altgood\n{R}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    for i in range(N): f.write(f"alt{i:03d}\t0\tchrP\t{i*200+26}\t60\t150M\t*\t0\t0\t*\t*\n")
    f.write(f"altgood\t0\tchrP\t{N*200+26}\t60\t150M\t*\t0\t0\t*\t*\n")
with open(f"{d}/reads.fq", "w") as f: f.write(f"@r-table\n{R}\n+\n{'I'*150}\n")
PY
proj "$TMPD/table" > "$TMPD/table.trace"
cat "$TMPD/table.trace"
awk '$1=="MB_PROJ" && $2=="chrP" && $3==60026 && $5=="len=150"{f=1} END{exit !f}' "$TMPD/table.trace" \
    || fail "(table) the one verifying projection (chrP:60026, 150bp) was not injected"
! grep -q 'dropped_tablefull=[1-9]' "$TMPD/table.trace" \
    || fail "(table) projections were dropped for a full table that only failed projections had filled"
ok "(table) 300 failed projections leave the table free; the verifying one is injected"

# =========================================================================
echo "== (length) a short seed does not take a longer seed's cap slot =="
mkdir "$TMPD/len"
python3 - "$TMPD/len" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(93)
g = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
R = g(150)
pri = g(500) + R + g(500)
other = {'A':'C','C':'G','G':'T','T':'A'}
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{pri}\n")
    # base 49 differs from R's, so these copies match exactly R[50:150)
    for k in range(6): f.write(f">altS{k}\n{g(49) + other[R[49]] + R[50:]}\n")
    f.write(f">altL\n{R}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    for k in range(6): f.write(f"altS{k}\t0\tchrP\t501\t60\t150M\t*\t0\t0\t*\t*\n")
    f.write("altL\t0\tchrP\t501\t60\t150M\t*\t0\t0\t*\t*\n")
with open(f"{d}/reads.fq", "w") as f: f.write(f"@r-len\n{R}\n+\n{'I'*150}\n")
PY
proj "$TMPD/len" > "$TMPD/len.trace"
cat "$TMPD/len.trace"
awk '$1=="MB_PROJ" && $3==551 && $5=="len=100"{n++} END{exit !(n==4)}' "$TMPD/len.trace" \
    || fail "(length) expected the 100bp projection capped at 4 copies"
awk '$1=="MB_PROJ" && $3==501 && $5=="len=150"{f=1} END{exit !f}' "$TMPD/len.trace" \
    || fail "(length) the 150bp projection (chrP:501) was dropped: the 100bp ones ending at the same base used its cap slot"
ok "(length) the 150bp projection keeps its own slot; the 100bp one is capped at 4"

echo "[test-projcap] PASS"
exit 0
