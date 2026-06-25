#!/bin/sh
# Fixture for the mate-rescue SECOND PEAK under liftover-group reconciliation.
#
# As mkfixture-pe-rescue.sh, R1 = chrP[3080,3200) anchors the pair and R2's true
# locus chrP[3440,3560) is peppered so that R2 is recovered only by mate rescue,
# inside the window [3000,3600) that chrP_altG duplicates.  Here the window also
# holds a weaker copy of R2's locus at chrP[3300,3420) (the same bases with a few
# more mismatches), so the rescue alignment has a second peak.  mb_matesw_align
# keeps that peak in the rescued hit's dp_max2 -- the only record of it, since
# the weaker copy never becomes a hit of its own -- and it must still lower the
# rescued mate's MAPQ after mb_reconcile_alt() regroups the read.
#
# With "notwin" as the second argument the reference omits chrP_altG and no .alt
# is written: the control.  The rescued mate must get the same MAPQ either way,
# since an exact ALT copy of a locus adds no competitor.
#
# Usage: mkfixture-pe-rescuepeak.sh <outdir> [twin|notwin]
set -eu
d="$1"; mode="${2:-twin}"; mkdir -p "$d"

python3 - "$d" "$mode" <<'PY'
import sys, random
d, mode = sys.argv[1], sys.argv[2]
random.seed(31)
N = 6000
S = list(''.join(random.choice('ACGT') for _ in range(N)))

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

def pepper(s, period, offset):
    flip = {'A':'C','C':'G','G':'T','T':'A'}
    out = list(s)
    for i in range(offset, len(out), period):
        out[i] = flip[out[i]]
    return ''.join(out)

# The weaker copy: R2's locus with every 23rd base also changed.
S[3300:3420] = list(pepper(''.join(S[3440:3560]), 23, 3))
S = ''.join(S)

ALT_ST, ALT_EN = 3000, 3600
ALTG = S[ALT_ST:ALT_EN]
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n")
    if mode == "twin":
        f.write(f">chrP_altG\n{ALTG}\n")
if mode == "twin":
    with open(f"{d}/ref.fa.alt", "w") as f:
        f.write(f"chrP_altG\t0\tchrP\t{ALT_ST+1}\t60\t{len(ALTG)}M\t*\t0\t0\t*\t*\n")

RL = 120
reads1, reads2 = [], []
def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

jit = random.Random(77)
pos = 200
for i in range(30):
    while ALT_ST - 200 < pos < ALT_EN + 200:
        pos += 600
    if pos + 520 + RL > N - 200:
        pos = 200
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 150

a, b = fq("r-peak", S[3080:3200], pepper(revcomp(S[3440:3560]), 11, 5))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY
