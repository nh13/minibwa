#!/bin/sh
# Fixture for a mate rescue that finds only a placement already in the hit list
# (test-pe.sh RESCUE-DUPSEED case).
#
# R2's last 30 bases (in reference order) match nothing, so its seeded hit is
# clipped to chrP[3218,3308).  R1 anchors at chrP[3080,3200): the hit's insert is
# just below the proper-pair range, so the two do not pair, but the rescue
# window, which allows for a full-length mate, holds the whole hit.  Rescue then
# gives the same alignment again and adds no hit.  A weaker copy of the 90
# matching bases at chrP[3500,3590), too peppered to seed, is a second peak that
# only the rescue sees.  chrP_altG duplicates chrP[3205,3400); it puts an ALT hit
# in R2's hit list, which turns the duplicate check on.
#
# Usage: mkfixture-pe-rescuedupseed.sh <outdir>
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(59)
N = 7000
flip = {'A':'C','C':'G','G':'T','T':'A'}
S = list(''.join(random.choice('ACGT') for _ in range(N)))

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

def mutate(s, sites):
    out = list(s)
    for i in sites:
        out[i] = flip[out[i]]
    return ''.join(out)

L0, L1 = 3218, 3308
S[3500:3590] = list(mutate(''.join(S[L0:L1]), range(18, 90, 19)))
S = ''.join(S)

ALT_ST, ALT_EN = 3205, 3400
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n>chrP_altG\n{S[ALT_ST:ALT_EN]}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    f.write(f"chrP_altG\t0\tchrP\t{ALT_ST+1}\t60\t{ALT_EN-ALT_ST}M\t*\t0\t0\t*\t*\n")

RL = 120
reads1, reads2 = [], []
def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

# filler pairs, clear of the loci above, to set the insert-size distribution
jit = random.Random(77)
pos = 200
for i in range(30):
    if pos + 520 + RL > 2900:
        pos = 200 + i
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 150

tail = ''.join(random.choice('ACGT') for _ in range(30))
a, b = fq("r-dupseed", S[3080:3200], revcomp(S[L0:L1] + tail))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-rescuedupseed) written to $d" >&2
