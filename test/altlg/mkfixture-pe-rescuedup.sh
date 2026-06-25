#!/bin/sh
# Fixture for one rescued placement found from two anchors (test-pe.sh
# RESCUE-DUP case).
#
# R1 fits chrP[3080,3200) with one mismatch and a second copy at chrP[3230,3350)
# with two, so both anchor a rescue.  R2 is peppered so it cannot seed; its locus
# chrP[3500,3620) lies in the rescue window of both anchors, and both rescues
# give the same alignment.  A weaker copy of R2's locus at chrP[3700,3820) is in
# the window of the second anchor only, so only the second, duplicate rescue sees
# it as a second peak.  chrP_altG duplicates chrP[3000,3660), without the weaker
# copy; it only puts an ALT hit in R2's hit list, which turns the duplicate check
# on.
#
# Usage: mkfixture-pe-rescuedup.sh <outdir>
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(53)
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

R1 = mutate(''.join(S[3080:3200]), [30])
S[3230:3350] = list(mutate(R1, [75, 95]))
S[3700:3820] = list(mutate(''.join(S[3500:3620]), range(3, 120, 23)))
S = ''.join(S)

ALT_ST, ALT_EN = 3000, 3660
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

a, b = fq("r-dup", R1, mutate(revcomp(S[3500:3620]), range(5, 120, 11)))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-rescuedup) written to $d" >&2
