#!/bin/sh
# Fixture for the mate-rescue budget (test-pe.sh RESCUE-CROWD case).
#
# chrP[3000,3300) has 12 exact ALT copies, chrP_alt01..chrP_alt12 (.alt 300M).
# R1 = chrP[3080,3200) with one mismatch (at 30), so it fits that locus and all
# its twins equally, and fits a paralog at chrP[5080,5200) with two mismatches (at
# 75 and 95).  The mismatches are placed so that both loci are seeded.
# R2 = revcomp(chrP[5440,5560)), peppered so it cannot seed: only mate rescue
# places it, and only beside the paralog, which scores below the 13 hits of the
# better locus.  With --rescue=10 those would use up every attempt.
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(41)
N = 8000
flip = {'A':'C','C':'G','G':'T','T':'A'}
S = ''.join(random.choice('ACGT') for _ in range(N))
R1 = list(S[3080:3200])
R1[30] = flip[R1[30]]
R1 = ''.join(R1)
copy = list(R1)
for i in (75, 95):
    copy[i] = flip[copy[i]]
S = S[:5080] + ''.join(copy) + S[5200:]

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

def pepper(s, period):
    out = list(s)
    for i in range(period//2, len(out), period):
        out[i] = flip[out[i]]
    return ''.join(out)

ALT_ST, ALT_EN, N_ALT = 3000, 3300, 12
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n")
    for k in range(1, N_ALT + 1):
        f.write(f">chrP_alt{k:02d}\n{S[ALT_ST:ALT_EN]}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    for k in range(1, N_ALT + 1):
        f.write(f"chrP_alt{k:02d}\t0\tchrP\t{ALT_ST+1}\t60\t{ALT_EN-ALT_ST}M\t*\t0\t0\t*\t*\n")

RL = 120
reads1, reads2 = [], []
def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

# filler pairs, clear of both loci, to set the insert-size distribution
jit = random.Random(77)
pos = 200
for i in range(30):
    if pos + 520 + RL > 2900:
        pos = 200 + i
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 150

a, b = fq("r-crowd", R1, pepper(revcomp(S[5440:5560]), 11))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-rescuecrowd) written to $d" >&2
