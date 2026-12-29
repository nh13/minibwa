#!/bin/sh
# Fixture for the within-group rescue tie (test-pe.sh RESCUE-TIE case).
#
# chrP[3000,3600) is duplicated, exactly, as ALT contig chrP_altG (.alt 600M).
# R1 = chrP[3080,3200) also has an exact paralog copy at chrP[5000,5120) with no
# mate sequence near it.  So R1 has three equal hits in two liftover groups:
# {chrP:3081, chrP_altG:81} and {chrP:5001}.
# R2 = revcomp(chrP[3440,3560)), peppered so it cannot seed: it is placed only
# by mate rescue, which recovers it beside chrP:3081 AND beside its ALT twin
# chrP_altG:81 -- two equal rescues from ONE group, the same locus pair -- and
# not beside the paralog.  The group pair is unique, so the pair MAPQ must stay
# high.  Counting the two same-group rescues as a tie makes the pair look like a
# coin flip between the paralogs and damps the MAPQ to ~1.
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(31)
N = 6000
S = ''.join(random.choice('ACGT') for _ in range(N))
S = S[:5000] + S[3080:3200] + S[5120:]   # paralog copy of R1 at [5000,5120)

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

def pepper(s, period):
    flip = {'A':'C','C':'G','G':'T','T':'A'}
    out = list(s)
    for i in range(period//2, len(out), period):
        out[i] = flip[out[i]]
    return ''.join(out)

ALT_ST, ALT_EN = 3000, 3600
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n>chrP_altG\n{S[ALT_ST:ALT_EN]}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    f.write(f"chrP_altG\t0\tchrP\t{ALT_ST+1}\t60\t{ALT_EN-ALT_ST}M\t*\t0\t0\t*\t*\n")

RL = 120
reads1, reads2 = [], []
def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

# filler pairs clear of the ALT window and the paralog copy
jit = random.Random(77)
pos = 200
for i in range(30):
    while ALT_ST - 200 < pos < ALT_EN + 200:
        pos += 600
    if pos + 520 + RL > 4800:
        pos = 200
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 150

a, b = fq("r-rtie", S[3080:3200], pepper(revcomp(S[3440:3560]), 11))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-rescuetie) written to $d" >&2
