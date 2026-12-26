#!/bin/sh
# Fixture for PE pairing across an ALT-only mate (test-pe.sh ALTPAIR case).
#
# chrP_altI is an ALT of chrP[1000,3000) carrying a 200bp insertion: .alt CIGAR
# 600M200I1400M from POS 1001, so ALT[600,800) has no primary counterpart.
#   R1 = chrP[1260,1380) fwd = chrP_altI[260,380)  -> maps to chrP AND to the ALT;
#        the ALT hit lifts exactly onto the chrP hit, so they form one group with
#        the chrP hit as its representative.
#   R2 = revcomp(chrP_altI[610,730))               -> inside the insertion: maps
#        ONLY to the ALT contig.
# On chrP_altI the mates form a concordant FR pair (insert 470).  The only
# physical pair uses R1's ALT hit, a non-representative group member; dropping
# that endpoint before pairing (instead of de-duplicating group pairs after)
# leaves no proper pair at all once rescue is off.
#
# r-altfar is the same pair with R1 160bp further out (insert 630): its R1 ALT
# hit is still the twin of its chrP hit, so the pair has no competitor.
#
# Filler pairs (jittered FR insert 400..520) from unique chrP windows establish
# pestat.
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(71)
N = 6000
S = ''.join(random.choice('ACGT') for _ in range(N))
INS = ''.join(random.choice('ACGT') for _ in range(200))

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

ALT = S[1000:1600] + INS + S[1600:3000]
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n>chrP_altI\n{ALT}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    f.write("chrP_altI\t0\tchrP\t1001\t60\t600M200I1400M\t*\t0\t0\t*\t*\n")

RL = 120
reads1, reads2 = [], []
def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

jit = random.Random(77)
pos = 3200
for i in range(30):
    if pos + 520 + RL > N - 100:
        pos = 3200
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 80

a, b = fq("r-altpair", ALT[260:380], revcomp(ALT[610:730]))
reads1.append(a); reads2.append(b)
# As r-altpair, but with a 630bp insert, far enough out of the filler
# distribution that the pair score sits well below the two single-end scores.
a, b = fq("r-altfar", ALT[100:220], revcomp(ALT[610:730]))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-altpair) written to $d" >&2
