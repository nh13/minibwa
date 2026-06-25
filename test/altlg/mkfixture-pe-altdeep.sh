#!/bin/sh
# Fixture for a pair endpoint two levels below the SAM primary (test-pe.sh
# ALTDEEP case).
#
# As in mkfixture-pe-altpair.sh, chrP_altI is an ALT of chrP[1000,3000) with a
# 200bp insertion (.alt 600M200I1400M at POS 1001) and R2 lies inside the
# insertion, so it maps ONLY to the ALT.  R1 = X (120bp) now has three loci:
#   A = chrP[6400,6520)   exact copy of X                       (best, score 120)
#   B = chrP[1260,1380)   X with one SNP                        (group rep)
#       chrP_altI[260,380) the same SNP, lifts exactly onto B   (B's ALT member)
# A is the read's best hit, so B's group is a competing placement: its rep hangs
# under A (secondary) and the ALT member hangs under B's rep.  The only proper
# pair uses that ALT member, so pairing promotes a hit whose parent is itself
# secondary.  The re-rooting must walk to the top and demote A; otherwise A stays
# self-parented and is emitted as a supplementary record with an SA tag.
#
# Filler pairs (jittered FR insert 400..520) from unique chrP windows establish
# pestat.
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(71)
N = 7000
S = list(''.join(random.choice('ACGT') for _ in range(N)))
INS = ''.join(random.choice('ACGT') for _ in range(200))

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

X = ''.join(S[1260:1380])
S[6400:6520] = list(X)                           # A: exact copy of X
S[1320] = {'A':'C','C':'G','G':'T','T':'A'}[S[1320]]  # B: one SNP vs X
S = ''.join(S)
ALT = S[1000:1600] + INS + S[1600:3000]          # carries B's SNP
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
    if pos + 520 + RL > 6300:
        pos = 3200
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 80

a, b = fq("r-altdeep", X, revcomp(ALT[610:730]))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-altdeep) written to $d" >&2
