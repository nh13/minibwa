#!/bin/sh
# Fixture for pairs that tie between a primary-assembly locus and a distinct
# ALT locus (test-pe.sh ALTTIE case).
#
# chrP_altW is an ALT of chrP[1000,3000) (.alt 2000M at POS 1001) whose
# [100,700) is replaced by a copy of chrP[5000,5600).  That copy lifts to
# chrP[1100,1700), which carries different sequence, so a pair drawn from
# chrP[5000,5600) maps exactly to two DIFFERENT loci -- chrP:5000+ and
# chrP_altW:100+ -- that do not share a liftover group.  The two group pairs tie
# exactly; the tie must be reported on the primary assembly, as single-end ties
# are.  Ten pairs with different names (so different hash tie-breaks) make an
# ALT-or-primary coin flip visible.
#
# Filler pairs (jittered FR insert 400..520) from unique chrP windows establish
# pestat.
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(97)
N = 8000
S = ''.join(random.choice('ACGT') for _ in range(N))

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

ALT = S[1000:1100] + S[5000:5600] + S[1700:3000]
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n>chrP_altW\n{ALT}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    f.write("chrP_altW\t0\tchrP\t1001\t60\t2000M\t*\t0\t0\t*\t*\n")

RL = 120
reads1, reads2 = [], []
def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

jit = random.Random(101)
pos = 5800
for i in range(30):
    if pos + 520 + RL > N - 100:
        pos = 5800
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 40

for i in range(10):
    o = 10 + 10 * i
    a, b = fq(f"r-alttie{i}", S[5000+o:5000+o+RL], revcomp(S[5000+o+330:5000+o+330+RL]))
    reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-alttie) written to $d" >&2
