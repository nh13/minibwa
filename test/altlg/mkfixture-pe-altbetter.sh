#!/bin/sh
# Fixture for a pair whose ALT copy fits better than its primary copy
# (test-pe.sh ALTBETTER case).
#
# chrP_altB is an ALT of chrP[1000,3000) (.alt 2000M at POS 1001) that differs
# from chrP by one SNP under each mate.  The read pair is drawn from the ALT, so
#   R1 = chrP_altB[300,420)          fwd  (chrP[1300,1420) has one mismatch)
#   R2 = revcomp(chrP_altB[700,820))      (chrP[1700,1820) has one mismatch)
# Each ALT hit lifts exactly onto its chrP hit, so (R1 group, R2 group) is one
# group pair with two physical pairs: the ALT pair scores higher than the chrP
# pair.  A group is reported on its representative (the primary-assembly copy)
# whatever the ALT scores, so both mates must be proper-pair primaries on chrP
# with the ALT records secondary.
#
# Filler pairs (jittered FR insert 400..520) from unique chrP windows establish
# pestat.
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]
random.seed(83)
N = 6000
S = ''.join(random.choice('ACGT') for _ in range(N))
sub = {'A':'C','C':'G','G':'T','T':'A'}

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

ALT = list(S[1000:3000])
ALT[360] = sub[ALT[360]]
ALT[760] = sub[ALT[760]]
ALT = ''.join(ALT)
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n>chrP_altB\n{ALT}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    f.write("chrP_altB\t0\tchrP\t1001\t60\t2000M\t*\t0\t0\t*\t*\n")

RL = 120
reads1, reads2 = [], []
def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

jit = random.Random(89)
pos = 3200
for i in range(30):
    if pos + 520 + RL > N - 100:
        pos = 3200
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", S[pos:pos+RL], revcomp(S[pos+gap:pos+gap+RL]))
    reads1.append(a); reads2.append(b)
    pos += 80

a, b = fq("r-altbetter", ALT[300:420], revcomp(ALT[700:820]))
reads1.append(a); reads2.append(b)
with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
PY

echo "fixture(pe-altbetter) written to $d" >&2
