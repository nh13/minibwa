#!/bin/sh
# Fixture for test-pe-spared.sh: a pair whose R1 has a self-parented split
# segment that the PE demotion guard spares.
#
# After pairing, pe.c demotes every other self-parented hit `p` of a read under
# the pair endpoint `q` when p's query span overlaps q's by more than
# mask_level * |p|.  Under ALT liftover groups the guard skips that demotion
# when p and q lift to different primary loci.  The spared hit stays top-level
# but did not form the pair, so it must not carry the proper-pair flag (0x2).
#
# Geometry (R1 is 200 bp, query coordinates):
#   Q = R1[50,200)  on chrP at Q0, forward.  It pairs with R2.
#   P = R1[0,145)   on chrX, a separate primary contig.  P and Q overlap by
#                   95 bp: mb_set_parent leaves P self-parented
#                   (95/145 - 50/150 < 0.5), but 95 > 0.5 * 145, so the
#                   demotion loop would make P secondary.
#   chrP_alt is an ALT copy of chrP around Q, so R1 has an ALT hit (the twin of
#   Q, one liftover group with Q) and the guard is consulted at all.
# R2 is a unique window downstream of Q, reverse-complemented: an FR pair
# inside the filler insert distribution.  Filler pairs set pestat.
set -eu
d="$1"; mkdir -p "$d"

python3 - "$d" <<'PY'
import sys, random
d = sys.argv[1]

def gen(seed, n):
    r = random.Random(seed)
    return ''.join(r.choice('ACGT') for _ in range(n))

def revcomp(s):
    c = {'A':'T','C':'G','G':'C','T':'A'}
    return ''.join(c[b] for b in reversed(s))

R1 = gen(11, 200)
CHRP = gen(12, 2000) + R1[50:200] + gen(13, 2000)
Q0 = 2000
CHRX = gen(14, 1500) + R1[0:145] + gen(15, 1500)
P0 = 1500
# ALT copy of chrP[Q0-300, Q0+450): the Q locus plus flanks, lifted 1:1.
AS, AE = Q0 - 300, Q0 + 450
CHRPALT = CHRP[AS:AE]

with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{CHRP}\n>chrX\n{CHRX}\n>chrP_alt\n{CHRPALT}\n")
with open(f"{d}/ref.fa.alt", "w") as f:
    f.write(f"chrP_alt\t0\tchrP\t{AS+1}\t60\t{AE-AS}M\t*\t0\t0\t*\t*\n")

def fq(name, r1, r2):
    return (f"@{name}/1\n{r1}\n+\n{'I'*len(r1)}\n", f"@{name}/2\n{r2}\n+\n{'I'*len(r2)}\n")

reads1, reads2 = [], []
# Filler pairs from chrP windows clear of the ALT-copied region, with a
# jittered insert (400..520) so the proper-pair window has width.
jit = random.Random(99)
starts = list(range(100, 1100, 35)) + list(range(2600, 3300, 35))
for i, st in enumerate(starts):
    gap = jit.randint(280, 400)
    a, b = fq(f"f{i:02d}", CHRP[st:st+120], revcomp(CHRP[st+gap:st+gap+120]))
    reads1.append(a); reads2.append(b)

# Test pair: R1 as above; R2 is chrP[Q0+290, Q0+410), reverse-complemented.
# Both lie inside chrP_alt's span, so R2 has an ALT twin too.
r2 = revcomp(CHRP[Q0+290:Q0+410])
a, b = fq("r-spared", R1, r2)
reads1.append(a); reads2.append(b)

with open(f"{d}/reads_1.fq", "w") as f: f.writelines(reads1)
with open(f"{d}/reads_2.fq", "w") as f: f.writelines(reads2)
sys.stderr.write(f"fixture(pe-spared): Q=chrP:{Q0+1} P=chrX:{P0+1} filler={len(starts)}\n")
PY

echo "fixture(pe-spared) written to $d" >&2
