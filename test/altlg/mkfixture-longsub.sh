#!/bin/sh
# Fixture for the chain-score competitor of a long read (test-reconcile.sh case j).
#
# chrP[1000,4000) and chrP[8000,11000) are paralogs that differ at 40 sites.  A
# 3 kb read of the locus carries the first copy's base at 28 of them and the
# second's at 12, so both copies seed and the second is a distinct, competing
# locus.  chrP_altL duplicates chrP[900,4100) and is the first copy's locus.
#
# With "notwin" as the second argument the reference omits chrP_altL and no .alt
# is written: the control.  An exact ALT copy adds no competitor, so the read's
# MAPQ and s2 tag must be the same either way.
#
# With "better" chrP_altL has the read's base at one of the 12 sites where the
# read differs from the first copy, so the ALT copy chains slightly better.
#
# Usage: mkfixture-longsub.sh <outdir> [twin|notwin|better]
set -eu
d="$1"; mode="${2:-twin}"; mkdir -p "$d"

python3 - "$d" "$mode" <<'PY'
import sys, random
d, mode = sys.argv[1], sys.argv[2]
random.seed(61)
flip = {'A':'C','C':'G','G':'T','T':'A'}
S = [random.choice('ACGT') for _ in range(13000)]
P = S[1000:4000]
R = list(P)
for n, i in enumerate(range(37, 3000, 75)):
    P[i] = flip[P[i]]
    if n % 10 in (2, 5, 8): R[i] = P[i]
S[8000:11000] = P
S = ''.join(S)
A = list(S[900:4100])
if mode == "better":
    i = next(i for i in range(3000) if R[i] != S[1000+i])
    A[100+i] = R[i]
with open(f"{d}/ref.fa", "w") as f:
    f.write(f">chrP\n{S}\n")
    if mode != "notwin": f.write(f">chrP_altL\n{''.join(A)}\n")
if mode != "notwin":
    with open(f"{d}/ref.fa.alt", "w") as f:
        f.write("chrP_altL\t0\tchrP\t901\t60\t3200M\t*\t0\t0\t*\t*\n")
with open(f"{d}/reads.fq", "w") as f:
    f.write(f"@r-long\n{''.join(R)}\n+\n{'I'*3000}\n")
PY

echo "fixture(longsub:$mode) written to $d" >&2
