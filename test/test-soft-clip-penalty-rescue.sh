#!/bin/sh
# End-to-end test: the -L soft-clip penalty applies to mate rescue.
#
# Builds a random reference, ~400 clean filler pairs (to estimate the insert
# size distribution) and test pairs with one mate that cannot be seeded: a
# mismatch every 12 bases leaves too few exact matches to seed it (checked
# below: it is unmapped with -P), so that mate is placed only by mate rescue.
# Each test mate carries a noisy, random or inserted end, which the local rescue
# alignment clips.
#
# Rescue decides the two ends of a mate differently: the left end (in SAM
# orientation) by the reverse extension, the right end by the right extension
# that -L adds. Reverse-strand mates (r_*, the R2 of an FR pair) have their
# read 3' end on the left; forward-strand mates (f_*, the R1) have it on the
# right, so both mirror images are covered:
#
#   *_noisy3/5   3 mismatches in the read's last/first 7 bases: extending costs
#                3*8 - 4*2 = 16 against the clip, so the end extends iff
#                end_bonus (10) + L > 16 (-L 5 clips, -L 7 extends), and only
#                for the L of that end (-L 100,0 vs -L 0,100)
#   r_tie5       mismatches at the read's first two bases: also costs 16, and
#                is extended by the ungapped path (-L 6 is the exact tie, not
#                asserted: its outcome depends on >= vs > in the comparison)
#   *_ins5       7 inserted bases at the read 5' end: the clip is kept at any
#                -L on both strands, since only the bonus would pay for an
#                insertion at the read end
#   r_end3/f_end5  a mismatch at the read's last/first base, on the left end:
#                end_bonus alone reaches the read end, 8 below the local best
#   r_lead, f_lead  one inserted base before 40 exact ones, on the left end, with
#                -O 4 -E 1: end_bonus alone keeps the insertion, which is then
#                reported as a clip; AS must not pay for it, whatever -L is
#   *_tail*_N    N random bases at one end: the mate must stay mapped at the
#                same position with the same MAPQ at any -L
#
# For every test mate and every -L, the CIGAR covers the whole read, no
# insertion sits at or next to a read end, and AS is the score of the CIGAR.
# The one exception is r_end3/f_end5 without -L: stock reports the local best as
# their AS, and output without -L stays that of stock.
#
# Run from the repo root after `make`. With BASELINE set to a minibwa built
# without this change, also require byte-identical SAM when -L is unset.

set -euf # -f: an unmapped CIGAR "*" must not glob

MINIBWA="${MINIBWA:-./minibwa}"
for tool in python3 awk; do
	command -v $tool > /dev/null || { echo "FAIL: $tool is required" >&2; exit 1; }
done
TMP=$(mktemp -d "${TMPDIR:-/tmp}/minibwa-scp-rescue.XXXXXX")
trap 'rm -rf "$TMP"' EXIT
trap 'exit 130' INT TERM

python3 - "$TMP" <<'PY'
import random, sys
d = sys.argv[1]
rng = random.Random(83)
N, RL, INS = 40000, 120, 350
ref = ''.join(rng.choice('ACGT') for _ in range(N))
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
def revcomp(s): return ''.join(comp[b] for b in reversed(s))
def flip(b): return {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[b]
def mutate(s, pos):
    s = list(s)
    for i in pos: s[i] = flip(s[i])
    return ''.join(s)
def rnd(n): return ''.join(rng.choice('ACGT') for _ in range(n))
def pepper(s): return mutate(s, range(13, RL - 12, 12))

with open(f"{d}/ref.fa", "w") as f:
    f.write(">chr1\n")
    for i in range(0, N, 80): f.write(ref[i:i+80] + "\n")

r1, r2 = [], []
def add(name, a, b):
    r1.append(f"@{name}/1\n{a}\n+\n{'I'*len(a)}\n")
    r2.append(f"@{name}/2\n{b}\n+\n{'I'*len(b)}\n")

pos, used = 1000, []
def case(name, edit):  # edit() maps the test mate, as sequenced (5'->3'), to its final sequence
    global pos
    frag = ref[pos:pos+INS]
    used.append(pos)
    pos += 1000
    if name.startswith("r_"):  # R2 is the test mate, on the reverse strand
        add(name, frag[:RL], edit(pepper(revcomp(frag[-RL:]))))
    else:                      # R1 is the test mate, on the forward strand
        add(name, edit(pepper(frag[:RL])), revcomp(frag[-RL:]))

for s in ("r", "f"):
    case(f"{s}_noisy3", lambda m: mutate(m, [RL-7, RL-4, RL-1]))
    case(f"{s}_noisy5", lambda m: mutate(m, [0, 3, 6]))
    case(f"{s}_ins5", lambda m, t=rnd(7): t + m[:-7])
for n in (30, 40, 60):
    t = rnd(n)
    case(f"r_tail5_{n}", lambda m, t=t, n=n: t + m[n:])
t = rnd(60)
case("r_tail3_60", lambda m, t=t: m[:-60] + t)
for n in (30, 40):
    t = rnd(n)
    case(f"f_tail3_{n}", lambda m, t=t, n=n: m[:-n] + t)
case("r_tie5", lambda m: mutate(m, [0, 1]))
case("r_end3", lambda m: mutate(m, [RL-1]))
case("f_end5", lambda m: mutate(m, [0]))

for i in range(400):
    p = rng.randrange(0, N - 600)
    ins = rng.randrange(300, 400)
    if any(u - 500 <= p <= u + 500 for u in used): continue
    frag = ref[p:p+ins]
    add(f"fill{i}", frag[:RL], revcomp(frag[-RL:]))

fill = [i for i, r in enumerate(r1) if r.startswith("@fill")]
l1, l2 = [r1[i] for i in fill], [r2[i] for i in fill]
for s, p in (("r", 30000), ("f", 32000)):
    frag = ref[p:p+INS]
    if s == "r": left, a, b = frag[-40:], frag[:RL], None
    else: left, a, b = frag[:40], None, revcomp(frag[-RL:])
    m = flip(ref[p+INS-41] if s == "r" else ref[p-1]) + left  # forward-strand sequence: the inserted base, then 40 exact
    if s == "r": b = revcomp(m)
    else: a = m
    l1.append(f"@{s}_lead/1\n{a}\n+\n{'I'*len(a)}\n")
    l2.append(f"@{s}_lead/2\n{b}\n+\n{'I'*len(b)}\n")
open(f"{d}/lead1.fq", "w").write(''.join(l1))
open(f"{d}/lead2.fq", "w").write(''.join(l2))

open(f"{d}/r1.fq", "w").write(''.join(r1))
open(f"{d}/r2.fq", "w").write(''.join(r2))
PY

fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*" >&2; fail=1; }

# map BINARY OUT [OPTIONS...]: SAM to $TMP/OUT.sam; a crash is a failure, with its stderr shown.
# Maps $TMP/r1.fq and r2.fq, or ${FQ}1.fq and ${FQ}2.fq if FQ is set.
map() {
	bin=$1 out=$2
	shift 2
	if ! "$bin" map -a "$@" "$TMP/ref.fa" "${FQ:-$TMP/r}1.fq" "${FQ:-$TMP/r}2.fq" > "$TMP/$out.sam" 2> "$TMP/$out.err"; then
		bad "$bin map -a $*: exited with an error"
		cat "$TMP/$out.err" >&2
		exit 1
	fi
}

"$MINIBWA" index "$TMP/ref.fa" 2> "$TMP/index.err" || { cat "$TMP/index.err" >&2; exit 1; }
LS="none 0,100 100,0 100 1000 32767 20 7 5"
for L in $LS; do
	if [ "$L" = none ]; then map "$MINIBWA" $L; else map "$MINIBWA" $L -L $L; fi
done
map "$MINIBWA" norescue -P

# rec LABEL NAME: "FLAG POS MAPQ CIGAR AS SCORE1 SCORE2 QLEN" for the primary
# record of the test mate (R2 for r_*, R1 for f_*). SCORE1/SCORE2 score the CIGAR
# with NM (match 2, mismatch 8) and gaps of 12+2k (the reverse extension's
# affine model) or min(12+2k, 23+k) (the right extension's dual-affine model).
# QLEN is the read length the CIGAR covers.
rec() {
	awk -v n="$2" '
	!/^@/ && $1 == n && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 && int($2 / (n ~ /^r_/? 128 : 64)) % 2 == 1 {
		as = "NA"; nm = 0
		for (i = 12; i <= NF; ++i) {
			if ($i ~ /^AS:i:/) as = substr($i, 6)
			if ($i ~ /^NM:i:/) nm = substr($i, 6)
		}
		c = $6; m = 0; g1 = 0; g2 = 0; gl = 0; ql = 0
		while (match(c, /^[0-9]+/)) {
			k = substr(c, 1, RLENGTH) + 0; op = substr(c, RLENGTH + 1, 1); c = substr(c, RLENGTH + 2)
			if (op == "M") m += k
			if (op ~ /[MIS=X]/) ql += k
			if (op == "I" || op == "D") { a = 12 + 2 * k; b = 23 + k; g1 += a; g2 += a < b? a : b; gl += k }
		}
		mm = nm - gl
		print $2, $4, $5, $6, as, 2 * (m - mm) - 8 * mm - g1, 2 * (m - mm) - 8 * mm - g2, ql
		exit
	}' "$TMP/$1.sam"
}

TESTS="r_noisy3 r_noisy5 f_noisy3 f_noisy5 r_ins5 f_ins5 r_tail5_30 r_tail5_40 r_tail5_60 r_tail3_60 f_tail3_30 f_tail3_40 r_tie5 r_end3 f_end5"

# Preconditions: each test mate is unmapped without rescue, and rescued on its strand.
for n in $TESTS; do
	set -- $(rec norescue $n)
	if [ $# -lt 1 ]; then bad "precondition: $n has no record without rescue"
	elif [ $(( $1 & 4 )) -eq 0 ]; then bad "precondition: $n mapped without rescue (flag $1)"
	fi
	set -- $(rec none $n)
	case $n in r_*) want=16 ;; *) want=0 ;; esac
	if [ $# -lt 1 ]; then bad "precondition: $n has no record"
	elif [ $(( $1 & 20 )) -ne $want ]; then bad "precondition: $n not rescued on the expected strand (flag $1)"
	fi
done

# expect LABEL NAME CIGAR_REGEX DESCRIPTION
expect() {
	set -- "$1" "$2" "$3" "$4" $(rec "$1" "$2")
	if [ $# -ge 8 ] && echo "$8" | grep -Eq "$3"; then ok "$1 $2 $8 ($4)"
	else bad "$1 $2 ${8:-no record}: expected $4"
	fi
}
NOCLIP='^([0-9]+[MIDN=X])+$' # the whole-read check below makes this "aligned end to end"
LCLIP='^[0-9]+S'
RCLIP='S$'

# Reverse strand: read 3' on the left, 5' on the right.
expect none  r_noisy3 "$LCLIP"  "a leading clip without -L"
expect none  r_noisy5 "$RCLIP"  "a trailing clip without -L"
expect 0,100 r_noisy3 "$NOCLIP" "no clip: the 3' penalty pays for the noisy 3' end"
expect 0,100 r_noisy5 "$RCLIP"  "a trailing clip: the 5' penalty is 0"
expect 100,0 r_noisy3 "$LCLIP"  "a leading clip: the 3' penalty is 0"
expect 100,0 r_noisy5 "$NOCLIP" "no clip: the 5' penalty pays for the noisy 5' end"
# Forward strand: read 5' on the left, 3' on the right.
expect none  f_noisy5 "$LCLIP"  "a leading clip without -L"
expect none  f_noisy3 "$RCLIP"  "a trailing clip without -L"
expect 100,0 f_noisy5 "$NOCLIP" "no clip: the 5' penalty pays for the noisy 5' end"
expect 100,0 f_noisy3 "$RCLIP"  "a trailing clip: the 3' penalty is 0"
expect 0,100 f_noisy5 "$LCLIP"  "a leading clip: the 5' penalty is 0"
expect 0,100 f_noisy3 "$NOCLIP" "no clip: the 3' penalty pays for the noisy 3' end"
for n in r_noisy3 r_noisy5 f_noisy3 f_noisy5; do
	expect 100 $n "$NOCLIP" "no clip with -L 100"
	expect 7   $n "$NOCLIP" "no clip: end_bonus + 7 > 16"
done
expect 5 r_noisy3 "$LCLIP" "a leading clip: end_bonus + 5 < 16"
expect 5 r_noisy5 "$RCLIP" "a trailing clip: end_bonus + 5 < 16"
expect 5 f_noisy5 "$LCLIP" "a leading clip: end_bonus + 5 < 16"
expect 5 f_noisy3 "$RCLIP" "a trailing clip: end_bonus + 5 < 16"
expect 7 r_tie5 "$NOCLIP" "no clip: end_bonus + 7 > 16"
expect 5 r_tie5 "$RCLIP"  "a trailing clip: end_bonus + 5 < 16"
for L in none 0,100 100,0 5; do # end_bonus reaches the end whatever -L is; the AS check below is what matters here
	expect $L r_end3 "$NOCLIP" "no clip: end_bonus > 8"
	expect $L f_end5 "$NOCLIP" "no clip: end_bonus > 8"
done
# An insertion at the read end is never bought with the bonus, on either strand.
for L in 20 100 32767; do
	expect $L r_ins5 "$RCLIP" "a trailing clip: no insertion at the read 5' end"
	expect $L f_ins5 "$LCLIP" "a leading clip: no insertion at the read 5' end"
done
# A right extension that does not reach the read end leaves the clip as it was.
expect 20 r_tail5_60 "$RCLIP" "a trailing clip: end_bonus + 20 does not pay for 60 random bases"
expect 20 f_tail3_40 "$RCLIP" "a trailing clip: end_bonus + 20 does not pay for 40 random bases"

# A noisy or random end must never cost the mate its rescue or its position.
# The rescue score stays that of the local alignment; MAPQ is checked here.
for n in $TESTS; do
	set -- $(rec none $n)
	pos0=${2:-NA} mapq0=${3:-NA}
	for L in 100 1000 32767; do
		set -- $(rec $L $n)
		if [ $# -lt 3 ] || [ $(( $1 & 4 )) -ne 0 ]; then bad "$L $n: unmapped, mapped without -L"
		elif [ "$3" != "$mapq0" ]; then bad "$L $n: MAPQ $3, expected $mapq0 as without -L"
		else
			case $n in # extending the left end moves POS; extending the right end must not
				r_noisy3|f_noisy5) ok "$L $n $4 at $2 MAPQ $3 (MAPQ kept from -L 0)" ;;
				*) if [ "$2" = "$pos0" ]; then ok "$L $n $4 at $2 MAPQ $3 (kept from -L 0)"
				   else bad "$L $n: POS $2, expected $pos0 as without -L"; fi ;;
			esac
		fi
	done
done

# For every test mate and -L: mapped, the CIGAR covers the read, no insertion at
# or next to (within 9 bases of) a read end, and AS is the score of the CIGAR
# (under either extension's gap model; scoring a clip as if it were an
# insertion matches neither).
n_bad=$fail
for L in $LS; do
	for n in $TESTS; do
		set -- $(rec $L $n)
		if [ $# -lt 8 ] || [ $(( $1 & 4 )) -ne 0 ]; then bad "$L $n: no mapped record"; continue; fi
		[ "$8" = 120 ] || bad "$L $n $4: the CIGAR covers $8 bases, not the read's 120"
		if echo "$4" | grep -Eq '^([0-9]+S)?([0-9]M)?[0-9]+I|I([0-9]M)?([0-9]+S)?$'; then bad "$L $n $4: insertion at a read end"; fi
		case $L:$n in none:r_end3|none:f_end5) continue ;; esac # AS as in stock
		if [ "$5" != "$6" ] && [ "$5" != "$7" ]; then bad "$L $n $4: AS:i:$5, but the CIGAR scores $6 or $7"; fi
	done
done
[ $fail -eq $n_bad ] && ok "every test mate, every -L: whole read, no end insertions, AS matches the CIGAR (with -L for r_end3 and f_end5)"

# An insertion that end_bonus alone keeps at the left end is reported as a clip, so AS is the score of the 40 matches.
LEAD="-k 50 -O 4 -E 1"
FQ="$TMP/lead" map "$MINIBWA" lead_norescue $LEAD -P
for L in none 0,1 1,0 1 100; do
	if [ "$L" = none ]; then FQ="$TMP/lead" map "$MINIBWA" lead_$L $LEAD; else FQ="$TMP/lead" map "$MINIBWA" lead_$L $LEAD -L $L; fi
	for n in r_lead f_lead; do
		set -- $(rec lead_norescue $n)
		if [ $# -lt 1 ] || [ $(( $1 & 4 )) -eq 0 ]; then bad "precondition: $n mapped without rescue"; fi
		set -- $(rec lead_$L $n)
		if [ "${4:-}" = 1S40M ] && [ "$5" = 80 ]; then ok "lead_$L $n $4 AS:i:$5 (the clipped insertion costs nothing)"
		else bad "lead_$L $n ${4:-no record} AS:i:${5:-NA}: expected 1S40M with AS:i:80"
		fi
	done
done

# Without -L (or with -L 0) the output must not change at all.
if [ -n "${BASELINE:-}" ]; then
	"$BASELINE" index "$TMP/ref.fa" 2> "$TMP/index.err" || { cat "$TMP/index.err" >&2; exit 1; }
	for opt in none "-L 0" "-L 0,0" "-u" "--eqx"; do
		if [ "$opt" = none ]; then set --; else set -- $opt; fi
		map "$MINIBWA" new "$@"
		case $opt in -L*) set -- ;; esac # a stock baseline has no -L: compare against no flag
		map "$BASELINE" base "$@"
		grep -v '^@PG' "$TMP/new.sam" > "$TMP/new.body"
		grep -v '^@PG' "$TMP/base.sam" > "$TMP/base.body"
		if [ -s "$TMP/new.body" ] && cmp -s "$TMP/new.body" "$TMP/base.body"; then ok "map -a $opt: byte-identical to $BASELINE"
		else bad "map -a $opt: SAM differs from $BASELINE"
		fi
	done
else
	echo "skip byte-identity: set BASELINE to a minibwa built without this change"
fi

[ $fail -eq 0 ] && echo "PASS" || { echo "FAILED" >&2; exit 1; }
