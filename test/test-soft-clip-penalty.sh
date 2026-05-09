#!/bin/sh
# End-to-end test: the -L soft-clip penalty in seed extension.
#
# Builds a random reference and single-end 120 bp reads, each with one end
# edited, on both strands. Forward reads (f_*) have their 5' end on the left of
# the alignment, reverse-strand reads (r_*) on the right, so every case runs
# through both the left and the right extension:
#
#   *_tie5/3   mismatches at the read's first/last two bases. The ungapped
#              extension costs 2*8 = 16 against the clip, so the end extends
#              iff end_bonus (10) + L > 16: -L 7 extends, -L 6 is the exact
#              tie and clips (the tie rule is strict, as in the DP kernels)
#   *_ins5/3   19 random bases at the read's 5'/3' end. Only the bonus would
#              pay for them as an insertion, so no -L may end the alignment in
#              one: on 2f2ebf3, -L 100 gave 1M16I103M, 101M17I2M, 100M17I3M and
#              1M18I101M, and in other draws 18S102M with AS 153 (the clip
#              paid for as an insertion)
#
# For every read and every -L, the CIGAR covers the whole read, no insertion
# sits at or next to a read end, and AS is the score of the CIGAR.
#
# Run from the repo root after `make`. With BASELINE set to a minibwa built
# without this change, also require byte-identical SAM when -L is unset.

set -euf # -f: an unmapped CIGAR "*" must not glob

MINIBWA="${MINIBWA:-./minibwa}"
for tool in python3 mawk; do
	command -v $tool > /dev/null || { echo "FAIL: $tool is required" >&2; exit 1; }
done
TMP=$(mktemp -d "${TMPDIR:-/tmp}/minibwa-scp.XXXXXX")
trap 'rm -rf "$TMP"' EXIT
trap 'exit 130' INT TERM

python3 - "$TMP" <<'PY'
import random, sys
d = sys.argv[1]
rng = random.Random(11)
N, RL = 40000, 120
ref = ''.join(rng.choice('ACGT') for _ in range(N))
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
def revcomp(s): return ''.join(comp[b] for b in reversed(s))
def flip(b): return {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}[b]
def mutate(s, pos):
    s = list(s)
    for i in pos: s[i] = flip(s[i])
    return ''.join(s)
def rnd(n): return ''.join(rng.choice('ACGT') for _ in range(n))

with open(f"{d}/ref.fa", "w") as f:
    f.write(">chr1\n")
    for i in range(0, N, 80): f.write(ref[i:i+80] + "\n")

reads, pos = [], 1000
def case(name, edit):  # edit() maps the read, as sequenced (5'->3'), to its final sequence
    global pos
    frag = ref[pos:pos+RL]
    pos += 1000
    for s in ("f", "r"):
        r = edit(frag if s == "f" else revcomp(frag))
        reads.append(f"@{s}_{name}\n{r}\n+\n{'I'*len(r)}\n")

case("tie5", lambda m: mutate(m, [0, 1]))
case("tie3", lambda m: mutate(m, [RL-2, RL-1]))
case("ins5", lambda m, t=rnd(19): t + m[19:])
case("ins3", lambda m, t=rnd(19): m[:-19] + t)
open(f"{d}/r.fq", "w").write(''.join(reads))
PY

fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*" >&2; fail=1; }

# map BINARY OUT [OPTIONS...]: SAM to $TMP/OUT.sam; a crash is a failure, with its stderr shown
map() {
	bin=$1 out=$2
	shift 2
	if ! "$bin" map -a "$@" "$TMP/ref.fa" "$TMP/r.fq" > "$TMP/$out.sam" 2> "$TMP/$out.err"; then
		bad "$bin map -a $*: exited with an error"
		cat "$TMP/$out.err" >&2
		exit 1
	fi
}

"$MINIBWA" index "$TMP/ref.fa" 2> "$TMP/index.err" || { cat "$TMP/index.err" >&2; exit 1; }
LS="none 5 6 7 100 100,0 0,100 32767"
for L in $LS; do
	if [ "$L" = none ]; then map "$MINIBWA" $L; else map "$MINIBWA" $L -L $L; fi
done

# rec LABEL NAME: "FLAG POS MAPQ CIGAR AS SCORE1 SCORE2 QLEN" for the primary
# record of the read. SCORE1/SCORE2 score the CIGAR with NM (match 2, mismatch 8)
# and gaps of 12+2k or min(12+2k, 23+k). QLEN is the read length the CIGAR covers.
rec() {
	mawk -v n="$2" '
	!/^@/ && $1 == n && int($2 / 256) % 2 == 0 && int($2 / 2048) % 2 == 0 {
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

TESTS="f_tie5 r_tie5 f_tie3 r_tie3 f_ins5 r_ins5 f_ins3 r_ins3"

# Precondition: each read maps on its strand.
for n in $TESTS; do
	set -- $(rec none $n)
	case $n in r_*) want=16 ;; *) want=0 ;; esac
	if [ $# -lt 1 ]; then bad "precondition: $n has no record"
	elif [ $(( $1 & 20 )) -ne $want ]; then bad "precondition: $n not mapped on the expected strand (flag $1)"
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

# The read's 5' end is on the left for f_*, on the right for r_*; 3' the reverse.
for e in 5 3; do
	if [ $e = 5 ]; then fclip=$LCLIP rclip=$RCLIP own=100,0 other=0,100
	else fclip=$RCLIP rclip=$LCLIP own=0,100 other=100,0; fi
	expect none  f_tie$e "$fclip"  "a clip without -L"
	expect none  r_tie$e "$rclip"  "a clip without -L"
	expect 5     f_tie$e "$fclip"  "a clip: end_bonus + 5 < 16"
	expect 5     r_tie$e "$rclip"  "a clip: end_bonus + 5 < 16"
	expect 6     f_tie$e "$fclip"  "a clip: end_bonus + 6 = 16 is a tie, and a tie clips"
	expect 6     r_tie$e "$rclip"  "a clip: end_bonus + 6 = 16 is a tie, and a tie clips"
	expect 7     f_tie$e "$NOCLIP" "no clip: end_bonus + 7 > 16"
	expect 7     r_tie$e "$NOCLIP" "no clip: end_bonus + 7 > 16"
	expect $own   f_tie$e "$NOCLIP" "no clip: this end's penalty pays for it"
	expect $own   r_tie$e "$NOCLIP" "no clip: this end's penalty pays for it"
	expect $other f_tie$e "$fclip"  "a clip: this end's penalty is 0"
	expect $other r_tie$e "$rclip"  "a clip: this end's penalty is 0"
done

# For every read and -L: mapped, the CIGAR covers the read, no insertion at or
# next to (within 9 bases of) a read end, and AS is the score of the CIGAR
# (under either gap model; scoring a clip as if it were an insertion matches
# neither).
n_bad=$fail
for L in $LS; do
	for n in $TESTS; do
		set -- $(rec $L $n)
		if [ $# -lt 8 ] || [ $(( $1 & 4 )) -ne 0 ]; then bad "$L $n: no mapped record"; continue; fi
		[ "$8" = 120 ] || bad "$L $n $4: the CIGAR covers $8 bases, not the read's 120"
		if echo "$4" | grep -Eq '^([0-9]+S)?([0-9]M)?[0-9]+I|I([0-9]M)?([0-9]+S)?$'; then bad "$L $n $4: insertion at a read end"; fi
		if [ "$5" != "$6" ] && [ "$5" != "$7" ]; then bad "$L $n $4: AS:i:$5, but the CIGAR scores $6 or $7"; fi
	done
done
[ $fail -eq $n_bad ] && ok "every read, every -L: whole read, no end insertions, AS matches the CIGAR"

# Without -L (or with -L 0) the output must not change at all.
if [ -n "${BASELINE:-}" ]; then
	"$BASELINE" index "$TMP/ref.fa" 2> "$TMP/index.err" || { cat "$TMP/index.err" >&2; exit 1; }
	for opt in none "-L 0" "-L 0,0" "-u" "--eqx"; do
		if [ "$opt" = none ]; then set --; else set -- $opt; fi
		map "$MINIBWA" new "$@"
		case $opt in -L*) set -- ;; esac # the baseline has no -L: compare against no flag
		map "$BASELINE" base "$@"
		grep -v '^@PG' "$TMP/new.sam" > "$TMP/new.body"
		grep -v '^@PG' "$TMP/base.sam" > "$TMP/base.body"
		if [ -s "$TMP/new.body" ] && cmp -s "$TMP/new.body" "$TMP/base.body"; then ok "map $opt: byte-identical to $BASELINE"
		else bad "map $opt: SAM differs from $BASELINE"
		fi
	done
else
	echo "skip byte-identity: set BASELINE to a minibwa built without this change"
fi

[ $fail -eq 0 ] && echo "PASS" || { echo "FAILED" >&2; exit 1; }
