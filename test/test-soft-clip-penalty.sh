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
# Long reads (-x lr), lrdel3/lrdel5: a 1000 bp anchor, then a 120 bp deletion
# and a 60 bp tail with a mismatch every 12 bases, so no seed reaches the tail.
# Only the extension can align it, and only if the target window spans the
# deletion. The dual affine kernel prices it with q2/e2; a window sized from
# q/e alone stops short and the tail clips even with -L 100.
#
# Extension windows, each case at both ends of the alignment:
#   cap     -x lr -g 200: a 1000 bp anchor and a 300 bp tail, so the window ends
#           200 bases into the tail, on a mismatch. That is not the read end, so
#           -L must not pull the alignment to it: same CIGAR as without -L
#   mat     -x lr -g 20000: a 6504 bp unseeded tail. Its window fits the DP
#           matrix limit (max_sw_mat) without -L; the wider window -L asks for
#           does not, and must not cost the extension
#   over    a match score so large that the tail's score exceeds INT32_MAX. The
#           window must still span the 30 bp deletion before the tail. map
#           rejects such a score, so check-window.c sets it through the library
#
# Run from the repo root after `make`. With BASELINE set to a minibwa built
# without this change, also require byte-identical SAM when -L is unset.

set -euf # -f: an unmapped CIGAR "*" must not glob

MINIBWA="${MINIBWA:-./minibwa}"
for tool in python3 awk; do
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

def mm12(s): return ''.join(flip(b) if i % 12 == 6 else b for i, b in enumerate(s))
lr = []
for end, p in (("3", 20000), ("5", 30000)):  # the tail's end on the forward strand
    frag = ref[p:p+1000] + mm12(ref[p+1120:p+1180]) if end == "3" else mm12(ref[p-180:p-120]) + ref[p:p+1000]
    for s in ("f", "r"):
        r = frag if s == "f" else revcomp(frag)
        lr.append(f"@{s}_lrdel{end}\n{r}\n+\n{'I'*len(r)}\n")
open(f"{d}/lr.fq", "w").write(''.join(lr))

def write(name, reads):  # {read name: forward-strand sequence}, on both strands
    with open(f"{d}/{name}.fq", "w") as f:
        for n, m in reads.items():
            for s in ("f", "r"): f.write(f"@{s}_{n}\n{m if s == 'f' else revcomp(m)}\n+\n{'I'*len(m)}\n")

def captail(s):  # s runs outward from the anchor; the seed side trims 10 bases and mm12 adds 6 matches to the anchor
    s = mm12(s[:195]) + flip(s[195]) # the last base of the 200-base window
    return s + rnd(104)
rev = lambda s: s[::-1]
write("cap", {"cap3": ref[5000:6000] + captail(ref[6000:6200]),
              "cap5": rev(captail(rev(ref[6800:7000]))) + ref[7000:8000]})
write("mat", {"mat3": ref[10000:11000] + mm12(ref[11000:17504]),
              "mat5": mm12(ref[20496:27000]) + ref[27000:28000]})
write("over", {"over3": ref[12000:12060] + mm12(ref[12090:12200]),
               "over5": mm12(ref[14000:14110]) + ref[14140:14200]})
PY

fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*" >&2; fail=1; }

# map BINARY OUT [OPTIONS...]: SAM to $TMP/OUT.sam; a crash is a failure, with its stderr shown.
# Maps $TMP/r.fq, or $FQ if set.
map() {
	bin=$1 out=$2
	shift 2
	if ! "$bin" map -a "$@" "$TMP/ref.fa" "${FQ:-$TMP/r.fq}" > "$TMP/$out.sam" 2> "$TMP/$out.err"; then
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
	awk -v n="$2" '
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

# expect LABEL NAME CIGAR_REGEX DESCRIPTION: the read is mapped, its CIGAR matches
# and covers all $QLEN bases of the read.
QLEN=120
expect() {
	set -- "$1" "$2" "$3" "$4" $(rec "$1" "$2")
	if [ $# -lt 12 ] || [ $(( $5 & 4 )) -ne 0 ]; then bad "$1 $2: no mapped record; expected $4"
	elif [ "${12}" != "$QLEN" ]; then bad "$1 $2 $8: the CIGAR covers ${12} bases, not the read's $QLEN"
	elif echo "$8" | grep -Eq "$3"; then ok "$1 $2 $8 ($4)"
	else bad "$1 $2 $8: expected $4"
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

# Long reads: the tail is on the read's 3' end for f_lrdel3 and r_lrdel5, on its 5' end for the other two.
for L in none 100 100,0 0,100; do
	if [ "$L" = none ]; then FQ="$TMP/lr.fq" map "$MINIBWA" lr_$L -x lr; else FQ="$TMP/lr.fq" map "$MINIBWA" lr_$L -x lr -L $L; fi
done
DEL='^[0-9]+M120D[0-9]+M$'
QLEN=1060
for n in f_lrdel3 r_lrdel5 f_lrdel5 r_lrdel3; do
	case $n in f_lrdel3|r_lrdel5) own=0,100 other=100,0 ;; *) own=100,0 other=0,100 ;; esac
	case $n in *3) clip=$RCLIP ;; *) clip=$LCLIP ;; esac # the tail's side on the reference
	expect lr_none   $n "$clip" "the tail clipped without -L"
	expect lr_100    $n "$DEL"  "the 120 bp deletion: the window spans it"
	expect lr_$own   $n "$DEL"  "the 120 bp deletion: this end's penalty pays for it"
	expect lr_$other $n "$clip" "the tail clipped: this end's penalty is 0"
done

# A window that stops short of the read end: -L changes nothing there.
CAP="-x lr -g 200"
QLEN=1300
for L in none 100 100,0 0,100; do
	if [ "$L" = none ]; then FQ="$TMP/cap.fq" map "$MINIBWA" cap_$L $CAP; else FQ="$TMP/cap.fq" map "$MINIBWA" cap_$L $CAP -L $L; fi
	for n in f_cap3 r_cap3; do expect cap_$L $n '^1195M105S$' "the local best kept: the window ends before the read"; done
	for n in f_cap5 r_cap5; do expect cap_$L $n '^105S1195M$' "the local best kept: the window ends before the read"; done
done

# A window -L would widen past max_sw_mat: keep the one that fits.
MAT="-x lr -g 20000"
QLEN=7504
for L in none 100 32767; do
	if [ "$L" = none ]; then FQ="$TMP/mat.fq" map "$MINIBWA" mat_$L $MAT; else FQ="$TMP/mat.fq" map "$MINIBWA" mat_$L $MAT -L $L; fi
	for n in f_mat3 r_mat3 f_mat5 r_mat5; do expect mat_$L $n "$NOCLIP" "the tail aligned: its window fits without -L"; done
done

# A window whose score budget exceeds INT32_MAX, through the library built from this checkout.
SDIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if ! make -s -C "$SDIR/../api-test" -f "$SDIR/soft-clip-penalty/Makefile" "CC=${CC:-cc}" \
	"WINDOW_SOURCE=$SDIR/soft-clip-penalty/check-window.c" "WINDOW_BINARY=$TMP/check-window" check-window; then
	bad "check-window.c did not build"
elif ! "$TMP/check-window" "$TMP/ref.fa" "$TMP/over.fq"; then
	bad "the window does not span the deletion when its score budget exceeds INT32_MAX"
fi

# Without -L (or with -L 0) the output must not change at all.
if [ -n "${BASELINE:-}" ]; then
	"$BASELINE" index "$TMP/ref.fa" 2> "$TMP/index.err" || { cat "$TMP/index.err" >&2; exit 1; }
	# "lr ...": the long reads with -x lr, so the long-read window sizing is covered too
	# "cap" and "mat": the window cases above, with their own options
	for opt in none "-L 0" "-L 0,0" "-u" "--eqx" lr "lr -L 0" "lr -L 0,0" cap "cap -L 0" mat "mat -L 0"; do
		set -- ${opt#none}
		fq= pre=
		case ${1:-} in
			lr)   pre="-x lr" ;;
			cap)  pre=$CAP ;;
			mat)  pre=$MAT ;;
		esac
		if [ -n "$pre" ]; then fq="$TMP/$1.fq"; shift; fi
		FQ=$fq map "$MINIBWA" new $pre "$@"
		case $opt in *-L*) set -- ;; esac # the baseline has no -L: compare against no flag
		FQ=$fq map "$BASELINE" base $pre "$@"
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
