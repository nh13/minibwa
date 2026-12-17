#!/bin/sh
# Integration test for the strict ALT fold rule in mb_reconcile_alt.
#
# An ALT hit joins a primary hit's liftover group only where the per-base lift
# co-locates the two (step 2).  An ALT hit that the per-base lift cannot
# co-locate -- because an .alt-internal structural indel DISPLACES it beyond
# MB_LIFT_TOL (r-disp) or drops it into an insertion HOLE (r-hole) -- is backed
# only by the lift blocks next to it, which does not show that it is the same
# locus.  It stays its own group and competes:
#   - the SAM primary is the non-ALT chrP hit (ties go to the primary assembly);
#   - the primary MAPQ is 0 (two equally good, distinct placements);
#   - the ALT hit is secondary (0x100), and at the grouping level is its own
#     representative (grp == its own id).
# An ALT hit that lifts 900bp away (r-far) is a competitor for the same reason.
#
# Baseline: chrM (no .alt) => mb_any_alt gate off => reconcile inert => output
# byte-identical across runs.
#
# Usage: test/altlg/test-altalt.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

# Shared no-.alt baseline check (see lib-baseline.sh).
. "$(dirname "$0")/lib-baseline.sh"
EX_GROUP="$MDIR/api-test/ex-group-check"
MK="$MDIR/test/altlg/mkfixture-altalt.sh"

TMPD=$(mktemp -d /tmp/altlg-altalt.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT


# primary record (no 0x100, no 0x800) fields for a qname
primary_rname() { mawk -v q="$2" '$1==q{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0){print $3; exit}}' "$1"; }

# group-check field for the ALT contig hit of a qname (is_alt=1 row on <ctg>)
grp_field() {
    mawk -v q="$2" -v c="$3" -v k="$4" '
        $1==q { ctg=""; want=""; for(i=1;i<=NF;i++){ n=index($i,"=");
            if(n>0){ key=substr($i,1,n-1); val=substr($i,n+1);
                     if(key=="ctg") ctg=val; if(key==k) want=val; } }
          if(ctg==c){ print want; exit } }' "$1"
}

echo "[test-altalt] building fixture ..."
/bin/sh "$MK" "$TMPD" 2>/dev/null
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null

echo "[test-altalt] mapping (--outn=50) ..."
"$MINIBWA" map --outn=50 --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/full.sam"
mawk '$1 !~ /^@/' "$TMPD/full.sam" > "$TMPD/aln.sam"
[ -s "$TMPD/aln.sam" ] || fail "no alignments emitted"
echo "----- altalt SAM -----"
mawk '{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/aln.sam"
echo "----------------------"

[ -x "$EX_GROUP" ] || fail "ex-group-check probe not built ($EX_GROUP); run 'make -C api-test'"
"$EX_GROUP" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/grp.txt"
echo "----- altalt grouping -----"
cat "$TMPD/grp.txt"
echo "---------------------------"

check_read() {   # <qname> <alt-ctg>
    q="$1"; altc="$2"
    pr=$(primary_rname "$TMPD/aln.sam" "$q")
    pf=$(primary_flag  "$TMPD/aln.sam" "$q")
    pq=$(primary_mapq  "$TMPD/aln.sam" "$q")
    [ -n "$pr" ] || fail "($q) no primary record"
    [ "$pr" = "chrP" ] || fail "($q) SAM primary on '$pr'; expected chrP (a tie is reported on the primary assembly)"
    ok "($q) SAM primary is chrP (flag=$pf)"
    [ "$pq" = "0" ] || fail "($q) primary MAPQ=$pq; expected 0 -- an ALT hit the per-base lift cannot co-locate was folded in"
    ok "($q) primary MAPQ=0: the uncolocated ALT hit still competes"
    af=$(flag_of "$TMPD/aln.sam" "$q" "$altc")
    [ -n "$af" ] || fail "($q) no $altc record"
    [ "$(has_bit "$af" 256)" = "1" ] || fail "($q) $altc present but not secondary (flag=$af)"
    ok "($q) $altc hit is secondary (flag=$af)"
    # grouping level: the ALT hit must be its own group (grp == its own id)
    gid=$(grp_field "$TMPD/grp.txt" "$q" "$altc" id)
    gpa=$(grp_field "$TMPD/grp.txt" "$q" "$altc" grp)
    [ -n "$gid" ] && [ -n "$gpa" ] || fail "($q) no $altc hit in grouping dump"
    [ "$gpa" = "$gid" ] || fail "($q) $altc folded into another group (grp=$gpa != id=$gid); only a per-base co-location may fold"
    ok "($q) $altc stays its own group (grp=$gpa == id=$gid)"
}

echo "== r-disp: a deletion-displaced ALT hit is not folded into chrP =="
check_read r-disp chrP_altF
echo "== r-hole: an ALT hit in an insertion hole is not folded into chrP =="
check_read r-hole chrP_altG

# --- far competitor: contig coverage is not co-location ---
# chrP_altW is an ALT of chrP[0,2000) (.alt 2000M) whose bases [100,250) carry
# X = chrP[1000,1150) instead of chrP's own [100,250), and whose [1000,1150) is
# unrelated sequence.  Read X therefore fits exactly at chrP:1001 and exactly at
# chrP_altW:101, which lifts to chrP:101 -- 900bp from the primary hit, a
# genuinely different locus.  The ALT contig's overall primary span [0,2000)
# covers chrP:1001, so a whole-span fold-in would merge the two and hand the
# primary hit a confident MAPQ; the per-base lift keeps them apart: two tied
# groups, MAPQ 0.
echo "== r-far: an ALT hit that lifts 900bp away is a competitor, not a twin =="
. "$(dirname "$0")/fixlib.sh"
FD="$TMPD/far"; mkdir -p "$FD"
F_S=$(gen 51 3000)
F_X=$(printf '%s' "$F_S" | cut -c1001-1150)
F_ALT="$(printf '%s' "$F_S" | cut -c1-100)${F_X}$(printf '%s' "$F_S" | cut -c251-1000)$(gen 52 150)$(printf '%s' "$F_S" | cut -c1151-2000)"
printf '>chrP\n%s\n>chrP_altW\n%s\n' "$F_S" "$F_ALT" > "$FD/ref.fa"
printf 'chrP_altW\t0\tchrP\t1\t60\t2000M\t*\t0\t0\t*\t*\n' > "$FD/ref.fa.alt"
printf '@r-far\n%s\n+\n%s\n' "$F_X" "$(printf '%150s' '' | tr ' ' 'I')" > "$FD/reads.fq"
"$MINIBWA" index "$FD/ref.fa" 2>/dev/null
"$MINIBWA" map --outn=5 --alt "$FD/ref.fa.alt" "$FD/ref.fa" "$FD/reads.fq" 2>/dev/null > "$FD/out.sam"
sam_body "$FD/out.sam" | cut -f1-6
"$EX_GROUP" "$FD/ref.fa" "$FD/reads.fq" 2>/dev/null > "$FD/grp.txt"
cat "$FD/grp.txt"
fr=$(primary_rname "$FD/out.sam" r-far)
fq=$(primary_mapq  "$FD/out.sam" r-far)
[ "$fr" = "chrP" ] || fail "(r-far) SAM primary on '$fr'; expected chrP on a tie between a primary and an ALT-only locus"
[ "$fq" = "0" ] || fail "(r-far) primary MAPQ=$fq; expected 0 -- the ALT hit lifting 900bp away was folded in as a twin"
fid=$(grp_field "$FD/grp.txt" r-far chrP_altW id)
fgr=$(grp_field "$FD/grp.txt" r-far chrP_altW grp)
[ -n "$fid" ] && [ -n "$fgr" ] || fail "(r-far) no chrP_altW hit in grouping dump"
[ "$fgr" = "$fid" ] || fail "(r-far) chrP_altW folded into another group (grp=$fgr != id=$fid)"
ok "(r-far) distant ALT hit stays its own group (grp=$fgr == id=$fid); primary chrP MAPQ 0"

echo "[test-altalt] chrM baseline (no .alt): byte-identical to stock ..."
chrm_baseline "(BASELINE) chrM" se --outn=5

echo "[test-altalt] PASS"
exit 0
