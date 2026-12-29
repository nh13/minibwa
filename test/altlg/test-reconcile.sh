#!/bin/sh
# Integration test for Task 4: mb_reconcile_alt (the reconciliation pass).
#
# Runs `minibwa mem` end-to-end on three synthetic fixtures and asserts on the
# SAM flags / MAPQ that the post-extension liftover-group reconciliation pass
# produces.  Reconciliation groups surviving hits by lifted placement (same
# pri_tid / rev, |Δlifted_st| <= MB_LIFT_TOL), picks the best member per group,
# and recomputes the group-scoped suboptimal fields so MAPQ reflects the
# second-best GROUP — not an ALT twin of the same locus.
#
# Cases:
#  (a) clean shared-flank read: chrP primary + identical chrP_altC twin.  Before
#      reconciliation the twin is a co-scoring competitor => MAPQ 0.  After,
#      they group => chrP is sam_pri (FLAG&0x100==0) with MAPQ>0; the twin is
#      flagged secondary (0x100) or dropped.
#  (b) PARALOG GUARD (boundary stress): two near-identical primary loci whose
#      ALT twins lift to lifted_st 20bp apart (== 2*MB_LIFT_TOL).  The groups
#      must NOT merge => read stays a low-MAPQ multi-mapper (MAPQ 0).  Proven by
#      the placement dump showing altA/altB lst differ by > MB_LIFT_TOL.
#  (c) homologous-divergent twin (lower score): best member (chrP) is the
#      primary with MAPQ>0; the lower-scoring chrP_altD twin is in the SAME
#      group, contributes nothing, and does NOT zero the MAPQ.
#  (d) CHIMERA (locks the query-overlap requirement of the merge predicate): a
#      read with two DISJOINT query segments whose hits lift to the SAME primary
#      lifted_st (same pri_tid/strand, |Δlst| <= MB_LIFT_TOL) must NOT be merged
#      — they are chimeric segments, not the same alignment on primary vs ALT.
#      The ALT-contig hit for the second segment stays an INDEPENDENT group
#      representative (grp == id), preserving the genuine competitor so MAPQ
#      is not inflated.  Before the fix the merge ignored query overlap and the
#      segment-2 hit was demoted to a same-group subordinate (grp != id).
#      Asserted via the ex-group-check probe (grp/subsc per hit).
#  (e) a competing group is scored by its best query-overlapping member, not
#      only by its non-ALT reporting representative: an ALT member that ties
#      the best hit must still zero its MAPQ.
#  (f) the representative's OWN group is scored the same way, so a read that
#      fits an ALT twin best is reported on that locus's primary representative
#      with a positive MAPQ; also pins verified projected anchors (true AS) and
#      secondary (not supplementary) competing placements.
#  (g) ALT twins of a kept locus do not spend the -N secondary budget, so a
#      locus with many ALT haplotypes cannot prune a distinct near-tied locus.
#  (i) running out of memory while grouping ends the run with an error and exit
#      status 1; it never reports the hits ungrouped.
#  (j) a competing group's chain score, not its DP score, feeds the s2 tag and
#      the long-read MAPQ: an exact ALT copy changes neither.
#  Baseline: chrM (no .alt) — mb_any_alt gate => pass never runs => byte-identical.
#
# Usage: test/altlg/test-reconcile.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

# Shared no-.alt baseline check (see lib-baseline.sh).
. "$(dirname "$0")/lib-baseline.sh"
EX_PLACE="$MDIR/api-test/ex-place-check"
EX_GROUP="$MDIR/api-test/ex-group-check"
MK_REC="$MDIR/test/altlg/mkfixture-reconcile.sh"
MK_PAR="$MDIR/test/altlg/mkfixture-paralog.sh"
MK_CHIM="$MDIR/test/altlg/mkfixture-chimera.sh"

TMPD=$(mktemp -d /tmp/altlg-reconcile.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT


# flag_of <sam> <qname> <rname>  -> FLAG of the first matching record
# has_bit <flag> <bit>  -> "1" if (flag & bit) else "0".  <bit> must be a single
# power-of-two (FLAG bits via integer arithmetic; awk lacks a portable &).
# primary_flag <sam> <qname>  -> FLAG of the record without 0x100 (secondary)
# and without 0x800 (supplementary) — i.e. the SAM primary line.

# =========================================================================
echo "[test-reconcile] building reconcile fixture ..."
/bin/sh "$MK_REC" "$TMPD" 2>/dev/null
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null

echo "[test-reconcile] mapping reconcile reads (--outn=50) ..."
"$MINIBWA" map --outn=50 --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null \
    > "$TMPD/rec.full.sam"
awk '$1 !~ /^@/' "$TMPD/rec.full.sam" > "$TMPD/rec.sam"
[ -s "$TMPD/rec.sam" ] || fail "reconcile mapping: no alignments emitted"
echo "----- reconcile SAM -----"
awk '{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/rec.sam"
echo "-------------------------"

# --- case (a): clean shared-flank read ---
echo "== case (a): clean twin groups; chrP primary, MAPQ>0 =="
ca_flag=$(flag_of "$TMPD/rec.sam" r-clean chrP)
ca_mapq=$(mapq_of "$TMPD/rec.sam" r-clean chrP)
[ -n "$ca_flag" ] || fail "(a) no chrP record for r-clean"
# chrP must be primary: 0x100 (256) secondary bit NOT set
sec=$(has_bit "$ca_flag" 256)
[ "$sec" = "0" ] || fail "(a) chrP r-clean is secondary (flag=$ca_flag); expected primary"
ok "(a) chrP r-clean is primary (flag=$ca_flag, 0x100 clear)"
[ "$ca_mapq" -gt 0 ] || fail "(a) chrP r-clean MAPQ=$ca_mapq; expected >0 after reconciliation"
ok "(a) chrP r-clean MAPQ=$ca_mapq > 0"
# the identical twin, if present, must be secondary (0x100 set)
ca_alt_flag=$(flag_of "$TMPD/rec.sam" r-clean chrP_altC)
if [ -n "$ca_alt_flag" ]; then
    altsec=$(has_bit "$ca_alt_flag" 256)
    [ "$altsec" = "1" ] || fail "(a) chrP_altC twin present but not secondary (flag=$ca_alt_flag)"
    ok "(a) chrP_altC twin is secondary (flag=$ca_alt_flag, 0x100 set)"
else
    ok "(a) chrP_altC twin absent (collapsed into primary group)"
fi

# --- case (c): homologous-divergent twin ---
echo "== case (c): divergent twin does not zero the MAPQ =="
# as_of <sam> <qname> <rname> -> integer of the AS:i: tag of the first match
cc_flag=$(flag_of "$TMPD/rec.sam" r-diverge chrP)
cc_mapq=$(mapq_of "$TMPD/rec.sam" r-diverge chrP)
[ -n "$cc_flag" ] || fail "(c) no chrP record for r-diverge"
sec=$(has_bit "$cc_flag" 256)
[ "$sec" = "0" ] || fail "(c) chrP r-diverge is secondary (flag=$cc_flag); expected primary (best member)"
ok "(c) chrP r-diverge is primary (best member; flag=$cc_flag)"
[ "$cc_mapq" -gt 0 ] || fail "(c) chrP r-diverge MAPQ=$cc_mapq; divergent twin should NOT zero it"
ok "(c) chrP r-diverge MAPQ=$cc_mapq > 0 (twin in same group, contributes nothing)"
# the lower-scoring divergent twin MUST survive to reconciliation, be flagged
# secondary, and score strictly lower than the primary (proving it is a real
# same-group member that contributes nothing rather than having been pruned).
ccx_flag=$(flag_of "$TMPD/rec.sam" r-diverge chrP_altD)
[ -n "$ccx_flag" ] || fail "(c) divergent twin chrP_altD absent; expected to survive as a secondary"
ccx_sec=$(has_bit "$ccx_flag" 256)
[ "$ccx_sec" = "1" ] || fail "(c) chrP_altD not secondary (flag=$ccx_flag)"
ok "(c) divergent twin chrP_altD present and secondary (flag=$ccx_flag)"
cc_as=$(as_of "$TMPD/rec.sam" r-diverge chrP)
ccx_as=$(as_of "$TMPD/rec.sam" r-diverge chrP_altD)
[ -n "$cc_as" ]  || fail "(c) missing AS for chrP"
[ -n "$ccx_as" ] || fail "(c) missing AS for chrP_altD"
[ "$ccx_as" -lt "$cc_as" ] || fail "(c) divergent twin AS=$ccx_as not < primary AS=$cc_as"
ok "(c) divergent twin scores lower (AS $ccx_as < $cc_as) yet did not zero MAPQ"

# =========================================================================
# --- case (b): paralog guard (boundary stress) ---
echo "[test-reconcile] building paralog fixture ..."
PARD="$TMPD/para"; mkdir -p "$PARD"
/bin/sh "$MK_PAR" "$PARD" 2>/dev/null
"$MINIBWA" index "$PARD/ref.fa" 2>/dev/null

echo "[test-reconcile] paralog placement dump ..."
"$EX_PLACE" "$PARD/ref.fa" "$PARD/reads.fq" all 2>/dev/null > "$PARD/place.txt"
cat "$PARD/place.txt"
# Prove the boundary: altA and altB lift to lifted_st > MB_LIFT_TOL apart.
lstA=$(awk '$1=="r-para" && $2=="chrP_altA"{for(i=1;i<=NF;i++){n=index($i,"lst=");if(n==1){print substr($i,5);exit}}}' "$PARD/place.txt")
lstB=$(awk '$1=="r-para" && $2=="chrP_altB"{for(i=1;i<=NF;i++){n=index($i,"lst=");if(n==1){print substr($i,5);exit}}}' "$PARD/place.txt")
[ -n "$lstA" ] && [ -n "$lstB" ] || fail "(b) could not read altA/altB lifted_st from placement dump"
dlt=$(( lstB - lstA )); [ "$dlt" -lt 0 ] && dlt=$(( -dlt ))
[ "$dlt" -gt 10 ] || fail "(b) altA lst=$lstA altB lst=$lstB only $dlt apart; fixture not stressing MB_LIFT_TOL boundary"
ok "(b) altA lst=$lstA altB lst=$lstB are $dlt bp apart (> MB_LIFT_TOL=10): distinct groups"

echo "[test-reconcile] mapping paralog read (--outn=50) ..."
"$MINIBWA" map --outn=50 --alt "$PARD/ref.fa.alt" "$PARD/ref.fa" "$PARD/reads.fq" 2>/dev/null \
    > "$PARD/par.full.sam"
awk '$1 !~ /^@/' "$PARD/par.full.sam" > "$PARD/par.sam"
[ -s "$PARD/par.sam" ] || fail "paralog mapping: no alignments emitted"
echo "----- paralog SAM -----"
awk '{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$PARD/par.sam"
echo "-----------------------"
# The read maps to multiple distinct primary loci (COPY1, COPY2) plus altB's own
# group => genuine multi-mapper => MAPQ must stay 0 (groups not collapsed).
pb_mapq=$(primary_mapq "$PARD/par.sam" r-para)
[ -n "$pb_mapq" ] || fail "(b) no primary record for r-para"
[ "$pb_mapq" = "0" ] || fail "(b) r-para primary MAPQ=$pb_mapq; expected 0 (paralogs must not merge)"
ok "(b) r-para primary MAPQ=$pb_mapq (low-MAPQ multi-mapper; groups not merged)"

# The MAPQ==0 check above is necessary but NOT sufficient: COPY1 and COPY2 are two
# distinct non-ALT primary loci, so they force MAPQ 0 regardless of what
# reconciliation does with altB — a wrongful merge of altB into COPY1's group
# would still leave two co-scoring groups and MAPQ 0, so it passes either way.
# Probe the grouping DIRECTLY: altB is 2*tol from COPY1 and MUST remain its own
# group representative (grp == id); a wrongful cross-tolerance merge would set
# its grp to COPY1's id.  (grp is the liftover group; parent is the separate SAM
# classification, and a competing representative is secondary, parent != id.)
# This is the assertion that actually exercises the paralog guard under test.
[ -x "$EX_GROUP" ] || fail "(b) ex-group-check probe not built ($EX_GROUP); run 'make -C api-test'"
echo "[test-reconcile] paralog grouping dump ..."
"$EX_GROUP" "$PARD/ref.fa" "$PARD/reads.fq" 2>/dev/null > "$PARD/grp.txt"
[ -s "$PARD/grp.txt" ] || fail "(b) ex-group-check emitted no grouping rows"
cat "$PARD/grp.txt"
grp_field() { # <file> <ctg> <key> -> value of key= on the first row for that ctg
    awk -v c="$2" -v k="$3" '
        { ctg=""; want=""; for(i=1;i<=NF;i++){ n=index($i,"=");
            if(n>0){ key=substr($i,1,n-1); val=substr($i,n+1);
                     if(key=="ctg") ctg=val; if(key==k) want=val; } }
          if(ctg==c){ print want; exit } }' "$1"
}
b_id=$(grp_field     "$PARD/grp.txt" chrP_altB id)
b_grp=$(grp_field "$PARD/grp.txt" chrP_altB grp)
[ -n "$b_id" ] && [ -n "$b_grp" ] || fail "(b) chrP_altB not present in grouping dump"
[ "$b_grp" = "$b_id" ] || fail "(b) chrP_altB merged into another group (grp=$b_grp != id=$b_id); paralog twin 2*tol away must NOT merge"
ok "(b) chrP_altB is its own group rep (grp=$b_grp == id=$b_id): paralog twin not merged across tolerance"

# Group membership is not SAM classification.  COPY1, COPY2 and the unmerged
# chrP_altB group are all full-read placements of the same 150 bases: they stay
# separate groups for MAPQ, but SAM must report one primary and the rest as
# secondary (0x100).  Supplementary records (0x800) and SA are for the split
# segments of a chimeric read, never for alternative placements.
n_supp=$(awk '$1=="r-para"{f=int($2); if(int(f/2048)%2==1) c++} END{print c+0}' "$PARD/par.sam")
[ "$n_supp" = "0" ] || fail "(b) $n_supp supplementary (0x800) record(s): competing full-read placements must be secondary"
n_sa=$(awk '$1=="r-para"{for(i=12;i<=NF;i++) if(substr($i,1,5)=="SA:Z:") c++} END{print c+0}' "$PARD/par.sam")
[ "$n_sa" = "0" ] || fail "(b) $n_sa record(s) carry SA: competing placements must not appear in SA"
pb_rname=$(awk '$1=="r-para"{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0){print $3; exit}}' "$PARD/par.sam")
[ "$pb_rname" = "chrP" ] || fail "(b) SAM primary on '$pb_rname'; expected chrP when a primary and an ALT-only group tie"
ok "(b) one primary on chrP, every competing placement secondary; no 0x800, no SA"

# =========================================================================
# --- case (d): chimera — disjoint query spans must NOT merge ---
# This case LOCKS the query-overlap requirement of mb_reconcile_alt's merge
# predicate.  The fixture builds a read with two disjoint query segments whose
# hits lift to the SAME primary lifted_st: SEG1 -> chrP, SEG2 -> chrP_altE which
# is (deliberately, via .alt) aligned onto SEG1's primary window.  They are
# co-located (same pri_tid/strand, |Δlst| <= MB_LIFT_TOL) but query-DISJOINT.
#
# Probed at the grouping level (SAM flags are insensitive here — chrP_altE is
# 0x100 secondary regardless, via mb_set_sam_pri's own overlap logic):
#   BEFORE the fix: the merge ignored query overlap -> chrP_altE demoted to a
#                   same-group SUBORDINATE (grp == the SEG1 hit's id, != its
#                   own id), competitor suppressed (subsc == 0), MAPQ inflated.
#   AFTER  the fix: chrP_altE stays its own group REPRESENTATIVE (grp == id),
#                   its competing score is preserved (subsc > 0).
echo "[test-reconcile] building chimera fixture ..."
CHIM="$TMPD/chim"; mkdir -p "$CHIM"
/bin/sh "$MK_CHIM" "$CHIM" 2>/dev/null
"$MINIBWA" index "$CHIM/ref.fa" 2>/dev/null

[ -x "$EX_GROUP" ] || fail "(d) ex-group-check probe not built ($EX_GROUP); run 'make -C api-test'"
echo "[test-reconcile] chimera grouping dump ..."
"$EX_GROUP" "$CHIM/ref.fa" "$CHIM/reads.fq" 2>/dev/null > "$CHIM/grp.txt"
[ -s "$CHIM/grp.txt" ] || fail "(d) ex-group-check emitted no grouping rows"
cat "$CHIM/grp.txt"

# field_of <file> <ctg> <key>  -> value of key=<v> on the first chrP_altE row,
# stripping the "key=" prefix.  is_alt=1 disambiguates the ALT-contig hit.
field_of() {
    awk -v c="$2" -v k="$3" '
        { ctg=""; want=""; for(i=1;i<=NF;i++){
            n=index($i,"=");
            if(n>0){ key=substr($i,1,n-1); val=substr($i,n+1);
                     if(key=="ctg") ctg=val;
                     if(key==k)     want=val; } }
          if(ctg==c){ print want; exit } }' "$1"
}
d_id=$(field_of     "$CHIM/grp.txt" chrP_altE id)
d_grp=$(field_of "$CHIM/grp.txt" chrP_altE grp)
d_subsc=$(field_of  "$CHIM/grp.txt" chrP_altE subsc)
[ -n "$d_id" ]     || fail "(d) no chrP_altE hit in grouping dump"
[ -n "$d_grp" ]    || fail "(d) chrP_altE missing grp field"
[ -n "$d_subsc" ]  || fail "(d) chrP_altE missing subsc field"
# Core assertion: the disjoint-span ALT hit is its OWN representative, not a
# subordinate folded into the SEG1 group.  grp == id  <=>  not merged.
[ "$d_grp" = "$d_id" ] || fail "(d) chrP_altE merged into another group (grp=$d_grp != id=$d_id); query-disjoint chimeric segments must NOT merge"
ok "(d) chrP_altE is its own group rep (grp=$d_grp == id=$d_id): disjoint spans not merged"
# And the genuine competitor's score is preserved (not zeroed by a wrongful merge).
[ "$d_subsc" -gt 0 ] || fail "(d) chrP_altE subsc=$d_subsc; competitor score should be preserved (>0) when kept separate"
ok "(d) chrP_altE competitor score preserved (subsc=$d_subsc > 0): MAPQ not inflated"

# =========================================================================
# --- case (e): a competing group is as good as its BEST overlapping member ---
# The read X sits exactly at chrP:301 (P1).  A second locus P2 (chrP:1451)
# carries X with 3 mismatches, and chrP_altX -- an ALT of P2 -- carries X
# exactly.  P2 and its ALT twin form one group whose reporting representative is
# the non-ALT P2 hit (3 mismatches), but the read fits that locus as well as the
# ALT twin does: a tie with P1.  Scoring the group by its representative alone
# hides the tie and gives P1 a confident MAPQ; it must be 0.
echo "== case (e): competing group scored by its best overlapping member =="
. "$(dirname "$0")/fixlib.sh"
ED="$TMPD/e"; mkdir -p "$ED"
E_X=$(gen 41 150)
E_XP=$(printf '%s' "$E_X" | python3 -c "
import sys
s = list(sys.stdin.read().strip())
for i in (30, 75, 120): s[i] = {'A':'C','C':'G','G':'T','T':'A'}[s[i]]
print(''.join(s))")
printf '>chrP\n%s%s%s%s%s\n>chrP_altX\n%s\n' \
    "$(gen 42 300)" "$E_X" "$(gen 43 1000)" "$E_XP" "$(gen 44 300)" "$E_X" > "$ED/ref.fa"
printf 'chrP_altX\t0\tchrP\t1451\t60\t150M\t*\t0\t0\t*\t*\n' > "$ED/ref.fa.alt"
printf '@r-e\n%s\n+\n%s\n' "$E_X" "$(printf '%150s' '' | tr ' ' 'I')" > "$ED/reads.fq"
"$MINIBWA" index "$ED/ref.fa" 2>/dev/null
"$MINIBWA" map --outn=5 --alt "$ED/ref.fa.alt" "$ED/ref.fa" "$ED/reads.fq" 2>/dev/null > "$ED/out.sam"
sam_body "$ED/out.sam" | cut -f1-6
e_pos=$(awk '$1!~/^@/{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0){print $3":"$4; exit}}' "$ED/out.sam")
[ "$e_pos" = "chrP:301" ] || fail "(e) SAM primary at '$e_pos', expected the exact match chrP:301"
e_mapq=$(primary_mapq "$ED/out.sam" r-e)
[ "$e_mapq" = "0" ] \
    || fail "(e) chrP:301 MAPQ=$e_mapq, expected 0: the P2 group's ALT member ties it"
ok "(e) exact hit ties the competing group's best (ALT) member: MAPQ 0"

# =========================================================================
# --- case (f): a representative's own group is also scored by its best member ---
# Read X sits on the ALT contig chrP_altY exactly; chrP_altY is an ALT of P1
# (chrP:301), which carries X with 3 mismatches.  A paralog P2 (chrP:1451)
# carries X with 1 mismatch.  Group {P1, chrP_altY} fits the read at 300 and
# {P2} at 290, so the read belongs to P1's locus, reported on its primary-
# assembly representative P1 with a positive MAPQ.  Scoring competitors by their
# best member but P1 by its own 270 would instead see P2 (290) beat P1, and
# give MAPQ 0 (or report P2).  The case also pins two more things:
#   - P1's AS is its real score, 270: a seed projected from the ALT hit onto P1
#     must not be trusted as an exact 150bp match across the 3 mismatches
#     (that reported AS:i:300 with ms:i:270);
#   - every competing placement is secondary; none is 0x800 or in SA.
echo "== case (f): own group scored by its best member; projected anchors verified =="
FD="$TMPD/f"; mkdir -p "$FD"
F_X=$(gen 61 150)
f_mut() { printf '%s' "$F_X" | python3 -c "
import sys
s = list(sys.stdin.read().strip())
for i in map(int, sys.argv[1:]): s[i] = {'A':'C','C':'G','G':'T','T':'A'}[s[i]]
print(''.join(s))" "$@"; }
printf '>chrP\n%s%s%s%s%s\n>chrP_altY\n%s\n' \
    "$(gen 62 300)" "$(f_mut 30 75 120)" "$(gen 63 1000)" "$(f_mut 75)" "$(gen 64 300)" "$F_X" > "$FD/ref.fa"
printf 'chrP_altY\t0\tchrP\t301\t60\t150M\t*\t0\t0\t*\t*\n' > "$FD/ref.fa.alt"
printf '@r-f\n%s\n+\n%s\n' "$F_X" "$(printf '%150s' '' | tr ' ' 'I')" > "$FD/reads.fq"
"$MINIBWA" index "$FD/ref.fa" 2>/dev/null
"$MINIBWA" map --outn=5 --alt "$FD/ref.fa.alt" "$FD/ref.fa" "$FD/reads.fq" 2>/dev/null > "$FD/out.sam"
sam_body "$FD/out.sam" | cut -f1-6,12-15
f_pos=$(awk '$1!~/^@/{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0){print $3":"$4; exit}}' "$FD/out.sam")
[ "$f_pos" = "chrP:301" ] || fail "(f) SAM primary at '$f_pos', expected P1 chrP:301 (its group fits the read best)"
f_mapq=$(primary_mapq "$FD/out.sam" r-f)
[ "$f_mapq" -gt 0 ] || fail "(f) chrP:301 MAPQ=$f_mapq, expected >0: P1's group (300) beats P2 (290)"
ok "(f) primary chrP:301 with MAPQ=$f_mapq: groups compared best member to best member"
f_as301=$(awk '$1=="r-f" && $3=="chrP" && $4==301{for(i=12;i<=NF;i++) if(substr($i,1,5)=="AS:i:") print substr($i,6)}' "$FD/out.sam")
[ "$f_as301" = "270" ] || fail "(f) chrP:301 AS:i:$f_as301, expected 270 (150 bases, 3 mismatches): an unverified projected anchor inflated the score"
ok "(f) chrP:301 AS:i:270: projected anchor verified, not trusted across mismatches"
f_bad=$(awk '$1=="r-f"{f=int($2); if(int(f/2048)%2==1) c++; for(i=12;i<=NF;i++) if(substr($i,1,5)=="SA:Z:") c++} END{print c+0}' "$FD/out.sam")
[ "$f_bad" = "0" ] || fail "(f) supplementary record or SA tag present: competing placements must be secondary"
ok "(f) competing placements secondary; no 0x800, no SA"

# =========================================================================
# --- case (g): ALT twins do not spend the secondary budget (-N) ---
# Read X sits exactly at chrP:301 (P1), and exactly on six ALT haplotypes of that
# locus.  A paralog P2 (chrP:1451) carries X with one mismatch.  The six twins
# group with P1 and add no competing locus; P2 is the only evidence that the
# read is ambiguous.  With -N 1 the twins used to take the single secondary
# slot, P2 was pruned, and P1 reported MAPQ 60.  The MAPQ must not depend on -N.
echo "== case (g): ALT twins do not crowd a distinct locus out of -N =="
GD="$TMPD/g"; mkdir -p "$GD"
G_X=$(gen 71 150)
G_XP=$(printf '%s' "$G_X" | python3 -c "
import sys
s = list(sys.stdin.read().strip())
s[75] = {'A':'C','C':'G','G':'T','T':'A'}[s[75]]
print(''.join(s))")
G_L=$(gen 72 300); G_M=$(gen 74 1000)
{ printf '>chrP\n%s%s%s%s%s\n' "$G_L" "$G_X" "$G_M" "$G_XP" "$(gen 75 300)"
  for k in 1 2 3 4 5 6; do
      printf '>chrP_alt%d\n%s%s%s\n' "$k" "$(printf '%s' "$G_L" | cut -c201-300)" "$G_X" "$(printf '%s' "$G_M" | cut -c1-100)"
  done; } > "$GD/ref.fa"
: > "$GD/ref.fa.alt"
for k in 1 2 3 4 5 6; do
    printf 'chrP_alt%d\t0\tchrP\t201\t60\t350M\t*\t0\t0\t*\t*\n' "$k" >> "$GD/ref.fa.alt"
done
printf '@r-g\n%s\n+\n%s\n' "$G_X" "$(printf '%150s' '' | tr ' ' 'I')" > "$GD/reads.fq"
"$MINIBWA" index "$GD/ref.fa" 2>/dev/null
"$MINIBWA" map --outn=10 --alt "$GD/ref.fa.alt" "$GD/ref.fa" "$GD/reads.fq" 2>/dev/null > "$GD/default.sam"
"$MINIBWA" map -N 1 --outn=10 --alt "$GD/ref.fa.alt" "$GD/ref.fa" "$GD/reads.fq" 2>/dev/null > "$GD/n1.sam"
sam_body "$GD/n1.sam" | cut -f1-6
g_def=$(primary_mapq "$GD/default.sam" r-g)
g_n1=$(primary_mapq "$GD/n1.sam" r-g)
[ "$g_def" -lt 60 ] || fail "(g) default -N: MAPQ=$g_def, expected < 60 (P2 is one mismatch away)"
[ "$(has_pos "$GD/n1.sam" 1451)" = "1" ] \
    || fail "(g) -N 1: the paralog chrP:1451 was pruned; the ALT twins spent the secondary budget"
[ "$g_n1" = "$g_def" ] \
    || fail "(g) -N 1: MAPQ=$g_n1, default -N: MAPQ=$g_def -- the twins crowded out the competing locus"
ok "(g) -N 1 keeps the paralog; MAPQ $g_n1 matches the default -N"

# =========================================================================
# --- case (h): -N 0 must not erase a pruned tied locus ---
# Read X sits exactly at two loci of chrP, P1 (chrP:1051) and P2 (chrP:2351),
# and chrP_alt is an exact ALT copy of the region around P1.  With -N 0,
# mb_select_sub keeps no secondary: it prunes P2 but keeps P1's ALT twin,
# which co-locates with a kept hit.  Reconciliation then rebuilt P1's
# competitor scores from the surviving groups alone -- only the twin's, which
# is P1's own -- and P1 reported MAPQ 60 for a read that ties two loci.  The
# pruned locus must still count, as it does on the reference without the twin.
echo "== case (h): -N 0 keeps the evidence of a pruned tied locus =="
HD="$TMPD/h"; mkdir -p "$HD"
H_X=$(gen 64 300); H_P="$(gen 61 1000)${H_X}$(gen 62 1000)${H_X}$(gen 63 1000)"
printf '>chrP\n%s\n' "$H_P" > "$HD/ctl.fa"
{ cat "$HD/ctl.fa"; printf '>chrP_alt\n%s\n' "$(printf '%s' "$H_P" | cut -c901-1500)"; } > "$HD/ref.fa"
printf 'chrP_alt\t0\tchrP\t901\t60\t600M\t*\t0\t0\t*\t*\n' > "$HD/ref.fa.alt"
printf '@r-h\n%s\n+\n%s\n' "$(printf '%s' "$H_X" | cut -c51-200)" "$(printf '%150s' '' | tr ' ' 'I')" > "$HD/reads.fq"
"$MINIBWA" index "$HD/ref.fa" 2>/dev/null
"$MINIBWA" index "$HD/ctl.fa" 2>/dev/null
"$MINIBWA" map -N 0 --outn=10 --alt "$HD/ref.fa.alt" "$HD/ref.fa" "$HD/reads.fq" 2>/dev/null > "$HD/n0.sam"
"$MINIBWA" map -N 0 --outn=10 "$HD/ctl.fa" "$HD/reads.fq" 2>/dev/null > "$HD/ctl.sam"
sam_body "$HD/n0.sam" | cut -f1-6
h_n0=$(primary_mapq "$HD/n0.sam" r-h)
h_ctl=$(primary_mapq "$HD/ctl.sam" r-h)
[ -n "$h_ctl" ] && [ "$h_ctl" -le 1 ] || fail "(h) control: -N 0 MAPQ=$h_ctl without the twin, expected <= 1 (the fixture is not a tie)"
[ "$h_n0" = "$h_ctl" ] \
    || fail "(h) -N 0 with the ALT twin: MAPQ=$h_n0, without it: $h_ctl -- the pruned tied locus was forgotten"
ok "(h) -N 0: MAPQ $h_n0 with the ALT twin, as without it"

# =========================================================================
# --- case (i): running out of memory while grouping is an error ---
# Carrying on with ungrouped hits would report wrong MAPQs and primaries with a
# zero exit status.  The probe makes one allocation fail (see ex-group-check.c)
# at each of the four places that keep or group ALT hits: the survival guard,
# single-end reconciliation, reconciliation after mate rescue, and the pair
# de-duplication.
echo "== case (i): out of memory while grouping ALT hits =="
MK_HAPPY="$MDIR/test/altlg/mkfixture-pe-happy.sh"
MK_RESC="$MDIR/test/altlg/mkfixture-pe-rescue.sh"
OD="$TMPD/oom"
test_reads() { awk '/^@r-/{p=4} p>0{print;p--}' "$1"; }   # drop the filler pairs
/bin/sh "$MK_REC" "$OD/se" 2>/dev/null
/bin/sh "$MK_HAPPY" "$OD/happy" 2>/dev/null
/bin/sh "$MK_RESC" "$OD/resc" 2>/dev/null
for d in se happy resc; do "$MINIBWA" index "$OD/$d/ref.fa" 2>/dev/null; done
for d in happy resc; do for r in 1 2; do test_reads "$OD/$d/reads_$r.fq" > "$OD/$d/r$r.fq"; done; done
oom_case() { # <label> <calloc|malloc|select> <function that must report it> <idx> <reads> [<mates>]
    label="$1"; kind="$2"; func="$3"; shift 3
    "$EX_GROUP" "$@" > "$OD/ctl.txt" 2>/dev/null || fail "(i) $label: control run failed"
    grep -q 'is_alt=1' "$OD/ctl.txt" || fail "(i) $label: control run has no ALT hit to group"
    rc=0
    "$EX_GROUP" -f "$kind" "$@" > "$OD/out.txt" 2> "$OD/err.txt" || rc=$?
    [ "$rc" = 1 ] || fail "(i) $label: exit status $rc, expected 1 (stderr: $(cat "$OD/err.txt"))"
    grep -qF "[E::$func] out of memory" "$OD/err.txt" \
        || fail "(i) $label: no out-of-memory error from $func (stderr: $(cat "$OD/err.txt"))"
    [ ! -s "$OD/out.txt" ] || fail "(i) $label: hits were reported after the failure"
    # For pairs the failure must be in mb_pair(), after both ends were mapped.
    [ $# -lt 3 ] || grep -q '^paired ' "$OD/err.txt" || fail "(i) $label: failed before pairing"
    ok "(i) $label: error from $func, exit status 1, no hits"
}
oom_case "survival guard" select mb_select_sub "$OD/se/ref.fa" "$OD/se/reads.fq"
oom_case "single-end" calloc mb_reconcile_alt "$OD/se/ref.fa" "$OD/se/reads.fq"
oom_case "paired-end, after mate rescue" calloc mb_reconcile_alt "$OD/resc/ref.fa" "$OD/resc/r1.fq" "$OD/resc/r2.fq"
oom_case "paired-end, pair de-duplication" malloc mb_pair_hits "$OD/happy/ref.fa" "$OD/happy/r1.fq" "$OD/happy/r2.fq"

# --- case (j): chain-score competitor of a long read ---
# DP scores are about twice chain scores, so a DP score in subsc makes a distinct
# paralog look like a better chain than the read's own and floors the MAPQ.
echo "== case (j): a competitor is counted in chain-score units =="
MK_LSUB="$MDIR/test/altlg/mkfixture-longsub.sh"
for m in twin notwin better; do
    /bin/sh "$MK_LSUB" "$TMPD/lsub-$m" "$m" 2>/dev/null
    "$MINIBWA" index "$TMPD/lsub-$m/ref.fa" 2>/dev/null
done
"$MINIBWA" map -f -x lr --outn=5 --alt "$TMPD/lsub-twin/ref.fa.alt" "$TMPD/lsub-twin/ref.fa" "$TMPD/lsub-twin/reads.fq" \
    2>/dev/null > "$TMPD/lsub-twin.paf" || fail "(j) minibwa map failed with the .alt"
"$MINIBWA" map -f -x lr --outn=5 "$TMPD/lsub-notwin/ref.fa" "$TMPD/lsub-notwin/reads.fq" \
    2>/dev/null > "$TMPD/lsub-notwin.paf" || fail "(j) minibwa map failed without the .alt"
grep -q 'chrP_altL' "$TMPD/lsub-twin.paf" || fail "(j) the ALT copy was not hit; the case is vacuous"
best_s2() { awk '{t=s="";for(i=13;i<=NF;i++){if($i=="tp:A:P")t=1;if(substr($i,1,5)=="s2:i:")s=substr($i,6)} if(t){print $6":"$8,"mapq="$12,"s2="s;exit}}' "$1"; }
lt=$(best_s2 "$TMPD/lsub-twin.paf"); ln=$(best_s2 "$TMPD/lsub-notwin.paf")
case "$ln" in *" s2=0"|*" s2="|"") fail "(j) the control has no competitor ('$ln'); the case is vacuous";; esac
[ "$lt" = "$ln" ] || fail "(j) with an exact ALT copy: '$lt', without: '$ln' -- expected the same"
ok "(j) same placement, MAPQ and s2 with and without the ALT copy ($lt)"
# When the ALT copy chains better than chrP, the group competes with the ALT
# copy's score, so chrP's s2 is the paralog's chain score less the ALT copy's lead.
"$MINIBWA" map -f -x lr --outn=5 --alt "$TMPD/lsub-better/ref.fa.alt" "$TMPD/lsub-better/ref.fa" "$TMPD/lsub-better/reads.fq" \
    2>/dev/null > "$TMPD/lsub-better.paf" || fail "(j) minibwa map failed with the better ALT copy"
got=$(awk '{s1=s2="";for(i=13;i<=NF;i++){if(substr($i,1,5)=="s1:i:")s1=substr($i,6);if(substr($i,1,5)=="s2:i:")s2=substr($i,6)}
    if($6=="chrP_altL")a=s1; else if($8<5000){p=s1;c=s2;q=$12} else o=s1}
    END{if(a!=""&&p!=""&&o!="") print a-p, c, o-(a-p), q}' "$TMPD/lsub-better.paf")
set -- $got
[ "${1:-0}" -gt 0 ] || fail "(j) the ALT copy does not chain better than chrP ('$got'); the case is vacuous"
[ "$2" = "$3" ] || fail "(j) s2 of chrP is $2, expected $3: the ALT copy's lead of $1 was not subtracted"
[ "$4" = 60 ] || fail "(j) MAPQ of chrP is $4 with a better ALT copy, expected 60"
ok "(j) s2 allows for an ALT copy that chains better (lead $1, s2 $2)"

# =========================================================================
# --- baseline: chrM (no .alt) — mb_any_alt gate => byte-identical ---
echo "[test-reconcile] chrM baseline (no .alt): byte-identical to stock ..."
chrm_baseline "(BASELINE) chrM" se --outn=5

echo "[test-reconcile] PASS"
exit 0
