#!/bin/sh
# Integration test for Task 8: PE liftover-group reconciliation integration.
#
# Runs `minibwa mem` in PAIRED-END mode on synthetic fixtures and asserts on the
# SAM flags / MAPQ that the three PE hooks produce.  WGS is always PE, so this is
# what makes the ALT liftover-group feature actually work on the real target.
#
# Cases:
#  (HAPPY) Hook B: a pair whose BOTH mates lie inside a primary region with an
#      identical ALT twin contig.  On primary the pair is best; on the ALT twin an
#      equally-good second PAIR forms (pairs form only within one contig).  Without
#      Hook B that twin pair depresses paux.sub_sc => mapq_pe ~= 0 and the ALT twin
#      can even win sam_pri.  With Hook B (keep one pair per liftover-group pair,
#      preferring representative endpoints) the twin pair is not a competitor:
#      chrP is the proper-pair primary for BOTH mates with MAPQ>0, the chrP_altF
#      twin records are secondary (0x100).
#      [RED proven: pre-Hook-B mapq_pe collapses and chrP_altF wins the pair.]
#  (PARALOG) Hook C: a pair where one mate is an ambiguous paralog (COPY1/COPY2 on
#      chrP whose ALT twins lift just outside MB_LIFT_TOL).  The chimeric demotion
#      loop (pe.c:524-535) would, by query overlap alone, fold the COPY2 hit under
#      the chosen COPY1 pair-hit -- merging two DISTINCT lifted groups and undoing
#      the Task-4 paralog guard.  Group membership is not SAM classification:
#      COPY2 is a competing placement of the same read bases, so it is emitted as
#      secondary (0x100), never supplementary (0x800) or in SA.  This checks the
#      outcome only: COPY2 overlaps COPY1 on the whole read, so it is already
#      secondary when the demotion loop (which looks only at self-parented hits)
#      runs; the Hook C guard is not reached, and removing it leaves this green.
#  (RESCUE) is_alt stamp + Hook A: one mate is peppered so it cannot seed and is
#      recovered only by mate rescue, landing inside an ALT-twinned window.  The
#      rescued ALT hit must carry is_alt (mb_matesw_align memset clears it) so the
#      reconciliation groups it.  Asserts: the unseedable mate is rescue-only
#      (unmapped single-end), the rescued chrP_altG hit is grouped (secondary,
#      0x100) rather than a second proper-pair primary, chrP is the proper-pair
#      primary with MAPQ>0.
#  (ALTPAIR) a mate that exists only inside an ALT insertion pairs with its
#      mate's ALT hit -- a non-representative member of the mate's group.  Pairs
#      are enumerated over every physical hit and only then de-duplicated per
#      group pair, so this pair is found (rescue off); dropping non-representative
#      ALT endpoints up front leaves the read pair unpaired.
#  (ALTBETTER) the ALT copy of a pair fits better than its primary copy.  The
#      group pair is reported on its representatives: both mates proper-pair
#      primaries on chrP, the ALT records secondary.
#  (ALTTIE) pairs that tie exactly between a primary-assembly locus and a
#      distinct ALT locus (different liftover groups) are reported on the
#      primary assembly, as single-end ties are.
#  (ALTDEEP) as ALTPAIR, but the mate's ALT hit belongs to a competing group
#      whose representative is secondary to an exact hit elsewhere, so the pair
#      endpoint is two levels below the SAM primary.  Re-rooting must demote that
#      top hit to secondary: no supplementary record and no SA tag.
#  (RESCUE-TIE) the anchor read has an ALT-twinned locus plus a paralog, and the
#      rescue-only mate fits beside the locus and its ALT twin but not the
#      paralog.  The two equal rescues come from ONE liftover group, so they are
#      not a tie: the pair MAPQ must not be damped to ~1.
#  (RESCUE-PEAK) as RESCUE, but the rescue window also holds a weaker copy of
#      the mate's locus, so the rescue alignment has a second peak that never
#      becomes a hit.  An exact ALT copy adds no competitor, so the pair must be
#      reported exactly as on the same reference without the ALT contig: same
#      MAPQ for both mates, and the rescued mate keeps its second peak (md tag).
#  (RESCUE-CROWD) the anchor read has a locus with more ALT twins than
#      --rescue allows attempts, and a paralog that fits it slightly worse; the
#      rescue-only mate fits only beside the paralog.  Each liftover group gets
#      an attempt before any twin gets a second one, so the mate is rescued
#      there; spending the attempts in score order leaves it unmapped.
#  (RESCUE-DUP) two anchors rescue the mate to the same placement, and only the
#      second rescue window holds a weaker copy of the mate's locus.  The second
#      rescue is dropped as a duplicate, but its second peak must be kept on the
#      first: losing it reports the mate as more certain than it is (md tag).
#  (RESCUE-DUPSEED) rescue finds only a placement that is already in the hit
#      list, so it adds no hit, but its window holds a second peak: the margin
#      (md tag) must still be recomputed with it.
#  (BASELINE) chrM PE with NO .alt: every hook is gated (mb_any_alt false / no ALT
#      hits), so output is byte-identical across runs.
#
# Usage: test/altlg/test-pe.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

# Shared no-.alt baseline check (see lib-baseline.sh).
. "$(dirname "$0")/lib-baseline.sh"
MK_HAPPY="$MDIR/test/altlg/mkfixture-pe-happy.sh"
MK_PARA="$MDIR/test/altlg/mkfixture-pe-paralog.sh"
MK_RESC="$MDIR/test/altlg/mkfixture-pe-rescue.sh"
MK_APAIR="$MDIR/test/altlg/mkfixture-pe-altpair.sh"
MK_RTIE="$MDIR/test/altlg/mkfixture-pe-rescuetie.sh"
MK_RCROWD="$MDIR/test/altlg/mkfixture-pe-rescuecrowd.sh"
MK_RDUP="$MDIR/test/altlg/mkfixture-pe-rescuedup.sh"
MK_RDSEED="$MDIR/test/altlg/mkfixture-pe-rescuedupseed.sh"
MK_ADEEP="$MDIR/test/altlg/mkfixture-pe-altdeep.sh"
MK_ABETTER="$MDIR/test/altlg/mkfixture-pe-altbetter.sh"
MK_ATIE="$MDIR/test/altlg/mkfixture-pe-alttie.sh"
MK_RPEAK="$MDIR/test/altlg/mkfixture-pe-rescuepeak.sh"

TMPD=$(mktemp -d /tmp/altlg-pe.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT


# has_bit <flag> <bit> -> "1" if (flag & bit) else "0" (single power-of-two bit).
# flag_of <sam> <qname> <rname> <pos> -> FLAG of the matching record (pos optional).
# proper-pair primary FLAG for a given mate-bit (0x40 first / 0x80 last).
prim_flag_mate() { awk -v q="$2" -v mb="$3" '$1==q { f=int($2);
    if (int(f/256)%2==0 && int(f/2048)%2==0 && int(f/mb)%2==1) { print $2; exit } }' "$1"; }
prim_mapq_mate() { awk -v q="$2" -v mb="$3" '$1==q { f=int($2);
    if (int(f/256)%2==0 && int(f/2048)%2==0 && int(f/mb)%2==1) { print $5; exit } }' "$1"; }

# map_body <out.sam> <map args...>: run `minibwa map`, fail unless it exits 0,
# then keep the SAM body.  Filtering in a pipeline would report awk's status,
# not the mapper's, so the raw SAM goes to a file first.
map_body() {
    out="$1"; shift
    "$MINIBWA" map "$@" 2>/dev/null > "$out.raw" || fail "minibwa map $* exited nonzero"
    awk '$1 !~ /^@/' "$out.raw" > "$out"
    rm -f "$out.raw"
}

run_pe() { # <fixture-dir> <out.sam> [extra map args...]
    d="$1"; o="$2"; shift 2
    "$MINIBWA" index "$d/ref.fa" 2>/dev/null
    map_body "$o" --outn=50 --alt "$d/ref.fa.alt" "$@" "$d/ref.fa" "$d/reads_1.fq" "$d/reads_2.fq"
    [ -s "$o" ] || fail "mapping produced no alignments ($d)"
}

# =========================================================================
echo "[test-pe] (HAPPY / Hook B) building fixture ..."
HD="$TMPD/happy"; /bin/sh "$MK_HAPPY" "$HD" 2>/dev/null
run_pe "$HD" "$TMPD/happy.sam" --alt-records
echo "----- happy r-twin SAM -----"
awk '$1=="r-twin"{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/happy.sam"
echo "----------------------------"

# chrP must be the proper-pair primary for BOTH mates with MAPQ>0.
for mb in 64 128; do  # 0x40 first mate, 0x80 last mate
    pf=$(prim_flag_mate "$TMPD/happy.sam" r-twin "$mb")
    pm=$(prim_mapq_mate "$TMPD/happy.sam" r-twin "$mb")
    [ -n "$pf" ] || fail "(HAPPY) no proper-pair primary for mate bit $mb"
    # primary must be on chrP (not the ALT twin) and a proper pair (0x2)
    rn=$(awk -v f="$pf" '$1=="r-twin" && $2==f{print $3; exit}' "$TMPD/happy.sam")
    [ "$rn" = "chrP" ] || fail "(HAPPY) mate $mb primary on $rn, expected chrP (ALT twin won the pair)"
    [ "$(has_bit "$pf" 2)" = "1" ] || fail "(HAPPY) mate $mb primary not a proper pair (flag=$pf)"
    # Both mates are unique on the primary assembly; their only other hits are
    # the exact ALT copies, which are the same locus.  Counting a copy as the
    # second-best single-end placement caps the pair MAPQ near 24.
    [ "$pm" = "60" ] || fail "(HAPPY) mate $mb MAPQ=$pm; the ALT twin depressed it (expected 60)"
    ok "(HAPPY) mate $mb: chrP proper-pair primary, MAPQ=$pm"
done
# Each mate has an ALT twin record, so the secondary check below has something to
# check, and every chrP_altF twin record must be secondary (0x100).
for mb in 64 128; do
    n=$(awk -v mb="$mb" '$1=="r-twin" && $3=="chrP_altF" && int($2/mb)%2==1' "$TMPD/happy.sam" | wc -l | tr -d ' ')
    [ "$n" -ge 1 ] || fail "(HAPPY) no chrP_altF twin record for mate bit $mb"
done
# Run the secondary assertion in a single awk that exits nonzero on the first non-secondary record; a `while read`
# pipeline would `exit 1` only from its subshell under /bin/sh, falsely PASSing.
if ! awk '$1=="r-twin" && $3=="chrP_altF" && int($2/256)%2==0 { bad=1; exit } END{ exit (bad?1:0) }' "$TMPD/happy.sam"; then
    fail "(HAPPY) found chrP_altF record that is not secondary (0x100)"
fi
ok "(HAPPY) all chrP_altF twin records are secondary (0x100)"

# =========================================================================
echo "[test-pe] (PARALOG / Hook C) building fixture ..."
PD="$TMPD/para"; /bin/sh "$MK_PARA" "$PD" 2>/dev/null
run_pe "$PD" "$TMPD/para.sam"
echo "----- paralog r-para SAM -----"
awk '$1=="r-para"{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/para.sam"
echo "------------------------------"
# COPY1 is the chosen pair-hit (first mate, the unique R2 anchors it near COPY1).
# COPY2 lives at chrP pos 2371 (0-based 2370) and is a DISTINCT lifted group.
# Group membership and SAM classification are separate: COPY2 stays its own
# group for MAPQ and pairing, but it is a competing placement of the same read
# bases, so SAM must emit it as secondary (0x100) -- never as a supplementary
# (0x800) record or an SA entry, which are reserved for split segments.
c2_flag=$(flag_of "$TMPD/para.sam" r-para chrP 2371)
[ -n "$c2_flag" ] || fail "(PARALOG) no chrP record at pos 2371 (COPY2)"
[ "$(has_bit "$c2_flag" 2048)" = "0" ] || fail "(PARALOG) COPY2 (pos 2371) is supplementary (flag=$c2_flag): a competing full-read placement must not be 0x800"
[ "$(has_bit "$c2_flag" 256)" = "1" ] || fail "(PARALOG) COPY2 (pos 2371) expected secondary (0x100), got flag=$c2_flag"
sa=$(awk '$1=="r-para"{for(i=12;i<=NF;i++) if(substr($i,1,5)=="SA:Z:") print $i}' "$TMPD/para.sam")
[ -z "$sa" ] || fail "(PARALOG) SA tag present ($sa): competing placements must not appear in SA"
ok "(PARALOG) COPY2 (pos 2371, flag=$c2_flag) is secondary, not supplementary; no SA tag"

# =========================================================================
echo "[test-pe] (RESCUE / is_alt stamp + Hook A) building fixture ..."
RD="$TMPD/resc"; /bin/sh "$MK_RESC" "$RD" 2>/dev/null
"$MINIBWA" index "$RD/ref.fa" 2>/dev/null
# (1) the peppered mate is rescue-only: unmapped when mapped single-end.
awk '/^@r-rescue/{p=4} p>0{print;p--}' "$RD/reads_2.fq" > "$RD/r2.fq"
map_body "$TMPD/resc-se.sam" --outn=50 --alt "$RD/ref.fa.alt" "$RD/ref.fa" "$RD/r2.fq"
r2se=$(awk '$1=="r-rescue/2"{print $2; exit}' "$TMPD/resc-se.sam")
[ -n "$r2se" ] || fail "(RESCUE) no single-end record for R2"
[ "$(has_bit "$r2se" 4)" = "1" ] || fail "(RESCUE) R2 mapped single-end (flag=$r2se); fixture must be rescue-only"
ok "(RESCUE) R2 is rescue-only (unmapped single-end, flag=$r2se)"
# (2) full PE run.
run_pe "$RD" "$TMPD/resc.sam"
echo "----- rescue r-rescue SAM -----"
awk '$1=="r-rescue"{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/resc.sam"
echo "-------------------------------"
# chrP must be the proper-pair primary for the rescued (last) mate with MAPQ>0.
rp_flag=$(prim_flag_mate "$TMPD/resc.sam" r-rescue 128)
rp_mapq=$(prim_mapq_mate "$TMPD/resc.sam" r-rescue 128)
[ -n "$rp_flag" ] || fail "(RESCUE) no proper-pair primary for the rescued mate"
rp_rn=$(awk -v f="$rp_flag" '$1=="r-rescue" && $2==f{print $3; exit}' "$TMPD/resc.sam")
[ "$rp_rn" = "chrP" ] || fail "(RESCUE) rescued-mate primary on $rp_rn, expected chrP"
[ "$(has_bit "$rp_flag" 2)" = "1" ] || fail "(RESCUE) rescued-mate primary flag=$rp_flag is not a proper pair (0x2)"
[ "$rp_mapq" -gt 0 ] || fail "(RESCUE) rescued-mate MAPQ=$rp_mapq; expected >0"
ok "(RESCUE) rescued mate: chrP proper-pair primary, MAPQ=$rp_mapq > 0"
# the rescued ALT hit must be GROUPED (secondary, 0x100) -- not a 2nd proper-pair
# primary on the ALT contig.
rg_flag=$(awk '$1=="r-rescue" && $3=="chrP_altG" && int($2/128)%2==1{print $2; exit}' "$TMPD/resc.sam")
[ -n "$rg_flag" ] || fail "(RESCUE) rescued ALT hit chrP_altG absent for the rescued mate"
[ "$(has_bit "$rg_flag" 256)" = "1" ] || fail "(RESCUE) rescued chrP_altG flag=$rg_flag not secondary; ALT mate not grouped"
[ "$(has_bit "$rg_flag" 2)" = "0" ] || fail "(RESCUE) rescued chrP_altG flag=$rg_flag is a proper pair; ALT mate competed"
ok "(RESCUE) rescued chrP_altG hit is grouped (secondary 0x100, not a competing pair)"

# =========================================================================
# =========================================================================
echo "[test-pe] (ALTPAIR) building fixture ..."
AD="$TMPD/altpair"; /bin/sh "$MK_APAIR" "$AD" 2>/dev/null
"$MINIBWA" index "$AD/ref.fa" 2>/dev/null
map_body "$TMPD/altpair.sam" --rescue=0 --outn=50 --alt "$AD/ref.fa.alt" "$AD/ref.fa" "$AD/reads_1.fq" "$AD/reads_2.fq"
echo "----- altpair r-altpair SAM -----"
awk '$1=="r-altpair"{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/altpair.sam"
echo "---------------------------------"
for mb in 64 128; do
    pf=$(prim_flag_mate "$TMPD/altpair.sam" r-altpair "$mb")
    [ -n "$pf" ] || fail "(ALTPAIR) no primary for mate bit $mb"
    [ "$(has_bit "$pf" 2)" = "1" ] || fail "(ALTPAIR) mate $mb primary not a proper pair (flag=$pf): the ALT-to-ALT pair was dropped before pairing"
    rn=$(awk -v mb="$mb" '$1=="r-altpair"{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0 && int(f/mb)%2==1){print $3; exit}}' "$TMPD/altpair.sam")
    [ "$rn" = "chrP_altI" ] || fail "(ALTPAIR) mate $mb primary on $rn, expected chrP_altI (the only concordant placement)"
done
ok "(ALTPAIR) both mates proper-pair primaries on chrP_altI with rescue off"
# r-altfar pairs the same way with a long insert, so its pair score is well
# below its single-end scores.  R1's ALT endpoint is a twin of its chrP hit, not
# a second locus: it must not be scored as trading the chrP placement away,
# which put R1's MAPQ at 42 instead of 60.
for mb in 64 128; do
    pf=$(prim_flag_mate "$TMPD/altpair.sam" r-altfar "$mb")
    pm=$(prim_mapq_mate "$TMPD/altpair.sam" r-altfar "$mb")
    [ -n "$pf" ] && [ "$(has_bit "$pf" 2)" = "1" ] || fail "(ALTPAIR) r-altfar mate $mb has no proper-pair primary (flag=${pf:-none})"
    [ "$pm" = "60" ] || fail "(ALTPAIR) r-altfar mate $mb MAPQ=$pm, expected 60: the ALT twin was scored as a competing locus"
done
ok "(ALTPAIR) an ALT twin endpoint does not cost the pair MAPQ"

# =========================================================================
echo "[test-pe] (ALTBETTER) building fixture ..."
BD="$TMPD/altbetter"; /bin/sh "$MK_ABETTER" "$BD" 2>/dev/null
run_pe "$BD" "$TMPD/altbetter.sam" --alt-records
echo "----- altbetter r-altbetter SAM -----"
awk '$1=="r-altbetter"{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/altbetter.sam"
echo "-------------------------------------"
for mb in 64 128; do
    pf=$(prim_flag_mate "$TMPD/altbetter.sam" r-altbetter "$mb")
    [ -n "$pf" ] || fail "(ALTBETTER) no primary for mate bit $mb"
    [ "$(has_bit "$pf" 2)" = "1" ] || fail "(ALTBETTER) mate $mb primary not a proper pair (flag=$pf)"
    rn=$(awk -v mb="$mb" '$1=="r-altbetter"{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0 && int(f/mb)%2==1){print $3; exit}}' "$TMPD/altbetter.sam")
    [ "$rn" = "chrP" ] || fail "(ALTBETTER) mate $mb primary on $rn, expected chrP (the group's representative)"
done
for mb in 64 128; do
    n=$(awk -v mb="$mb" '$1=="r-altbetter" && $3=="chrP_altB" && int($2/mb)%2==1' "$TMPD/altbetter.sam" | wc -l | tr -d ' ')
    [ "$n" -ge 1 ] || fail "(ALTBETTER) no chrP_altB record for mate bit $mb"
done
n_altpri=$(awk '$1=="r-altbetter" && $3=="chrP_altB" && int($2/256)%2==0' "$TMPD/altbetter.sam" | wc -l | tr -d ' ')
[ "$n_altpri" = "0" ] || fail "(ALTBETTER) $n_altpri chrP_altB record(s) not secondary"
ok "(ALTBETTER) a better-scoring ALT pair is reported on its primary-assembly representatives"

# =========================================================================
echo "[test-pe] (ALTTIE) building fixture ..."
ED="$TMPD/alttie"; /bin/sh "$MK_ATIE" "$ED" 2>/dev/null
run_pe "$ED" "$TMPD/alttie.sam"
echo "----- alttie primaries -----"
awk '$1~/^r-alttie/ && int($2/256)%2==0 && int($2/2048)%2==0 {printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/alttie.sam"
echo "----------------------------"
n_pri=$(awk '$1~/^r-alttie/ && int($2/256)%2==0 && int($2/2048)%2==0 && int($2/2)%2==1 && $3=="chrP"' "$TMPD/alttie.sam" | wc -l | tr -d ' ')
[ "$n_pri" = "20" ] || fail "(ALTTIE) $n_pri of 20 mates are proper-pair primaries on chrP: a tie between distinct groups was reported on the ALT contig"
ok "(ALTTIE) exact ties between a primary and an ALT group pair are reported on the primary assembly"

# =========================================================================
echo "[test-pe] (ALTDEEP) building fixture ..."
DD="$TMPD/altdeep"; /bin/sh "$MK_ADEEP" "$DD" 2>/dev/null
"$MINIBWA" index "$DD/ref.fa" 2>/dev/null
map_body "$TMPD/altdeep.sam" --rescue=0 --outn=50 --alt "$DD/ref.fa.alt" "$DD/ref.fa" "$DD/reads_1.fq" "$DD/reads_2.fq"
echo "----- altdeep r-altdeep SAM -----"
awk '$1=="r-altdeep"{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/altdeep.sam"
echo "---------------------------------"
pf=$(prim_flag_mate "$TMPD/altdeep.sam" r-altdeep 64)
[ -n "$pf" ] || fail "(ALTDEEP) no primary for R1"
[ "$(has_bit "$pf" 2)" = "1" ] || fail "(ALTDEEP) R1 primary not a proper pair (flag=$pf)"
rn=$(awk '$1=="r-altdeep"{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0 && int(f/64)%2==1){print $3":"$4; exit}}' "$TMPD/altdeep.sam")
[ "$rn" = "chrP_altI:261" ] || fail "(ALTDEEP) R1 primary at $rn, expected chrP_altI:261 (the only concordant placement)"
n_supp=$(awk '$1=="r-altdeep" && int($2/2048)%2==1' "$TMPD/altdeep.sam" | wc -l | tr -d ' ')
[ "$n_supp" = "0" ] || fail "(ALTDEEP) $n_supp supplementary record(s): the read's old top hit was left self-parented"
n_sa=$(awk '$1=="r-altdeep"{for(i=12;i<=NF;i++) if($i~/^SA:Z:/) n++} END{print n+0}' "$TMPD/altdeep.sam")
[ "$n_sa" = "0" ] || fail "(ALTDEEP) $n_sa SA tag(s) on r-altdeep"
af=$(flag_of "$TMPD/altdeep.sam" r-altdeep chrP 6401)
[ -n "$af" ] && [ "$(has_bit "$af" 256)" = "1" ] || fail "(ALTDEEP) exact hit chrP:6401 not secondary (flag=${af:-none})"
ok "(ALTDEEP) a two-level-deep pair endpoint re-roots: old top hit secondary, no supplementary/SA"

# =========================================================================
echo "[test-pe] (RESCUE-TIE) building fixture ..."
TD="$TMPD/rtie"; /bin/sh "$MK_RTIE" "$TD" 2>/dev/null
run_pe "$TD" "$TMPD/rtie.sam"
echo "----- rescue-tie r-rtie SAM -----"
awk '$1=="r-rtie"{printf "%s flag=%d %s pos=%s mapq=%s\n",$1,$2,$3,$4,$5}' "$TMPD/rtie.sam"
echo "---------------------------------"
for mb in 64 128; do
    pf=$(prim_flag_mate "$TMPD/rtie.sam" r-rtie "$mb")
    pm=$(prim_mapq_mate "$TMPD/rtie.sam" r-rtie "$mb")
    rn=$(awk -v mb="$mb" '$1=="r-rtie"{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0 && int(f/mb)%2==1){print $3":"$4; exit}}' "$TMPD/rtie.sam")
    [ -n "$pf" ] || fail "(RESCUE-TIE) no primary for mate bit $mb"
    [ "$(has_bit "$pf" 2)" = "1" ] || fail "(RESCUE-TIE) mate $mb primary not a proper pair (flag=$pf)"
    case "$rn" in chrP:3081|chrP:3441) ;; *) fail "(RESCUE-TIE) mate $mb primary at $rn, expected chrP:3081/3441";; esac
    # The coin-flip damp floors the pair MAPQ at 1; a unique group pair must be above it.
    [ "$pm" -gt 1 ] || fail "(RESCUE-TIE) mate $mb MAPQ=$pm: a within-group rescue tie damped a unique group-pair recovery"
done
ok "(RESCUE-TIE) same-group rescues are not a tie: pair MAPQ kept above the damp floor"

# =========================================================================
echo "[test-pe] (RESCUE-PEAK) building fixtures ..."
/bin/sh "$MK_RPEAK" "$TMPD/rpeak" twin 2>/dev/null
/bin/sh "$MK_RPEAK" "$TMPD/rpeak-ctl" notwin 2>/dev/null
"$MINIBWA" index "$TMPD/rpeak-ctl/ref.fa" 2>/dev/null
map_body "$TMPD/rpeak-ctl.sam" --outn=50 "$TMPD/rpeak-ctl/ref.fa" "$TMPD/rpeak-ctl/reads_1.fq" "$TMPD/rpeak-ctl/reads_2.fq"
run_pe "$TMPD/rpeak" "$TMPD/rpeak.sam"
# FLAG, contig, POS, MAPQ and the md tag (dp_max - dp_max2) of each primary.
prim_summary() { awk '$1=="r-peak" { f=int($2); if (int(f/256)%2==0 && int(f/2048)%2==0) {
    md="-"; for (i=12;i<=NF;i++) if (substr($i,1,5)=="md:i:") md=$i
    print $2, $3, $4, $5, md } }' "$1"; }
echo "----- rescue-peak r-peak primaries: with ALT twin / without -----"
prim_summary "$TMPD/rpeak.sam"; echo "--"; prim_summary "$TMPD/rpeak-ctl.sam"
echo "-----------------------------------------------------------------"
# Both runs must actually rescue the mate: an unmapped pair also prints a
# summary, and two of them would compare equal.  Each mate needs a mapped
# proper-pair primary, and the rescued mate (R2) a real md tag.
for f in rpeak rpeak-ctl; do
    for mb in 64 128; do
        pf=$(prim_flag_mate "$TMPD/$f.sam" r-peak "$mb")
        [ -n "$pf" ] && [ "$(has_bit "$pf" 4)" = "0" ] && [ "$(has_bit "$pf" 2)" = "1" ] \
            || fail "(RESCUE-PEAK) $f: no mapped proper-pair primary for mate bit $mb (flag=${pf:-none})"
    done
    md=$(awk '$1=="r-peak" { f=int($2); if (int(f/128)%2==1 && int(f/256)%2==0 && int(f/2048)%2==0) {
        for (i=12;i<=NF;i++) if (substr($i,1,5)=="md:i:") { print substr($i,6); exit } } }' "$TMPD/$f.sam")
    [ -n "$md" ] || fail "(RESCUE-PEAK) $f: the rescued mate has no md tag"
done
[ "$(prim_summary "$TMPD/rpeak.sam")" = "$(prim_summary "$TMPD/rpeak-ctl.sam")" ] \
    || fail "(RESCUE-PEAK) primaries differ from the reference without the ALT twin (a lost rescue second peak shows in md; a twin counted as a second hit shows in MAPQ)"
ok "(RESCUE-PEAK) primaries match the reference without the ALT twin, second peak included"

# =========================================================================
echo "[test-pe] (RESCUE-CROWD) building fixture ..."
TD="$TMPD/rcrowd"; /bin/sh "$MK_RCROWD" "$TD" 2>/dev/null
run_pe "$TD" "$TMPD/rcrowd.sam"
n_twin=$(awk '$1=="r-crowd" && $3 ~ /^chrP_alt/' "$TMPD/rcrowd.sam" | wc -l)
[ "$n_twin" -gt 10 ] || fail "(RESCUE-CROWD) only $n_twin ALT twin hits, expected more than the 10 rescue attempts"
for want in 64:5081 128:5441; do
    mb=${want%:*}
    at=$(awk -v mb="$mb" '$1=="r-crowd"{f=int($2); if(int(f/256)%2==0 && int(f/2048)%2==0 && int(f/mb)%2==1){print int(f/2)%2, $3":"$4; exit}}' "$TMPD/rcrowd.sam")
    [ "$at" = "1 chrP:${want#*:}" ] || fail "(RESCUE-CROWD) mate $mb primary is '${at:-none}' (proper-pair bit, place), expected '1 chrP:${want#*:}' -- ALT twins used up the rescue attempts"
done
ok "(RESCUE-CROWD) the mate is rescued beside the paralog despite $n_twin ALT twin hits"

# =========================================================================
echo "[test-pe] (RESCUE-DUP) building fixture ..."
TD="$TMPD/rdup"; /bin/sh "$MK_RDUP" "$TD" 2>/dev/null
run_pe "$TD" "$TMPD/rdup.sam"
got=$(awk '$1=="r-dup"{f=int($2); if(int(f/128)%2==1 && int(f/256)%2==0 && int(f/2048)%2==0){
    for(i=12;i<=NF;i++){ if(substr($i,1,5)=="AS:i:") as=substr($i,6); if(substr($i,1,5)=="md:i:") md=substr($i,6) }
    print $3":"$4, as, md; exit}}' "$TMPD/rdup.sam")
set -- $got
[ "${1:-}" = "chrP:3501" ] || fail "(RESCUE-DUP) rescued mate is at '${1:-none}', expected chrP:3501"
# The weaker copy has 6 extra mismatches, 10 points each at most (2 for the lost
# match, 8 for the mismatch), so the margin to it is under 60.
[ "${3:-999}" -lt 60 ] || fail "(RESCUE-DUP) margin to the second-best placement (md) is ${3:-missing} with AS ${2:-missing}, expected under 60 -- the dropped duplicate's second peak was lost"
ok "(RESCUE-DUP) the duplicate rescue's second peak is kept (AS $2, md $3)"

# =========================================================================
echo "[test-pe] (RESCUE-DUPSEED) building fixture ..."
TS="$TMPD/rdupseed"; /bin/sh "$MK_RDSEED" "$TS" 2>/dev/null
run_pe "$TS" "$TMPD/rdupseed.sam"
got=$(awk '$1=="r-dupseed"{f=int($2); if(int(f/128)%2==1 && int(f/256)%2==0 && int(f/2048)%2==0){
    for(i=12;i<=NF;i++){ if(substr($i,1,5)=="AS:i:") as=substr($i,6); if(substr($i,1,5)=="md:i:") md=substr($i,6) }
    print $3":"$4, int(f/2)%2, as, md, $5; exit}}' "$TMPD/rdupseed.sam")
set -- $got
[ "${1:-}" = "chrP:3219" ] || fail "(RESCUE-DUPSEED) the mate is at '${1:-none}', expected chrP:3219"
[ "${2:-}" = 0 ] || fail "(RESCUE-DUPSEED) the pair is flagged proper, so the mate was not a rescue candidate"
# The weaker copy has 4 mismatches, 10 points each at most.
[ "${4:-999}" -le 40 ] || fail "(RESCUE-DUPSEED) margin to the second-best placement (md) is ${4:-missing} with AS ${3:-missing}, expected at most 40 -- the second peak was recorded but not used"
# Without a second peak the mate would have MAPQ 60. With md 38 over 90 aligned
# bases the short-read formula gives 6.02 * (3/ln 90)^2 * 38/2 = 51.
[ "${5:-}" = 51 ] || fail "(RESCUE-DUPSEED) the mate has MAPQ ${5:-missing}, expected 51 -- the second peak did not reach MAPQ"
ok "(RESCUE-DUPSEED) a rescue that adds no hit still updates the margin and MAPQ (AS $3, md $4, MAPQ $5)"

echo "[test-pe] (BASELINE) chrM PE, no .alt: byte-identical to stock ..."
chrm_baseline "(BASELINE) chrM PE" pe --outn=5

echo "[test-pe] PASS"
exit 0
