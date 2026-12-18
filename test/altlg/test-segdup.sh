#!/bin/sh
# Integration test for Task 7: ALT-seed -> primary anchor projection.
#
# Proves the segdup-recovery mechanism end-to-end on a single binary by toggling
# the projection with the MB_NO_ALT_PROJECT test seam:
#
#   RED  (MB_NO_ALT_PROJECT=1): a segduplicated primary locus whose CORE seed is
#        subsampled out by `-c` produces NO primary candidate -> there is NO chrP
#        record at the ALT-lifted locus (POS 201).
#   GREEN (default): the surviving, unique ALT seed lifts to that locus and
#        injects a primary anchor -> a chrP record at POS 201 appears.
#
# Also asserts the chrM baseline is byte-identical with/without the seam (no .alt
# => no ALT anchors => projection is a strict no-op), for SE and PE.
#
# Usage: test/altlg/test-segdup.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"
MK_SEG="$MDIR/test/altlg/mkfixture-segdup.sh"

C=4         # max_occ: < N+1 so the CORE seed interval is subsampled
N=20        # primary copies of CORE

TMPD=$(mktemp -d /tmp/altlg-segdup.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT


# chrP_pos_list <sam>  -> sorted space-separated list of chrP POS values
chrP_pos_list() { mawk '$1!~/^@/ && $3=="chrP"{print $4}' "$1" | sort -n | tr '\n' ' '; }
# has_pos <sam> <pos>  -> "1" if any chrP record has that POS, else "0"

echo "[test-segdup] building segdup fixture (N=$N copies) ..."
/bin/sh "$MK_SEG" "$TMPD" "$N" 2>/dev/null
. "$TMPD/meta.txt"   # sets LIFT_POS1
[ -n "${LIFT_POS1:-}" ] || fail "fixture did not export LIFT_POS1"
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null

echo "[test-segdup] LIFT locus is chrP POS=$LIFT_POS1; max_occ (-c) = $C"

# --- RED: projection disabled ---
echo "== RED: MB_NO_ALT_PROJECT=1 (no projection) =="
"$MINIBWA" map --dbg-no-alt-proj -c "$C" --outn=999 --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
    2>/dev/null > "$TMPD/red.sam"
mawk '$1 !~ /^@/' "$TMPD/red.sam" > "$TMPD/red.body.sam"
[ -s "$TMPD/red.body.sam" ] || fail "RED: no alignments emitted"
echo "  chrP POS (RED):   $(chrP_pos_list "$TMPD/red.sam")"
red_hit=$(has_pos "$TMPD/red.sam" "$LIFT_POS1")
[ "$red_hit" = "0" ] || fail "RED: a chrP record exists at LIFT POS=$LIFT_POS1 without projection; fixture is not forcing the segdup-subsample drop (try a smaller -c or larger N)"
ok "RED: no chrP candidate at LIFT POS=$LIFT_POS1 (segdup seed subsampled out)"

# --- GREEN: projection enabled (default) ---
echo "== GREEN: projection enabled (default) =="
"$MINIBWA" map -c "$C" --outn=999 --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" \
    2>/dev/null > "$TMPD/green.sam"
echo "  chrP POS (GREEN): $(chrP_pos_list "$TMPD/green.sam")"
green_hit=$(has_pos "$TMPD/green.sam" "$LIFT_POS1")
[ "$green_hit" = "1" ] || fail "GREEN: projection did not produce a chrP candidate at LIFT POS=$LIFT_POS1"
ok "GREEN: chrP candidate recovered at LIFT POS=$LIFT_POS1 (ALT seed projected to primary)"

# The projected anchor is only as good as the bases under it: the ALT tail
# differs from the LIFT copy's TAIL1, so the projection must be verified and
# split rather than trusted as a 150bp exact match.  An unverified anchor shows
# up as an impossible score: AS (the alignment's DP score) above ms (its
# best-scoring segment), e.g. 150M AS:i:300 ms:i:200 NM:i:35.
lift_rec=$(mawk -v p="$LIFT_POS1" '$1!~/^@/ && $3=="chrP" && $4==p{as=-1; ms=-1;
    for(i=12;i<=NF;i++){ if(substr($i,1,5)=="AS:i:") as=substr($i,6)+0; if(substr($i,1,5)=="ms:i:") ms=substr($i,6)+0 }
    print $6, as, ms; exit}' "$TMPD/green.sam")
echo "  LIFT record CIGAR/AS/ms: $lift_rec"
set -- $lift_rec
[ "$#" = "3" ] && [ "$2" -le "$3" ] \
    || fail "GREEN: LIFT record AS ($2) exceeds ms ($3): the projected anchor was credited as an exact match across mismatching bases"
ok "GREEN: LIFT record AS=$2 <= ms=$3 (projected anchor verified against chrP)"

# One full-read placement per locus, so nothing is supplementary and no SA.
sg_bad=$(mawk '$1!~/^@/{f=int($2); if(int(f/2048)%2==1) c++; for(i=12;i<=NF;i++) if(substr($i,1,5)=="SA:Z:") c++} END{print c+0}' "$TMPD/green.sam")
[ "$sg_bad" = "0" ] || fail "GREEN: supplementary record or SA tag present; the segdup copies are competing placements and must be secondary"
ok "GREEN: segdup copies secondary; no 0x800, no SA"

# The ALT twin itself must still be present (sanity: the ALT seed survived).
alt_present=$(mawk '$1!~/^@/ && $3=="chrP_altS"{print "1"; exit}' "$TMPD/green.sam")
[ "${alt_present:-0}" = "1" ] || fail "GREEN: chrP_altS ALT hit missing (ALT seed did not survive)"
ok "GREEN: chrP_altS ALT hit present (the projected anchor's source seed)"

# Determinism: GREEN chrP POS list is stable across runs.
"$MINIBWA" map -c "$C" --outn=999 --alt "$TMPD/ref.fa.alt" "$TMPD/ref.fa" "$TMPD/reads.fq" 2>/dev/null > "$TMPD/green2.sam"
[ "$(chrP_pos_list "$TMPD/green.sam")" = "$(chrP_pos_list "$TMPD/green2.sam")" ] \
    || fail "GREEN: chrP POS list not deterministic across runs"
ok "GREEN: chrP POS list deterministic across runs"

# =========================================================================
# --- projection cap is per placement, not per locus ---
# A 30bp motif M sits once on chrP and once on chrP_alt, which lifts onto it.
# The read carries M at five query positions, so five ALT seeds project to the
# SAME primary locus at five DIFFERENT query positions.  Each is a distinct
# placement that chaining may need; a cap keyed on the primary locus alone kept
# four and dropped the fifth.
echo "== projection cap: distinct query positions on one locus all project =="
. "$(dirname "$0")/fixlib.sh"
CP="$TMPD/cap"; mkdir -p "$CP"
CP_M=$(gen 81 30); CP_F1=$(gen 82 300); CP_F2=$(gen 83 300)
printf '>chrP\n%s%s%s\n>chrP_alt\n%s%s%s\n' "$CP_F1" "$CP_M" "$CP_F2" \
    "$(printf '%s' "$CP_F1" | cut -c201-300)" "$CP_M" "$(printf '%s' "$CP_F2" | cut -c1-100)" > "$CP/ref.fa"
printf 'chrP_alt\t0\tchrP\t201\t60\t230M\t*\t0\t0\t*\t*\n' > "$CP/ref.fa.alt"
CP_R="$CP_M"; for s in 84 85 86 87; do CP_R="$CP_R$(gen "$s" 30)$CP_M"; done
printf '@r-cap\n%s\n+\n%s\n' "$CP_R" "$(printf '%270s' '' | tr ' ' 'I')" > "$CP/reads.fq"
"$MINIBWA" index "$CP/ref.fa" 2>/dev/null
"$MINIBWA" map --dbg-alt-proj --alt "$CP/ref.fa.alt" "$CP/ref.fa" "$CP/reads.fq" 2>"$CP/proj.err" >/dev/null
cp_n=$(grep -c '^MB_PROJ	chrP	' "$CP/proj.err" || true)
! grep -q 'dropped_locuscap=[1-9]' "$CP/proj.err" \
    || fail "projection cap dropped a distinct query placement: $(grep MB_PROJ_CAP "$CP/proj.err")"
[ "$cp_n" = "5" ] || fail "expected 5 projected anchors on chrP (one per query copy of M), got $cp_n"
ok "projection cap: all 5 query placements of M project onto chrP"

# =========================================================================
# --- baseline: chrM (no .alt) -- projection is a strict no-op; SE + PE ---
echo "[test-segdup] chrM baseline (no .alt; projection inert) ..."
CHRM_FA="$MDIR/test/chrM-human.fa.gz"
CHRM_R1="$MDIR/test/chrM-read_1.fa.gz"
CHRM_R2="$MDIR/test/chrM-read_2.fa.gz"
if [ -f "$CHRM_FA" ] && [ -f "$CHRM_R1" ]; then
    # Copy and index inside TMPD rather than beside the shared fixture (same reason as
    # lib-baseline.sh): keeps the check hermetic, avoids racing another script indexing
    # the same chrM, and leaves no untracked .mbw/.l2b in test/.
    cp "$CHRM_FA" "$TMPD/chrM-ref.fa.gz"; CHRM_FA="$TMPD/chrM-ref.fa.gz"
    "$MINIBWA" index "$CHRM_FA" 2>/dev/null
    # SE: default vs seam-off must be byte-identical (no ALT anchors either way).
    "$MINIBWA" map --outn=5 "$CHRM_FA" "$CHRM_R1" 2>/dev/null > "$TMPD/chrM-se-on.sam"
    "$MINIBWA" map --dbg-no-alt-proj --outn=5 "$CHRM_FA" "$CHRM_R1" 2>/dev/null > "$TMPD/chrM-se-off.sam"
    [ -s "$TMPD/chrM-se-on.sam" ] || fail "chrM SE baseline: empty output"
    grep -v '^@' "$TMPD/chrM-se-on.sam" > "$TMPD/chrM-se-on.body" || true
    grep -v '^@' "$TMPD/chrM-se-off.sam" > "$TMPD/chrM-se-off.body" || true
    cmp -s "$TMPD/chrM-se-on.body" "$TMPD/chrM-se-off.body" \
        || fail "chrM SE baseline: projection changed alignments without .alt"
    ok "chrM SE baseline: identical alignments with/without projection (no .alt => inert)"
    if [ -f "$CHRM_R2" ]; then
        "$MINIBWA" map --outn=5 "$CHRM_FA" "$CHRM_R1" "$CHRM_R2" 2>/dev/null > "$TMPD/chrM-pe-on.sam"
        "$MINIBWA" map --dbg-no-alt-proj --outn=5 "$CHRM_FA" "$CHRM_R1" "$CHRM_R2" 2>/dev/null > "$TMPD/chrM-pe-off.sam"
        grep -v '^@' "$TMPD/chrM-pe-on.sam" > "$TMPD/chrM-pe-on.body" || true
        grep -v '^@' "$TMPD/chrM-pe-off.sam" > "$TMPD/chrM-pe-off.body" || true
        cmp -s "$TMPD/chrM-pe-on.body" "$TMPD/chrM-pe-off.body" \
            || fail "chrM PE baseline: projection changed alignments without .alt"
        ok "chrM PE baseline: identical alignments with/without projection (no .alt => inert)"
    else
        echo "  skip: chrM R2 not found ($CHRM_R2)"
    fi
else
    echo "  skip: chrM baseline files not found ($CHRM_FA)"
fi

echo "[test-segdup] PASS"
exit 0
