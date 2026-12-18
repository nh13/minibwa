#!/bin/sh
# Strict cp_occ validation requires the separate terminal-ambiguity producer fix
# c478d6b116919ec90ac51c05c55d4ac0afb43dd9 and rebuilt native indexes.
set -eu
MINIBWA="${MINIBWA:-./minibwa}"
BWAMEM3="${BWAMEM3:-bwa-mem3}"
: "${CHECK_REFERENCE:?set CHECK_REFERENCE to the direct-API test executable}"
WORK="$(mktemp -d "${TMPDIR:-/tmp}/minibwa-b2-reference.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
failed=0
"$CHECK_REFERENCE" chunks "$WORK/chunks" || failed=1
"$CHECK_REFERENCE" loaders "$WORK/loader.l2b" || failed=1

# The direct loader cases are tiny and bounded. The actual mapping path must
# reject their count metadata and reconstruct from .pac, not use the edited base.
mawk 'BEGIN {print ">ref"; for(i=0;i<64;i++) printf "ACGT"; print ""}' > "$WORK/count.fa"
printf '>q\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n' > "$WORK/read.fa"
"$MINIBWA" index "$WORK/count.fa" "$WORK/count" > /dev/null 2>&1
"$BWAMEM3" index -p "$WORK/count" "$WORK/count.fa" > /dev/null 2>&1
cp "$WORK/count.l2b" "$WORK/valid.l2b"
"$MINIBWA" map -a -x sr --index-regime sa8-b2 "$WORK/count" "$WORK/read.fa" > "$WORK/valid.sam" 2> "$WORK/valid.err"
grep -v '^@PG' "$WORK/valid.sam" > "$WORK/valid.nopg"
for kind in zero under over; do
    "$CHECK_REFERENCE" count "$WORK/valid.l2b" "$WORK/count.l2b" "$kind"
    if ( "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$WORK/count" "$WORK/read.fa" > "$WORK/count.sam" 2> "$WORK/count.err"; exit $? ) 2>/dev/null; then
        grep -v '^@PG' "$WORK/count.sam" > "$WORK/count.nopg"
        if cmp -s "$WORK/valid.nopg" "$WORK/count.nopg"; then
            printf 'PASS: bounded %s n_pac reconstructs the reference\n' "$kind"
        else
            printf 'FAIL: %s n_pac reconstruction changed SAM\n' "$kind" >&2; failed=1
        fi
    else
        printf 'FAIL: %s n_pac did not reconstruct\n' "$kind" >&2
        cat "$WORK/count.err" >&2; failed=1
    fi
done

# Each positive fixture is built from the same FASTA by both producers. Compare
# co-located and reconstruction paths, not native-vs-cp_occ ambiguous-base fill.
for kind in clean internal leading trailing all-n nonfinal adjacent mixed; do
    mawk -v kind="$kind" 'BEGIN {
        for(i=0;i<64;i++) s=s "ACGT";
        if(kind=="clean") print ">ref\n" s;
        else if(kind=="internal") print ">ref\n" substr(s,1,64) "NN" substr(s,67);
        else if(kind=="leading") print ">ref\nNN" s;
        else if(kind=="trailing") print ">ref\n" s "NN";
        else if(kind=="all-n") {print ">ref"; for(i=0;i<256;i++) printf "N"; print ""}
        else if(kind=="nonfinal") print ">a\n" s "NN\n>b\n" s;
        else if(kind=="adjacent") print ">a\n" s "NN\n>b\nNN" s;
        else if(kind=="mixed") print ">ref\n" s "NRYSWKMBDHVN";
    }' > "$WORK/$kind.fa"
    p="$WORK/$kind"
    "$MINIBWA" index "$p.fa" "$p" > /dev/null 2>&1
    "$BWAMEM3" index -p "$p" "$p.fa" > /dev/null 2>&1
    if ( "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$p" "$WORK/read.fa" > "$p.sam" 2> "$p.err"; exit $? ) 2>/dev/null; then
        mv "$p.l2b" "$p.saved-l2b"
        "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$p" "$WORK/read.fa" > "$p.rebuilt.sam" 2> "$p.rebuilt.err"
        mv "$p.saved-l2b" "$p.l2b"
        grep -v '^@PG' "$p.sam" > "$p.nopg"
        grep -v '^@PG' "$p.rebuilt.sam" > "$p.rebuilt.nopg"
        if cmp -s "$p.nopg" "$p.rebuilt.nopg" && [ "$(grep -vc '^@' "$p.sam")" -gt 0 ]; then
            printf 'PASS: same-FASTA %s co-located/reconstructed SAM\n' "$kind"
        else
            printf 'FAIL: %s changed SAM across reference paths\n' "$kind" >&2; failed=1
        fi
    else
        printf 'FAIL: same-FASTA %s needs terminal-ambiguity prerequisite c478d6b and rebuilt indexes\n' "$kind" >&2
        cat "$p.err" >&2; failed=1
    fi
done

# Genuine changes remain errors, even with terminal-ambiguity handling present.
for kind in base ambig; do
    mawk -v kind="$kind" 'BEGIN {
        for(i=0;i<64;i++) s=s "ACGT";
        if(kind=="base") s="C" substr(s,2);
        else s=substr(s,1,64) "NN" substr(s,67);
        print ">ref\n" s;
    }' > "$WORK/negative.fa"
    negative="$WORK/negative-$kind"
    "$MINIBWA" index "$WORK/negative.fa" "$negative" > /dev/null 2>&1
    "$BWAMEM3" index -p "$negative" "$WORK/count.fa" > /dev/null 2>&1
    if ( "$MINIBWA" map -a -x sr --index-regime sa8-b2 "$negative" "$WORK/read.fa" > "$WORK/negative.sam" 2> "$WORK/negative.err"; exit $? ) 2>/dev/null; then
        printf 'FAIL: genuine %s mismatch was accepted\n' "$kind" >&2; failed=1
    elif grep -q 'does not match' "$WORK/negative.err"; then
        printf 'PASS: genuine %s mismatch rejected\n' "$kind"
    else
        cat "$WORK/negative.err" >&2; failed=1
    fi
done
exit "$failed"
