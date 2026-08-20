#!/bin/sh
# Generated checks of the cp_occ reference comparison and the l2b loaders.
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
awk 'BEGIN {print ">ref"; for(i=0;i<64;i++) printf "ACGT"; print ""}' > "$WORK/count.fa"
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
# No fixture ends a contig in ambiguous bases: the native .l2b writer drops such
# a terminal run, which the strict ambiguity comparison then refuses. That is a
# separate producer fix, not part of the cp_occ backend.
for kind in clean internal leading; do
    awk -v kind="$kind" 'BEGIN {
        for(i=0;i<64;i++) s=s "ACGT";
        if(kind=="clean") print ">ref\n" s;
        else if(kind=="internal") print ">ref\n" substr(s,1,64) "NN" substr(s,67);
        else if(kind=="leading") print ">ref\nNN" s;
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
        printf 'FAIL: same-FASTA %s was refused\n' "$kind" >&2
        cat "$p.err" >&2; failed=1
    fi
done

# Genuine changes remain errors.
for kind in base ambig; do
    awk -v kind="$kind" 'BEGIN {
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
# FM-index probe: the .bwt.2bit.64 must encode the reference in .pac. Each
# mismatched pair keeps the reference files of one FASTA and swaps in the FM
# index of another of the same length: random bases, a single-base edit, or the
# reverse complement (every k-mer still occurs, but on the other strand, so
# only the position check catches it). Refused with and without a co-located
# .l2b; the matched pair, whose N run covers many probe slots, must still load
# and map.
awk -v dir="$WORK" 'BEGIN {
    srand(7); for(i=0;i<20000;i++) s=s substr("ACGT",int(rand()*4)+1,1);
    for(i=0;i<3000;i++) n=n "N"; s=substr(s,1,12000) n substr(s,15001); # spans many probe slots
    srand(11); for(i=0;i<20000;i++) t=t substr("ACGT",int(rand()*4)+1,1);
    for(i=20000;i>=1;i--) { c=substr(s,i,1); r=r (c=="A"?"T":c=="C"?"G":c=="G"?"C":"A") }
    e=substr(s,1,5000) (substr(s,5001,1)=="A"?"C":"A") substr(s,5002);
    print ">ref\n" s > (dir "/probe-ref.fa"); print ">ref\n" t > (dir "/probe-random.fa");
    print ">ref\n" r > (dir "/probe-revcomp.fa"); print ">ref\n" e > (dir "/probe-edit.fa");
    print ">q\n" substr(s,3001,150) > (dir "/probe-read.fa");
}'
p="$WORK/probe-ref"
"$MINIBWA" index "$p.fa" "$p" > /dev/null 2>&1
"$BWAMEM3" index -p "$p" "$p.fa" > /dev/null 2>&1
if "$MINIBWA" map -x sr --index-regime sa8-b2 "$p" "$WORK/probe-read.fa" > "$p.sam" 2> "$p.err" \
    && [ "$(grep -v '^@' "$p.sam" | cut -f3,4)" = "$(printf 'ref\t3001')" ]; then
    printf 'PASS: matched FM index and reference load and map\n'
else
    printf 'FAIL: matched FM index and reference\n' >&2; cat "$p.err" >&2; failed=1
fi
for kind in random edit revcomp; do
    "$BWAMEM3" index -p "$WORK/fm-$kind" "$WORK/probe-$kind.fa" > /dev/null 2>&1
    cp "$WORK/fm-$kind.bwt.2bit.64" "$p.bwt.2bit.64"
    for layer in co-located reconstructed; do
        if [ "$layer" = reconstructed ]; then mv "$p.l2b" "$p.saved-l2b"; fi
        if "$MINIBWA" map -x sr --index-regime sa8-b2 "$p" "$WORK/probe-read.fa" > /dev/null 2> "$p.err"; then
            printf 'FAIL: %s FM index accepted (%s reference)\n' "$kind" "$layer" >&2; failed=1
        elif grep -q 'does not encode the reference' "$p.err"; then
            printf 'PASS: %s FM index refused (%s reference)\n' "$kind" "$layer"
        else
            printf 'FAIL: %s FM index refused for another reason (%s reference)\n' "$kind" "$layer" >&2
            cat "$p.err" >&2; failed=1
        fi
        if [ "$layer" = reconstructed ]; then mv "$p.saved-l2b" "$p.l2b"; fi
    done
done

# Without a .l2b the reference is rebuilt from .ann/.amb/.pac, whose contig
# coordinates bwa-mem3 does not check. Contigs that leave a gap before the
# first one, or do not cover the reference, must be refused, not copied.
two="$WORK/two"
awk 'NR==2 {print ">c1\n" substr($0,1,8000) "\n>c2\n" substr($0,8001,12000)}' "$WORK/probe-ref.fa" | tr N A > "$two.fa"
"$BWAMEM3" index -p "$two" "$two.fa" > /dev/null 2>&1
cp "$two.ann" "$two.ann.good"
for kind in matched gap short; do
    case "$kind" in
        gap) awk 'NR==3{$1=100; $2=7900} {print}' "$two.ann.good" > "$two.ann";;
        short) awk 'NR==5{$2=11000} {print}' "$two.ann.good" > "$two.ann";;
        *) cp "$two.ann.good" "$two.ann";;
    esac
    if "$MINIBWA" map -x sr --index-regime sa8-b2 "$two" "$WORK/probe-read.fa" > "$two.sam" 2> "$two.err"; then
        if [ "$kind" = matched ] && [ "$(grep -v '^@' "$two.sam" | cut -f3,4)" = "$(printf 'c1\t3001')" ]; then
            printf 'PASS: matched .ann rebuilds the reference\n'
        else
            printf 'FAIL: %s .ann accepted\n' "$kind" >&2; failed=1
        fi
    elif [ "$kind" != matched ] && grep -q "in '$two.ann'" "$two.err"; then
        printf 'PASS: %s .ann contig coordinates refused\n' "$kind"
    else
        printf 'FAIL: %s .ann\n' "$kind" >&2; cat "$two.err" >&2; failed=1
    fi
done
exit "$failed"
