#!/bin/sh
# Resolving the SA rows of many reads at once must not mix up reads or sample other rows, and the
# SAM must match stock on a repetitive genome. The gate's fixture has no repeats.
. "$(dirname -- "$0")/run.sh"
run_check sa

if [ -z "${MB_STOCK:-}" ]; then
	echo "NOTE: MB_STOCK is not set, so the SAM is not compared with stock"
	exit 0
fi
"$TMPD/check" "$TMPD/ref" "$TMPD/r1.fa" "$TMPD/r2.fa" "$TMPD/long.fa"
"$MB_STOCK" index "$TMPD/ref.fa" "$TMPD/stock" 2> /dev/null
for b in "$MB_STOCK" "$MINIBWA"; do
	[ "$b" = "$MINIBWA" ] && p=ref || p=stock
	"$b" index --meth "$TMPD/ref.fa" "$TMPD/$p-meth" 2> /dev/null
done
sam() { # OUTPUT COMMAND...
	out=$1; shift
	"$@" > "$TMPD/raw" 2> "$TMPD/log" || { cat "$TMPD/log" >&2; exit 1; }
	grep -v '^@PG' "$TMPD/raw" > "$out"
}
compare() { # MIN_RECORDS OPTIONS READS; $new_opt: options stock does not have
	# shellcheck disable=SC2086 # options and files are split on purpose
	sam "$TMPD/stock.sam" "$MB_STOCK" map -t 2 $2 "$TMPD/stock$sfx" $3
	# shellcheck disable=SC2086
	sam "$TMPD/new.sam" "$MINIBWA" map -t 2 $2 $new_opt "$TMPD/ref$sfx" $3
	[ "$(grep -vc '^@' "$TMPD/new.sam")" -ge "$1" ] || { echo "FAIL: too few records for map $2" >&2; exit 1; }
	cmp "$TMPD/stock.sam" "$TMPD/new.sam" || { echo "FAIL: SAM differs from stock: map $2 $3" >&2; exit 1; }
}
sfx= new_opt=
for opt in "" "-x sr" "-c 0" "-c 1" "-c 7" "-c 1000" "-k 11"; do
	compare 1500 "$opt" "$TMPD/r1.fa"
	compare 1500 "$opt" "$TMPD/r1.fa $TMPD/r2.fa"
done
compare 1500 "-x lr" "$TMPD/r1.fa"
compare 60 "" "$TMPD/long.fa"
compare 60 "-x lr" "$TMPD/long.fa"
sfx=-meth new_opt="--meth-tags none" # stock has no methylation tags
compare 1500 "--meth" "$TMPD/r1.fa"
compare 1500 "--meth" "$TMPD/r1.fa $TMPD/r2.fa"
echo "PASS sa-cross-read: SAM matches stock on a repetitive genome"
