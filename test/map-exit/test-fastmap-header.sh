#!/bin/sh
# fastmap must exit 1 and name the file if it can't be opened, or can't be read to its end, after the output for the
# reads before the problem. map and mem must do the same for the file of -H, but before they write anything.
# Usage: test-fastmap-header.sh [minibwa]
set -eu
TDIR=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
MINIBWA=${1:-${MINIBWA:-$TDIR/../minibwa}}
case $MINIBWA in /*) ;; *) MINIBWA=$PWD/$MINIBWA;; esac
TMPD=$(mktemp -d "${TMPDIR:-/tmp}/map-exit.XXXXXX")
trap 'rm -rf "$TMPD"' EXIT
trap 'exit 1' HUP INT TERM
IDX=$TMPD/ref
n_fail=0

fail() { echo "FAIL $*" | sed "s|$TMPD/||g"; n_fail=$((n_fail + 1)); }

run() { # sets rc
	rc=0
	"$@" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
}

run_pipe() { # <file> <command...>; the same with the file on a pipe
	f=$1; shift
	cat "$f" | { run "$@"; echo $rc > "$TMPD/rc"; }
	rc=$(cat "$TMPD/rc")
}

byte() { for b in "$@"; do printf "\\$(printf %o "$b")"; done; }

block() { # <text file> <n>; a gzip file that is damaged right after the first n bytes: a stored block, then an invalid one
	printf '\037\213\010\000\000\000\000\000\000\003\000'
	byte $(($2 % 256)) $(($2 / 256)) $((255 - $2 % 256)) $((255 - $2 / 256))
	head -c $2 "$1"
	printf '\377\377\377\377\377\377'
}

variants() { # <text file> <lines in the first gzip member> <directory>; valid files in <directory>/good, others in /bad
	t=$1 d=$3
	mkdir "$d" "$d/good" "$d/bad" "$d/bad/dir" # a directory can be opened, but read() fails
	head -n $2 "$t" > "$TMPD/p1"
	tail -n +$(($2 + 1)) "$t" > "$TMPD/p2"
	gzip -nc "$TMPD/p1" > "$TMPD/p1.gz"
	gzip -nc "$TMPD/p2" > "$TMPD/p2.gz"
	gzip -nc "$t" > "$d/good/one.gz"
	cp "$t" "$d/good/plain"
	cat "$TMPD/p1.gz" "$TMPD/p2.gz" > "$d/good/members.gz"
	{ cat "$d/good/one.gz"; head -c 1000 /dev/zero; } > "$d/good/padded.gz"
	n=$(wc -c < "$d/good/one.gz")
	n1=$(wc -c < "$TMPD/p1.gz")
	n2=$(wc -c < "$d/good/members.gz")
	head -c 1 "$d/good/one.gz" > "$d/bad/cut-first.gz"
	head -c 5 "$d/good/one.gz" > "$d/bad/cut-head.gz"
	head -c $((n / 2)) "$d/good/one.gz" > "$d/bad/cut-data.gz"
	head -c $((n - 3)) "$d/good/one.gz" > "$d/bad/cut-tail.gz"
	head -c $((n1 + 1)) "$d/good/members.gz" > "$d/bad/cut2-first.gz"
	head -c $(((n1 + n2) / 2)) "$d/good/members.gz" > "$d/bad/cut2-data.gz"
	head -c $((n2 - 3)) "$d/good/members.gz" > "$d/bad/cut2-tail.gz"
	{ head -c $((n - 8)) "$d/good/one.gz"; printf '\000\000\000\000\000\000\000\000'; } > "$d/bad/crc.gz"
	{ head -c $((n / 2)) "$d/good/one.gz"; printf '\377\377\377\377\377\377\377\377'; tail -c +$((n / 2 + 9)) "$d/good/one.gz"; } > "$d/bad/damaged.gz"
	block "$t" 32768 > "$d/bad/block.gz"
	for f in "$d"/bad/*.gz; do
		if gzip -t "$f" 2> /dev/null; then fail "setup: $f is valid"; fi
	done
}

bad_error() { # <file> <its name in the message>; is the right error in $TMPD/err?
	case ${1##*/} in
		missing*) grep -qF "ERROR: failed to open file '$2': " "$TMPD/err" ;;
		*cut*) grep -qxF "ERROR: failed to read file: $2: unexpected end of file" "$TMPD/err" ;;
		after*) grep -qxF "ERROR: failed to read file: $2: unexpected data after a gzip member" "$TMPD/err" ;;
		*) grep -qF "ERROR: failed to read file: $2: " "$TMPD/err" ;; # the reason is zlib's or the system's
	esac
}

"$MINIBWA" index "$TDIR/chrM-human.fa.gz" "$IDX" > /dev/null 2>&1 || { echo "FAIL setup: minibwa index"; exit 1; }

# ---- fastmap ----

gzip -dc "$TDIR/chrM-read_1.fa.gz" | head -n 1000 > "$TMPD/r.fa"
while IFS= read -r name && IFS= read -r seq; do
	printf '@%s\n%s\n+\n%s\n' "${name#>}" "$seq" "$seq" # any quality string will do
done < "$TMPD/r.fa" > "$TMPD/r.fq"
[ "$(grep -c '^>' "$TMPD/r.fa")" -eq 500 ] && [ "$(wc -l < "$TMPD/r.fq")" -eq 2000 ] || fail "setup: wrong number of reads"

run "$MINIBWA" fastmap "$IDX" "$TMPD/r.fa"
[ $rc -eq 0 ] && [ "$(grep -c '^SQ' "$TMPD/out")" -eq 500 ] || fail "fastmap: exit $rc or lost reads on valid input"
cp "$TMPD/out" "$TMPD/want"
sed '/^>/!y/ACGT/acgt/' "$TMPD/r.fa" | fold -w 60 | sed "s/\$/$(printf '\r')/" > "$TMPD/lines.fa" # lower case, several lines, CRLF
sed '/^>/!s/T/U/g' "$TMPD/r.fa" > "$TMPD/u.fa" # a U is not a T here, but an ambiguous base
sed '/^>/!s/T/N/g' "$TMPD/r.fa" > "$TMPD/n.fa"
run "$MINIBWA" fastmap "$IDX" "$TMPD/n.fa"
mv "$TMPD/out" "$TMPD/n.out"
for b in 1 7; do
	run "$MINIBWA" fastmap -b $b "$IDX" "$TMPD/lines.fa"
	[ $rc -eq 0 ] && cmp -s "$TMPD/out" "$TMPD/want" || fail "fastmap -b $b: exit $rc or different output for lower case, CRLF and several lines"
	run "$MINIBWA" fastmap -b $b "$IDX" "$TMPD/u.fa"
	[ $rc -eq 0 ] && cmp -s "$TMPD/out" "$TMPD/n.out" || fail "fastmap -b $b: exit $rc or different output for U"
done

map_reads() { "$MINIBWA" map "$IDX" "$1" 2> /dev/null | awk -F '\t' '!/^@/ && $2 < 256 { print $1 "\t" ($10 == "*"? 0 : length($10)) }' > "$TMPD/map.reads"; } # one line per read
same_reads() { grep '^SQ' "$TMPD/out" | cut -f2,3 | cmp -s - "$TMPD/map.reads"; } # the same names and lengths as map?

for fmt in fa fq; do
	variants "$TMPD/r.$fmt" 301 "$TMPD/$fmt"
	{ cat "$TMPD/$fmt/good/one.gz"; echo junk; } > "$TMPD/$fmt/good/junk.gz" # map ignores this too
	for f in "$TMPD/$fmt"/good/*; do
		for b in 1 7; do
			run "$MINIBWA" fastmap -b $b "$IDX" "$f"
			[ $rc -eq 0 ] && cmp -s "$TMPD/out" "$TMPD/want" || fail "fastmap -b $b: exit $rc or different output for $f"
			run_pipe "$f" "$MINIBWA" fastmap -b $b "$IDX" -
			[ $rc -eq 0 ] && cmp -s "$TMPD/out" "$TMPD/want" || fail "fastmap -b $b: exit $rc or different output for $f from a pipe"
		done
	done
	for f in "$TMPD/$fmt"/bad/* "$TMPD/missing"; do
		map_reads "$f"
		for b in 1 7; do
			run "$MINIBWA" fastmap -b $b "$IDX" "$f"
			[ $rc -eq 1 ] || fail "fastmap -b $b: exit $rc on $f, expected 1"
			bad_error "$f" "$f" || fail "fastmap -b $b: wrong error for $f"
			[ "$(grep -c '^SQ' "$TMPD/out")" -eq "$(grep -c '^//' "$TMPD/out")" ] || fail "fastmap -b $b: incomplete output for $f"
			case ${f##*/} in
				cut-tail.gz|cut2-tail.gz) cmp -s "$TMPD/out" "$TMPD/want" || fail "fastmap -b $b: lost reads before the end of $f" ;;
				block.gz) # the record that the damage cuts is left out
					n=$(wc -c < "$TMPD/out")
					[ $n -gt 0 ] && head -c $n "$TMPD/want" | cmp -s - "$TMPD/out" || fail "fastmap -b $b: wrong output for $f" ;;
			esac
			same_reads || fail "fastmap -b $b: not the same reads as map for $f"
			[ -f "$f" ] || continue
			mv "$TMPD/out" "$TMPD/file.out"
			run_pipe "$f" "$MINIBWA" fastmap -b $b "$IDX" -
			[ $rc -eq 1 ] && bad_error "$f" stdin || fail "fastmap -b $b: exit $rc or wrong error for $f from a pipe"
			cmp -s "$TMPD/out" "$TMPD/file.out" || fail "fastmap -b $b: different output for $f from a pipe"
		done
	done
done

# Damage after each byte of a few short records, the last one without a sequence, and around the 16 KB (16384) at which
# the first record of a longer file ends. fastmap must keep the same records as map: those that the parser has seen end.
printf '>r1\nACGTACGT\n>r2 c\nTTGCA\nGG\n>r3\n\n>' > "$TMPD/short.fa"
printf '@r1\nACGTACGT\n+\nIIIIIIII\n@r2 c\nTTGCAGG\n+\nIIIIIII\n@r3\n\n+\n\n@' > "$TMPD/short.fq"
{ printf '>pad '; head -c 16373 /dev/zero | tr '\000' x; printf '\nACGT\n'; cat "$TMPD/short.fa"; } > "$TMPD/long.fa"
{ printf '@pad '; head -c 16366 /dev/zero | tr '\000' x; printf '\nACGT\n+\nIIII\n'; cat "$TMPD/short.fq"; } > "$TMPD/long.fq"
sweep() { # <text file> <first n> <last n>
	n=$2
	while [ $n -le $3 ]; do
		block "$1" $n > "$TMPD/sweep.gz"
		map_reads "$TMPD/sweep.gz"
		cat "$TMPD/map.reads" >> "$TMPD/sweep.reads"
		run "$MINIBWA" fastmap "$IDX" "$TMPD/sweep.gz"
		[ $rc -eq 1 ] && bad_error sweep.gz "$TMPD/sweep.gz" || fail "fastmap: exit $rc or wrong error for $1 damaged after byte $n"
		same_reads || fail "fastmap: not the same reads as map for $1 damaged after byte $n"
		n=$((n + 1))
	done
}
for fmt in fa fq; do
	[ "$(head -c 16385 "$TMPD/long.$fmt" | tail -c 2 | tr '>\n' '@.')" = .@ ] || fail "setup: the first record of long.$fmt does not end at 16 KB"
	: > "$TMPD/sweep.reads"
	sweep "$TMPD/short.$fmt" 1 $(wc -c < "$TMPD/short.$fmt")
	sweep "$TMPD/long.$fmt" 16382 16386
	[ "$(sort -u "$TMPD/sweep.reads" | tr '\t\n' ' ,')" = 'pad 4,r1 8,r2 7,r3 0,' ] || fail "setup: map did not keep each record of $fmt at some point"
done

# fastmap stops at a malformed record and exits 0, but it must still report a truncation after that record. The record
# is the third one, and more than the parser's buffer of 1 MB comes after it.
{ head -n 8 "$TMPD/r.fq"; printf '@x\nACGT\n+\nIIIIII\n'; for i in 1 2 3 4 5 6 7 8; do cat "$TMPD/r.fq"; done; } > "$TMPD/stop.fq"
[ $(wc -c < "$TMPD/stop.fq") -gt 1100000 ] || fail "setup: stop.fq is too short"
gzip -nc "$TMPD/stop.fq" > "$TMPD/stop.gz"
head -c $(($(wc -c < "$TMPD/stop.gz") - 3)) "$TMPD/stop.gz" > "$TMPD/cut-stop.gz"
run "$MINIBWA" fastmap "$IDX" "$TMPD/stop.gz"
[ $rc -eq 0 ] && [ "$(grep -c '^SQ' "$TMPD/out")" -eq 2 ] || fail "fastmap: exit $rc or wrong output with a malformed record"
mv "$TMPD/out" "$TMPD/file.out"
run "$MINIBWA" fastmap "$IDX" "$TMPD/cut-stop.gz"
[ $rc -eq 1 ] && bad_error "$TMPD/cut-stop.gz" "$TMPD/cut-stop.gz" || fail "fastmap: exit $rc or wrong error for a cut after a malformed record"
cmp -s "$TMPD/out" "$TMPD/file.out" || fail "fastmap: different output for a cut after a malformed record"

: > "$TMPD/empty"
run "$MINIBWA" fastmap "$IDX" "$TMPD/empty"
[ $rc -eq 0 ] && [ ! -s "$TMPD/out" ] || fail "fastmap: exit $rc or some output on an empty file"

# Neither the index nor the read file exists. The error is about the read file, because it is opened before the index is used.
run "$MINIBWA" fastmap "$TMPD/no-index" "$TMPD/missing"
[ $rc -eq 1 ] && bad_error "$TMPD/missing" "$TMPD/missing" || fail "fastmap: exit $rc or wrong error without an index and a read file"

# ---- map -H and mem -H ----

i=0
while [ $i -lt 3000 ]; do i=$((i + 1)); printf '@CO\tline %d of the header file\n' $i; done > "$TMPD/h.txt"
variants "$TMPD/h.txt" 1001 "$TMPD/hdr"
{ cat "$TMPD/p1.gz"; printf '\000'; tail -c +2 "$TMPD/p2.gz"; } > "$TMPD/hdr/bad/after-magic.gz"
cat "$TMPD/p1.gz" "$TMPD/p2" > "$TMPD/hdr/bad/after-plain.gz"
{ printf 'not a header line\n'; cat "$TMPD/h.txt"; printf '@CO\n\n@COMMENT\tx\n'; } > "$TMPD/hdr/good/others" # lines that are skipped
head -n 4 "$TMPD/r.fa" > "$TMPD/few.fa"

has_co() { # <file>; do its lines follow the other header lines?
	grep '^@CO' "$TMPD/out" | cmp -s - "$1" && grep -v '^@CO' "$TMPD/out" | grep -v '^@PG' | cmp -s - "$TMPD/$cmd.sam"
}

for cmd in map mem; do
	run "$MINIBWA" $cmd "$IDX" "$TMPD/few.fa"
	[ $rc -eq 0 ] || fail "$cmd: exit $rc on valid input"
	grep -q 'index loaded' "$TMPD/err" || fail "$cmd: no message when the index is loaded, which the checks below look for"
	grep -v '^@PG' "$TMPD/out" > "$TMPD/$cmd.sam"
	for f in "$TMPD"/hdr/good/*; do
		run "$MINIBWA" $cmd -H "$f" "$IDX" "$TMPD/few.fa"
		[ $rc -eq 0 ] && has_co "$TMPD/h.txt" || fail "$cmd -H: exit $rc or different output for $f"
		run_pipe "$f" "$MINIBWA" $cmd -H /dev/stdin "$IDX" "$TMPD/few.fa"
		[ $rc -eq 0 ] && has_co "$TMPD/h.txt" || fail "$cmd -H: exit $rc or different output for $f from a pipe"
	done
	for f in "$TMPD"/hdr/bad/* "$TMPD/missing"; do
		echo keep > "$TMPD/old.sam"
		run "$MINIBWA" $cmd -H "$f" -o "$TMPD/old.sam" "$IDX" "$TMPD/few.fa"
		[ $rc -eq 1 ] || fail "$cmd -H: exit $rc on $f, expected 1"
		bad_error "$f" "$f" || fail "$cmd -H: wrong error for $f"
		[ "$(cat "$TMPD/old.sam")" = keep ] || fail "$cmd -H: overwrote -o for $f"
		if grep -q 'index loaded' "$TMPD/err"; then fail "$cmd -H: loaded the index before the error for $f"; fi
		run "$MINIBWA" $cmd -H "$f" "$IDX" "$TMPD/few.fa"
		[ $rc -eq 1 ] && [ ! -s "$TMPD/out" ] || fail "$cmd -H: exit $rc or some output for $f"
	done

	run "$MINIBWA" $cmd -H "$TMPD/missing" "$TMPD/no-index" "$TMPD/few.fa"
	[ $rc -eq 1 ] && bad_error "$TMPD/missing" "$TMPD/missing" || fail "$cmd -H: exit $rc or wrong error without an index and a header file"

	# a header line, strings that add nothing, and more than one -H: the last one wins, but every file must be readable
	printf '@CO\tone\ttwo\n' > "$TMPD/line"
	run "$MINIBWA" $cmd -H '@CO\tone\ttwo' "$IDX" "$TMPD/few.fa"
	[ $rc -eq 0 ] && has_co "$TMPD/line" || fail "$cmd -H: exit $rc or different output for a header line"
	for s in '' @ @CO; do
		run "$MINIBWA" $cmd -H "$s" "$IDX" "$TMPD/few.fa"
		[ $rc -eq 0 ] && has_co "$TMPD/empty" || fail "$cmd -H: exit $rc or different output for '$s'"
	done
	run "$MINIBWA" $cmd -H "$TMPD/h.txt" -H '@CO\tone\ttwo' "$IDX" "$TMPD/few.fa"
	[ $rc -eq 0 ] && has_co "$TMPD/line" || fail "$cmd -H: exit $rc or different output for a file, then a line"
	run "$MINIBWA" $cmd -H '@CO\tone\ttwo' -H "$TMPD/h.txt" "$IDX" "$TMPD/few.fa"
	[ $rc -eq 0 ] && has_co "$TMPD/h.txt" || fail "$cmd -H: exit $rc or different output for a line, then a file"
	run "$MINIBWA" $cmd -H "$TMPD/missing" -H "$TMPD/h.txt" "$IDX" "$TMPD/few.fa"
	[ $rc -eq 1 ] && bad_error "$TMPD/missing" "$TMPD/missing" || fail "$cmd -H: exit $rc or wrong error for a missing file, then a good one"

	# "-" is a file name here, and must leave the reads on standard input alone
	mkdir -p "$TMPD/cwd"; rm -f "$TMPD/cwd/-"
	rc=0; (cd "$TMPD/cwd" && "$MINIBWA" $cmd -H - "$IDX" -) < "$TMPD/few.fa" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
	[ $rc -eq 1 ] && bad_error missing - || fail "$cmd -H -: exit $rc or wrong error without a file of that name"
	cp "$TMPD/hdr/bad/cut-data.gz" "$TMPD/cwd/-"
	rc=0; (cd "$TMPD/cwd" && "$MINIBWA" $cmd -H - "$IDX" -) < "$TMPD/few.fa" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
	[ $rc -eq 1 ] && bad_error cut-data.gz - || fail "$cmd -H -: exit $rc or wrong error for a truncated file of that name"
	cp "$TMPD/h.txt" "$TMPD/cwd/-"
	rc=0; (cd "$TMPD/cwd" && "$MINIBWA" $cmd -H - "$IDX" -) < "$TMPD/few.fa" > "$TMPD/out" 2> "$TMPD/err" || rc=$?
	[ $rc -eq 0 ] && has_co "$TMPD/h.txt" || fail "$cmd -H -: exit $rc or different output"
done

[ $n_fail -eq 0 ] || exit 1
echo "ok   fastmap and -H exit status"
