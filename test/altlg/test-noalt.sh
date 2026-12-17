#!/bin/sh
# Integration test for how a run selects its .alt: --alt, its absence, and --no-alt.
#
# The fixture (mkfixture.sh) is a primary chrP plus an ALT twin chrP_alt that
# differs only by a 5bp insertion, and a read landing in the shared flank.  The
# read therefore hits both contigs equally well, which is precisely the case
# ALT-awareness exists for: with the .alt loaded the two hits are recognised as
# one locus and the primary keeps MAPQ 60; without it they look like a genuine
# repeat and MAPQ collapses to 0.  That 60-vs-0 split is the signal every check
# below keys on -- it is unambiguous and it is the user-visible consequence.
#
# ALT mode is opt-in: only --alt FILE turns it on.  The fixture's ref.fa.alt sits
# beside the index throughout, so every "off" check also shows that an adjacent
# .alt is not picked up on its own.
#
# Verifies:
#   1. Explicit   -- --alt FILE turns ALT mode on (MAPQ 60).
#   2. Missing    -- without --alt there is no ALT behaviour (MAPQ 0), even with
#      <idx>.alt beside the index: the records match a run with no .alt on disk
#      and, with MB_STOCK set, stock minibwa byte for byte.  The adjacent file
#      gets a warning so the change of default is not silent.
#   3. Precedence -- --no-alt wins over --alt FILE, in either order.
#   4. mmap parity-- --mmap agrees with the normal loader, ALT on AND off.
#   5. mem parity -- the bwa-compat `mem` subcommand selects the .alt as `map` does.
#   6. Bad --alt   -- an explicitly named .alt that cannot be read is an error
#      with a non-zero exit status, not a silent fallback to stock behaviour.
#   7. Switches -- --no-alt, --alt-records and the ALT --dbg-* switches take no
#      argument; "--no-alt=false" and the like are refused, in map and mem.
#   8. mem drop-in -- a switch `mem` does not know is ignored as stock `mem`
#      ignores it (same exit status and records; byte-compared with MB_STOCK
#      set), while a misused ALT switch is still refused.  --version and --help
#      are ignored too when operands are given, and print when there are none.
#
# Usage: test/altlg/test-noalt.sh [<minibwa-dir>]
set -eu
. "$(dirname "$0")/lib.sh"

MDIR="${1:-$(cd "$(dirname "$0")/../.." && pwd)}"
MINIBWA="$MDIR/minibwa"

TMPD=$(mktemp -d /tmp/altlg-noalt.XXXXXX)
trap 'rm -rf "$TMPD"' EXIT

# Run `<sub>` (map or mem) with the fixture and the given extra flags, into
# $TMPD/$out.sam; the alignment records alone go to $TMPD/$out.body, since @PG
# carries the command line, which legitimately differs between two runs we
# expect to align identically.
run_sub() {
	sub="$1"; out="$2"; shift 2
	"$MINIBWA" "$sub" "$@" "$TMPD/ref.fa" "$TMPD/r1.fq" \
		2>"$TMPD/$out.err" > "$TMPD/$out.sam" \
		|| fail "minibwa $sub failed for '$out' (flags: $*)"
	[ -s "$TMPD/$out.sam" ] || fail "empty output for '$out' (flags: $*)"
	sam_body "$TMPD/$out.sam" > "$TMPD/$out.body"
}
run() { out="$1"; shift; run_sub map "$out" --outn=5 "$@"; }

echo "[test-noalt] building fixture ..."
sh "$MDIR/test/altlg/mkfixture.sh" "$TMPD"
[ -f "$TMPD/ref.fa.alt" ] || fail "fixture did not produce ref.fa.alt"
"$MINIBWA" index "$TMPD/ref.fa" 2>/dev/null || fail "indexing the fixture failed"
cp "$TMPD/ref.fa.alt" "$TMPD/elsewhere.alt"

# ============================================================
# 1. Explicit --alt turns ALT mode on, from beside the index or anywhere else
# ============================================================
echo "== explicit --alt =="
run alt-on --alt "$TMPD/ref.fa.alt"
mq_on=$(primary_mapq "$TMPD/alt-on.sam")
[ "${mq_on:-}" = "60" ] \
	|| fail "--alt: primary MAPQ is '${mq_on:-<none>}', expected 60 (is the .alt being loaded at all?)"
ok "--alt: primary MAPQ 60 (ALT twin recognised, MAPQ preserved)"
# Move the adjacent copy aside, so only the named file can supply the records.
mv "$TMPD/ref.fa.alt" "$TMPD/hidden.alt"
run alt-elsewhere --alt "$TMPD/elsewhere.alt"
mv "$TMPD/hidden.alt" "$TMPD/ref.fa.alt"
cmp -s "$TMPD/alt-elsewhere.body" "$TMPD/alt-on.body" \
	|| fail "--alt with the same content at another path changed the records"
ok "--alt reads the named file, wherever it is"

# ============================================================
# 2. Missing --alt: no ALT behaviour, despite the adjacent ref.fa.alt
# ============================================================
echo "== missing --alt =="
run alt-missing
mq_off=$(primary_mapq "$TMPD/alt-missing.sam")
[ "${mq_off:-}" = "0" ] \
	|| fail "no --alt: primary MAPQ is '${mq_off:-<none>}', expected 0 -- the adjacent ref.fa.alt was loaded without --alt"
ok "no --alt: primary MAPQ 0; the adjacent ref.fa.alt is not loaded"
cmp -s "$TMPD/alt-on.body" "$TMPD/alt-missing.body" \
	&& fail "no --alt produced the same records as --alt; the check above cannot tell them apart"
grep -q "ref.fa.alt' is not loaded: ALT-aware mapping needs --alt" "$TMPD/alt-missing.err" \
	|| fail "no --alt with an adjacent .alt printed no warning (stderr: $(cat "$TMPD/alt-missing.err"))"
ok "no --alt with an adjacent .alt warns that it is not loaded"

mv "$TMPD/ref.fa.alt" "$TMPD/hidden.alt"
run alt-absent
mv "$TMPD/hidden.alt" "$TMPD/ref.fa.alt"
cmp -s "$TMPD/alt-missing.body" "$TMPD/alt-absent.body" \
	|| fail "no --alt differs from running with no .alt on disk"
! grep -q 'needs --alt' "$TMPD/alt-absent.err" \
	|| fail "a run with no .alt anywhere warned about one: $(cat "$TMPD/alt-absent.err")"
ok "no --alt is byte-identical to having no .alt at all, and then says nothing"

if [ -n "${MB_STOCK:-}" ]; then
	[ -x "$MB_STOCK" ] || fail "MB_STOCK='$MB_STOCK' is not executable"
	for f in "$TMPD"/ref.fa.l2b "$TMPD"/ref.fa.mbw; do [ -f "$f" ] || fail "missing index file $f"; done
	"$MB_STOCK" map --outn=5 "$TMPD/ref.fa" "$TMPD/r1.fq" 2>/dev/null > "$TMPD/stock.sam" \
		|| fail "MB_STOCK map exited nonzero"
	sam_body "$TMPD/stock.sam" > "$TMPD/stock.body"
	cmp -s "$TMPD/alt-missing.body" "$TMPD/stock.body" \
		|| fail "no --alt differs from stock minibwa on the same index"
	ok "no --alt is byte-identical to stock minibwa"
else
	echo "  skip: stock comparison -- set MB_STOCK=<stock minibwa> to run it"
fi

# ============================================================
# 3. Precedence: --no-alt beats --alt, in either order
# ============================================================
echo "== --no-alt precedence =="
run alt-then-no --alt "$TMPD/elsewhere.alt" --no-alt
run no-then-alt --no-alt --alt "$TMPD/elsewhere.alt"
cmp -s "$TMPD/alt-then-no.body" "$TMPD/alt-missing.body" \
	|| fail "'--alt FILE --no-alt' did not suppress ALT-awareness"
ok "'--alt FILE --no-alt' suppresses ALT-awareness"
cmp -s "$TMPD/no-then-alt.body" "$TMPD/alt-missing.body" \
	|| fail "'--no-alt --alt FILE' did not suppress ALT-awareness (order-dependent!)"
ok "'--no-alt --alt FILE' suppresses ALT-awareness (order-independent)"

# ============================================================
# 4. mmap parity, ALT on and ALT off
# ============================================================
echo "== --mmap parity =="
run mmap-on  --mmap --alt "$TMPD/ref.fa.alt"
run mmap-off --mmap
cmp -s "$TMPD/mmap-on.body" "$TMPD/alt-on.body" \
	|| fail "--mmap changed the alignment records with --alt (loader-dependent .alt handling)"
ok "--mmap matches the normal loader with --alt"
cmp -s "$TMPD/mmap-off.body" "$TMPD/alt-missing.body" \
	|| fail "--mmap changed the alignment records without --alt"
ok "--mmap matches the normal loader without --alt"

# ============================================================
# 5. `mem` selects the .alt the same way `map` does
# ============================================================
echo "== bwa-compat \`mem\` parity =="
run_sub mem mem-on --alt "$TMPD/ref.fa.alt"
mq_mem=$(primary_mapq "$TMPD/mem-on.sam")
[ "${mq_mem:-}" = "$mq_on" ] \
	|| fail "mem --alt: primary MAPQ is '${mq_mem:-<none>}', but map --alt gives '$mq_on'"
ok "mem --alt: primary MAPQ $mq_mem matches map"
run_sub mem mem-missing
mq_mem_missing=$(primary_mapq "$TMPD/mem-missing.sam")
[ "${mq_mem_missing:-}" = "$mq_off" ] \
	|| fail "mem without --alt: primary MAPQ is '${mq_mem_missing:-<none>}', expected '$mq_off' -- mem loaded the adjacent .alt"
ok "mem without --alt: primary MAPQ $mq_mem_missing matches map; the adjacent .alt is not loaded"

# ============================================================
# 6. An unreadable --alt FILE is an error, not a silent fallback
# ============================================================
echo "== unreadable --alt FILE =="
for sub in map mem; do
	rc=0
	"$MINIBWA" "$sub" --alt "$TMPD/does-not-exist.alt" \
		"$TMPD/ref.fa" "$TMPD/r1.fq" > "$TMPD/bad-alt.sam" 2> "$TMPD/bad-alt.err" || rc=$?
	[ "$rc" -ne 0 ] || fail "$sub --alt with an unreadable path exited 0"
	grep -q 'failed to load the ALT file' "$TMPD/bad-alt.err" \
		|| fail "$sub --alt with an unreadable path printed no diagnostic (stderr: $(cat "$TMPD/bad-alt.err"))"
	[ ! -s "$TMPD/bad-alt.sam" ] \
		|| fail "$sub --alt with an unreadable path still emitted alignments; it silently fell back to stock behaviour"
	ok "$sub --alt with an unreadable path fails (exit $rc) with a diagnostic and no alignments"
done

# ============================================================
# 7. The ALT switches take no argument; one given with "=" is refused
# ============================================================
# ketopt passes the text after "=" to any long option.  Ignoring it read
# "--no-alt=false" as --no-alt, which then silently overrode a valid --alt.
echo "== ALT switches refuse an argument =="
for sub in map mem; do
	for sw in no-alt alt-records dbg-no-alt-proj dbg-alt-proj dbg-no-alt-survive; do
		rc=0
		"$MINIBWA" "$sub" "--$sw=false" --alt "$TMPD/ref.fa.alt" \
			"$TMPD/ref.fa" "$TMPD/r1.fq" > "$TMPD/swarg.sam" 2> "$TMPD/swarg.err" || rc=$?
		[ "$rc" -ne 0 ] || fail "$sub --$sw=false exited 0"
		grep -q "option '--$sw' takes no argument" "$TMPD/swarg.err" \
			|| fail "$sub --$sw=false printed no diagnostic (stderr: $(cat "$TMPD/swarg.err"))"
		[ ! -s "$TMPD/swarg.sam" ] || fail "$sub --$sw=false still emitted alignments"
	done
	ok "$sub: every ALT switch refuses '=value' (non-zero exit, no output)"
done
run swbare --no-alt --alt-records --alt "$TMPD/ref.fa.alt"
ok "the bare switches are still accepted"

# ============================================================
# 8. `mem` ignores a switch it does not know, as stock `mem` does
# ============================================================
# Stock `mem` drops an unknown switch (or a trailing one missing its argument)
# and maps with the rest, so a bwa wrapper that passes one keeps working.  The
# ALT knobs are this build's own, so misusing one of them is still an error.
echo "== mem ignores unknown switches; ALT switches are still checked =="
# mem_ref <tag> <binary> [switches]: run `mem` with the switches after the
# operands, so a lone -t is missing its argument rather than taking ref.fa.
# The exit status goes to $TMPD/<tag>.rc and the output, without @PG (it holds
# the version and command line), to $TMPD/<tag>.out.
mem_ref() {
	_t="$1"; _b="$2"; shift 2
	_rc=0
	"$_b" mem "$TMPD/ref.fa" "$TMPD/r1.fq" "$@" 2>/dev/null > "$TMPD/$_t.raw" || _rc=$?
	echo "$_rc" > "$TMPD/$_t.rc"
	awk '!/^@PG/' "$TMPD/$_t.raw" > "$TMPD/$_t.out"
}
mem_ref mem-plain "$MINIBWA"
[ "$(cat "$TMPD/mem-plain.rc")" = 0 ] && [ -s "$TMPD/mem-plain.out" ] || fail "plain mem run failed"
for sw in "-Q" "--foo" "--meth" "--outn=5" "--mmap" "--alt-foo" \
	"--version" "--help" "--ver" "--he" "--version --help" "-t"; do
	# -t last: a known short option with its argument missing
	mem_ref mem-unk "$MINIBWA" $sw
	if [ -n "${MB_STOCK:-}" ]; then
		mem_ref mem-unk-stock "$MB_STOCK" $sw
		ref=mem-unk-stock; what="stock"
	else
		ref=mem-plain; what="mem without it"
	fi
	[ "$(cat "$TMPD/mem-unk.rc")" = "$(cat "$TMPD/$ref.rc")" ] \
		|| fail "mem $sw exited $(cat "$TMPD/mem-unk.rc"), $what exited $(cat "$TMPD/$ref.rc")"
	cmp -s "$TMPD/mem-unk.out" "$TMPD/$ref.out" || fail "mem $sw output differs from $what"
	[ "$(cat "$TMPD/mem-unk.rc")" = 0 ] && cmp -s "$TMPD/mem-unk.out" "$TMPD/mem-plain.out" \
		|| fail "mem $sw did not map as if the switch were absent"
done
unk="-Q, --foo, --meth, --outn=5, --mmap, --alt-foo, --version, --help (also abbreviated) and a trailing -t"
if [ -n "${MB_STOCK:-}" ]; then
	ok "mem ignores $unk exactly as stock does"
else
	ok "mem ignores $unk (stock comparison skipped: set MB_STOCK)"
fi
# Before the operands, where wrappers usually put switches.
for sw in --version --help; do
	run_sub mem mem-info "$sw"
	awk '!/^@PG/' "$TMPD/mem-info.sam" > "$TMPD/mem-info.out"
	cmp -s "$TMPD/mem-info.out" "$TMPD/mem-plain.out" || fail "mem $sw <idx> <reads> did not map as if $sw were absent"
done
ok "mem ignores --version and --help before the operands too"
# With no operands there is nothing to map: they print to stdout and exit 0.
"$MINIBWA" version > "$TMPD/version.want" 2>/dev/null || fail "minibwa version exited nonzero"
for sw in --version --ver "-t 2 --version"; do
	"$MINIBWA" mem $sw > "$TMPD/version.got" 2>/dev/null || fail "mem $sw with no operands exited nonzero"
	cmp -s "$TMPD/version.got" "$TMPD/version.want" || fail "mem $sw with no operands printed '$(cat "$TMPD/version.got")'"
done
for sw in --help --he; do
	"$MINIBWA" mem $sw > "$TMPD/help.got" 2>/dev/null || fail "mem $sw with no operands exited nonzero"
	grep -q '^Usage: minibwa mem' "$TMPD/help.got" || fail "mem $sw with no operands did not print the usage"
done
ok "mem --version and --help still print and exit 0 with no operands"
# "--=x" has an empty name, which ketopt calls ambiguous and leaves among the
# operands.  Everything around it must still parse: the operands before it, and
# a short option after it.
for args in "$TMPD/ref.fa --=x $TMPD/r1.fq" "$TMPD/ref.fa $TMPD/r1.fq --=x" \
	"--=x $TMPD/ref.fa $TMPD/r1.fq" "$TMPD/ref.fa $TMPD/r1.fq --=x -t 2" \
	"$TMPD/ref.fa --=x --=y $TMPD/r1.fq"; do
	for b in "$MINIBWA" ${MB_STOCK:+"$MB_STOCK"}; do
		rc=0
		"$b" mem $args 2>/dev/null > "$TMPD/mem-empty.raw" || rc=$?
		awk '!/^@PG/' "$TMPD/mem-empty.raw" > "$TMPD/mem-empty.out"
		[ "$rc" = 0 ] || fail "$b mem $args exited $rc"
		cmp -s "$TMPD/mem-empty.out" "$TMPD/mem-plain.out" || fail "$b mem $args output differs from mem without it"
	done
done
ok "mem ignores an option with an empty name (--=x) wherever it appears"
# A misused ALT switch: --alt/--alt-lift-tol with no argument, or an
# abbreviation matching more than one of mem's long options.
for bad in "--alt:option '--alt' requires an argument" \
	"--alt-lift-tol:option '--alt-lift-tol' requires an argument" \
	'--al:ambiguous option "--al"' '--alt-:ambiguous option "--alt-"' \
	'--dbg-no-alt-:ambiguous option "--dbg-no-alt-"'; do
	msg="${bad#*:}"; bad="${bad%%:*}"
	rc=0
	"$MINIBWA" mem "$TMPD/ref.fa" "$TMPD/r1.fq" "$bad" > "$TMPD/badsw.sam" 2> "$TMPD/badsw.err" || rc=$?
	[ "$rc" -ne 0 ] || fail "mem $bad exited 0"
	grep -qF "$msg" "$TMPD/badsw.err" \
		|| fail "mem $bad did not print '$msg' (stderr: $(cat "$TMPD/badsw.err"))"
	[ ! -s "$TMPD/badsw.sam" ] || fail "mem $bad still emitted alignments"
done
ok "mem refuses --alt and --alt-lift-tol without an argument and ambiguous abbreviations"
# A unique abbreviation is still accepted, as ketopt and map accept it.
run_sub mem mem-abbrev --alt-rec --alt "$TMPD/ref.fa.alt"
ok "mem accepts a unique abbreviation (--alt-rec)"

echo "[test-noalt] PASS"
exit 0
