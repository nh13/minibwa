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
run alt-elsewhere --alt "$TMPD/elsewhere.alt"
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
	"$MB_STOCK" map --outn=5 "$TMPD/ref.fa" "$TMPD/r1.fq" 2>/dev/null | sam_body /dev/stdin > "$TMPD/stock.body"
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

echo "[test-noalt] PASS"
exit 0
