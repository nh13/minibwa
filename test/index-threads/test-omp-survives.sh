#!/bin/sh
# Static guard for the index-threads-v2 feature.
#
# index-threads-v2 parallelizes the fused SSA-sampling / BWT-inversion loop in
# mb_bwt_libsais() with OpenMP. A downstream merge (e.g. against a feature that
# refactors the same region) can silently DROP that parallelization: the SA and
# BWT it produces are byte-identical either way, so the distribution's
# byte-identity gate passes while `dist` quietly ships a correct-but-slower index
# build. The byte-identity gate structurally cannot catch a same-output slowdown;
# this suite is the thing that does.
#
# It is a STATIC check (grep the assembled source), not a timing measurement, so
# it is deterministic and never perf-flaky. Run against the assembled checkout,
# whose path is passed as $1 (the convention the in-tree suites use).
set -eu

REPO="${1:-.}"
SRC="$REPO/index.c"
[ -f "$SRC" ] || { echo "FAIL: '$SRC' not found (assembled checkout path wrong?)"; exit 1; }

# Extract just mb_bwt_libsais so the pragmas we require are the ones inside THIS
# function, not some unrelated OpenMP loop elsewhere in the file.
fn="$(awk '/mb_bwt_t \*mb_bwt_libsais\(/{f=1} f{print} f&&/^}/{exit}' "$SRC")"
[ -n "$fn" ] || { echo "FAIL: mb_bwt_libsais() not found in index.c"; exit 1; }

# Each fused SSA-sampling / BWT-inversion loop (the `k <= len` loops with a
# body; the one-line bwt_byte compaction loops do not match) must carry its own
# parallel-for. A file-wide grep is not enough: the seq-fill loop's directive
# would satisfy it after a merge dropped both inversion directives.
counts="$(printf '%s\n' "$fn" | awk '
	/#pragma omp parallel for/ { pend = 1; next }
	/^[ \t]*#endif/ { next }
	/for \(int64_t k = 0; k <= len; \+\+k\) \{/ { n++; if (pend) ok++ }
	{ pend = 0 }
	END { printf "%d %d\n", n + 0, ok + 0 }')"
n_fused=${counts% *}
n_par=${counts#* }
[ "$n_fused" -eq 2 ] || {
	echo "FAIL: expected 2 fused SSA/inversion loops in mb_bwt_libsais, found $n_fused -- update this guard if the loops were restructured"
	exit 1
}
[ "$n_par" -eq "$n_fused" ] || {
	echo "FAIL: only $n_par of $n_fused fused SSA/inversion loops in mb_bwt_libsais keep '#pragma omp parallel for' -- the index-threads-v2 parallel BWT inversion was dropped in a merge"
	exit 1
}
# The atomic write is unique to the fused loop's single-primary store.
printf '%s\n' "$fn" | grep -q '#pragma omp atomic write' || {
	echo "FAIL: mb_bwt_libsais lost the fused-inversion '#pragma omp atomic write' -- the parallel BWT inversion was dropped in a merge"
	exit 1
}

echo "PASS: index-threads-v2 OpenMP parallelization intact in mb_bwt_libsais"
