#!/bin/sh
# Negative case for test-omp-survives.sh: a merge that drops only the two fused
# inversion loops' '#pragma omp parallel for' (keeping the seq-fill directive and
# the atomic write) must make the guard fail. The intact source must pass.
set -eu

REPO="${1:-.}"
HERE="$(cd "$(dirname "$0")" && pwd)"
GUARD="$HERE/test-omp-survives.sh"
[ -f "$REPO/index.c" ] || { echo "FAIL: '$REPO/index.c' not found (assembled checkout path wrong?)"; exit 1; }

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT INT TERM

mkdir "$TMP/intact" "$TMP/dropped"
cp "$REPO/index.c" "$TMP/intact/index.c"
sh "$GUARD" "$TMP/intact" >/dev/null || { echo "FAIL: the guard rejects the unmodified index.c"; exit 1; }

# Delete each parallel-for whose loop (after its #endif) is a fused inversion loop.
awk '
	{ line[NR] = $0 }
	END {
		for (i = 1; i <= NR; i++) {
			if (line[i] ~ /#pragma omp parallel for/ && line[i+1] ~ /^[ \t]*#endif/ \
			    && line[i+2] ~ /for \(int64_t k = 0; k <= len; \+\+k\) \{/) { n++; continue }
			print line[i]
		}
		if (n != 2) { print "expected to drop 2 directives, dropped " n > "/dev/stderr"; exit 1 }
	}' "$REPO/index.c" > "$TMP/dropped/index.c" || { echo "FAIL: could not build the dropped-directive fixture"; exit 1; }

if sh "$GUARD" "$TMP/dropped" >/dev/null 2>&1; then
	echo "FAIL: the guard passed with both fused inversion directives removed"
	exit 1
fi
echo "PASS: the guard rejects index.c with the fused inversion directives removed"
