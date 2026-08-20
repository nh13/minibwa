// Every index loader must build the 12-mer table once the BWT is long enough. test-kmer.sh builds
// this with MB_PRE12_MIN_LEN below, then above, the length of the generated genome.
#include <stdio.h>
#include <stdlib.h>
#include "mbpriv.h"
#include "regime.h"

static int check(mb_idx_t *idx, const char *loader, int32_t want)
{
	int ok = idx && idx->bwt->pre && idx->bwt->pre_len == want;
	if (!ok) fprintf(stderr, "FAIL: %s: k-mer length %d, expected %d\n", loader, idx? (int)idx->bwt->pre_len : -1, (int)want);
	if (idx) mb_idx_destroy(idx);
	return ok;
}

int main(int argc, char *argv[])
{
	int32_t want = argc == 3? atoi(argv[2]) : 0;
	int i, n, ok = 1;
	mb_regime_t rg[8];
	ok &= check(mb_idx_load(argv[1], 0), "mb_idx_load", want);
	ok &= check(mb_idx_load_mmap(argv[1], 0, 0), "mb_idx_load_mmap", want);
	n = mb_regime_discover(argv[1], 0, 0, rg, 8);
	if (n != 2) fprintf(stderr, "FAIL: %d regimes, expected a bundled and a sidecar SA\n", n), ok = 0;
	for (i = 0; i < n; ++i) {
		ok &= check(mb_idx_load_regime(argv[1], &rg[i], 0, 0), rg[i].name, want);
		ok &= check(mb_idx_load_regime(argv[1], &rg[i], 1, 0), rg[i].name, want);
	}
	return !ok;
}
