// Every index loader must build the 12-mer table once the BWT is long enough. test-kmer.sh builds
// this with MB_PRE12_MIN_LEN below, then above, the length of the generated genome.
#include <stdio.h>
#include <stdlib.h>
#include "mbpriv.h"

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
	int ok = 1;
	ok &= check(mb_idx_load(argv[1], 0), "mb_idx_load", want);
	ok &= check(mb_idx_load_mmap(argv[1], 0, 0), "mb_idx_load_mmap", want);
	return !ok;
}
