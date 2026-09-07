// Boundary test for mb_idx_len_ok(), the reference-length limit the index builders
// enforce so that coordinates fit the 5-byte radix sort keys. Needs no genome:
//
//   cc -I. -o idx-len-check test/idx-len-check.c && ./idx-len-check
#include <stdio.h>
#include "mbpriv.h"

static int n_fail = 0;

static void check(uint64_t tot_len, int is_meth, int expected)
{
	int got = mb_idx_len_ok(tot_len, is_meth);
	if (got != expected) {
		fprintf(stderr, "FAIL: mb_idx_len_ok(%llu, %d) = %d, expected %d\n",
				(unsigned long long)tot_len, is_meth, got, expected);
		++n_fail;
	}
}

int main(void)
{
	const uint64_t lim = 1ULL << MB_COORD_BITS;
	const uint64_t max_key = (1ULL << 40) - 1; // the largest value a 5-byte key holds

	// both-strand and forward-only (-1) builds: SA positions reach 2*tot_len and
	// doubled-strand target positions reach 2*tot_len - 1, so 2*tot_len must fit
	check(0, 0, 1);
	check(16569, 0, 1);
	check(lim / 2 - 1, 0, 1);
	check(lim / 2, 0, 0);
	check(lim / 2 + 100, 0, 0);
	check((uint64_t)-1, 0, 0);
	if ((lim / 2 - 1) * 2 > max_key) {
		fprintf(stderr, "FAIL: largest accepted length overflows a 5-byte key\n");
		++n_fail;
	}

	// --meth: the methylation BWT is 4*tot_len long
	check(lim / 4 - 1, 1, 1);
	check(lim / 4, 1, 0);
	check(lim / 2 - 1, 1, 0);
	if ((lim / 4 - 1) * 4 > max_key) {
		fprintf(stderr, "FAIL: largest accepted --meth length overflows a 5-byte key\n");
		++n_fail;
	}

	if (n_fail == 0) printf("idx-len-check: PASS\n");
	return n_fail == 0? 0 : 1;
}
