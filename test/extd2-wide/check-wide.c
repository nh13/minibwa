/* Compare ksw_extd2_sse(), which picks an AVX2 or AVX-512 kernel at run time, with the 128-bit kernel on random
 * gap-fill calls. Half use minibwa's default scores. Most bands are narrower than the sequences: that is where cells
 * just outside the band can reach into it. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ksw2.h"

void extd2_ref_impl(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat,
					int8_t q, int8_t e, int8_t q2, int8_t e2, int w, int zdrop, int end_bonus, int flag, ksw_extz_t *ez);

static uint64_t seed = 0x9E3779B97F4A7C15ULL;

static int rnd(int n) // xorshift, so every platform makes the same cases
{
	seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
	return (int)((seed >> 16 & 0x7fffffff) % n);
}

// Whether the kernel that MINIBWA_EXTD2_ISA asks for can run; the dispatcher makes the same checks
static int has_isa(void)
{
	const char *isa = getenv("MINIBWA_EXTD2_ISA");
	if (isa == 0) return 1;
#if defined(__x86_64__) || defined(__i386__)
	if (strcmp(isa, "avx2") == 0) return !!__builtin_cpu_supports("avx2");
	if (strcmp(isa, "avx512") == 0) return !!__builtin_cpu_supports("avx512bw");
#endif
	return 0;
}

int main(int argc, char *argv[])
{
	static const int band[] = { 1, 2, 3, 7, 16, 33, 48, 100, 150, 751, -1 }; // 48: a 64-byte step just doesn't fit
	static uint8_t qs[4096], ts[1024];
	int i, j, k, n = argc > 1? atoi(argv[1]) : 100000, n_diff = 0;
	ksw_extz_t a, b;
	if (!has_isa()) {
		printf("NOT TESTED: this CPU can't run the kernel\n");
		return 0;
	}
	memset(&a, 0, sizeof(a)), memset(&b, 0, sizeof(b));
	for (i = 0; i < n; ++i) {
		int prod = rnd(2), sa = prod? 2 : 1 + rnd(5), sb = prod? 8 : rnd(10), q = prod? 12 : rnd(20), e = prod? 2 : 1 + rnd(4);
		int q2 = prod? 23 : q + rnd(20), e2 = prod? 1 : rnd(e + 1), w = band[rnd(11)];
		int tl = 1 + rnd(rnd(4)? 200 : 1000), ql = 0, div = rnd(20), pn = rnd(3)? 0 : 5;
		int drop = !prod && rnd(4) == 0, zdrop = drop? rnd(200) : -1, flag = KSW_EZ_APPROX_MAX | (drop? KSW_EZ_APPROX_DROP : 0);
		int8_t mat[25];
		for (j = 0; j < 5; ++j)
			for (k = 0; k < 5; ++k)
				mat[j * 5 + k] = j == 4 || k == 4? -(i & 1) : j == k? sa : -sb;
		for (j = 0; j < tl; ++j) ts[j] = rnd(100) < pn? 4 : rnd(4);
		for (j = 0; j < tl; ++j) {
			int z = rnd(1000);
			if (z < div * 6) qs[ql++] = rnd(4);
			else if (z < div * 7) { for (k = rnd(8); k >= 0 && ql < 4000; --k) qs[ql++] = rnd(4); }
			else if (z < div * 8) j += rnd(8);
			else qs[ql++] = ts[j];
		}
		if (ql == 0) qs[ql++] = 0;
		extd2_ref_impl(0, ql, qs, tl, ts, 5, mat, q, e, q2, e2, w, zdrop, 0, flag, &a);
		ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, q, e, q2, e2, w, zdrop, 0, flag, &b);
		if (a.score != b.score || a.zdropped != b.zdropped || a.n_cigar != b.n_cigar || (a.n_cigar && memcmp(a.cigar, b.cigar, a.n_cigar * 4) != 0)) {
			if (n_diff++ < 3) printf("case %d: qlen=%d tlen=%d w=%d flag=%#x score %d vs %d, zdropped %d vs %d, n_cigar %d vs %d\n", i, ql, tl, w, flag, a.score, b.score, a.zdropped, b.zdropped, a.n_cigar, b.n_cigar);
		}
	}
	free(a.cigar); free(b.cigar);
	printf("%d of %d cases differ from the 128-bit kernel\n", n_diff, n);
	return n_diff != 0;
}
