/* Run ksw_extd2_sse() on random extension and gap-fill calls with an exact maximum, and print a checksum of every
 * result. The kernel must give the same results however it finds the maximum and on every CPU, so test-exact.sh
 * compares the checksum with one recorded from a kernel that tracked the position of the maximum on every
 * anti-diagonal. Half of the calls use minibwa's default scores; a few have a negative gap extension. The largest
 * Z-drop makes zdrop + l * e in ksw_apply_zdrop() overflow on purpose: the kernel must treat such calls as before, so
 * a fix to that sum changes the checksum. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ksw2.h"

static uint64_t seed = 0x9E3779B97F4A7C15ULL, sum = 0xcbf29ce484222325ULL;

static int rnd(int n) // xorshift, so every platform makes the same cases
{
	seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
	return (int)((seed >> 16 & 0x7fffffff) % n);
}

static void add(uint32_t x) // FNV-1a, a word at a time
{
	sum = (sum ^ x) * 0x100000001b3ULL;
}

int main(int argc, char *argv[])
{
	static const int band[] = { 1, 2, 3, 7, 16, 33, 100, 150, 500, 751, -1 }, drop[] = { -1, 0, 20, 100, 160, 480, 800, 2147483600 };
	static const int bonus[] = { -1, 0, 10, 60 };
	static const int flags[] = { 0, KSW_EZ_EXTZ_ONLY, KSW_EZ_EXTZ_ONLY|KSW_EZ_RIGHT|KSW_EZ_REV_CIGAR, KSW_EZ_EXTZ_ONLY|KSW_EZ_SCORE_ONLY,
								 KSW_EZ_GENERIC_SC, KSW_EZ_GENERIC_SC|KSW_EZ_EXTZ_ONLY };
	static uint8_t qs[8192], ts[1024];
	int i, j, k, n = argc > 1? atoi(argv[1]) : 100000, n_drop = 0, n_end = 0;
	ksw_extz_t z;
	memset(&z, 0, sizeof(z));
	for (i = 0; i < n; ++i) {
		int prod = rnd(2), sa = prod? 2 : 1 + rnd(5), sb = prod? 8 : rnd(10), q = prod? 12 : rnd(20), e = prod? 2 : 1 + rnd(4);
		int q2 = prod? 23 : q + rnd(20), e2 = prod? 1 : i % 32 == 7? -1 : rnd(e + 1), w = band[rnd(11)], zdrop = drop[rnd(8)], eb = bonus[rnd(4)];
		int tl = 1 + rnd(rnd(4)? 200 : 1000), ql = 0, div = rnd(4)? rnd(20) : 30, pn = rnd(3)? 0 : 5, stop = rnd(3)? tl : rnd(tl + 1), flag = flags[rnd(6)];
		int8_t mat[25];
		ksw_gen_nt4_mat(mat, sa, sb, 0, i & 1, 0);
		for (j = 0; j < tl; ++j) ts[j] = rnd(100) < pn? 4 : rnd(4);
		if (rnd(8) == 0) // a short repeat, for ties
			for (j = 3; j < tl; ++j) ts[j] = ts[j - 3];
		for (j = 0; j < tl; ++j) {
			int x = rnd(1000);
			if (j >= stop || x < div * 6) qs[ql++] = rnd(4); // unrelated from stop on, to reach the Z-drop
			else if (x < div * 7) { for (k = rnd(rnd(5)? 4 : 40); k >= 0 && ql < 8000; --k) qs[ql++] = rnd(4); }
			else if (x < div * 8) j += rnd(rnd(5)? 4 : 40);
			else qs[ql++] = ts[j];
		}
		if (ql == 0) qs[ql++] = 0;
		if (rnd(3) == 0) ql = 1 + rnd(ql);
		if (rnd(4) == 0) tl = 1 + rnd(tl);
		ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, q, e, q2, e2, w, zdrop, eb, flag, &z);
		add(z.max), add(z.max_q), add(z.max_t), add(z.mqe), add(z.mqe_t), add(z.mte), add(z.mte_q), add(z.score);
		add(z.zdropped), add(z.reach_end), add(z.n_cigar);
		for (j = 0; j < z.n_cigar; ++j) add(z.cigar[j]);
		n_drop += z.zdropped, n_end += z.reach_end;
	}
	free(z.cigar);
	printf("%016llx %d calls, %d Z-dropped, %d reached the end\n", (unsigned long long)sum, n, n_drop, n_end);
	return 0;
}
