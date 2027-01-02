/* Compare ksw_ll_u8_core() and ksw_ll_i16_core() with the plain 128-bit loops, built from the same file under ref_ names.
 * On arm64, those loops include the change of the ll-affine-reassoc feature, so this is not a comparison with upstream's.
 * Every field of ksw_llrst_t is compared: pe.c uses the ends and the 2nd score too. Each call must also run the
 * CPU-specific loop if and only if it should; otherwise this could compare the plain loop with itself. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include "ksw2.h"

void *ref_ll_qinit(void *km, int size, int qlen, const uint8_t *query, int m, const int8_t *mat);
ksw_llrst_t ref_ll_u8_core(void *q, int tlen, const uint8_t *target, int gapo, int gape, int xtra);
ksw_llrst_t ref_ll_i16_core(void *q, int tlen, const uint8_t *target, int gapo, int gape, int xtra);

int n_simd[3]; // calls that ran a CPU-specific loop, by score size; see KSW_LL_ENTER() in ksw2_ll_sse.c

static uint64_t seed = 0x9E3779B97F4A7C15ULL;

static int rnd(int n) // xorshift, so that a run can be repeated
{
	seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
	return (int)((seed >> 16 & 0x7fffffff) % n);
}

int main(int argc, char *argv[])
{
	static uint8_t qs[1024], ts[4096];
	int i, j, k, c, n = 100000, n_diff[3] = {0,0,0}, n_call[3] = {0,0,0}, n_2nd = 0, n_sat = 0;
	if (argc > 1) {
		char *end;
		long x = strtol(argv[1], &end, 10);
		if (end == argv[1] || *end != 0 || x <= 0 || x > INT_MAX) {
			fprintf(stderr, "ERROR: the number of cases must be an integer from 1 to %d, not '%s'\n", INT_MAX, argv[1]);
			return 2;
		}
		n = x;
	}
#if defined(__x86_64__)
	if (!__builtin_cpu_supports("avx2")) {
		printf("NOT TESTED: this CPU has no AVX2, so there is only the plain loop\n");
		return 0;
	}
#endif
	for (i = 0; i < n; ++i) {
		int ql = 1 + rnd(rnd(3)? 160 : rnd(2)? 40 : 600), tl = 1 + rnd(rnd(4)? 700 : 60), amb = rnd(3)? 0 : 5, div = rnd(25);
		int prod = rnd(2), sa = prod? 1 : 1 + rnd(5), sb = prod? 4 : rnd(12), copies = rnd(4), size = 1 + rnd(2), sn = -rnd(2), odd = rnd(50), big = rnd(20) == 0, high = rnd(20) == 0, simd = 1;
		int8_t mat[25];
		uint8_t *query, *target; // of the exact sizes, so that sanitizers find a read past the end
		void *a, *b;
		for (j = 0; j < 5; ++j)
			for (k = 0; k < 5; ++k)
				mat[j * 5 + k] = j == 4 || k == 4? sn : j == k? sa : -sb;
		if (odd == 0) mat[rnd(25)] = rnd(256) - 128;
		else if (odd <= 2) for (j = 0; j < 25; ++j) mat[j] = mat[j] < odd - 1? odd - 1 : mat[j]; // no negative score, or all positive
		for (j = 0; j < ql; ++j) qs[j] = rnd(100) < amb? 4 : rnd(4);
		if (rnd(10) == 0) for (j = 0; j < ql; ++j) qs[j] = rnd(8)? 0 : rnd(4); // low complexity, for many equal scores
		for (j = 0; j < tl; ++j) ts[j] = rnd(100) < amb? 4 : rnd(8)? rnd(4) : 0;
		for (c = 0; c < copies; ++c) { // put diverged pieces of the query in the target
			int q0 = rnd(ql), t0 = rnd(tl), len = 1 + rnd(ql);
			for (j = q0, k = t0; j < ql && k < tl && j < q0 + len; ++j) {
				int z = rnd(1000);
				if (z < div * 6) ts[k++] = rnd(4);
				else if (z < div * 7) k += rnd(12);
				else if (z < div * 8) j += rnd(12);
				else ts[k++] = qs[j];
			}
		}
#if defined(__x86_64__)
		size = 1; // there is only the plain 16-bit loop
#endif
		if (big) { // twice the gap extension exceeds 255: a long read with a short insertion and a high score before it
			size = 1, ql = 200 + rnd(120), tl = ql - 1 - rnd(6);
			for (j = 0; j < 25; ++j) mat[j] = j % 6 == 0 && j < 24? 1 : -4;
			for (j = 0; j < ql; ++j) qs[j] = rnd(4);
			for (j = 0; j < tl; ++j) ts[j] = qs[j < 150? j : j + ql - tl];
		}
		if (high && size == 2) { // a long read with few differences and a high match score, to reach 32767
			ql = 400 + rnd(200), tl = ql + rnd(200);
			for (j = 0; j < 25; ++j) mat[j] = j % 6 == 0 && j < 24? 127 : -4;
			for (j = 0; j < ql; ++j) qs[j] = rnd(4);
			for (j = 0; j < tl; ++j) ts[j] = j < ql && rnd(50)? qs[j] : rnd(4);
		}
#if !defined(__x86_64__)
		if (size == 1) // the 8-bit NEON loop needs a negative score
			for (j = simd = 0; j < 25; ++j) simd |= mat[j] < 0;
#endif
		query = (uint8_t*)malloc(ql), target = (uint8_t*)malloc(tl);
		memcpy(query, qs, ql); memcpy(target, ts, tl);
		a = ref_ll_qinit(0, size, ql, query, 5, mat);
		b = ksw_ll_qinit(0, size, ql, query, 5, mat);
		for (c = 0; c < 3; ++c) { // reuse the profile with other gap scores, as a zero open changes it
			static const int go[] = { 0, 1, 2, 3, 6, 12, 40, 255, 300 };
			int o = prod && c == 0? 6 : go[rnd(9)], e = prod && c == 0? 1 : rnd(20)? rnd(5) : rnd(256), xtra = 0, n0[3];
			ksw_llrst_t x, y;
			if (big) o = 1 + rnd(4), e = 128 + rnd(8);
			if (size == 2 && rnd(10) == 0) o = rnd(70000), e = 30000 + rnd(35536); // the sum may exceed 65535
			if (rnd(4)) xtra |= KSW_LL_SUBO | rnd(60);
			else if (rnd(2)) xtra |= KSW_LL_STOP | (1 + rnd(200));
			if (size == 1) simd = simd && (uint8_t)(o + e) > (uint8_t)e; // once a profile is used by the plain loop, it stays there
			else simd = (uint16_t)(o + e) > (uint16_t)e;
			memcpy(n0, n_simd, sizeof(n0));
			x = size == 1? ref_ll_u8_core(a, tl, target, o, e, xtra) : ref_ll_i16_core(a, tl, target, o, e, xtra);
			if (memcmp(n0, n_simd, sizeof(n0)) != 0) {
				printf("FAIL: case %d.%d: the reference is not the plain loop\n", i, c);
				return 1;
			}
			y = size == 1? ksw_ll_u8_core(b, tl, target, o, e, xtra) : ksw_ll_i16_core(b, tl, target, o, e, xtra);
			n0[size] += simd;
			if (memcmp(n0, n_simd, sizeof(n0)) != 0) {
				printf("FAIL: case %d.%d: size=%d o=%d e=%d should %srun the CPU-specific loop\n", i, c, size, o, e, simd? "" : "not ");
				return 1;
			}
			++n_call[size], n_2nd += x.score2 > 0, n_sat += x.score == (size == 1? 255 : 32767);
			if (x.score != y.score || x.te != y.te || x.qe != y.qe || x.score2 != y.score2 || x.te2 != y.te2)
				if (n_diff[size]++ < 3)
					printf("case %d.%d: size=%d qlen=%d tlen=%d o=%d e=%d xtra=%#x score,te,qe,score2,te2 %d,%d,%d,%d,%d vs %d,%d,%d,%d,%d\n", i, c, size, ql, tl, o, e, xtra,
						   x.score, x.te, x.qe, x.score2, x.te2, y.score, y.te, y.qe, y.score2, y.te2);
		}
		free(a); free(b); free(query); free(target);
	}
	printf("8-bit: %d of %d calls differ, %d with the CPU-specific loop; ", n_diff[1], n_call[1], n_simd[1]);
#if defined(__x86_64__)
	printf("16-bit: NOT TESTED, as there is only the plain loop on x86");
#else
	printf("16-bit: %d of %d differ, %d with the CPU-specific loop", n_diff[2], n_call[2], n_simd[2]);
#endif
	printf(" (%d calls with a 2nd score, %d saturated)\n", n_2nd, n_sat);
	return n_diff[1] || n_diff[2];
}
