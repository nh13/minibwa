/* Run ksw_extd2_sse() on random extension and gap-fill calls with an exact maximum, and print a checksum of every
 * result. The kernel must give the same results however it finds the maximum and on every CPU, so test-exact.sh
 * compares the checksum with one recorded from a kernel that tracked the position of the maximum on every
 * anti-diagonal. Half of the calls use minibwa's default scores; a few have a negative gap extension. The largest
 * Z-drop makes zdrop + l * e in ksw_apply_zdrop() overflow on purpose: the kernel must treat such calls as before, so
 * a fix to that sum changes the checksum. Extensions are repeated with KSW_EZ_EXTZ_BOUND, which may stop
 * them earlier but must not change what the callers of an extension read. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "ksw2.h"
#include "mbpriv.h"

void mb_align_pair(void *km, const mb_opt_t *opt, int qlen, const uint8_t *qseq, int tlen, const uint8_t *tseq, const int8_t *mat, int w, int end_bonus, int pen_clip, int zdrop, int ksw_flag, ksw_extz_t *ez);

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

static int same_ext(const ksw_extz_t *a, const ksw_extz_t *b) // what an extension's caller reads
{
	return a->max == b->max && a->max_q == b->max_q && a->max_t == b->max_t && a->reach_end == b->reach_end
		&& (!a->reach_end || (a->mqe == b->mqe && a->mqe_t == b->mqe_t))
		&& a->n_cigar == b->n_cigar && (a->n_cigar == 0 || memcmp(a->cigar, b->cigar, a->n_cigar * 4) == 0);
}

static int n_bad = 0;

static int diff_bound(const char *what, int ql, const uint8_t *qs, int tl, const uint8_t *ts, const int8_t *mat, int q, int e, int q2, int e2, int w, int zdrop, int eb, int flag)
{ // run an extension without and with KSW_EZ_EXTZ_BOUND; return whether the flag stopped it earlier
	static ksw_extz_t z, y;
	int i, early;
	ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, q, e, q2, e2, w, zdrop, eb, flag, &z);
	ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, q, e, q2, e2, w, zdrop, eb, flag|KSW_EZ_EXTZ_BOUND, &y);
	early = y.score != z.score || y.mte != z.mte || y.zdropped != z.zdropped; // fields that only a full run completes
	if (same_ext(&z, &y) || n_bad++ >= 5) return early;
	printf("FAIL: KSW_EZ_EXTZ_BOUND changed a result (%s): flag=0x%x a=%d b=%d q=%d,%d e=%d,%d w=%d zdrop=%d end_bonus=%d\n", what, flag, mat[0], -mat[1], q, q2, e, e2, w, zdrop, eb);
	for (i = 0, printf("  query  "); i < ql; ++i) putchar("ACGTN"[qs[i]]);
	for (i = 0, printf("\n  target "); i < tl; ++i) putchar("ACGTN"[ts[i]]);
	printf("\n  max %d, was %d; max_q %d, was %d; max_t %d, was %d; reach_end %d, was %d; mqe %d, was %d; mqe_t %d, was %d; n_cigar %d, was %d\n", (int)y.max, (int)z.max,
		y.max_q, z.max_q, y.max_t, z.max_t, y.reach_end, z.reach_end, y.mqe, z.mqe, y.mqe_t, z.mqe_t, y.n_cigar, z.n_cigar);
	return early;
}

static int check_edges(void) // calls whose best path runs along the edge of the band or of the matrix, which random reads rarely give
{
	uint8_t a[256], b[256];
	int8_t mat[25];
	int i, j, n_early = 0;
	for (i = 0; i < 2000000; ++i) { // very short ones, some with larger scores
		int ql = 1 + rnd(8), tl = 1 + rnd(8), sa = rnd(8)? 2 : 1 + rnd(20), q2 = 23 + rnd(sa == 2? 1 : 30);
		ksw_gen_nt4_mat(mat, sa, 8, 0, 0, 0);
		for (j = 0; j < ql; ++j) a[j] = rnd(4);
		for (j = 0; j < tl; ++j) b[j] = rnd(4);
		n_early += diff_bound("short", ql, a, tl, b, mat, 12, 2, q2, 1, 2 + rnd(11), -1, rnd(40), KSW_EZ_EXTZ_ONLY);
	}
	ksw_gen_nt4_mat(mat, 2, 8, 0, 0, 0);
	for (i = 0; i < 300000; ++i) { // one sequence has extra bases at its start, often as many as the band allows
		int w = 2 + rnd(60), gap = rnd(2)? w : 1 + rnd(w), len = 1 + rnd(60), la = gap + len, lb = len + rnd(8), ins = rnd(2);
		for (j = 0; j < lb; ++j) b[j] = 1 + rnd(3);
		for (j = 0; j < gap; ++j) a[j] = rnd(4)? 0 : b[j % lb];
		for (j = 0; j < len; ++j) a[gap + j] = b[j];
		n_early += diff_bound(ins? "insertion" : "deletion", ins? la : lb, ins? a : b, ins? lb : la, ins? b : a, mat, 12, 2, 23, 1, w, rnd(2)? -1 : 160, rnd(3) * 10, KSW_EZ_EXTZ_ONLY);
	}
	{ // scores so large that the kernel's 8-bit differences wrap: the flag must do nothing
		static const char nt[] = "ACGT", s[] = "GATAGTATTTTGTTCTCCGTTTAGAGCTAAAGTTCACGTTTTCCGATCAG";
		for (j = 0; s[j]; ++j) a[j] = strchr(nt, s[j]) - nt;
		b[0] = 2;
		ksw_gen_nt4_mat(mat, 60, 25, 0, 0, 0);
		diff_bound("large scores", j, a, 1, b, mat, 59, 6, 63, 6, 156, -1, -1, KSW_EZ_EXTZ_ONLY);
	}
	return n_early;
}

static void check_answer(const char *what, int ql, const uint8_t *qs, int tl, const uint8_t *ts, int a, int b, int q, int e, int q2, int e2, int w, int flag, int max, int max_t, int mqe, int mte, int score)
{ // the values are those of the kernel in lh3/minibwa, which keeps every score in 32 bits
	static ksw_extz_t z;
	int8_t mat[25];
	ksw_gen_nt4_mat(mat, a, b, 0, 0, 0);
	ksw_extd2_sse(0, ql, qs, tl, ts, 5, mat, q, e, q2, e2, w, -1, -1, flag, &z);
	if ((int)z.max == max && z.max_t == max_t && z.mqe == mqe && z.mte == mte && z.score == score) return;
	++n_bad;
	printf("FAIL: %s: max %d, want %d; max_t %d, want %d; mqe %d, want %d; mte %d, want %d; score %d, want %d\n", what, (int)z.max, max, z.max_t, max_t, z.mqe, mqe, z.mte, mte, z.score, score);
}

static void check_large(void) // scores and lengths around the limits of 16 bits, which the calls above never reach
{
	static uint8_t a[16384], c[16384], s[16384], x[16384]; // a: all A; c: all C; s: random; x: s with 60 mismatches in a row
	int8_t mat[25];
	int i, w;
	memset(c, 1, sizeof(c));
	ksw_gen_nt4_mat(mat, 2, 8, 0, 0, 0);
	for (i = 0; i < 16384; ++i) s[i] = rnd(4), x[i] = i >= 300 && i < 360? 3 - s[i] : s[i];
	check_answer("just above 32767 at the end", 656, a, 656, a, 50, 8, 6, 2, 20, 1, 50, 0, 32800, 655, 32800, 32800, 32800);
	check_answer("far above 32767", 700, a, 700, a, 50, 8, 6, 2, 20, 1, 50, 0, 35000, 699, 35000, 35000, 35000);
	check_answer("exactly 32768", 16384, s, 16384, s, 2, 8, 12, 2, 23, 1, 100, 0, 32768, 16383, 32768, 32768, 32768);
	check_answer("far below -32768", 4000, a, 4000, c, 1, 20, 20, 10, 40, 8, 50, 0, 0, -1, -65344, -65352, -65752);
	check_answer("a long insertion", 2000, a, 20, a, 2, 8, 10, 20, 20, 19, -1, 0, 40, 19, -37600, 40, -37600);
	check_answer("a long deletion", 20, a, 2000, a, 2, 8, 10, 20, 20, 19, -1, 0, 40, 19, 40, -37600, -37600);
	diff_bound("long", 9000, x, 9000, s, mat, 12, 2, 23, 1, 100, -1, 10, KSW_EZ_EXTZ_ONLY);
	// The early stop, with matches left worth more than 32767: a run of A against C, so long that only cells near the main
	// diagonal can still raise the maximum. Those at the edges of the band, which the bound always reads one at a time, would
	// hide a mistake in the others. The width decides how the cells are grouped.
	ksw_gen_nt4_mat(mat, 20, 40, 0, 0, 0);
	memcpy(x, s, 3150), memset(&x[500], 0, 900), memset(&s[500], 1, 900);
	for (w = 96; w < 112; ++w)
		diff_bound("large scores left", 3150, x, 3150, s, mat, 20, 20, 20, 20, w, -1, 0, KSW_EZ_EXTZ_ONLY);
}

static int check_caller(void) // mb_align_pair() has to pass the flag; return the number of its extensions that stopped earlier
{
	ksw_extz_t z, y;
	mb_opt_t opt;
	uint8_t qs[200], ts[200];
	int8_t mat[25];
	int i, j, n = 0;
	memset(&z, 0, sizeof(z)), memset(&y, 0, sizeof(y));
	mb_opt_init(&opt);
	ksw_gen_nt4_mat(mat, opt.a, opt.b, 0, 0, 0);
	for (i = 0; i < 1000; ++i) {
		for (j = 0; j < 200; ++j) ts[j] = rnd(4), qs[j] = j < 100? ts[j] : rnd(4);
		ksw_extd2_sse(0, 200, qs, 200, ts, 5, mat, opt.q, opt.e, opt.q2, opt.e2, 100, opt.zdrop * opt.a, 10, KSW_EZ_EXTZ_ONLY, &z);
		mb_align_pair(0, &opt, 200, qs, 200, ts, mat, 100, 10, 0, opt.zdrop, KSW_EZ_EXTZ_ONLY, &y);
		if (!same_ext(&z, &y) && n_bad++ < 5) printf("FAIL: mb_align_pair() differs from ksw_extd2_sse(): max %d and %d\n", (int)y.max, (int)z.max);
		n += y.score != z.score || y.mte != z.mte || y.zdropped != z.zdropped;
	}
	free(z.cigar); free(y.cigar);
	return n;
}

int main(int argc, char *argv[])
{
	static const int band[] = { 1, 2, 3, 7, 16, 33, 100, 150, 500, 751, -1 }, drop[] = { -1, 0, 20, 100, 160, 480, 800, 2147483600 };
	static const int bonus[] = { -1, 0, 10, 60 };
	static const int flags[] = { 0, KSW_EZ_EXTZ_ONLY, KSW_EZ_EXTZ_ONLY|KSW_EZ_RIGHT|KSW_EZ_REV_CIGAR, KSW_EZ_EXTZ_ONLY|KSW_EZ_SCORE_ONLY,
								 KSW_EZ_GENERIC_SC, KSW_EZ_GENERIC_SC|KSW_EZ_EXTZ_ONLY };
	static uint8_t qs[8192], ts[1024];
	int i, j, k, n = argc > 1? atoi(argv[1]) : 100000, n_drop = 0, n_end = 0, n_early = 0, n_edge, n_caller;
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
		if (flag & KSW_EZ_EXTZ_ONLY) n_early += diff_bound("random", ql, qs, tl, ts, mat, q, e, q2, e2, w, zdrop, eb, flag);
	}
	n_edge = check_edges(), n_caller = check_caller(), check_large(); // after the calls above, so that the checksum does not depend on them
	if (n_early < n / 20 || n_edge < 1000) ++n_bad, printf("FAIL: KSW_EZ_EXTZ_BOUND stopped only %d and %d calls earlier\n", n_early, n_edge);
	if (n_caller == 0) ++n_bad, printf("FAIL: mb_align_pair() does not use KSW_EZ_EXTZ_BOUND\n");
	free(z.cigar);
	printf("%016llx %d calls, %d Z-dropped, %d reached the end; KSW_EZ_EXTZ_BOUND stopped %d earlier, %d at edges, %d in mb_align_pair()\n", (unsigned long long)sum, n, n_drop, n_end, n_early, n_edge, n_caller);
	return n_bad > 0;
}
