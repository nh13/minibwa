// Check the k-mer counts of mate rescue against plain loops, and that no window that could reach the score is skipped.
#include <stdio.h>
#include "../../pe.c"

static uint64_t seed = 5;

static uint32_t rnd(uint32_t n) // xorshift, so every platform makes the same cases
{
	seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
	return (seed >> 11) % n;
}

static int sw(int m, const uint8_t *q, int n, const uint8_t *t, const int8_t *mat, int o, int e) // best local score with affine gaps
{
	static int H[512], E[512];
	int i, j, best = 0;
	memset(H, 0, sizeof(H));
	for (j = 0; j <= m; ++j) E[j] = -1000000;
	for (i = 0; i < n; ++i) {
		int F = -1000000, diag = 0;
		for (j = 1; j <= m; ++j) {
			int h = diag + mat[t[i] * 5 + q[j-1]];
			E[j] = H[j] - o - e > E[j] - e? H[j] - o - e : E[j] - e; // H[j] is still that of the row above
			F = H[j-1] - o - e > F - e? H[j-1] - o - e : F - e;
			diag = H[j];
			if (h < E[j]) h = E[j];
			if (h < F) h = F;
			H[j] = h > 0? h : 0;
			if (best < H[j]) best = H[j];
		}
	}
	return best;
}

int main(void)
{
	enum { K = MB_RESCUE_K };
	int c, i, j, d, n_bad = 0, n_skip = 0, n_reach = 0, n_off = 0, n_many = 0;
	for (c = 0; c < 20000; ++c) {
		int qlen = rnd(20)? 30 + rnd(130) : 300 + rnd(200), tlen = qlen + 1 + rnd(200), per = rnd(3)? 0 : 1 + rnd(60), // a tandem repeat of this period
			 n_edit = rnd(10), amb = rnd(12) == 0, n = 0, l = 0, best_i = -1, n_good = 0, n_kmer = 0;
		int32_t max_i, good, kmer = 0, dc_ok, max, max_i2, good2, dc_ok2, max2, best = 0, want_n = 0, T, span = 0, min_hit, gapo, gape, score;
		uint8_t *q = (uint8_t*)malloc(qlen), *t = (uint8_t*)malloc(tlen);
		uint16_t *qh = 0, *dc = (uint16_t*)calloc(tlen + qlen, 2);
		int *want = (int*)calloc(tlen + qlen, sizeof(int)), *last = (int*)calloc(tlen, sizeof(int));
		int8_t mat[25];
		mb_opt_t opt;
		mb_opt_init(&opt);
		if (rnd(2)) opt.b = 2 + rnd(12), opt.b_ts = 2 + rnd(opt.b - 1), opt.q = 2 + rnd(16), opt.e = 1 + rnd(4);
		for (i = 0; i < tlen; ++i) t[i] = per && i >= per && rnd(40)? t[i - per] : rnd(4);
		// the query is a stretch of the target with n_edit mismatches and gaps
		for (i = rnd(tlen - qlen); n < qlen; ) {
			if (rnd(qlen) < (uint32_t)n_edit) {
				int kind = rnd(4);
				if (kind == 0) i += 1 + rnd(4);
				else if (kind == 1) q[n++] = rnd(4);
				else q[n++] = rnd(4), ++i;
			} else if (i < tlen) q[n++] = t[i++];
			else q[n++] = rnd(4);
		}
		if (amb) { if (rnd(2)) q[rnd(qlen)] = 4; else t[rnd(tlen)] = 4; }
		// k-mer hits by plain loops
		for (i = 0; i < tlen; ++i)
			for (j = l = 0; j < qlen; ++j) {
				for (d = 0; d < K && i >= d && j >= d && t[i - d] == q[j - d] && t[i - d] < 4; ++d) {}
				if (d == K && j > 0) ++want[i - j + qlen], ++want_n, l = j;
				if (j == qlen - 1 && l > 0 && i >= l) ++last[i - l];
			}
		for (i = K - 1; i < qlen; ++i) { // distinct k-mers
			for (d = 0; d < K && q[i - d] < 4; ++d) {}
			for (j = K - 1; d == K && j < i; ++j)
				if (memcmp(&q[j - K + 1], &q[i - K + 1], K) == 0) d = 0;
			n_kmer += d == K;
		}
		for (i = 0; i < tlen; ++i) if (last[i] > best) best = last[i], best_i = i;
		for (i = 0; i < tlen; ++i) n_good += last[i] > best >> 1;
		max = mb_ungap(0, qlen, q, tlen, t, K, L2B_METH_NONE, &max_i, &good, &kmer, &qh, dc, &dc_ok);
		if (max != best || max_i != best_i || good != n_good || kmer != n_kmer) ++n_bad, printf("case %d: max %d (want %d) at %d (%d), %d good (%d), %d k-mers (%d)\n", c, max, best, max_i, best_i, good, n_good, kmer, n_kmer);
		max2 = mb_ungap(0, qlen, q, tlen, t, K, L2B_METH_NONE, &max_i2, &good2, &kmer, &qh, 0, &dc_ok2); // with the table from above, and without counts
		if (max2 != max || max_i2 != max_i || good2 != good || kmer != n_kmer || dc_ok2) ++n_bad, printf("case %d: different with the same query table\n", c);
		for (i = 0; i < tlen && t[i] < 4; ++i) {}
		if (dc_ok != (i == tlen && want_n <= tlen)) ++n_bad, printf("case %d: dc_ok=%d with %d hits\n", c, dc_ok, want_n);
		n_off += !dc_ok, n_many += want_n > tlen;
		for (i = 0; dc_ok && i < tlen + qlen; ++i)
			if (dc[i] != want[i]) { ++n_bad; printf("case %d: %d hits on diagonal %d; want %d\n", c, dc[i], i - qlen, want[i]); break; }
		// the bound: ask for scores from 3 below to 12 above that of the best alignment
		mb_matesw_sc(&opt, L2B_METH_NONE, mat, &gapo, &gape);
		score = sw(qlen, q, tlen, t, mat, gapo, gape);
		for (T = score - 3; T <= score + 12; ++T) {
			min_hit = mb_rescue_min_hit(&opt, qlen, q, T, K, &span);
			if (min_hit > 0 && dc_ok && !mb_rescue_hit_ok(tlen + qlen, dc, min_hit, span)) {
				++n_skip;
				if (T <= score) ++n_bad, printf("case %d: skipped at %d, but the score is %d\n", c, T, score);
			} else if (T <= score && min_hit > 0 && dc_ok) ++n_reach;
		}
		free(q); free(t); free(qh); free(dc); free(want); free(last);
	}
	if (n_skip < 1000 || n_reach < 1000 || n_off < 100 || n_many < 100)
		++n_bad, printf("too few cases of a kind: %d skips, %d kept that reach the score, %d without counts, %d of them for too many hits\n", n_skip, n_reach, n_off, n_many);
	printf("%s: %d problems in %d cases; %d skips, %d windows kept that reach the score, %d without counts\n", n_bad? "FAIL" : "ok", n_bad, c, n_skip, n_reach, n_off);
	return n_bad != 0;
}
