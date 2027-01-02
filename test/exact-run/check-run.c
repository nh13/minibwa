// Compare mb_update_extra(), which scores a run of exact matches at once, with a plain loop over the bases.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mbpriv.h"

static uint64_t seed = 11;

static uint32_t rnd(uint32_t n) // xorshift, so every platform makes the same cases
{
	seed ^= seed << 13, seed ^= seed >> 7, seed ^= seed << 17;
	return (seed >> 11) % n;
}

int main(void)
{
	enum { MAX_OP = 7 };
	int c, i, j, k, n_bad = 0, n_long = 0, n_gap = 0;
	for (c = 0; c < 200000; ++c) {
		int rate = 2 + rnd(60), kind = rnd(4), log_gap = rnd(4) == 0, n_op = rnd(2)? 1 : 1 + 2 * (1 + rnd(3));
		int match = kind == 2? 0 : kind == 3? -1 : 1 + rnd(3), max_len = c % 4 == 0? 400 : 40, gapo = 6, gape = 1 + rnd(2);
		int run = 0, n_ambi = 0, n_diff = 0, blen = 0, qlen = 0, tlen = 0, qoff, toff, score;
		double s = 0, max = 0;
		uint32_t cigar[MAX_OP];
		int8_t mat[25];
		uint8_t *q, *t;
		mb_hit_t r;
		for (i = 0; i < 5; ++i)
			for (j = 0; j < 5; ++j)
				mat[i * 5 + j] = i > 3 || j > 3? -1 : i == j? match : -(int)(1 + rnd(6));
		if (kind == 1) mat[6 * rnd(4)] = match + 1; // unequal match scores: no shortcut
		for (k = 0; k < n_op; ++k) { // matches with a gap between them
			int op = k % 2 == 0? MB_CIGAR_MATCH : rnd(2)? MB_CIGAR_INS : MB_CIGAR_DEL, len = 1 + rnd(k % 2? 12 : max_len);
			cigar[k] = (uint32_t)len << 4 | op;
			if (op != MB_CIGAR_DEL) qlen += len;
			if (op != MB_CIGAR_INS) tlen += len;
		}
		q = (uint8_t*)malloc(qlen), t = (uint8_t*)malloc(tlen); // of the exact size, for memory checkers
		for (i = 0; i < tlen; ++i) t[i] = rnd(rate * 4) == 0? 4 : rnd(4);
		for (k = qoff = toff = 0; k < n_op; ++k) {
			int op = cigar[k] & 0xf, len = cigar[k] >> 4;
			for (i = 0; op != MB_CIGAR_DEL && i < len; ++i) {
				uint8_t *x = &q[qoff + i];
				*x = op == MB_CIGAR_INS? rnd(4) : t[toff + i]; // N against N is also covered
				if (rnd(rate) == 0) *x = rnd(5);
			}
			if (op != MB_CIGAR_DEL) qoff += len;
			if (op != MB_CIGAR_INS) toff += len;
		}
		memset(&r, 0, sizeof(r));
		r.p = (mb_extra_t*)calloc(1, sizeof(mb_extra_t) + sizeof(cigar));
		r.p->n_cigar = n_op, memcpy(r.p->cigar, cigar, n_op * 4);
		r.qe = qlen, r.te = tlen;
		mb_update_extra(0, &r, q, t, mat, gapo, gape, 0, log_gap);
		// the plain loop; it follows the new CIGAR, because mb_update_extra() may move or merge gaps
		for (k = 0, qoff = r.qs, toff = r.ts; k < (int)r.p->n_cigar; ++k) {
			int op = r.p->cigar[k] & 0xf, len = r.p->cigar[k] >> 4;
			n_gap += op != MB_CIGAR_MATCH, blen += len;
			if (op != MB_CIGAR_MATCH) s -= log_gap? gapo + (double)gape * mb_log2(1.0 + len) : gapo + gape;
			for (i = 0; i < len; ++i) {
				int cq = op == MB_CIGAR_DEL? 0 : q[qoff++], ct = op == MB_CIGAR_INS? 0 : t[toff++];
				n_ambi += cq > 3 || ct > 3;
				if (op != MB_CIGAR_MATCH) { n_diff += cq < 4 && ct < 4; continue; }
				n_diff += cq < 4 && ct < 4 && cq != ct;
				run = cq == ct && cq < 4? run + 1 : 0;
				if (run == 17) ++n_long;
				s += mat[ct * 5 + cq];
				if (s < 0) s = 0;
				if (s > max) max = s;
			}
			if (s < 0) s = 0;
			if (op != MB_CIGAR_MATCH) run = 0;
		}
		score = (int)(max + .499);
		if (r.p->dp_max != score || r.p->dp_max0 != score || r.blen != blen - n_ambi || r.mlen != blen - n_ambi - n_diff || r.p->n_ambi != n_ambi) {
			if (n_bad++ < 5)
				printf("case %d, %d bases: score %d and %d (want %d), blen %d (%d), mlen %d (%d), n_ambi %d (%d)\n", c, qlen, r.p->dp_max, r.p->dp_max0, score, r.blen, blen - n_ambi, r.mlen, blen - n_ambi - n_diff, (int)r.p->n_ambi, n_ambi);
		}
		free(r.p); free(q); free(t);
	}
	if (n_long < 1000 || n_gap < 1000) ++n_bad, printf("too few long runs or gaps\n");
	printf("%s: %d of %d cases differ; %d runs of 17+ matches, %d gaps\n", n_bad? "FAIL" : "ok", n_bad, c, n_long, n_gap);
	return n_bad != 0;
}
