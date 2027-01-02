#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>
#include <math.h>
#include "mbpriv.h"
#include "kalloc.h"
#include "ksw2.h"

static inline int mb_insert_dir(const mb_hit_t *h0, const mb_hit_t *h1, int64_t *dist)
{
	int64_t p0, p1;
	p0 = h0->rev? h0->te : h0->ts;
	p1 = h1->rev? h1->te : h1->ts;
	*dist = p0 > p1? p0 - p1 : p1 - p0;
	return ((int32_t)h0->rev << 1 | (int32_t)h1->rev) ^ (p0 < p1? 0 : 3);
}

/* ALT liftover-group (cross-group guard): true iff two hits are DISTINCT lifted groups --
 * both liftable, but sharing NO lifted sub-interval within lift_tol (different
 * primary contigs, opposite lifted strands, or all sub-placement pairs > lift_tol
 * apart -- i.e. real paralogs).  Used to STOP the chimeric demotion from
 * collapsing two distinct primary loci that merely overlap in query span.  A
 * breakpoint-spanning ALT hit that shares a sub-interval with its primary twin is
 * NOT distinct (same locus).  An UNLIFTABLE hit is NOT a protected distinct group:
 * it returns 0 here so it falls through to normal demotion (preserving baseline
 * behavior and not shielding spurious hits). */
/* As mb_distinct_lifted_group() but with b's placement precomputed, so a caller
 * that tests many `a` against a fixed `b` (the pair-chosen endpoint) does not
 * recompute mb_hit_place(b) on every iteration. */
static inline int mb_distinct_lifted_group_pb(const l2b_t *l2b, const mb_hit_t *a, const mb_place_t *pb, int lift_tol)
{
	mb_place_t pa = mb_hit_place(l2b, a);
	if (!pa.liftable || !pb->liftable) return 0;         /* unliftable -> NOT a protected distinct group */
	/* Distinct (protected) iff they do NOT co-locate: no shared lifted
	 * sub-interval (different pri_tid, opposite strand, or all sub-placements
	 * > lift_tol apart).  A breakpoint-spanning ALT hit that shares a
	 * sub-interval with its primary twin is NOT distinct (same locus -> may be
	 * demoted), while two genuine paralog loci stay protected. */
	return !mb_places_colocate(&pa, pb, lift_tol);
}

/* Liftover-group key of a hit: its group representative's id when the read has
 * an ALT hit (mb_reconcile_alt set `grp`), otherwise the hit itself. */
static inline int32_t mb_hit_grp(const mb_hit_t *h, int any_alt)
{
	return any_alt? h->grp : h->id;
}

/* Whether pair endpoint h (of a read with n_hit hits) is a placement other than
 * the one the read would be reported on unpaired, so that pairing it trades
 * the best unpaired placement for another locus.  Without an ALT hit that is
 * any non-self-parented hit, as in stock.  Under ALT liftover groups an ALT
 * twin of the read's top hit is secondary to it but is the same locus, so
 * compare groups: walk to the self-parented top hit and ask whether h belongs
 * to its group. */
static int mb_pe_other_locus(int32_t n_hit, const mb_hit_t *hit, const mb_hit_t *h)
{
	const mb_hit_t *t = h;
	int32_t i;
	if (h->id == h->parent) return 0;
	if (!mb_any_alt(n_hit, hit)) return 1;
	for (i = 0; t->parent != t->id && i < n_hit; ++i)
		t = &hit[t->parent];
	return t->grp != h->grp;
}

static inline double mb_pair_score(const mb_hit_t *h0, const mb_hit_t *h1, const mb_pestat_t pes[4], int32_t match_sc)
{
	const double MB_SQRT1_2 = 0.707106781186547524401;
	int32_t dir;
	int64_t dist;
	dir = mb_insert_dir(h0, h1, &dist);
	if (!pes[dir].failed && dist >= pes[dir].lo && dist <= pes[dir].hi) {
		double ns = (dist - pes[dir].avg) / pes[dir].std; // normalized score
		return h0->p->dp_max + h1->p->dp_max + .721 * log(2. * erfc(fabs(ns) * MB_SQRT1_2)) * match_sc; // .721 = 1/log(4)
	}
	return -1.0;
}

static const mb_hit_t *mb_select_unique_se(int32_t n_hit, const mb_hit_t *hit)
{
	int32_t j, n_pri = 0, mapq = 0, k = -1;
	for (j = 0; j < n_hit; ++j)
		if (hit[j].id == hit[j].parent) 
			++n_pri, mapq = hit[j].mapq, k = j;
	return n_pri == 1 && mapq >= 10? &hit[k] : 0;
}

static int32_t mb_hit_sum_score(void *km, int32_t n_hit, const mb_hit_t *hit)
{
	static const int32_t max_cnt_heap = 8;
	int32_t i, k, n_pri, sc, qe;
	uint64_t *a, aa[max_cnt_heap];
	for (i = 0, n_pri = sc = 0; i < n_hit; ++i) // precalculate size
		if (hit[i].id == hit[i].parent && hit[i].p)
			++n_pri, sc = hit[i].p->dp_max; // NB: requiring base alignment
	if (n_pri == 0) return 0;
	if (n_pri == 1) return sc;
	a = n_pri < max_cnt_heap? aa : Kmalloc(km, uint64_t, n_pri);
	for (i = k = 0; i < n_hit; ++i)
		if (hit[i].id == hit[i].parent && hit[i].p)
			a[k++] = (uint64_t)hit[i].qs << 32 | i;
	radix_sort_mb64(a, a + k);
	for (i = 0, sc = qe = 0; i < k; ++i) {
		const mb_hit_t *h = &hit[(uint32_t)a[i]];
		if (h->qe <= qe) continue;
		if (h->qs < qe)
			sc += (int32_t)((double)(h->qe - qe) / (h->qe - h->qs) * h->p->dp_max + .499);
		else sc += h->p->dp_max;
		qe = h->qe;
	}
	if (a != aa) kfree(km, a);
	return sc;
}

void mb_pestat(void *km, const mb_opt_t *opt, int32_t n_frag, const int32_t *seg_off, const int32_t *seg_cnt, const int32_t *n_hit, mb_hit_t *const *hit, mb_pestat_t pes[4])
{
	const int MIN_DIR_CNT = 20;
	const double MIN_DIR_RATIO = 0.05, OUTLIER_BOUND = 2.0, MAPPING_BOUND = 3.0, MAX_STDDEV = 4.0;
	int32_t i, d, max;
	struct { int32_t n, m; uint64_t *a; } is[4], *q;
	memset(is, 0, sizeof(is[0]) * 4);
	memset(pes, 0, sizeof(pes[0]) * 4);
	for (i = 0; i < n_frag; ++i) {
		const mb_hit_t *r[2];
		int32_t off, dir;
		int64_t dist;
		if (seg_cnt[i] != 2) continue;
		off = seg_off[i];
		r[0] = mb_select_unique_se(n_hit[off + 0], hit[off + 0]);
		r[1] = mb_select_unique_se(n_hit[off + 1], hit[off + 1]);
		if (r[0] == 0 || r[1] == 0) continue;
		if (r[0]->tid != r[1]->tid) continue; // not on the same contig
		dir = mb_insert_dir(r[0], r[1], &dist);
		if (dist < opt->max_pe_ins) {
			if (is[dir].n == is[dir].m)
				Kgrow(km, uint64_t, is[dir].a, is[dir].n, is[dir].m);
			is[dir].a[is[dir].n++] = dist;
		}
	}
	if (kom_verbose >= 3)
		fprintf(stderr, "[M::%s] # candidate unique pairs for (FF, FR, RF, RR): (%d, %d, %d, %d)\n", __func__, is[0].n, is[1].n, is[2].n, is[3].n);
	for (d = 0, max = 0; d < 4; ++d)
		max = max > is[d].n? max : is[d].n;
	for (d = 0; d < 4; ++d) {
		mb_pestat_t *r = &pes[d];
		q = &is[d];
		int p25, p50, p75, x, n_out_lo, n_out_hi;
		if (q->n < MIN_DIR_CNT || q->n < max * MIN_DIR_RATIO) {
			r->failed = 1;
			kfree(km, q->a);
			continue;
		}
		radix_sort_mb64(q->a, q->a + q->n);
		p25 = q->a[(int)(.25 * q->n + .499)];
		p50 = q->a[(int)(.50 * q->n + .499)];
		p75 = q->a[(int)(.75 * q->n + .499)];
		r->lo  = (int)(p25 - OUTLIER_BOUND * (p75 - p25) + .499);
		if (r->lo < 1) r->lo = 1;
		r->hi = (int)(p75 + OUTLIER_BOUND * (p75 - p25) + .499);
		for (i = x = 0, r->avg = 0; i < q->n; ++i)
			if (q->a[i] >= r->lo && q->a[i] <= r->hi)
				r->avg += q->a[i], ++x;
		r->avg /= x;
		for (i = 0, r->std = 0; i < q->n; ++i)
			if (q->a[i] >= r->lo && q->a[i] <= r->hi)
				r->std += (q->a[i] - r->avg) * (q->a[i] - r->avg);
		r->std = sqrt(r->std / x);
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s::%c%c] (25, 50, 75) percentile: (%d, %d, %d); mean and std.dev: (%.2f, %.2f)\n",
				__func__, "FR"[d>>1&1], "FR"[d&1], p25, p50, p75, r->avg, r->std);
		r->lo  = (int)(p25 - MAPPING_BOUND * (p75 - p25) + .499);
		r->hi = (int)(p75 + MAPPING_BOUND * (p75 - p25) + .499);
		if (r->lo  > r->avg - MAX_STDDEV * r->std) r->lo  = (int)(r->avg - MAX_STDDEV * r->std + .499);
		if (r->hi < r->avg + MAX_STDDEV * r->std) r->hi = (int)(r->avg + MAX_STDDEV * r->std + .499);
		if (r->lo < 1) r->lo = 1;
		for (i = n_out_lo = n_out_hi = 0; i < q->n; ++i) {
			if (q->a[i] < r->lo) ++n_out_lo;
			else if (q->a[i] > r->hi) ++n_out_hi;
		}
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s::%c%c] low and high boundaries for proper pairs: (%d, %d); %.2f/%.2f%% pairs are below/above the boundaries\n",
				__func__, "FR"[d>>1&1], "FR"[d&1], r->lo, r->hi, 100.0 * n_out_lo / q->n, 100.0 * n_out_hi / q->n);
		kfree(km, q->a);
	}
}

typedef struct {
	int32_t score, sub_sc, n_sub, n_pp;
	int32_t i[2];
} mb_pairaux_t;

static void mb_pair_hits(void *km, const mb_opt_t *opt, const l2b_t *l2b, int32_t n_hit[2], mb_hit_t *hit[2], const mb_pestat_t pes[4], mb_pairaux_t *ret)
{
	int32_t r, i, k, n_pa, y[4], n_pp = 0, m_pp = 0;
	mb128_t *pa, *pp = 0; // pp: proper pairs

	ret->i[0] = ret->i[1] = ret->score = ret->sub_sc = -1, ret->n_sub = ret->n_pp = 0;
	if (n_hit[0] == 0 || n_hit[1] == 0) return;
	pa = Kcalloc(km, mb128_t, n_hit[0] + n_hit[1]);
	for (r = n_pa = 0; r < 2; ++r) {
		for (i = 0; i < n_hit[r]; ++i) {
			mb128_t *p = &pa[n_pa++];
			mb_hit_t *h = &hit[r][i];
			h->proper_pair = 0;
			p->x = l2b->ctg[h->tid].off + (h->rev? h->te : h->ts);
			p->y = (uint64_t)i << 2 | (uint64_t)h->rev << 1 | r;
		}
	}
	radix_sort_mb128x_b5(pa, pa + n_pa);

	y[0] = y[1] = y[2] = y[3] = -1;
	for (i = 0; i < n_pa; ++i) {
		mb128_t *pi = &pa[i];
		mb_hit_t *hi = &hit[pi->y&1][pi->y>>2];
		for (r = 0; r < 2; ++r) {
			int which, dir = r << 1 | (pi->y>>1&1);
			if (pes[dir].failed) continue; // invalid orientation
			which = r << 1 | ((pi->y&1) ^ 1);
			if (y[which] < 0) continue; // no previous hit
			for (k = y[which]; k >= 0; --k) {
				mb128_t *pk = &pa[k], *q;
				mb_hit_t *hk = &hit[pk->y&1][pk->y>>2];
				int64_t dist;
				double s;
				if ((pk->y&3) != which) continue;
				if (hi->tid != hk->tid) break;
				dist = pi->x - pk->x;
				if (dist > pes[dir].hi) break;
				if (dist < pes[dir].lo) continue;
				hk->proper_pair = hi->proper_pair = 1; // paired
				s = mb_pair_score(hk, hi, pes, opt->a);
				if (s < 0.) s = 0.;
				if (n_pp == m_pp) Kgrow(km, mb128_t, pp, n_pp, m_pp);
				q = &pp[n_pp++];
				q->y = (pk->y&1) == 0? (uint64_t)(pk->y>>2) << 32 | (pi->y>>2) : (uint64_t)(pi->y>>2) << 32 | (pk->y>>2); // upper bits: index to read[0]
				q->x = (uint64_t)(s + .499) << 32 | (hk->hash ^ hi->hash);
			}
		}
		y[pi->y&3] = i;
	}

	/* ALT liftover groups: every physical pair was enumerated above, so an ALT
	 * endpoint whose mate exists only on the ALT contig still pairs.  Now keep
	 * one pair per (R1 group, R2 group): a primary pair and its ALT-twin pair
	 * are the same locus pair, and counting both would make the twin the
	 * second-best pair and collapse mapq_pe.  sub_sc then measures the gap to
	 * the second-best GROUP pair.  As in mb_reconcile_alt, the group pair is
	 * reported on its representatives (the primary-assembly copies) whatever
	 * the ALT pair scores, and scored by its best physical pair: the survivor
	 * is the pair with the most representative endpoints (then the higher
	 * score, then the hash), carrying the group pair's best score.  Between
	 * group pairs that tie on score, mb_pair_hits' choice falls to the low 32
	 * bits; their top two bits are replaced by the number of primary-assembly
	 * endpoints, so a tie is reported on the primary assembly before an ALT
	 * contig, as mb_reconcile_alt breaks single-end ties.  `grp` is
	 * set by the SE-path reconcile and, on rescued reads, by the post-rescue
	 * regroup before the second call here. */
	if (n_pp > 1 && (mb_any_alt(n_hit[0], hit[0]) || mb_any_alt(n_hit[1], hit[1]))) {
		int32_t a0 = mb_any_alt(n_hit[0], hit[0]), a1 = mb_any_alt(n_hit[1], hit[1]), n, best;
		uint64_t gsc = 0;   /* best pair score within the current group pair */
		mb128_t *g = Kmalloc(km, mb128_t, n_pp), *t = Kmalloc(km, mb128_t, n_pp);
		/* km == NULL (MB_F_NO_KALLOC) is libc malloc, which can fail.  Keeping
		 * every pair would count an ALT twin as the second-best pair, so this is
		 * fatal, as in mb_reconcile_alt(). */
		if (g == 0 || t == 0) mb_alt_oom(__func__);
		for (i = 0; i < n_pp; ++i) {
			const mb_hit_t *h0 = &hit[0][pp[i].y>>32], *h1 = &hit[1][(uint32_t)pp[i].y];
			g[i].x = (uint64_t)(uint32_t)mb_hit_grp(h0, a0) << 32 | (uint32_t)mb_hit_grp(h1, a1);
			g[i].y = (uint64_t)((h0->grp == h0->id || !a0) + (h1->grp == h1->id || !a1)) << 32 | (uint32_t)i;
		}
		radix_sort_mb128x(g, g + n_pp);
		for (i = n = 0, best = -1; i < n_pp; ++i) {
			int32_t c = (uint32_t)g[i].y;
			if (best < 0 || pp[c].x>>32 > gsc) gsc = pp[c].x>>32;
			/* order: representative endpoints, then pair score (and hash) */
			if (best < 0 || g[i].y>>32 > g[k].y>>32 || (g[i].y>>32 == g[k].y>>32 && pp[c].x > pp[best].x))
				best = c, k = i;
			if (i == n_pp - 1 || g[i+1].x != g[i].x) { /* end of this group pair */
				const mb_hit_t *e0 = &hit[0][pp[best].y>>32], *e1 = &hit[1][(uint32_t)pp[best].y];
				uint32_t n_pri = !e0->is_alt + !e1->is_alt;
				t[n] = pp[best], best = -1;
				t[n].x = gsc << 32 | (uint64_t)n_pri << 30 | (t[n].x & 0x3fffffffULL);
				++n;
			}
		}
		memcpy(pp, t, n * sizeof(mb128_t));
		kfree(km, t);
		n_pp = n;
		kfree(km, g);
	}
	ret->n_pp = n_pp;
	if (n_pp > 0) {
		uint64_t max = 0, max2 = 0;
		int32_t tmp = opt->a + opt->b > opt->q + opt->e? opt->a + opt->b : opt->q + opt->e;
		for (i = 0; i < n_pp; ++i) { // find max and max2
			mb128_t *q = &pp[i];
			if (q->x > max) max2 = max, max = q->x, ret->i[0] = q->y>>32, ret->i[1] = (uint32_t)q->y;
			else if (q->x > max2) max2 = q->x;
		}
		assert(ret->i[0] < n_hit[0] && ret->i[1] < n_hit[1]);
		ret->score = max>>32, ret->sub_sc = max2>>32;
		for (i = 0; i < n_pp; ++i)
			if (pp[i].x>>32 >= ret->score - tmp)
				ret->n_sub++;
	}
	kfree(km, pp);
	kfree(km, pa);
}

#define MB_RESCUE_K 7 // k-mer size in mate rescue; the cached query tables are only valid for this k

/**
 * A linear algorithm to find an ungapped alignment, from the k-mer hits on each diagonal
 *
 * @param qh      query k-mer table; built, with *n_kmer set, if *qh is 0, and reused otherwise
 * @param max_i   (out) the diagonal with the most hits, or -1 if there are none
 * @param n_good  (out) number of diagonals with more than half of the most hits
 * @param n_kmer  number of distinct k-mers on the query
 * @param dc      if not 0, tlen+qlen zeros; dc[i-p+qlen] is incremented for each hit between target end i and query end p,
 *                counting all the occurrences of a k-mer on the query while max_i, n_good and the return value use its last one
 * @param dc_ok   (out) whether dc[] is complete; 0 if dc is 0, qlen is too large, tseq has an ambiguous base, or it has more hits than bases, which may cost more to count than ksw_ll
 *
 * @return the most hits on a diagonal
 */
static int32_t mb_ungap(void *km, int32_t qlen, const uint8_t *qseq, int32_t tlen, const uint8_t *tseq, int32_t kmer, l2b_meth_t mt, int32_t *max_i, int32_t *n_good, int32_t *n_kmer, uint16_t **qh, uint16_t *dc, int32_t *dc_ok)
{
	static uint8_t c2t[4] = { 0, 3, 2, 3 };
	static uint8_t g2a[4] = { 0, 1, 0, 3 };
	int32_t i, l, p, n = 0, cap = 1 << kmer*2, mask = cap - 1;
	uint16_t *h, *a, x, max;
	*max_i = -1, *n_good = 0, *dc_ok = 0;
	if (qlen >= UINT16_MAX) return 0;
	a = Kcalloc(km, uint16_t, tlen); // no more than qlen hits on a diagonal
	if (*qh == 0) {
		h = *qh = Kcalloc(km, uint16_t, cap + qlen); // h[cap+i]: the previous end of the k-mer ending at i
		for (i = l = 0, x = 0, *n_kmer = 0; i < qlen; ++i) {
			if (qseq[i] < 4) {
				uint8_t c = mt == L2B_METH_C2T? c2t[qseq[i]] : mt == L2B_METH_G2A? g2a[qseq[i]] : qseq[i];
				x = (x << 2 | c) & mask;
				if (++l >= kmer) {
					if (h[x] == 0) ++*n_kmer; // n_kmer is the number of distinct k-mers on the query sequence
					h[cap + i] = h[x];
					h[x] = i;
				}
			} else x = 0, l = 0;
		}
	}
	h = *qh;
	for (i = l = 0, x = 0; i < tlen; ++i) {
		if (tseq[i] < 4) {
			uint8_t c = mt == L2B_METH_C2T? c2t[tseq[i]] : mt == L2B_METH_G2A? g2a[tseq[i]] : tseq[i];
			x = (x << 2 | c) & mask;
			if (++l >= kmer && (p = h[x]) > 0) {
				if (i >= p)
					++a[i - p]; // inspired by the Hough transform for line finding
				if (dc && n <= tlen)
					for (; p > 0; p = h[cap + p], ++n)
						++dc[i - p + qlen];
			}
		} else x = 0, l = 0, n = tlen + 1; // stop counting
	}
	*dc_ok = dc && n <= tlen;
	for (i = 0, max = 0; i < tlen; ++i) // a separate loop, as compilers can vectorize it
		max = max > a[i]? max : a[i];
	if (max > 0) {
		for (i = 0; a[i] != max; ++i) {}
		*max_i = i;
	}
	for (i = 0, l = 0; i < tlen; ++i)
		l += a[i] > max>>1;
	*n_good = l;
	kfree(km, a);
	return max;
}

static void mb_matesw_sc(const mb_opt_t *opt, l2b_meth_t mt, int8_t mat[25], int32_t *gapo, int32_t *gape)
{ // mate rescue scoring for ksw_ll, with the match score scaled to 1
	ksw_gen_nt4_mat(mat, 1, (opt->b + opt->a - 1) / opt->a, (opt->b_ts + opt->a - 1) / opt->a, (opt->b_ambi + opt->a - 1) / opt->a, (int)mt);
	*gapo = (opt->q + opt->a - 1) / opt->a, *gape = (opt->e + opt->a - 1) / opt->a;
}

// defined in align.c; not in mbpriv.h because that header does not include ksw2.h
void mb_align_pair(void *km, const mb_opt_t *opt, int qlen, const uint8_t *qseq, int tlen, const uint8_t *tseq, const int8_t *mat, int w, int end_bonus, int pen_clip, int zdrop, int ksw_flag, ksw_extz_t *ez);
// defined in align.c, shared with seed extension: whether a to-end extension ends at an insertion only the bonus pays for
int mb_end_ins_by_bonus(int n_cigar, const uint32_t *cigar, int step, const uint8_t *qseq, const uint8_t *tseq, int qi, int ti, const int8_t *mat, int q, int e, int q2, int e2);

static void mb_matesw_align(void *km, const mb_opt_t *opt, int32_t qlen, uint8_t *qseq, int32_t tlen, uint8_t *tseq, mb_hit_t *h, int32_t min_sc, l2b_meth_t mt, int32_t rev, ksw_extz_t *ez)
{
	int8_t mat[25];
	int32_t max_sc = qlen < tlen? qlen : tlen;
	int32_t b_mm = (opt->b + opt->a - 1) / opt->a;
	// -L names the read's 5'/3' ends; a reverse-strand mate is reverse-complemented, so its query end is the read's 5' end
	int32_t pen_clip_l = rev? opt->pen_clip3 : opt->pen_clip5;
	int32_t pen_clip_r = rev? opt->pen_clip5 : opt->pen_clip3;
	int32_t sz, xtra, gapo, gape, qs0;
	void *qp;
	ksw_llrst_t rst;

	memset(h, 0, sizeof(*h));
	if (max_sc >= 32767) return;
	mb_matesw_sc(opt, mt, mat, &gapo, &gape);
	sz = max_sc < 255 - b_mm? 1 : 2;
	qp = ksw_ll_qinit(km, sz, qlen, qseq, 5, mat);
	xtra = KSW_LL_SUBO | opt->min_len;
	if (sz == 1)
		rst = ksw_ll_u8_core(qp, tlen, tseq, gapo, gape, xtra);
	else
		rst = ksw_ll_i16_core(qp, tlen, tseq, gapo, gape, xtra);
	if (kom_dbg_flag & MB_DBG_ALN_PE) {
		int i;
		fprintf(stderr, "===> qlen=%d; tlen=%d; score=%d; qe=%d; te=%d <===\n", qlen, tlen, rst.score, rst.qe + 1, rst.te + 1);
		for (i = 0; i < qlen; ++i) fputc("ACGTN"[qseq[i]], stderr);
		fputc('\n', stderr);
		for (i = 0; i < tlen; ++i) fputc("ACGTN"[tseq[i]], stderr);
		fputc('\n', stderr);
	}
	kfree(km, qp);
	if (rst.score >= min_sc) { // min_sc is already divided by opt->a and at least opt->min_dp_max
		int32_t te = rst.te + 1, qe = rst.qe + 1, ksw_flag = KSW_EZ_EXTZ_ONLY|KSW_EZ_RIGHT|KSW_EZ_REV_CIGAR;
		mb_seq_rev(qe, qseq);
		mb_seq_rev(te, tseq);
		ksw_gen_nt4_mat(mat, opt->a, opt->b, opt->b_ts, opt->b_ambi, (int)mt);
		if (mt != L2B_METH_NONE) ksw_flag |= KSW_EZ_GENERIC_SC;
		ksw_extz2_sse(km, qe, qseq, te, tseq, 5, mat, opt->q, opt->e, opt->bw, opt->zdrop, opt->end_bonus + pen_clip_l, ksw_flag, ez); // the reverse extension decides the left end
		// -L must not buy an insertion at the read start (it would also be rewritten to a clip that AS still pays
		// for): then align as without -L. The sequences are reversed here, and cigar[0] is the op at the read start.
		if (pen_clip_l > 0 && ez->reach_end && mb_end_ins_by_bonus(ez->n_cigar, ez->cigar, 1, qseq, tseq, qe, ez->mqe_t + 1, mat, opt->q, opt->e, opt->q, opt->e))
			ksw_extz2_sse(km, qe, qseq, te, tseq, 5, mat, opt->q, opt->e, opt->bw, opt->zdrop, opt->end_bonus, ksw_flag, ez);
		mb_seq_rev(qe, qseq);
		mb_seq_rev(te, tseq);
		if (ez->n_cigar > 0 && ez->max >= opt->min_dp_max * opt->a) {
			mb_append_cigar(h, ez->n_cigar, ez->cigar);
			h->rescued = 1;
			h->qe = qe, h->te = te;
			h->ts = te - (ez->reach_end? ez->mqe_t + 1 : ez->max_t + 1);
			h->qs = qe - (ez->reach_end? qe : ez->max_q + 1);
			h->p->dp_max = h->p->dp_score = ez->max;
			// With -L, score the alignment as reported, as the extension path does. Without it, keep stock's AS: the local
			// best, even when end_bonus alone made the alignment reach the read end with a lower score.
			if (ez->reach_end && (pen_clip_l > 0 || pen_clip_r > 0))
				h->p->dp_score = ez->mqe;
			h->p->dp_max2 = (int32_t)((double)ez->max / rst.score * rst.score2 + .499);
			if (h->p->dp_max2 < 0) h->p->dp_max2 = 0;
			h->score = h->score0 = rst.score;
			h->subsc = rst.score2;
			/* The window's second peak is a competitor that never becomes a hit;
			 * keep a copy for mb_reconcile_alt(), which rebuilds subsc/dp_max2. */
			h->xsub_sc = h->subsc, h->xsub_dp = h->p->dp_max2;
			h->cnt = 0, h->as = -1;
			h->parent = MB_PARENT_UNSET;
			if (kom_dbg_flag & MB_DBG_ALN_PE) {
				int i;
				fprintf(stderr, "max=%d; ts=%ld; qs=%d; reach_end=%d; cigar=", ez->max, (long)h->ts, h->qs, ez->reach_end);
				for (i = 0; i < ez->n_cigar; ++i) fprintf(stderr, "%d%c", ez->cigar[i]>>4, MB_CIGAR_STR[ez->cigar[i]&0xf]);
				fputc('\n', stderr);
			}
			// -L on the right end: the local alignment above clips the right end with no end bonus at all. With -L set,
			// extend from the local end to the read end the way the seed path's right extension does (end_bonus + L,
			// with the seed path's gap model and Z-drop), so a right-side L > 0 also switches on end_bonus there. Only a
			// to-end result is taken, and never one ending in an insertion that only the bonus pays for. The rescue
			// score and sub-optimal score stay those of the local alignment, so -L cannot lose a mate rescue found.
			// dp_max and the identity (mlen/blen) that pairing and MAPQ read are recomputed by mb_update_extra()
			// below from the reported alignment, extended ends included, as after seed extension.
			if (pen_clip_r > 0 && qe < qlen && te < tlen) {
				int32_t flag_r = KSW_EZ_EXTZ_ONLY | (mt != L2B_METH_NONE? KSW_EZ_GENERIC_SC : 0);
				mb_align_pair(km, opt, qlen - qe, qseq + qe, tlen - te, tseq + te, mat, opt->bw, opt->end_bonus, pen_clip_r, opt->zdrop, flag_r, ez);
				if (ez->reach_end && ez->n_cigar > 0 && !mb_end_ins_by_bonus(ez->n_cigar, ez->cigar, -1, qseq + qe, tseq + te, qlen - qe, ez->mqe_t + 1, mat, opt->q, opt->e, opt->q2, opt->e2)) {
					mb_append_cigar(h, ez->n_cigar, ez->cigar);
					h->qe = qlen, h->te = te + ez->mqe_t + 1;
					h->p->dp_score += ez->mqe;
				}
			}
			qs0 = h->qs;
			mb_update_extra(km, h, &qseq[h->qs], &tseq[h->ts], mat, opt->q, opt->e, opt->flag, !mb_is_sr_mode(opt, qlen));
			// end_bonus alone can keep an insertion at the left end when gaps are cheap (e.g. -O4 -E1). mb_fix_cigar() has
			// just turned it into a clip, so with -L take its cost back out of AS.
			if (h->qs > qs0 && (pen_clip_l > 0 || pen_clip_r > 0))
				h->p->dp_score += opt->q + opt->e * (h->qs - qs0);
		}
	}
}

/* Fewest k-mer hits in an alignment scoring T or more under mb_matesw_sc(), or <= 0 for no bound. A full match has qlen-k+1 hits.
 * Per point of the d = qlen-T drop, a clip removes <= 1 hit, a mismatch k/(1+pen), a deletion <= (k-1)/(gapo+gape) and an insertion
 * <= max(k/(gapo+gape+1), 1/(1+gape)), the latter <= 1 as for a clip. Gaps total <= (d-gapo)/gape bp, the diagonal *span. */
static int32_t mb_rescue_min_hit(const mb_opt_t *opt, int32_t qlen, const uint8_t *qseq, int32_t T, int32_t k, int32_t *span)
{
	int8_t mat[25];
	int32_t i, pen, w, gapo, gape, d = qlen - T;
	for (i = 0; i < qlen; ++i)
		if (qseq[i] > 3) return 0;
	mb_matesw_sc(opt, L2B_METH_NONE, mat, &gapo, &gape);
	if (d < 0 || qlen >= UINT16_MAX || gapo < 0 || gape < 1 || gapo + gape > 255) return 0; // ksw_ll_u8_core() truncates gapo+gape to 8 bits
	pen = -mat[1] < -mat[2]? -mat[1] : -mat[2]; // A:C and A:G
	if (pen < 0) return 0;
	w = d;
	if (d * k / (1 + pen) > w) w = d * k / (1 + pen);
	if (d * (k - 1) / (gapo + gape) > w) w = d * (k - 1) / (gapo + gape);
	if (d * k / (gapo + gape + 1) > w) w = d * k / (gapo + gape + 1);
	*span = d > gapo? (d - gapo) / gape : 0;
	return qlen - (k - 1) - w;
}

static int32_t mb_rescue_hit_ok(int32_t n, const uint16_t *dc, int32_t min_hit, int32_t span)
{ // whether some span+1 adjacent diagonals in dc[0..n) hold min_hit k-mer hits or more
	int32_t i, s;
	for (i = s = 0; i < n && s < min_hit; ++i) {
		s += dc[i];
		if (i > span) s -= dc[i - span - 1];
	}
	return s >= min_hit;
}

typedef struct {
	int32_t n, m;
	mb_hit_t *a;
} mb_hit_v;

/* *rescored is set if a rescue raised the competitor scores of a hit already in
 * h1, which can happen without a hit being added. */
static const mb_hit_t *mb_matesw_core(void *km, const mb_opt_t *opt, const l2b_t *l2b, const mb_pestat_t pes[4], const mb_hit_t *h0, int32_t r0,
	int32_t len, uint8_t *seq[2], l2b_meth_t mt0, mb_hit_v *h1, int32_t min_sc, ksw_extz_t *ez, uint16_t *qh[2], int32_t n_kmer[2], int32_t *rescored)
{
	int32_t dir, skip[4], min_hit = 0, span = 0;
	int64_t pos5;
	const mb_hit_t *ret = 0;
	// find permitted orientation
	for (dir = 0; dir < 4; ++dir) skip[dir] = !!pes[dir].failed;
	if (skip[0] + skip[1] + skip[2] + skip[3] == 4) return 0; // no need to perform SW
	if (opt->min_dp_max > min_sc) min_sc = opt->min_dp_max; // the score threshold in mb_matesw_align()
	if (mt0 == L2B_METH_NONE && !(kom_dbg_flag & MB_DBG_ALN_PE)) // skip windows that can't reach the score; not with --dbg-aln-pe, which prints every alignment
		min_hit = mb_rescue_min_hit(opt, len, seq[0], min_sc, MB_RESCUE_K, &span);
	// perform SW
	pos5 = h0->rev? h0->te : h0->ts;
	for (dir = 0; dir < 4; ++dir) {
		int is_rev, is_larger;
		int64_t ts, te;
		if (skip[dir]) continue;
		is_rev = (dir>>1 != (dir&1)) ^ h0->rev; // whether to reverse complement the mate
		if (dir>>1 != (dir&1)) is_larger = dir>>1 ^ is_rev; // whether the mate has larger coordinate (FR or RF)
		else is_larger = dir>>1 ^ r0 ^ h0->rev; // FF or RR
		ts = (is_larger? pos5 + pes[dir].lo : pos5 - pes[dir].hi) - (!is_rev? 0 : len);
		te = (is_larger? pos5 + pes[dir].hi : pos5 - pes[dir].lo) + (!is_rev? len : 0);
		if (ts < 0) ts = 0;
		if (te > l2b->ctg[h0->tid].len) te = l2b->ctg[h0->tid].len;
		if (te - ts > len) {
			int64_t ts2 = ts, te2 = te;
			int32_t max_ug, max_i, n_good, dc_ok;
			uint16_t *dc = 0;
			uint8_t *ref;
			l2b_meth_t mt = mt0;
			mb_hit_t ht;
			ht.p = 0;
			ref = Kmalloc(km, uint8_t, te - ts);
			if (is_rev) mt = l2b_meth_rev(mt0);
			l2b_getseq(l2b, h0->tid, ts, te, ref);
			if (min_hit > 0) dc = Kcalloc(km, uint16_t, te - ts + len);
			max_ug = mb_ungap(km, len, seq[is_rev], te - ts, ref, MB_RESCUE_K, mt, &max_i, &n_good, &n_kmer[is_rev], &qh[is_rev], dc, &dc_ok);
			if (max_ug >= 10 && max_ug >= len>>1 && n_good == 1) {
				ts2 = ts + max_i - len / 2;
				te2 = ts2 + len * 2;
				if (ts2 < ts) ts2 = ts;
				if (te2 > te) te2 = te;
			}
			if ((max_ug >= 10 || max_ug >= n_kmer[is_rev] * 0.33) && (!dc_ok || mb_rescue_hit_ok(te - ts + len, dc, min_hit, span)))
				mb_matesw_align(km, opt, len, seq[is_rev], te2 - ts2, &ref[ts2 - ts], &ht, min_sc, mt, is_rev, ez);
			kfree(km, dc);
			if (ht.p) { // a good hit found
				ht.tid = h0->tid;
				/* Stamp is_alt from the contig: mb_matesw_align memset(h,0) cleared
				 * it, and a mate rescued onto an ALT contig must be visible to the
				 * liftover-group reconciliation (post-rescue regroup), else grouping is blind to
				 * exactly the reads mate rescue exists to recover.  Mirrors the stamp
				 * mb_gen_hit applies to seeded hits. */
				ht.is_alt = l2b->ctg[ht.tid].is_alt;
				ht.ts += ts2, ht.te += ts2;
				ht.rev = is_rev;
				if (is_rev) {
					int32_t qt = ht.qs;
					ht.qs = len - ht.qe;
					ht.qe = len - qt;
				}
				//fprintf(stderr, "X\t%s\tsc0=%d\tnew_sc=%d\tnew_ts=%ld\tn_cigar=%d\tcigar[0]=%d\n", l2b->ctg[ht.tid].name, h0->p->dp_max, ht.p->dp_max, (long)ht.ts, ht.p->n_cigar, ht.p->cigar[0]>>4);
				/* Skip a rescued hit that exactly duplicates one the seeder already
				 * found (same contig/strand/coords).  With ALT twins, a hit left
				 * unpaired (proper_pair == 0) can have a twin whose rescue lands
				 * exactly on a hit the seeder already found -- without this guard
				 * that yields two identical secondary SAM records.  An identical-coordinate
				 * duplicate carries no new information once its competitor scores
				 * are merged below (two windows can reach the same alignment but
				 * hold different second peaks), so dropping it would be safe
				 * on the non-ALT path too -- but "safe" is not "byte-identical", and
				 * the manifest promises byte-identity without a .alt.  The duplicate
				 * only arises from ALT twins, so gate
				 * on ALT being involved and leave the baseline path untouched.  If
				 * this is worth having generally it belongs upstream on its own. */
				if (mb_any_alt(h1->n, h1->a) || ht.is_alt) {
					int32_t e; mb_hit_t *dup = 0;
					for (e = 0; e < h1->n; ++e) {
						mb_hit_t *he = &h1->a[e];
						if (he->tid == ht.tid && he->rev == ht.rev &&
						    he->ts == ht.ts && he->te == ht.te &&
						    he->qs == ht.qs && he->qe == ht.qe) { dup = he; break; }
					}
					if (dup) {
						if (ht.xsub_sc > dup->xsub_sc) dup->xsub_sc = ht.xsub_sc, *rescored = 1;
						if (ht.xsub_dp > dup->xsub_dp) dup->xsub_dp = ht.xsub_dp, *rescored = 1;
						free(ht.p); kfree(km, ref);
						continue;
					}
				}
				if (h1->n == h1->m) kom_grow(mb_hit_t, h1->a, h1->n, h1->m);
				h1->a[h1->n++] = ht;
				ret = &h1->a[h1->n - 1];
			}
			kfree(km, ref);
		}
	}
	return ret;
}

/* Choose which hits of an ALT read are tried as mate-rescue anchors: at most
 * max_rescue of the unpaired hits near the best score, as without an ALT hit,
 * but the best one of each liftover group first.  The ALT twins of one locus are
 * kept outside the -N budget, so there can be more of them than max_rescue (HLA),
 * and in plain score order they would use up every attempt and leave a distinct
 * locus untried.  Twins fill the attempts that remain, since a mate may exist
 * only beside an ALT copy.  Sets pick[i] for each chosen hit; the count chosen
 * is the same as in score order. */
static void mb_rescue_pick_alt(const mb_opt_t *opt, int32_t n, const mb_hit_t *h, uint8_t *pick)
{
	int32_t i, k, m = 0, twin;
	for (twin = 0; twin < 2; ++twin) {
		for (i = 0; i < n && m < opt->max_rescue; ++i) {
			if (pick[i] || h[i].proper_pair || h[i].p->dp_max < h[0].p->dp_max - opt->pen_unpair * opt->a) continue;
			if (!twin) {
				for (k = 0; k < i; ++k)
					if (pick[k] && h[k].grp == h[i].grp) break;
				if (k < i) continue; /* its group already has an attempt */
			}
			pick[i] = 1, ++m;
		}
	}
}

/* Returns the number of hits added.  rescored[r] is set if a hit already in read
 * r's list had its competitor scores raised (only with an ALT hit). */
static int32_t mb_matesw(void *km, const mb_opt_t *opt, const l2b_t *l2b, int32_t n_hit[2], mb_hit_t *hit[2], const mb_pestat_t pes[4], const mb_pairaux_t *paux0,
	int32_t qlen[2], char *const qseq[2], int32_t is_meth, int32_t rescue_tie[2], int32_t rescored[2])
{
	int32_t i, r, n_add, n_res, max[2], max2[2], skip[2], min_sc[2], n_kmer[2][2], any_alt[2], max_g[2];
	mb_hit_v ha[2];
	ksw_extz_t ez;
	mb128_t *a;
	uint8_t *qs[2][2], *pick[2] = {0, 0};
	uint16_t *qh[2][2]; // k-mer tables of qs[][], built on demand; reusable as mt depends only on the mate and strand
	if (opt->max_rescue == 0) return 0;
	for (r = 0; r < 2; ++r) {
		if (!(any_alt[r] = mb_any_alt(n_hit[r], hit[r]))) continue;
		if ((pick[r] = Kcalloc(km, uint8_t, n_hit[r])) == 0) mb_alt_oom(__func__); /* km may be NULL (MB_F_NO_KALLOC) */
		mb_rescue_pick_alt(opt, n_hit[r], hit[r], pick[r]);
	}
	// precalculate the number of rescue candidates
	for (r = 0, n_res = 0; r < 2; ++r) {
		const mb_hit_t *h0 = hit[r];
		int32_t m, n = n_hit[r];
		for (i = 0, m = 0; i < n && m < opt->max_rescue; ++i)
			if (pick[r]? pick[r][i] : h0[i].proper_pair == 0 && h0[i].p->dp_max >= h0[0].p->dp_max - opt->pen_unpair * opt->a)
				++m;
		n_res += m;
	}
	if (n_res == 0) {
		kfree(km, pick[0]); kfree(km, pick[1]);
		return 0;
	}
	// collect rescue candidates; MUST match the loop above
	a = Kcalloc(km, mb128_t, n_res);
	for (r = 0, n_res = 0; r < 2; ++r) {
		const mb_hit_t *h0 = hit[r];
		int32_t m, n = n_hit[r];
		for (i = 0, m = 0; i < n && m < opt->max_rescue; ++i) {
			if (pick[r]? pick[r][i] : h0[i].proper_pair == 0 && h0[i].p->dp_max >= h0[0].p->dp_max - opt->pen_unpair * opt->a) {
				mb128_t *p = &a[n_res++];
				p->x = (uint64_t)h0[i].p->dp_max << 32 | h0[i].hash;
				p->y = i << 1 | r;
				++m;
			}
		}
	}
	radix_sort_mb128x(a, a + n_res);
	kfree(km, pick[0]); kfree(km, pick[1]);

	// prepare sequences for alignment
	qs[0][0] = Kcalloc(km, uint8_t, (qlen[0] + qlen[1]) * 2);
	qs[0][1] = qs[0][0] + qlen[0];
	qs[1][0] = qs[0][1] + qlen[0];
	qs[1][1] = qs[1][0] + qlen[1];
	for (r = 0; r < 2; ++r) {
		ha[r].n = ha[r].m = n_hit[r];
		ha[r].a = hit[r];
		for (i = 0; i < qlen[r]; ++i) {
			int32_t c = kom_nt4_table[(uint8_t)qseq[r][i]];
			qs[r][0][i] = c;
			qs[r][1][qlen[r] - 1 - i] = c < 4? 3 - c : 4;
		}
	}
	min_sc[0] = mb_hit_sum_score(km, n_hit[0], hit[0]) / opt->a - opt->pen_unpair;
	min_sc[1] = mb_hit_sum_score(km, n_hit[1], hit[1]) / opt->a - opt->pen_unpair;

	// do alignment
	max[0] = paux0->score, max2[0] = paux0->sub_sc, skip[0] = 0;
	max[1] = paux0->score, max2[1] = paux0->sub_sc, skip[1] = 0;
	/* ALT liftover groups: a primary anchor and its ALT twin rescue the same
	 * mate at the same locus pair, so two equal rescues from ONE group are not a
	 * tie.  Track the group of the anchor behind max[r] (the best existing pair's
	 * endpoint to start with) and do not let a rescue from that same group count
	 * as the second-best.  Without an ALT hit every anchor is its own group and
	 * this is inert. */
	for (r = 0; r < 2; ++r)
		max_g[r] = any_alt[r] && paux0->n_pp > 0? mb_hit_grp(&hit[r][paux0->i[r]], 1) : -1;
	memset(&ez, 0, sizeof(ez));
	ez.m_cigar = 16;
	ez.cigar = Kmalloc(km, uint32_t, ez.m_cigar);
	memset(qh, 0, sizeof(qh));
	memset(n_kmer, 0, sizeof(n_kmer));
	for (i = n_res - 1; i >= 0; --i) {
		int32_t sc, r = a[i].y&1, j = a[i].y>>1;
		const mb_hit_t *h0 = &ha[r].a[j], *h1;
		l2b_meth_t mt = !is_meth? L2B_METH_NONE : r == 0? L2B_METH_G2A : L2B_METH_C2T; // rescuing mate: r=0 rescues R2(G2A), r=1 rescues R1(C2T)
		if (skip[r]) continue;
		h1 = mb_matesw_core(km, opt, l2b, pes, h0, r, qlen[!r], qs[!r], mt, &ha[!r], min_sc[!r], &ez, qh[!r], n_kmer[!r], &rescored[!r]);
		if (h1) { // rescue successful
			int32_t g = any_alt[r]? mb_hit_grp(h0, 1) : -1;
			sc = mb_pair_score(h0, h1, pes, opt->a);
			if (sc > max[r]) max2[r] = max[r], max[r] = sc, max_g[r] = g;
			else if (sc == max[r] && g >= 0 && g == max_g[r]) {} // same group as the best: not a competitor
			else if (sc > max2[r]) max2[r] = sc;
			if (max[r] == max2[r]) skip[r] = 1;
		}
	}

	for (r = 0; r < 4; ++r) kfree(km, qh[r>>1][r&1]);
	kfree(km, ez.cigar);
	kfree(km, qs[0][0]);
	kfree(km, a);
	/* Surface the rescue-tie signal: skip[r] is set iff, while using read r's copies
	 * as rescue anchors, two equal-scoring rescued pairs were found from distinct
	 * liftover groups -- i.e. the mate fits EQUALLY beside >=2 of r's loci.  mb_pair
	 * uses this to recognise a coin-flip pair (see the MAPQ damp below). */
	rescue_tie[0] = skip[0], rescue_tie[1] = skip[1];
	n_add = (ha[0].n - n_hit[0]) + (ha[1].n - n_hit[1]);
	for (r = 0; r < 2; ++r)
		n_hit[r] = ha[r].n, hit[r] = ha[r].a;
	return n_add;
}

void mb_pair(void *km, const mb_opt_t *opt, const l2b_t *l2b, int32_t n_hit[2], mb_hit_t *hit[2], const mb_pestat_t pes[4], int32_t qlen[2], char *const qseq[2])
{
	const int32_t pe_bonus = 4;
	int32_t r, i, dp_max_se[2], score_se, dp_max_se2[2], score_se2, do_matesw, is_meth = !!(opt->flag & MB_F_METH), reset_sam_pri = 1;
	mb_pairaux_t paux;
	int32_t seed_ratio[2], min_seed_ratio;
	int32_t rescored[2] = {0, 0}; /* per-read: mate rescue raised the competitor scores of an existing hit, whether or not it added one */
	int32_t rescue_tie[2] = {0, 0}; /* per-read: set when mate rescue found >=2 equal pairs from this read's anchors */

	if (n_hit[0] == 0 && n_hit[1] == 0) return;
	seed_ratio[0] = n_hit[0] > 0? hit[0][0].seed_ratio : 255;
	seed_ratio[1] = n_hit[1] > 0? hit[1][0].seed_ratio : 255;
	min_seed_ratio = seed_ratio[0] < seed_ratio[1]? seed_ratio[0] : seed_ratio[1];
	mb_pair_hits(km, opt, l2b, n_hit, hit, pes, &paux);
	do_matesw = paux.n_pp > 0 && paux.score == paux.sub_sc? 0 : 1; // skip mate rescue if we see two equally best pairs
	if (do_matesw && opt->max_rescue > 0) {
		int32_t sub_diff = opt->a + opt->b > opt->q + opt->e? opt->a + opt->b : opt->q + opt->e;
		int32_t n_add = mb_matesw(km, opt, l2b, n_hit, hit, pes, &paux, qlen, qseq, is_meth, rescue_tie, rescored);
		if (n_add > 0 || rescored[0] || rescored[1]) {
			for (r = 0; r < 2; ++r) {
				if (n_add == 0 && !rescored[r]) continue; /* nothing changed for this read */
				for (i = 0; i < n_hit[r]; ++i) {
					mb_hit_t *h = &hit[r][i];
					if (!h->rescued)
						h->n_sub = h->subsc = h->p->dp_max2 = 0;
				}
				mb_hit_sort(km, &n_hit[r], hit[r]);
				mb_set_parent(km, opt->mask_level, opt->mask_len, n_hit[r], hit[r], sub_diff, 0);
				/* post-rescue regroup (ALT liftover-group): mate rescue zeroed the suboptimal
				 * fields (:481) and mb_set_parent re-derived `parent` with no group
				 * knowledge, wiping the SE-path reconciliation for THIS read.  Re-
				 * impose liftover groups before mb_set_mapq consumes the group-scoped
				 * subsc/dp_max2/n_sub, and before the second mb_pair_hits so the
				 * group-pair de-duplication sees the correct grp.  Only runs on rescued reads (this block is
				 * rescue-conditional); the no-rescue majority keeps the SE reconcile. */
				if (mb_any_alt(n_hit[r], hit[r]))
					mb_reconcile_alt(km, l2b, n_hit[r], hit[r], sub_diff, opt->lift_tol);
				mb_set_mapq(km, qlen[r], n_hit[r], hit[r], opt->min_chain_score, opt->a, mb_is_sr_mode(opt, qlen[r]), opt->max_sr_len);
			}
			mb_pair_hits(km, opt, l2b, n_hit, hit, pes, &paux); // pair again if new hits rescued
		}
	}
	if (paux.n_pp == 0) goto end_pairing; // skip the rest if there are no properly paired hits

	for (r = 0; r < 2; ++r) {
		int32_t best = -1;
		for (dp_max_se[r] = dp_max_se2[r] = 0, i = 0; i < n_hit[r]; ++i) {
			if (dp_max_se[r] < hit[r][i].p->dp_max)
				dp_max_se2[r] = dp_max_se[r], dp_max_se[r] = hit[r][i].p->dp_max, best = i;
			else if (dp_max_se2[r] < hit[r][i].p->dp_max)
				dp_max_se2[r] = hit[r][i].p->dp_max;
		}
		/* ALT liftover groups: an ALT twin of the best hit is the same locus,
		 * not a second-best single-end placement, so take the second-best score
		 * from the other groups only (each scored by its best member).  Without
		 * an ALT hit every hit is its own group and this is skipped. */
		if (best >= 0 && mb_any_alt(n_hit[r], hit[r])) {
			for (dp_max_se2[r] = 0, i = 0; i < n_hit[r]; ++i)
				if (hit[r][i].grp != hit[r][best].grp && dp_max_se2[r] < hit[r][i].p->dp_max)
					dp_max_se2[r] = hit[r][i].p->dp_max;
		}
	}
	score_se = dp_max_se[0] + dp_max_se[1];
	score_se2 = dp_max_se2[0] + dp_max_se2[1];

	mb_sync_high_cov(n_hit[0], hit[0]);
	mb_sync_high_cov(n_hit[1], hit[1]);
	for (r = 0; r < 2; ++r) // clear 0x2 as these will be re-evaluated and set in the following
		for (i = 0; i < n_hit[r]; ++i)
			hit[r][i].proper_pair = 0;
	mb_hit_t *h[2];
	h[0] = &hit[0][paux.i[0]];
	h[1] = &hit[1][paux.i[1]];
	/* A chosen endpoint can be a non-representative group member -- an ALT twin
	 * whose mate exists only on the ALT contig, or a competing placement that
	 * mb_reconcile_alt classified as secondary.  The re-rooting below promotes
	 * it to primary as it does any secondary endpoint. */
	if (paux.score >= score_se - opt->pen_unpair * opt->a) { // choose the paired hits
		int32_t mapq_pe, score2 = paux.sub_sc, diff;
		double identity;
		assert(n_hit[0] > 0 && n_hit[1] > 0);
		identity = (double)(h[0]->mlen + h[1]->mlen) / (h[0]->blen + h[1]->blen);
		/* Pairing away from the best unpaired placement puts that placement up
		 * as the alternative; an ALT twin of it is the same locus and does not. */
		if ((mb_pe_other_locus(n_hit[0], hit[0], h[0]) || mb_pe_other_locus(n_hit[1], hit[1], h[1])) && score2 < score_se - opt->pen_unpair * opt->a)
			score2 = score_se - opt->pen_unpair * opt->a;
		diff = paux.score - score2;
		if (diff > paux.score + pe_bonus * opt->a - score_se2) // inspired by dragmap
			diff = paux.score + pe_bonus * opt->a - score_se2;
		mapq_pe = (int)(6.02 * identity * identity * diff / opt->a - 4.343 * log(paux.n_sub + 1) + .499);
		if (mapq_pe < 0) mapq_pe = 0;
		mapq_pe = (int)(mapq_pe * (1. - .5 * (h[0]->frac_high / 255. + h[1]->frac_high / 255.)) + .499);
		if (min_seed_ratio < 50) mapq_pe *= (double)min_seed_ratio * min_seed_ratio / 2500.0;
		/* Coin-flip damp.  A proper pair is a coin-flip -- arbitrary among several
		 * equivalent placements -- when ALL of:
		 *   (a) one endpoint was placed ONLY by mate rescue (the other anchored it),
		 *   (b) mate rescue found >=2 equal-scoring pairs from the anchor's copies
		 *       (rescue_tie: the mate fits >=2 of them equally), and
		 *   (c) the anchor end really has >=2 co-optimal liftover groups (a member of
		 *       each scores within one match score of its best).
		 * The surviving single pair is then an arbitrary pick of one tied copy, so the
		 * high pair-based mapq overstates confidence -- damp it to ~0 (bwa-mem stays
		 * cautious here too).  Conditions (a)+(b) keep this off genuine recoveries,
		 * where the mate fits exactly one copy.  Reuses already-computed fields.
		 *
		 * Gated on an ALT hit actually being present.  This block used to carry an
		 * ARGUMENT that it was a no-op without a .alt rather than a check, and the
		 * argument was wrong: two genuine paralogs both surviving as representatives
		 * with dp_max within opt->a, plus a rescue tie, satisfies (a)-(c) with no ALT
		 * anywhere.  Measured on 100k HG002 WGS pairs against an index with no .alt,
		 * the SAM differed from stock.  The chrM fixture is too small to reach here,
		 * so the distribution's byte-identity gate passed throughout. */
		{	int rr;
			for (rr = 0; rr < 2; ++rr) {
				int32_t j, n_coopt = 0;
				if (!mb_any_alt(n_hit[rr], hit[rr])) continue;
				if (!h[!rr]->rescued || h[rr]->rescued || !rescue_tie[rr]) continue;
				/* count distinct liftover groups with a co-optimal member: a
				 * primary hit and its ALT twin are one copy, not two */
				for (j = 0; j < n_hit[rr]; ++j) {
					const mb_hit_t *hj = &hit[rr][j];
					int32_t k;
					if (!hj->p || hj->p->dp_max < dp_max_se[rr] - opt->a) continue;
					for (k = 0; k < j; ++k) {
						const mb_hit_t *hk = &hit[rr][k];
						if (hk->p && hk->p->dp_max >= dp_max_se[rr] - opt->a && hk->grp == hj->grp) break;
					}
					if (k == j) ++n_coopt;
				}
				if (n_coopt >= 2) { mapq_pe = 0; break; }
			}
		}
		if (mapq_pe > 60) mapq_pe = 60;
		if (mapq_pe <= 0 && paux.score > score2) mapq_pe = 1;
		for (r = 0; r < 2; ++r) {
			/* Under ALT liftover groups a read whose hits are all one locus -- a
			 * hit and its ALT copies -- counts as having one hit. */
			int32_t one_locus = n_hit[r] == 1;
			if (!one_locus && mb_any_alt(n_hit[r], hit[r])) {
				for (i = 0; i < n_hit[r] && hit[r][i].grp == h[r]->grp; ++i) {}
				one_locus = i == n_hit[r];
			}
			if (one_locus) // if this read only has one hit, take max(mapq_se,mapq_pe)
				h[r]->mapq = h[r]->mapq > mapq_pe? h[r]->mapq : mapq_pe;
			else // if this read has multiple hits, cap mapq and penalize if mapq_se is small
				h[r]->mapq = h[r]->mapq > mapq_pe? mapq_pe : (int32_t)(.2 * h[r]->mapq + .8 * mapq_pe + .499);
			if (h[r]->id != h[r]->parent) { // then lift the paired hit to primary and update parent
				mb_hit_t *p = &hit[r][h[r]->parent];
				/* Under ALT liftover groups the endpoint can sit two levels down: an
				 * ALT member whose group representative is itself a competing
				 * placement, secondary to the read's top hit.  Re-root at the top
				 * (without ALT, mb_set_parent parents only to self-parented hits,
				 * so this loop never runs). */
				for (i = 0; p->parent != p->id && i < n_hit[r]; ++i)
					p = &hit[r][p->parent];
				for (i = 0; i < n_hit[r]; ++i)
					if (hit[r][i].parent == p->id)
						hit[r][i].parent = h[r]->id;
				h[r]->parent = h[r]->id; // already set above unless h[r] was two levels down
				p->mapq = 0;
			}
			/* cross-group guard gate (ALT liftover-group): only consult lifted placement when
			 * this mate actually has ALT hits, so a reference with no .alt loaded is
			 * byte-identical (mb_any_alt is false => no behavior change). */
			int r_any_alt = mb_any_alt(n_hit[r], hit[r]);
			/* q == h[r] is invariant across the loop, so lift its placement once
			 * rather than recomputing it (a CIGAR walk + lift searches) per hit. */
			mb_place_t pq;
			if (r_any_alt) pq = mb_hit_place(l2b, h[r]);
			for (i = 0; i < n_hit[r]; ++i) { // handle other chimeric hits
				const mb_hit_t *q = h[r];
				mb_hit_t *p = &hit[r][i];
				if (q != p && p->id == p->parent) { // p is a chimeric hit that is not h[r]
					int32_t j, ol = p->qe <= q->qs || p->qs >= q->qe? 0 : (p->qe < q->qe? p->qe : q->qe) - (p->qs > q->qs? p->qs : q->qs);
					/* cross-group guard (ALT liftover-group): the demotion below collapses `p`
					 * under the pair-hit `q` by QUERY overlap alone.  When `p` and `q`
					 * are co-located copies (same lifted group) the demotion is
					 * correct -- the ALT twin SHOULD become secondary.  But when they
					 * are DIFFERENT lifted groups (distinct primary loci / paralogs)
					 * the demotion would wrongly merge two genuine competing loci and
					 * inflate MAPQ, undoing the Task-4 paralog guard for PE.  Skip the
					 * demotion across distinct groups.  Gated on r_any_alt so the
					 * no-.alt baseline is unchanged.
					 *
					 * A hit the guard spares stays top-level, but it is not the pair
					 * endpoint and did not form the pair, so it must not get 0x2.
					 * Only a hit the overlap test would demote counts as spared: a
					 * query-disjoint split segment keeps 0x2, as in stock.  The mark
					 * borrows proper_pair, which the "clear 0x2" loop above left 0
					 * on every hit, until the flag pass below. */
					if (r_any_alt && mb_distinct_lifted_group_pb(l2b, p, &pq, opt->lift_tol)) {
						if (ol > opt->mask_level * (p->qe - p->qs)) p->proper_pair = 1;
						continue;
					}
					if (ol > opt->mask_level * (p->qe - p->qs)) { // if p overlaps with h[r] a lot, make it a secondary hit
						for (j = 0; j < n_hit[r]; ++j) // FIXME: quadratic time complexity, but almost never an issue on real data
							if (hit[r][j].parent == p->id)
								hit[r][j].parent = q->id;
						p->mapq = 0;
					}
				}
			}
			for (i = 0; i < n_hit[r]; ++i) {
				mb_hit_t *p = &hit[r][i];
				int32_t spared = p->proper_pair;
				p->sam_pri = p->proper_pair = 0;
				if (p->id == p->parent && !spared)
					p->proper_pair = 1;
			}
			h[r]->sam_pri = 1;
		}
		if (opt->flag & MB_F_PRIMARY5) {
			int32_t pri[2];
			/* -1: this block asks what the 5-prime rule alone would pick, so the
			 * pair-chosen endpoint must not override it or the test below is vacuous. */
			pri[0] = mb_set_sam_pri(n_hit[0], hit[0], 1);
			pri[1] = mb_set_sam_pri(n_hit[1], hit[1], 1);
			if (&hit[0][pri[0]] != h[0] || &hit[1][pri[1]] != h[1]) // if sam_pri is changed, clear flag 0x2
				for (r = 0; r < 2; ++r)
					for (i = 0; i < n_hit[r]; ++i)
						hit[r][i].proper_pair = 0;
		}
		reset_sam_pri = 0;
	} else { // choose the unpaired hits
		int32_t diff = score_se - opt->pen_unpair * opt->a - paux.score;
		int32_t mapq_pe = 6 * diff / opt->a;
		for (r = 0; r < 2; ++r)
			for (i = 0; i < n_hit[r]; ++i)
				hit[r][i].mapq = hit[r][i].mapq < mapq_pe? hit[r][i].mapq : mapq_pe;
	}
end_pairing:
	if (reset_sam_pri) {
		mb_set_sam_pri_alt(n_hit[0], hit[0], !!(opt->flag & MB_F_PRIMARY5));
		mb_set_sam_pri_alt(n_hit[1], hit[1], !!(opt->flag & MB_F_PRIMARY5));
	}
}
