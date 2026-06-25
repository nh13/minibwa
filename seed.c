#include <string.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include "mbpriv.h"
#include "kalloc.h"
#include "ksort.h"
#ifdef MB_HAVE_B2
#include "b2idx.h"
#endif

#define key_sai0(a) ((a).x[0])
// key_sai0 is an SA/BWT coordinate, < 2^40 by mb_idx_len_ok(); 5 bytes suffice.
KRADIX_SORT_INIT(mb_sai0, mb_sai_t, key_sai0, 5)

#define key_sais(a) ((a).size)
KRADIX_SORT_INIT(mb_sais, mb_sai_t, key_sais, 8)

#define key_saii(a) ((a).info)
KRADIX_SORT_INIT(mb_saii, mb_sai_t, key_saii, 8)

#define key_anchor(a) ((a).tpos)
// key_anchor is a doubled-strand reference coordinate (< 2*tot_len), < 2^40 by mb_idx_len_ok(); 5 bytes suffice.
KRADIX_SORT_INIT(mb_anchor, mb_anchor_t, key_anchor, 5)

/***********
 * Seeding *
 ***********/

void mb_seed_intv(void *km, const mb_idx_t *idx, int32_t len, const uint8_t *seq, int32_t min_len, int32_t max_sub_occ, int32_t min_sub_occ, mb_sai_v *v)
{
	const mb_bwt_t *bwt = idx->bwt;
	int64_t x = 0, i, n_a0;
	mb_sai_t p;

	if (idx->b2) { // the b2 backend has no scalar SMEM; route through the batch path with n=1
		int32_t len1 = len;
		const uint8_t *seq1 = seq;
		mb_seed_intv_batch(km, idx, 1, &len1, (uint8_t *const*)&seq1, min_len, max_sub_occ, min_sub_occ, v);
		return;
	}
	v->n = 0;
	do { // pass 1: standard SMEMs
		x = mb_bwt_smem(bwt, len, seq, x, min_len, 1, &p);
		if (p.size > 0) {
			Kgrow(km, mb_sai_t, v->a, v->n, v->m);
			v->a[v->n++] = p;
		}
	} while (x < len);

	n_a0 = v->n;
	for (i = 0; i < n_a0; ++i) { // pass 2: sub-SMEMs
		int32_t sub_min_len;
		uint32_t st = v->a[i].info>>32, en = (uint32_t)v->a[i].info;
		if (en - st < min_len * 2 || v->a[i].size > max_sub_occ || v->a[i].size < min_sub_occ)
			continue;
		x = st;
		sub_min_len = (en - st) / 2 > min_len? (en - st) / 2 : min_len;
		do { // if two SMEMs have large overlaps, we may find the same sub intervals in both. A rare case not worth optimizing
			x = mb_bwt_smem(bwt, en, seq, x, sub_min_len, v->a[i].size + 1, &p);
			if (p.size > v->a[i].size) {
				Kgrow(km, mb_sai_t, v->a, v->n, v->m);
				v->a[v->n++] = p;
			}
		} while (x < en);
	}
}

typedef struct { // pending jobs of mb_seed_intv_batch()
	void *km;
	int32_t min_len, max_sub_occ, min_sub_occ;
	size_t i, n, m;
	mb_smem_entry_t *a;
} seed_jobs_t;

static int seed_feed(void *data, mb_smem_entry_t *s, int fin)
{
	seed_jobs_t *f = (seed_jobs_t*)data;
	size_t j;
	if (fin && s->min_occ == 1) { // the first pass of a read has finished; queue its sub-SMEMs
		for (j = 0; j < s->v->n; ++j) {
			mb_smem_entry_t *t;
			uint32_t st = s->v->a[j].info>>32, en = (uint32_t)s->v->a[j].info;
			if (en - st < f->min_len * 2 || s->v->a[j].size > f->max_sub_occ || s->v->a[j].size < f->min_sub_occ)
				continue;
			Kgrow(f->km, mb_smem_entry_t, f->a, f->n, f->m);
			t = &f->a[f->n++];
			t->min_len = (en - st) / 2 > f->min_len? (en - st) / 2 : f->min_len;
			t->min_occ = s->v->a[j].size + 1;
			assert(t->min_occ > 1); // min_occ == 1 marks a first pass
			t->st = st, t->en = en;
			t->q = s->q, t->v = s->v;
		}
	}
	if (f->i == f->n) { f->i = f->n = 0; return 0; }
	*s = f->a[f->i++];
	return 1;
}

/* Run the batch SMEM loop on the native or the b2 cp_occ index, depending on
 * which one this mb_idx_t carries. Without MB_HAVE_B2 nothing sets idx->b2. */
static inline void seed_smem_feed(void *km, const mb_idx_t *idx, const uint64_t *pac, int32_t n, mb_smem_entry_t *a, mb_smem_feed_f feed, void *data)
{
#ifdef MB_HAVE_B2
	if (idx->b2) {
		mb_b2_smem_feed(km, idx->b2, n, a, feed, data);
		return;
	}
#endif
	mb_bwt_smem_feed(km, idx->bwt, pac, n, a, feed, data);
}

void mb_seed_intv_batch(void *km, const mb_idx_t *idx, int32_t n_seq, const int32_t *len, uint8_t *const* seq, int32_t min_len, int32_t max_sub_occ, int32_t min_sub_occ, mb_sai_v *v)
{ // identical to mb_seed_intv() except that the order of intervals is often different and x[1] may carry MB_SA_KNOWN
	const int max_batch_size = 50;
	mb_smem_entry_t *s;
	seed_jobs_t f;
	const uint64_t *pac;
	int32_t i;

	// queue first passes; seed_feed() queues the sub-SMEMs of a read when its first pass finishes
	f.km = km, f.min_len = min_len, f.max_sub_occ = max_sub_occ, f.min_sub_occ = min_sub_occ;
	f.i = 0, f.n = f.m = n_seq;
	f.a = Kcalloc(km, mb_smem_entry_t, n_seq);
	for (i = 0; i < n_seq; ++i) {
		mb_smem_entry_t *t = &f.a[i];
		v[i].n = 0;
		t->min_len = min_len;
		t->min_occ = 1;
		t->st = 0, t->en = len[i];
		t->q = seq[i];
		t->v = &v[i];
	}
	s = Kcalloc(km, mb_smem_entry_t, max_batch_size);
	pac = !idx->b2 && !idx->is_meth && idx->bwt->sa && idx->bwt->seq_len == idx->l2b->tot_len * 2? idx->l2b->pac : 0; // the BWT text is pac and its reverse complement, but not in the methylation index; without an SA (raw2bwt) there is no text position to walk to, and on cp_occ idx->bwt is NULL
	seed_smem_feed(km, idx, pac, max_batch_size, s, seed_feed, &f);
	kfree(km, f.a);
	kfree(km, s);
}

/*****************************
 * Seed/anchor deduplication *
 *****************************/

static void mb_seed_sort_dedup(mb_sai_v *u)
{
	int64_t i, i0, j;
	if (u->n <= 1) return;
	// sort by ::{x[0],size,info}
	radix_sort_mb_sai0(u->a, u->a + u->n); // sort by ::x[0]
	for (i = 1, i0 = 0; i <= u->n; ++i) {
		if (i == u->n || u->a[i].x[0] != u->a[i0].x[0]) {
			if (i - i0 > 1) {
				int64_t k, k0, n1 = i - i0;
				mb_sai_t *a1 = &u->a[i0];
				radix_sort_mb_sais(&u->a[i0], &u->a[i]); // sort by ::size
				kom_reverse(mb_sai_t, n1, a1);
				for (k = i0 + 1, k0 = i0; k <= i; ++k) {
					if (k == i || u->a[k0].size != u->a[k].size) {
						if (k - k0 > 1)
							radix_sort_mb_saii(&u->a[k0], &u->a[k]); // sort by ::info
						k0 = k;
					}
				}
			}
			i0 = i;
		}
	}
	// dedup
	for (i = 1, j = 0; i < u->n; ++i)
		if (!(u->a[i].x[0] == u->a[j].x[0] && u->a[i].size == u->a[j].size && u->a[i].info == u->a[j].info))
			u->a[++j] = u->a[i];
	u->n = j + 1;
}

/* Remove duplicated anchors. The two-round seeding algorithm may lead an
 * anchor precisely contained in a longer anchor. This routine filters out the
 * shorter anchor. This wouldn't happen to minimap2. */
static void mb_anchor_dedup(mb_anchor_v *v) // NB: assuming sorted by tpos
{
	const int max_back = 100; // to avoid quadratic behavior in the worst case
	int64_t i, j, k;
	for (i = 1; i < v->n; ++i) {
		mb_anchor_t *ai = &v->a[i];
		int64_t tsj, tsi = ai->tpos + 1 - ai->len;
		int32_t qsj, qsi = ai->qpos + 1 - ai->len;
		for (j = i - 1, k = 0; j >= 0 && k < max_back; --j, ++k) {
			mb_anchor_t *aj = &v->a[j];
			if (aj->sid != ai->sid) break;
			if (aj->tpos < tsi) break;
			tsj = aj->tpos + 1 - aj->len;
			qsj = aj->qpos + 1 - aj->len;
			if (tsj >= tsi) { // then j is contained in i
				if (tsj - tsi == qsj - qsi) aj->flt = 1;
			} else if (ai->tpos == aj->tpos) { // then i is contained in j
				if (ai->qpos == aj->qpos) ai->flt = 1;
			}
		}
	}
	for (i = j = 0; i < v->n; ++i)
		if (!v->a[i].flt) v->a[j++] = v->a[i];
	v->n = j;
}

/****************************************
 * ALT-seed -> primary anchor projection *
 ****************************************/

/* Maximum number of projections injected per projected PLACEMENT: one
 * (pri_tid, folded strand, primary last base, query last base, seed length).
 * Segduplicated loci can have hundreds of ALT/paralog copies, and every copy of
 * one seed projects to the same placement; without a cap those duplicates would
 * blow up mb_lchain_dp's O(n*max_iter) inner loop on exactly the repeat-heavy
 * reads.  The key includes the query position and the seed length, so the cap
 * only ever collapses repeats of a projection already injected (which the
 * following mb_anchor_dedup would collapse anyway); a seed at a different query
 * position, or a longer seed ending at the same place, is a distinct projection
 * that chaining may need, and it gets its own slot. */
#define MB_PROJ_CAP_PER_PLACEMENT 4

/* Maximum number of DISTINCT projected placements tracked per read.  Only a
 * placement that injected at least one verified anchor takes a slot: a
 * projection whose primary bases do not match the read injects nothing and
 * leaves the table as it was.  Sized so it effectively never fires on short
 * reads: a read with more distinct verified placements than this is in a
 * massive repeat family and will be MAPQ 0 regardless, so stopping early is
 * correctness-neutral.  The bound exists only to keep the per-locus bookkeeping
 * table on the stack.  Both caps are silent in production but counted and
 * emitted under --dbg-alt-proj so truncation is observable. */
#define MB_PROJ_MAX_LOCI 256

/* Project ALT-contig anchors onto the primary assembly so a segduplicated
 * primary locus gets a candidate even when max_occ subsampling drops the
 * primary's OWN seed (DRAGEN's mechanism: use ALT-contig seed matches to obtain
 * the corresponding primary alignment).
 *
 * Called from mb_anchor() AFTER add_anchors() has filled v->a[] and BEFORE the
 * radix_sort + tpos-rebase + mb_anchor_dedup at the tail of mb_anchor().  All
 * coordinates here are in the CONCATENATED frame (mirroring seed.c:207); the
 * existing sort/rebase/dedup then handle ordering and exact-duplicate removal of
 * the injected anchors for free.
 *
 * Each injected anchor is written as a NATIVE-equivalent primary anchor (no
 * provenance bit any chaining code reads): sid = pri_tid<<1 | folded_rev, with
 * tpos/qpos = last base in the strand-FOLDED concatenated frame and len = seed
 * length.  It then chains normally under comput_sc() as a genuine primary anchor
 * -- this is NOT a chainer-merge of an ALT anchor into an ALT chain.
 *
 * A lift carries coordinates, not sequence: the primary bases under a projected
 * span can differ from the read wherever the ALT and primary haplotypes differ.
 * Extension trusts an anchor as an exact match (it is never re-aligned), so an
 * unchecked projection over a SNP is credited as matches and inflates the DP
 * score.  Each projection is therefore compared against the primary reference
 * and split, like mb_anchor_split_meth(), into the exact-match runs of at least
 * min_len bases; only those runs are injected.  A span that crosses a balanced
 * indel shifts the sequence and so breaks into short runs that are dropped. */
static void mb_anchor_project_alt(void *km, const l2b_t *l2b, int32_t min_len, int32_t qlen, const uint8_t *qseq0, l2b_meth_t mt0, mb_anchor_v *v)
{
	int64_t i, n0 = v->n;
	uint8_t *tseq = 0, *qseq2[2] = {0, 0}; /* lazily allocated on the first projection */
	/* --dbg-no-alt-proj ablates projection so the segdup regression tests can
	 * compare WITH vs WITHOUT projection from a single binary; production leaves
	 * it off (projection is unconditional, gated only on per-anchor is_alt). */
	if (kom_dbg_flag & MB_DBG_NO_ALT_PROJ) return;
	/* --dbg-alt-proj traces each projected primary anchor (see the trace below). */
	int proj_trace = (kom_dbg_flag & MB_DBG_ALT_PROJ) != 0;
	/* Per-placement cap bookkeeping: a tiny rolling table keyed by the projected
	 * sid (pri_tid<<1|folded_rev), the projected forward last base (fold_last),
	 * the folded query last base (new_qpos) AND the seed length, so the cap is
	 * per distinct projected PLACEMENT rather than per (contig,strand) or per
	 * locus -- two paralog seeds that lift to different positions on the same
	 * contig+strand, one motif read at several query positions that all lift to
	 * the same locus, or a short and a long seed that end at the same base, must
	 * NOT share a cap slot.  Placements are few per read in practice, so a
	 * linear scan is fine; this also dedups projected-vs-projected at the same
	 * placement. */
	int32_t cap_sid[MB_PROJ_MAX_LOCI];
	int64_t cap_pos[MB_PROJ_MAX_LOCI];
	int64_t cap_qpos[MB_PROJ_MAX_LOCI];
	int32_t cap_len[MB_PROJ_MAX_LOCI];
	int32_t cap_cnt[MB_PROJ_MAX_LOCI];
	int32_t n_cap = 0;
	int64_t n_drop_locuscap = 0, n_drop_tablefull = 0; /* observability (trace only) */

	if (n0 == 0) return;

	for (i = 0; i < n0; ++i) {
		const mb_anchor_t *q = &v->a[i];
		int64_t alt_tid = q->sid >> 1;
		int32_t alt_rev = q->sid & 1;
		const l2b_ctg_t *alt_ctg;
		int64_t alt_cst, alt_clast;       /* ALT contig-local forward span [cst, clast] inclusive */
		int64_t pt_lo, pt_hi;             /* lifted primary tids of the two endpoints */
		uint64_t pp_lo, pp_hi;            /* lifted primary positions (forward, contig-local) */
		uint8_t rv_lo, rv_hi;
		int64_t pri_tid, pri_st, pri_en;  /* primary forward span [st, en] inclusive */
		uint8_t blk_rev, folded_rev;
		const l2b_ctg_t *pri_ctg;
		int64_t qf_s;                     /* query forward start of the seed */
		int64_t new_qpos, fold_last, new_tpos;
		int32_t new_sid, j, c, q_len, n_inj;
		mb_anchor_t *p;

		/* Gate: only ALT contigs with lift blocks project. */
		if (alt_tid < 0 || alt_tid >= (int64_t)l2b->n_ctg) continue;
		alt_ctg = &l2b->ctg[alt_tid];
		if (!alt_ctg->is_alt || alt_ctg->n_lift == 0) continue;

		/* Recover the ALT contig-local FORWARD span from the concatenated tpos
		 * (inverse of add_anchors's q->tpos = off*2 + len*rev + cst + len-1).
		 * l2b_intv2cid() returns cst in the FORWARD contig frame for both strands
		 * (strand lives only in sid&1 and the len*rev half-frame shift), so once
		 * that shift is removed the position is the forward LAST base of the span
		 * for either strand -- do not reflect it again for a reverse seed. */
		int64_t alt_flast = q->tpos - alt_ctg->off * 2 - alt_ctg->len * alt_rev;
		if (alt_flast < 0 || alt_flast >= (int64_t)alt_ctg->len) continue;
		alt_cst = alt_flast + 1 - q->len;
		alt_clast = alt_cst + q->len - 1; /* inclusive last forward ALT base */
		if (alt_cst < 0 || alt_clast >= (int64_t)alt_ctg->len) continue;

		/* Lift both inclusive endpoints; a reverse block maps low ALT -> high
		 * primary, so take min/max over the two lifted outputs.  Require both to
		 * lift, to the same primary tid and the same block strand (a hole or a
		 * cross-block seed yields no clean primary anchor -> skip). */
		if (!l2b_lift(l2b, alt_tid, (uint64_t)alt_cst,   &pt_lo, &pp_lo, &rv_lo)) continue;
		if (!l2b_lift(l2b, alt_tid, (uint64_t)alt_clast, &pt_hi, &pp_hi, &rv_hi)) continue;
		if (pt_lo != pt_hi || rv_lo != rv_hi) continue;
		pri_tid = pt_lo;
		blk_rev = rv_lo;
		pri_st = (int64_t)pp_lo < (int64_t)pp_hi ? (int64_t)pp_lo : (int64_t)pp_hi;
		pri_en = (int64_t)pp_lo > (int64_t)pp_hi ? (int64_t)pp_lo : (int64_t)pp_hi;
		if (pri_tid < 0 || pri_tid >= (int64_t)l2b->n_ctg) continue;
		pri_ctg = &l2b->ctg[pri_tid];

		/* Reject length-changing lifts: a seed spanning an indel or two adjacent
		 * lift blocks maps to a primary span whose length differs from the seed
		 * length.  Injecting it as a contiguous len-bp anchor would corrupt the
		 * chain coordinates, so skip it. */
		if (pri_en - pri_st + 1 != q->len) continue;

		/* Strand fold: the projected primary strand is the .alt block strand
		 * XOR the seed's strand on the ALT contig (mirrors mb_hit_place's
		 * blk_rev ^ h->rev). */
		folded_rev = (uint8_t)(blk_rev ^ alt_rev);

		/* Recover the query FORWARD start of the seed, then re-fold qpos for the
		 * projected strand (qpos = last base in the folded query frame). */
		qf_s = alt_rev ? (int64_t)qlen - 1 - q->qpos : q->qpos - (q->len - 1);
		if (qf_s < 0 || qf_s + q->len > qlen) continue;
		new_qpos = folded_rev ? (int64_t)qlen - 1 - qf_s : qf_s + q->len - 1;

		/* Forward contig-local LAST base of the primary span.  add_anchors
		 * stores tpos's position component in the FORWARD contig frame for BOTH
		 * strands (strand lives in sid&1 plus the len*rev half-frame shift; the
		 * consumer mb_hit_set_coor does ts = tpos+1-len with no reverse-unfold).
		 * The min/max over the two lifted endpoints already handled the
		 * reverse-block low-alt -> high-primary inversion, so use pri_en
		 * unconditionally -- do NOT re-fold for folded_rev. */
		fold_last = pri_en;
		if (fold_last < 0 || fold_last >= (int64_t)pri_ctg->len) continue;

		/* Concatenated-frame tpos, mirroring seed.c:207. */
		new_tpos = pri_ctg->off * 2 + pri_ctg->len * folded_rev + fold_last;
		new_sid = (int32_t)(pri_tid << 1 | folded_rev);

		/* Per-placement cap + projected-vs-projected dedup at the same projected
		 * placement (sid + forward last base + query last base + seed length).
		 * (Projected-vs-native exact duplicates are removed by the
		 * mb_anchor_dedup that runs right after this; here we only bound volume
		 * and squash redundant paralog projections to the same coordinates.)
		 * A projection is charged to its slot only if it injects an anchor
		 * (below), so one that fails verification uses up neither the
		 * placement's cap nor a table slot. */
		c = -1;
		for (j = 0; j < n_cap; ++j)
			if (cap_sid[j] == new_sid && cap_pos[j] == fold_last && cap_qpos[j] == new_qpos && cap_len[j] == q->len) { c = j; break; }
		if (c < 0 && n_cap >= (int32_t)(sizeof(cap_sid) / sizeof(cap_sid[0]))) {
			++n_drop_tablefull; continue; /* table full: stop projecting new placements */
		}
		if (c >= 0 && cap_cnt[c] >= MB_PROJ_CAP_PER_PLACEMENT) { ++n_drop_locuscap; continue; }

		/* Verify the projection against the primary reference and inject each
		 * exact-match run of >= min_len bases as a native-equivalent primary
		 * anchor (flag/flt = 0 via memset).  In the folded frame, query
		 * [new_qpos+1-len, new_qpos] of strand folded_rev pairs with forward
		 * primary [fold_last+1-len, fold_last] base for base.  Under methylation
		 * the comparison allows the converted base, as mb_anchor_split_meth()
		 * does.  Kgrow may move v->a, leaving q dangling: read everything needed
		 * from q before growing (q_len), and never touch q after. */
		q_len = q->len;
		n_inj = 0;
		if (tseq == 0) {
			int32_t k;
			tseq = Kmalloc(km, uint8_t, qlen * 3);
			qseq2[0] = tseq + qlen;
			qseq2[1] = qseq2[0] + qlen;
			memcpy(qseq2[0], qseq0, qlen);
			for (k = 0; k < qlen; ++k)
				qseq2[1][qlen - 1 - k] = qseq0[k] > 3? 4 : 3 - qseq0[k];
		}
		{
			const uint8_t *qs = qseq2[folded_rev] + (new_qpos + 1 - q_len);
			l2b_meth_t mt = folded_rev? l2b_meth_rev(mt0) : mt0;
			uint8_t t_allow = mt == L2B_METH_C2T? 1 : mt == L2B_METH_G2A? 2 : 255;
			uint8_t q_allow = mt == L2B_METH_C2T? 3 : mt == L2B_METH_G2A? 0 : 255;
			int32_t k, k0;
			l2b_getseq(l2b, pri_tid, fold_last + 1 - q_len, fold_last + 1, tseq);
			for (k0 = k = 0; k <= q_len; ++k) {
				if (k == q_len || tseq[k] > 3 || qs[k] > 3 || (tseq[k] != qs[k] && !(tseq[k] == t_allow && qs[k] == q_allow))) {
					if (k - k0 >= min_len) {
						Kgrow(km, mb_anchor_t, v->a, v->n, v->m);
						p = &v->a[v->n++];
						memset(p, 0, sizeof(*p));
						p->sid  = new_sid;
						p->len  = k - k0;
						p->qpos = (int32_t)(new_qpos - (q_len - k));
						p->tpos = new_tpos - (q_len - k);
						++n_inj;
						/* --dbg-alt-proj emits one line per injected (verified) anchor
						 * giving the primary contig, 1-based POS, projected strand and
						 * length -- the load-bearing coordinates produced by the
						 * reverse-span recovery and forward-frame fold.  Observable
						 * even when the resulting alignment is masked at SAM level by
						 * identical-scoring paralog collapse (reverse RC repeats), so a
						 * fixture can assert the projected locus directly. */
						if (proj_trace) {
							int64_t pri_pos1 = fold_last - (q_len - k) - p->len + 2; /* 1-based POS of the run */
							fprintf(stderr, "MB_PROJ\t%s\t%lld\t%c\tlen=%d\n",
								pri_ctg->name, (long long)pri_pos1, folded_rev ? '-' : '+', p->len);
						}
					}
					k0 = k + 1;
				}
			}
		}
		if (n_inj > 0) { /* charge the placement only now that it injected */
			if (c < 0) {
				c = n_cap++;
				cap_sid[c] = new_sid;
				cap_pos[c] = fold_last;
				cap_qpos[c] = new_qpos;
				cap_len[c] = q_len;
				cap_cnt[c] = 0;
			}
			++cap_cnt[c];
		}
	}
	kfree(km, tseq);
	/* Make cap-driven truncation observable (default-off diagnostic seam): in
	 * production both caps are correctness-neutral, but a non-zero drop count on
	 * a repeat-heavy read is worth seeing when investigating recovery. */
	if (proj_trace && (n_drop_locuscap || n_drop_tablefull))
		fprintf(stderr, "MB_PROJ_CAP\tdropped_locuscap=%lld\tdropped_tablefull=%lld\tn_loci=%d\n",
			(long long)n_drop_locuscap, (long long)n_drop_tablefull, n_cap);
}

/************************
 * Get contig positions *
 ************************/

static inline int sa_same_rows(const mb_sai_t *p, const mb_sai_t *q) { return p->x[0] == q->x[0] && p->size == q->size; } // then they share SA values
static inline int64_t sa_n_rows(const mb_sai_t *p, int32_t max_occ) { return p->size < max_occ? p->size : max_occ; } // rows seed_sa() resolves; all if max_occ is negative

// resolve n SA rows in place, on the native or the b2 cp_occ index
static inline void seed_sa_batch(void *km, const mb_idx_t *idx, int64_t n, uint64_t *a)
{
#ifdef MB_HAVE_B2
	if (idx->b2) {
		mb_b2_sa_batch(km, idx->b2, n, a);
		return;
	}
#endif
	mb_bwt_sa_batch(km, idx->bwt, n, a);
}

// sort and dedup the intervals of n_seq reads, and get the SA of min(size,max_occ) rows per interval
static uint64_t *seed_sa(void *km, const mb_idx_t *idx, int32_t n_seq, mb_sai_v *v, int32_t max_occ, int64_t *n_sa)
{
	const int64_t batch_size = 4096; // not sensitive: other sizes timed the same on arm64
	int64_t i, i0, j, n = 0, m = 0;
	int32_t k;
	uint64_t *a = 0;
	for (k = 0; k < n_seq; ++k) {
		mb_sai_v *u = &v[k];
		mb_seed_sort_dedup(u);
		for (i = 1, i0 = 0; i <= u->n; ++i) {
			if (i == u->n || !sa_same_rows(&u->a[i], &u->a[i0])) {
				const mb_sai_t *q = &u->a[i0];
				Kgrow(km, uint64_t, a, n + sa_n_rows(q, max_occ) - 1, m);
				if (q->size <= max_occ) { // get SA for all of them
					if (q->x[1] & MB_SA_KNOWN) a[n++] = q->x[1]; // the text position of x[0], the same for any duplicate
					else for (j = 0; j < q->size; ++j)
						a[n++] = q->x[0] + j;
				} else { // sample exactly max_occ, as mb_anchor() expects
					int32_t l = 0;
					for (j = 0; j < q->size && l < max_occ; ++l) {
						int32_t step = (q->size - j) / (max_occ - l);
						if (step < 1) step = 1;
						a[n++] = q->x[0] + j;
						j += step;
					}
				}
				i0 = i;
			}
		}
	}
	for (i = 0; i < n; i += batch_size)
		seed_sa_batch(km, idx, n - i < batch_size? n - i : batch_size, &a[i]);
	*n_sa = n;
	return a;
}

/* Get the SA used by mb_anchor() for all reads in a sub-batch, so that
 * mb_bwt_sa_batch() has many rows to prefetch. Return NULL with --dbg-seed,
 * which prints unsorted intervals; mb_anchor() then works per read. */
uint64_t *mb_seed_sa(void *km, const mb_idx_t *idx, int32_t n_seq, mb_sai_v *v, int32_t max_occ, int64_t *n_sa)
{
	*n_sa = 0;
	if (kom_dbg_flag & MB_DBG_SEED) return 0;
	return seed_sa(km, idx, n_seq, v, max_occ, n_sa);
}

// add the anchors of intervals u->a[st..en), which share the m SA values in a[]
static void add_anchors(void *km, const mb_idx_t *idx, int64_t st, int64_t en, int64_t m, const uint64_t *a, int32_t qlen, l2b_meth_t mt, const mb_sai_v *u, mb_anchor_v *v)
{
	int64_t j, k;
	for (k = 0; k < m; ++k) {
		for (j = st; j < en; ++j) {
			int32_t qs = u->a[j].info>>32, qe = (int32_t)u->a[j].info;
			int32_t rev, len = qe - qs;
			int64_t tid, cst;
			l2b_meth_t mt_anchor;
			const l2b_ctg_t *ctg;
			mb_anchor_t *q;
			if (mt != L2B_METH_NONE) {
				tid = l2b_intv2cid_meth(idx->l2b, a[k], a[k] + len, &mt_anchor, &cst, &rev);
				if (tid < 0) continue;
				// R1(C2T): keep c2t_f(copy0) and g2a_r(copy2); R2(G2A): keep g2a_f(copy1) and c2t_r(copy3)
				if ((mt_anchor == mt) != (rev == 0)) continue; // filter
			} else {
				tid = l2b_intv2cid(idx->l2b, a[k], a[k] + len, &cst, &rev);
				if (tid < 0) continue;
			}
			rev = !!rev;
			ctg = &idx->l2b->ctg[tid];
			Kgrow(km, mb_anchor_t, v->a, v->n, v->m);
			q = &v->a[v->n++];
			memset(q, 0, sizeof(*q));
			q->sid = tid << 1 | rev;
			q->len = len;
			q->qpos = rev? qlen - 1 - qs : qs + len - 1;
			q->tpos = ctg->off * 2 + ctg->len * rev + cst + len - 1; // for sorting; will be adjusted later
		}
	}
}

static void mb_anchor_split_meth(void *km, const l2b_t *l2b, int32_t min_len, int32_t qlen, const uint8_t *qseq0, l2b_meth_t mt0, mb_anchor_v *v)
{
	int64_t i, m_a = v->n * 2, n_a = 0;
	int32_t max_len = 0;
	mb_anchor_t *a;
	uint8_t *tseq, *qseq2[2];

	for (i = 0; i < v->n; ++i)
		if (max_len < v->a[i].len)
			max_len = v->a[i].len;
	tseq = Kmalloc(km, uint8_t, max_len + qlen * 2);
	qseq2[0] = tseq + max_len;
	qseq2[1] = qseq2[0] + qlen;
	memcpy(qseq2[0], qseq0, qlen);
	for (i = 0; i < qlen; ++i)
		qseq2[1][qlen - 1 - i] = qseq0[i] > 3? 4 : 3 - qseq0[i];

	a = Kmalloc(km, mb_anchor_t, m_a);
	for (i = 0; i < v->n; ++i) {
		mb_anchor_t *p, *q = &v->a[i];
		const l2b_ctg_t *ctg = &l2b->ctg[q->sid>>1];
		int32_t rev = q->sid&1;
		int64_t tpos = q->tpos - (ctg->off * 2 + ctg->len * rev); // NB: requiring concatenated ::tpos!!
		int64_t ts = tpos + 1 - q->len;
		int32_t qs = q->qpos + 1 - q->len, j, j0;
		uint8_t t_allow, q_allow;
		l2b_meth_t mt;
		const uint8_t *qseq = qseq2[rev] + qs;
		l2b_getseq(l2b, q->sid>>1, ts, ts + q->len, tseq);
		mt = q->sid&1? l2b_meth_rev(mt0) : mt0;
		t_allow = mt == L2B_METH_C2T? 1 : 2;
		q_allow = mt == L2B_METH_C2T? 3 : 0;
		for (j0 = j = 0; j <= q->len; ++j) {
			if (j == q->len || tseq[j] == 4 || qseq[j] == 4 || (tseq[j] != qseq[j] && !(tseq[j] == t_allow && qseq[j] == q_allow))) {
				if (j - j0 >= min_len) {
					Kgrow(km, mb_anchor_t, a, n_a, m_a);
					p = &a[n_a++];
					*p = *q;
					p->len = j - j0;
					p->qpos = q->qpos - (q->len - j);
					p->tpos = q->tpos - (q->len - j);
				}
				j0 = j + 1;
			}
		}
	}
	kfree(km, tseq);
	Kgrow(km, mb_anchor_t, v->a, n_a, v->m);
	memcpy(v->a, a, n_a * sizeof(mb_anchor_t));
	v->n = n_a;
	kfree(km, a);
}

/* Converting seed intervals to anchors. If sa is NULL, this function sorts and
 * dedups u in place and gets its SA. Otherwise, u and *sa must come from one
 * mb_seed_sa() call with the same max_occ, and *sa is moved past u's SA. */
double mb_anchor(void *km, const mb_idx_t *idx, mb_sai_v *u, uint64_t **sa, int32_t min_len, int32_t qlen, const uint8_t *qseq, l2b_meth_t mt, int32_t max_occ, mb_anchor_v *v)
{
	int64_t i, i0, k, n_a = 0;
	uint64_t *a = 0, *p = 0;
	double seed_ratio = 1.0;

	v->n = 0;
	if (u->n == 0 || max_occ == 0) return seed_ratio; // no anchors; a negative max_occ takes every row, here and in seed_sa()
	if (sa == 0) a = p = seed_sa(km, idx, 1, u, max_occ, &n_a), sa = &p;

	for (i = 0, k = 0; i < u->n; ++i) // pre-calculate the size of v->a
		k += sa_n_rows(&u->a[i], max_occ);
	Kgrow(km, mb_anchor_t, v->a, k - 1, v->m); // preallocate

	for (i = 1, i0 = 0; i <= u->n; ++i) {
		if (i == u->n || !sa_same_rows(&u->a[i], &u->a[i0])) {
			k = sa_n_rows(&u->a[i0], max_occ);
			add_anchors(km, idx, i0, i, k, *sa, qlen, mt, u, v);
			*sa += k, i0 = i;
		}
	}
	assert(a == 0 || p == a + n_a);
	kfree(km, a);

	if (mt != L2B_METH_NONE && v->n > 0) {
		int64_t t0, t1;
		for (i = 0, t0 = 0; i < v->n; ++i) t0 += v->a[i].len;
		mb_anchor_split_meth(km, idx->l2b, min_len, qlen, qseq, mt, v);
		for (i = 0, t1 = 0; i < v->n; ++i) t1 += v->a[i].len;
		seed_ratio = (double)t1 / t0;
	}

	/* ALT-seed -> primary anchor projection (segdup recovery).  Inject in the
	 * concatenated frame so the radix_sort + tpos-rebase + mb_anchor_dedup below
	 * order and dedup the injected anchors for free.  No-op unless a seed landed
	 * on an ALT contig (so non-ALT references are byte-identical). */
	mb_anchor_project_alt(km, idx->l2b, min_len, qlen, qseq, mt, v);

	radix_sort_mb_anchor(v->a, v->a + v->n);
	for (i = 0; i < v->n; ++i) { // adjust mb_anchor_t::tpos
		mb_anchor_t *q = &v->a[i];
		const l2b_ctg_t *ctg = &idx->l2b->ctg[q->sid>>1];
		q->tpos -= ctg->off * 2 + ctg->len * (q->sid&1);
	}
	mb_anchor_dedup(v);
	return seed_ratio;
}

void mb_anchor_sort(const l2b_t *l2b, int64_t n_a, mb_anchor_t *a)
{
	int64_t i;
	if (n_a <= 1) return;
	for (i = 0; i < n_a; ++i) {
		const l2b_ctg_t *ctg = &l2b->ctg[a[i].sid>>1];
		a[i].tpos += ctg->off * 2 + ctg->len * (a[i].sid&1);
	}
	radix_sort_mb_anchor(a, a + n_a);
	for (i = 0; i < n_a; ++i) {
		const l2b_ctg_t *ctg = &l2b->ctg[a[i].sid>>1];
		a[i].tpos -= ctg->off * 2 + ctg->len * (a[i].sid&1);
	}
}
