#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include "mbpriv.h"
#include "kalloc.h"
#include "kommon.h"
#include "ksort.h"
#include "regime.h"
#ifdef MB_HAVE_B2
#include "b2idx.h"
#endif

#define key_128x(a) ((a).x)
KRADIX_SORT_INIT(mb128x, mb128_t, key_128x, 8)
// Narrowed key-width variants for radix_sort. The klib radix does one 8-bit pass
// per key byte, so declaring the true key width skips passes over always-zero high
// bytes. Both bounds below are structural, not workload-dependent:
//   _b5: keys that are concatenated-reference coordinates, < 2^MB_COORD_BITS (2^40)
//        because the index builders and loaders enforce mb_idx_len_ok().
//   _b4: keys that are a non-negative int32 chain score stored in a uint64 (< 2^32).
KRADIX_SORT_INIT(mb128x_b5, mb128_t, key_128x, 5)
KRADIX_SORT_INIT(mb128x_b4, mb128_t, key_128x, 4)

#define key_64(a) (a)
KRADIX_SORT_INIT(mb64, uint64_t, key_64, 8)

/*****************
 * Index loading *
 *****************/

// The coordinate sorts use 5-byte keys (see mb_idx_len_ok() in mbpriv.h). The
// index builders reject longer references, but an index built elsewhere (e.g. by
// a stock minibwa) has not been through that check, so the loaders apply it too.
static int mb_idx_len_check(const char *prefix, const l2b_t *l2b, int32_t is_meth)
{
	if (mb_idx_len_ok(l2b->tot_len, is_meth)) return 1;
	if (kom_verbose >= 1)
		fprintf(stderr, "[ERROR] the reference in index '%s' is %llu bp long; minibwa maps at most %llu bp%s\n",
				prefix, (unsigned long long)l2b->tot_len, (unsigned long long)((1ULL << MB_COORD_BITS) / (is_meth? 4 : 2) - 1),
				is_meth? " with --meth" : "");
	return 0;
}

// Returns 0 if the BWT of a .meth.mbw can't have been built from l2b. Each
// sampled SA entry says where in the converted reference the suffix of that rank
// starts, and the C array says which base such a suffix starts with, so a
// matching pair always passes, whichever minibwa built it. For an unrelated
// reference of the same length, about a third of the entries would agree. Up to
// n_probe entries, spread evenly, are checked.
//
// Passing is not proof of a match: references that differ in a fraction f of
// their positions are missed with a probability of about exp(-0.6*f*n_probe).
// With an SA so sparse that it has one entry (4*tot_len < 2^sa_bit), only the
// length is checked, and with a few entries the check is weak.
int mb_meth_bwt_matches(const l2b_t *l2b, const mb_bwt_t *bwt, uint64_t n_probe)
{
	uint64_t i, n;
	if (bwt->seq_len != l2b->tot_len * 4) return 0;
	if (bwt->sa == 0 || bwt->n_sa < 2) return 1;
	n = bwt->n_sa - 1 < n_probe? bwt->n_sa - 1 : n_probe;
	for (i = 0; i < n; ++i) {
		uint64_t j = 1 + (bwt->n_sa - 1) * i / n; // sa[0] is for the sentinel and holds no position
		uint64_t k = j << bwt->sa_bit, x = bwt->sa[j];
		uint8_t c;
		if (x >= bwt->seq_len) return 0;
		c = l2b_seqbase(l2b, 1, 1, l2b->tot_len, x);
		if (k <= bwt->L2[c] || k > bwt->L2[c+1]) return 0; // ranks are off by one for the sentinel
	}
	return 1;
}

// An older minibwa index without --meth, or one that failed, can leave the
// .meth.mbw of another reference beside the .l2b. With --mmap, each probe can
// cost two page faults, so there are fewer of them.
static int mb_idx_meth_check(const char *prefix, const l2b_t *l2b, const mb_bwt_t *bwt)
{
	if (mb_meth_bwt_matches(l2b, bwt, bwt->mmap? 4096 : 65536)) return 1;
	if (kom_verbose >= 1)
		fprintf(stderr, "[ERROR] '%s.meth.mbw' does not match '%s.l2b' and may have been made from another reference; "
				"run 'minibwa index --meth <ref.fa> %s'\n", prefix, prefix, prefix);
	return 0;
}

mb_idx_t *mb_idx_load(const char *prefix, int32_t is_meth)
{
	char *buf;
	mb_idx_t *idx = 0;
	l2b_t *l2b;
	mb_bwt_t *bwt;
	buf = kom_calloc(char, strlen(prefix) + 10);
	strcat(strcpy(buf, prefix), ".l2b");
	l2b = l2b_load(buf);
	if (l2b == 0) goto end_idx_load;
	if (!mb_idx_len_check(prefix, l2b, is_meth)) {
		l2b_destroy(l2b);
		goto end_idx_load;
	}
	if (is_meth) strcat(strcpy(buf, prefix), ".meth.mbw");
	else strcat(strcpy(buf, prefix), ".mbw");
	bwt = mb_bwt_load(buf);
	if (bwt && is_meth && !mb_idx_meth_check(prefix, l2b, bwt)) { mb_bwt_destroy(bwt); bwt = 0; }
	if (bwt == 0) {
		l2b_destroy(l2b);
		goto end_idx_load;
	}
	mb_bwt_cache(bwt, 10); // TODO: don't hard code this
	idx = kom_calloc(mb_idx_t, 1);
	idx->is_meth = !!is_meth, idx->l2b = l2b, idx->bwt = bwt;
end_idx_load:
	free(buf);
	return idx;
}

mb_idx_t *mb_idx_load_mmap(const char *prefix, int32_t is_meth, int preload)
{
	char *buf;
	mb_idx_t *idx = 0;
	l2b_t *l2b;
	mb_bwt_t *bwt;
	buf = kom_calloc(char, strlen(prefix) + 10);
	strcat(strcpy(buf, prefix), ".l2b");
	l2b = l2b_load_mmap(buf, preload);
	if (l2b == 0) goto end_idx_load_mmap;
	if (!mb_idx_len_check(prefix, l2b, is_meth)) {
		l2b_destroy(l2b);
		goto end_idx_load_mmap;
	}
	if (is_meth) strcat(strcpy(buf, prefix), ".meth.mbw");
	else strcat(strcpy(buf, prefix), ".mbw");
	bwt = mb_bwt_load_mmap(buf, preload);
	if (bwt && is_meth && !mb_idx_meth_check(prefix, l2b, bwt)) { mb_bwt_destroy(bwt); bwt = 0; }
	if (bwt == 0) {
		l2b_destroy(l2b);
		goto end_idx_load_mmap;
	}
	mb_bwt_cache(bwt, 10); // TODO: don't hard code this
	idx = kom_calloc(mb_idx_t, 1);
	idx->is_meth = !!is_meth, idx->l2b = l2b, idx->bwt = bwt;
end_idx_load_mmap:
	free(buf);
	return idx;
}

#ifdef MB_HAVE_B2
/* Load an index backed by the bwa-mem2/bwa-mem3 cp_occ FM-index (b2idx.cpp)
 * instead of minibwa's native BWT. idx->bwt is left NULL (see seed.c's
 * idx->b2 dispatch) and idx->b2 holds the opaque cp_occ handle. is_meth is
 * not yet supported on this backend (SR/PE only).
 *
 * Reference layer (idx->l2b): prefer minibwa's own <prefix>.l2b when it is
 * present -- loading it is a cheap slurp (~1s on hg38). Only when it is absent
 * (or fails to load) fall back to Phase-2 reconstruction, rebuilding the
 * reference in memory from the bwa-mem3 index's own layer
 * (<prefix>.pac/.amb/.ann, via mb_b2_load_bns + l2b_from_bns). Reconstruction is byte-identical to the real .l2b (task-4
 * test/report) but loops over the entire 2N packed reference, which costs ~8.5s
 * on hg38 -- so it is worth avoiding whenever the .l2b already exists (the
 * common case: bwa-mem2/3 indexes are usually built alongside minibwa's). The
 * fallback keeps the cp_occ backend fully functional with no .l2b at all
 * ("reference purity"). Downstream mapping only ever sees idx->l2b.
 * Returns NULL on any failure, freeing anything already allocated. */
static mb_idx_t *mb_idx_load_b2(const char *prefix, int32_t is_meth)
{
	mb_idx_t *idx = 0;
	void *b2, *bns;
	uint8_t *pac;
	int64_t l_pac;
	l2b_t *l2b;
	char *fn_l2b;
	uint64_t l2b_size;
	int l2b_from_pac = 0;
	if (is_meth) return 0; /* not supported by the cp_occ backend yet */
	b2 = mb_b2_load(prefix);
	if (!b2) return 0; /* mb_b2_load has said why */
	fn_l2b = (char*)malloc(strlen(prefix) + 5); /* sized to the prefix: no truncation */
	if (!fn_l2b) { fprintf(stderr, "[ERROR] out of memory loading the cp_occ index\n"); mb_b2_destroy(b2); return 0; }
	strcat(strcpy(fn_l2b, prefix), ".l2b");
	l2b = mb_l2b_loadable(fn_l2b, &l2b_size)? l2b_load(fn_l2b) : 0; /* fast path: co-located .l2b that discovery also counts as usable */
	if (!l2b) { /* .l2b absent or unloadable -> Phase-2 reconstruction from the cp_occ index's bns/pac */
		if (mb_b2_load_bns(prefix, &bns, &pac, &l_pac) != 0) {
			fprintf(stderr, "[ERROR] no usable '%s' and the reference could not be rebuilt from the bwa-mem3 index's .pac/.ann/.amb\n", fn_l2b);
			free(fn_l2b);
			mb_b2_destroy(b2);
			return 0;
		}
		l2b = l2b_from_bns(bns, pac, l_pac);
		mb_b2_free_bns(bns, pac); /* l2b_from_bns deep-copies; bns/pac not needed anymore */
		if (!l2b) { fprintf(stderr, "[ERROR] out of memory loading the cp_occ index\n"); free(fn_l2b); mb_b2_destroy(b2); return 0; }
		l2b_from_pac = 1;
	}
	free(fn_l2b);
	/* The cp_occ positions are resolved against l2b, so a stale bwa-mem3 index
	 * at this prefix would silently leave every read unmapped; refuse it. */
	if (mb_b2_check_ref(prefix, l2b, /*check_bases=*/!l2b_from_pac) != 0 || mb_b2_probe_ref(b2, l2b, prefix) != 0) { l2b_destroy(l2b); mb_b2_destroy(b2); return 0; }
	idx = kom_calloc(mb_idx_t, 1);
	if (!idx) {
		fprintf(stderr, "[ERROR] out of memory loading the cp_occ index\n");
		l2b_destroy(l2b); mb_b2_destroy(b2);
		return 0;
	}
	idx->l2b = l2b; idx->b2 = b2; idx->bwt = 0; idx->is_meth = 0;
	return idx;
}
#endif

/* Load an index for a specific SA regime `rg` (see regime.h). The .l2b is
 * loaded per `use_mmap` as usual. For the .mbw:
 *   - bundled SA (rg->sa_path[0]==0): loaded normally via mb_bwt_load[_mmap],
 *     same as mb_idx_load/mb_idx_load_mmap.
 *   - sidecar SA (rg->sa_path[0]!=0): `use_mmap` is ignored and the BWT is
 *     always heap-loaded (mb_bwt_load_nosa), then the sidecar SA is attached
 *     with mb_bwt_load_sa. This is required because mb_bwt_load_sa refuses
 *     to attach a heap-allocated SA to an mmap-loaded BWT (mb_bwt_destroy
 *     only frees bwt->sa when bwt->mmap==0, so mixing the two would either
 *     leak the sidecar SA or double-free/munmap it); forcing the heap path
 *     keeps a single, consistent owner for every allocation in `bwt`.
 * MB_BACKEND_CP_OCC regimes route to mb_idx_load_b2 (compile-optional,
 * requires MB_HAVE_B2); without it, a cp_occ regime never reaches here
 * because mb_regime_discover never offers one.
 * Returns NULL on any failure, freeing anything already allocated. */
mb_idx_t *mb_idx_load_regime(const char *prefix, const mb_regime_t *rg, int use_mmap, int preload)
{
	char *buf;
	mb_idx_t *idx = 0;
	l2b_t *l2b;
	mb_bwt_t *bwt = 0;
	if (rg->backend == MB_BACKEND_CP_OCC) {
#ifdef MB_HAVE_B2
		return mb_idx_load_b2(prefix, /*is_meth=*/0);
#else
		return 0; /* unreachable: discovery never offers cp_occ without MB_HAVE_B2 */
#endif
	}
	buf = kom_calloc(char, strlen(prefix) + 16); /* room for ".meth.mbw" */
	strcat(strcpy(buf, prefix), ".l2b");
	l2b = use_mmap? l2b_load_mmap(buf, preload) : l2b_load(buf);
	if (!l2b) { free(buf); return 0; }
	if (!mb_idx_len_check(prefix, l2b, rg->is_meth)) { l2b_destroy(l2b); free(buf); return 0; }
	/* A meth regime loads the converted <prefix>.meth.mbw; a normal one <prefix>.mbw.
	 * A meth index is always bundled (no sidecars), so it takes the bundled path. */
	strcat(strcpy(buf, prefix), rg->is_meth? ".meth.mbw" : ".mbw");
	if (rg->sa_path[0] == 0) { /* bundled SA */
		bwt = use_mmap? mb_bwt_load_mmap(buf, preload) : mb_bwt_load(buf);
	} else { /* sidecar SA: force heap-load to preserve the single mmap-owner free invariant */
		bwt = mb_bwt_load_nosa(buf);
		if (bwt && mb_bwt_load_sa(bwt, rg->sa_path) != 0) { mb_bwt_destroy(bwt); bwt = 0; }
	}
	if (bwt && rg->is_meth && !mb_idx_meth_check(prefix, l2b, bwt)) { mb_bwt_destroy(bwt); bwt = 0; }
	free(buf);
	if (!bwt) { l2b_destroy(l2b); return 0; }
	mb_bwt_cache(bwt, 10); // TODO: don't hard code this
	idx = kom_calloc(mb_idx_t, 1);
	idx->l2b = l2b; idx->bwt = bwt; idx->is_meth = rg->is_meth; /* preserve meth selection */
	return idx;
}

int mb_idx_set_alt(mb_idx_t *idx, const char *fn)
{
	if (idx == 0 || idx->l2b == 0) return -1;
	return l2b_set_alt(idx->l2b, fn);
}

/* Reference (target) span the hit's CIGAR consumes, as a half-open interval on
 * h->tid.  Post-DP (h->p != NULL) this walks the CIGAR's reference-consuming ops
 * (M/=/X/D/N) starting at h->ts; pre-DP (h->p == NULL) it falls back to the
 * coarse chain interval [ts,te).  Either way the footprint starts at h->ts. */
static void mb_hit_footprint(const mb_hit_t *h, int64_t *fp_st, int64_t *fp_en)
{
	*fp_st = h->ts;
	if (h->p != 0 && h->p->n_cigar > 0) {
		int64_t pos = h->ts;
		int32_t k;
		for (k = 0; k < h->p->n_cigar; ++k) {
			uint32_t op = h->p->cigar[k] & 0xf, len = h->p->cigar[k] >> 4;
			if (op == MB_CIGAR_MATCH || op == MB_CIGAR_EQ_MATCH || op == MB_CIGAR_X_MISMATCH ||
			    op == MB_CIGAR_DEL || op == MB_CIGAR_N_SKIP)
				pos += len;
		}
		*fp_en = pos;
	} else {
		*fp_en = h->te;
	}
	if (*fp_en <= *fp_st) *fp_en = *fp_st + 1; /* guard against a degenerate span */
}

mb_place_t mb_hit_place(const l2b_t *l2b, const mb_hit_t *h)
{
	mb_place_t pl;
	int64_t fp_st, fp_en;
	const l2b_ctg_t *ctg;
	uint32_t b;
	int64_t en = 0;             /* max over lifted PRIMARY outputs (cosmetic lifted_en) */

	mb_hit_footprint(h, &fp_st, &fp_en);

	/* Non-ALT hit (or no .alt loaded / no lift blocks): identity passthrough.
	 * One sub-placement at the hit's own position; representative fields are
	 * byte-identical to the pre-multi-interval baseline so non-ALT grouping is
	 * unchanged. */
	if (!h->is_alt || h->tid < 0 || h->tid >= (int64_t)l2b->n_ctg ||
	    !l2b->ctg[h->tid].is_alt || l2b->ctg[h->tid].n_lift == 0) {
		pl.pri_tid          = h->tid;
		pl.lifted_st        = fp_st;
		pl.lifted_en        = fp_en;
		pl.rev              = h->rev;
		pl.liftable         = 1;
		pl.n_subpl          = 1;
		pl.subpl[0].st      = fp_st;
		pl.subpl[0].pri_tid = h->tid;
		pl.subpl[0].rev     = h->rev;
		return pl;
	}

	/* ALT hit: lift the footprint through the .alt span-lift.  We walk the lift
	 * blocks: a reverse block maps alt_st to the HIGH primary coordinate (not the
	 * low one), and the footprint may begin/end in a hole (a gap between blocks).
	 * Rather than min/max-COLLAPSING every overlapping block into a single span
	 * (which inflates the placement by an SV-scale indel and drags the grouping
	 * key thousands of bp from a breakpoint-spanning twin), we record ONE
	 * sub-placement per overlapping block: subpl[k].st is that block's
	 * representative (min) lifted primary coordinate.  A breakpoint-spanning ALT
	 * hit thus keeps a sub-interval AT each side of the breakpoint, so it can
	 * still co-locate with its primary twin via the matching one.  Each block
	 * carries its OWN (pri_tid, rev): a multi-contig/mixed-strand ALT scaffold
	 * (which the old single-interval code flagged liftable=0 and dropped) now
	 * yields per-block sub-placements that co-locate only with a primary hit
	 * sharing that block's (pri_tid, rev) -- safe, and strictly more recoverable. */
	ctg = &l2b->ctg[h->tid];
	pl.n_subpl = 0;
	for (b = 0; b < ctg->n_lift; ++b) {
		const l2b_lift_t *blk = &ctg->lift[b];
		int64_t a_lo, a_hi;       /* clamped ALT endpoints inside the footprint */
		int64_t p0, p1, blk_st;
		int64_t pt0; uint8_t rv0;
		uint8_t blk_rev;

		if ((int64_t)blk->alt_en <= fp_st || (int64_t)blk->alt_st >= fp_en)
			continue;             /* block does not overlap the footprint */
		a_lo = (int64_t)blk->alt_st > fp_st ? (int64_t)blk->alt_st : fp_st;
		a_hi = (int64_t)blk->alt_en < fp_en ? (int64_t)blk->alt_en : fp_en;
		a_hi -= 1;                /* inclusive last liftable ALT base in this block */
		if (a_hi < a_lo) continue;

		/* Project both endpoints through THIS block.  A per-endpoint l2b_lift()
		 * would pick whichever block it finds first, and with overlapping .alt
		 * records the two endpoints could come from different blocks -- even
		 * different primary contigs -- yielding a coordinate neither block maps
		 * the footprint to.  For disjoint blocks the result is the same. */
		pt0 = blk->pri_tid; rv0 = blk->rev;
		if (!blk->rev) {
			p0 = (int64_t)blk->pri_st + (a_lo - (int64_t)blk->alt_st);
			p1 = (int64_t)blk->pri_st + (a_hi - (int64_t)blk->alt_st);
		} else {
			p0 = (int64_t)blk->pri_en - 1 - (a_lo - (int64_t)blk->alt_st);
			p1 = (int64_t)blk->pri_en - 1 - (a_hi - (int64_t)blk->alt_st);
		}
		blk_st = p0 < p1 ? p0 : p1;   /* block's representative (min) lifted start */

		/* MB_MAX_SUBPL spill: a footprint over a normal .alt CIGAR overlaps only a
		 * couple of blocks, but a pathologically fragmented region could exceed the
		 * cap.  Keep the FIRST MB_MAX_SUBPL blocks and drop the rest.  Dropping a
		 * candidate sub-interval can only REMOVE a possible co-location, never add a
		 * spurious one, so the cap is safe for paralog isolation. */
		if (pl.n_subpl >= MB_MAX_SUBPL) break;

		blk_rev = (uint8_t)(rv0 ^ h->rev);
		pl.subpl[pl.n_subpl].st      = blk_st;
		pl.subpl[pl.n_subpl].pri_tid = pt0;
		pl.subpl[pl.n_subpl].rev     = blk_rev;
		++pl.n_subpl;

		/* Track the max lifted primary coordinate for the cosmetic lifted_en. */
		if (pl.n_subpl == 1) en = blk_st;
		if (p0 > en) en = p0;
		if (p1 > en) en = p1;
	}

	if (pl.n_subpl == 0) {
		/* Entire footprint falls in holes -> ALT-specific; own group. */
		pl.pri_tid   = h->tid;
		pl.lifted_st = fp_st;
		pl.lifted_en = fp_en;
		pl.rev       = h->rev;
		pl.liftable  = 0;
		return pl;
	}

	/* Representative fields come from subpl[0] (back-compat); lifted_en is the max
	 * over sub-placements (cosmetic -- no decision reads it). */
	pl.pri_tid   = pl.subpl[0].pri_tid;
	pl.lifted_st = pl.subpl[0].st;
	pl.lifted_en = en + 1;        /* half-open upper bound */
	pl.rev       = pl.subpl[0].rev;
	pl.liftable  = 1;
	return pl;
}

/* Multi-interval co-location test (SV-breakpoint-aware grouping primitive).
 *
 * Two placements co-locate iff BOTH are liftable AND there exists a pair of
 * sub-placements (one from each) that share a primary contig and strand and whose
 * representative lifted starts are within lift_tol bp.  This generalizes the old
 * scalar "|Δlifted_st| <= lift_tol on the single collapsed interval" test:
 *   - A breakpoint-spanning ALT hit (multiple sub-placements straddling an
 *     SV-scale indel) co-locates with its primary twin via the matching
 *     sub-interval, instead of being dragged away by a min/max-collapsed span.
 *   - PARALOG SAFETY: co-location still requires a SHARED (pri_tid, rev, |Δst|<=tol)
 *     sub-interval.  Two distinct primary loci have single, far-apart
 *     sub-placements and therefore never co-locate -- the multi-interval change
 *     can ONLY let an ALT hit join the group of a primary at one of its own lifted
 *     positions; it can NOT merge two primary loci.  (Non-ALT hits carry exactly
 *     one sub-placement at their own position, so two primaries reduce to the
 *     original scalar test.)
 *
 * O(n_subpl_a * n_subpl_b), each bounded by MB_MAX_SUBPL. */
int mb_places_colocate(const mb_place_t *a, const mb_place_t *b, int lift_tol)
{
	int i, j;
	if (!a->liftable || !b->liftable) return 0;
	for (i = 0; i < a->n_subpl; ++i) {
		for (j = 0; j < b->n_subpl; ++j) {
			int64_t d;
			if (a->subpl[i].pri_tid != b->subpl[j].pri_tid) continue;
			if (a->subpl[i].rev     != b->subpl[j].rev)     continue;
			d = a->subpl[i].st - b->subpl[j].st;
			if (d < 0) d = -d;
			if (d <= lift_tol) return 1;
		}
	}
	return 0;
}

void mb_idx_destroy(mb_idx_t *idx)
{
	if (idx == 0) return;
	mb_bwt_destroy(idx->bwt);
#ifdef MB_HAVE_B2
	if (idx->b2) mb_b2_destroy(idx->b2);
#endif
	l2b_destroy(idx->l2b);
	free(idx);
}

const char *mb_idx_ctg_name(const mb_idx_t *idx, int32_t tid)
{
	return tid >= 0 && tid < idx->l2b->n_ctg? idx->l2b->ctg[tid].name : 0;
}

int64_t mb_idx_ctg_len(const mb_idx_t *idx, int32_t tid)
{
	return tid >= 0 && tid < idx->l2b->n_ctg? idx->l2b->ctg[tid].len : -1;
}

/*****************
 * Thread buffer *
 *****************/

struct mb_tbuf_s {
	void *km;
};

mb_tbuf_t *mb_tbuf_init(int no_kalloc)
{
	mb_tbuf_t *b;
	b = kom_calloc(mb_tbuf_t, 1);
	if (!no_kalloc) b->km = km_init();
	return b;
}

void *mb_tbuf_km(mb_tbuf_t *b)
{
	return b->km;
}

void mb_tbuf_destroy(mb_tbuf_t *b)
{
	if (b->km) km_destroy(b->km);
	free(b);
}

int32_t mb_tbuf_reset(mb_tbuf_t *b, int64_t max_blk_sz)
{
	km_stat_t kmst;
	int64_t max_sz = max_blk_sz < 1U<<28? max_blk_sz : 1U<<28;
	if (b->km == 0) return 0;
	km_stat(b->km, &kmst);
	assert(kmst.n_blocks == kmst.n_cores);
	if (kmst.largest > max_sz || kmst.capacity > max_sz * 2) {
		km_destroy(b->km);
		b->km = km_init();
		return 1;
	}
	return 0;
}

/************************
 * Basic hit operations *
 ************************/

int32_t mb_cal_mblen(int32_t n, const mb_anchor_t *a, int32_t *blen_)
{
	int32_t i;
	int64_t mlen, blen;
	*blen_ = 0;
	if (n <= 0) return 0;
	mlen = blen = a[0].len;
	for (i = 1; i < n; ++i) {
		int span = a[i].len;
		int tl = (int32_t)a[i].tpos - (int32_t)a[i-1].tpos;
		int ql = (int32_t)a[i].qpos - (int32_t)a[i-1].qpos;
		blen += tl > ql? tl : ql;
		mlen += tl > span && ql > span? span : tl < ql? tl : ql;
	}
	*blen_ = blen;
	return mlen;
}

static void mb_cal_fuzzy_len(mb_hit_t *r, const mb_anchor_t *a)
{
	r->mlen = mb_cal_mblen(r->cnt, &a[r->as], &r->blen);
}

static inline void mb_hit_set_coor(mb_hit_t *r, int32_t qlen, const l2b_t *l2b, const mb_anchor_t *a)
{ // NB: r->as and r->cnt MUST BE set correctly for this function to work
	int32_t k = r->as;
	const mb_anchor_t *ak0 = &a[k];
	const mb_anchor_t *ak1 = &a[k + r->cnt - 1];

	r->tid = ak0->sid>>1, r->rev = ak0->sid&1;
	r->ts = ak0->tpos + 1 - ak0->len;
	r->te = ak1->tpos + 1;
	if (!r->rev) { // forward strand
		r->qs = ak0->qpos + 1 - ak0->len;
		r->qe = ak1->qpos + 1;
	} else { // reverse strand
		r->qs = qlen - (ak1->qpos + 1);
		r->qe = qlen - (ak0->qpos + 1 - ak0->len);
	}
	mb_cal_fuzzy_len(r, a);
}

int32_t mb_cal_high_cov(void *km, int32_t n, const mb_sai_t *sai, int32_t max_occ)
{
	int32_t i, n_hi = 0, hi_st, hi_en, hi_cov;
	uint64_t *b;
	for (i = 0; i < n; ++i)
		if (sai[i].size > max_occ)
			++n_hi;
	if (n_hi == 0) return 0;
	b = Kmalloc(km, uint64_t, n_hi);
	for (i = 0, n_hi = 0; i < n; ++i)
		if (sai[i].size > max_occ)
			b[n_hi++] = sai[i].info;
	radix_sort_mb64(b, b + n_hi);
	hi_st = b[0]>>32, hi_en = (int32_t)b[0], hi_cov = 0;
	for (i = 1; i < n_hi; ++i) {
		int32_t st = b[i]>>32, en = (int32_t)b[i];
		if (st > hi_en) {
			hi_cov += hi_en - hi_st;
			hi_st = st, hi_en = en;
		} else hi_en = hi_en > en? hi_en : en;
	}
	hi_cov += hi_en - hi_st;
	kfree(km, b);
	return hi_cov;
}

void mb_sync_high_cov(int32_t n, mb_hit_t *h)
{
	int32_t i, max_frac = 0;
	for (i = 0; i < n; ++i)
		max_frac = max_frac > h[i].frac_high? max_frac : h[i].frac_high;
	for (i = 0; i < n; ++i)
		h[i].frac_high = max_frac;
}

mb_hit_t *mb_gen_hit(void *km, uint32_t hash, int qlen, const l2b_t *l2b, int n_u, uint64_t *u, mb_anchor_t *a)
{ // convert chains to hits
	mb128_t *z, tmp;
	mb_hit_t *r;
	int i, k;

	if (n_u <= 0) return 0;

	// sort by score
	z = Kmalloc(km, mb128_t, n_u);
	for (i = k = 0; i < n_u; ++i) {
		uint32_t h;
		h = (uint32_t)mb_hash64((mb_hash64(a[k].tpos) + mb_hash64(a[k].qpos)) ^ hash);
		z[i].x = u[i] ^ h; // u[i] -- higher 32 bits: chain score; lower 32 bits: number of anchors
		z[i].y = (uint64_t)k << 32 | (int32_t)u[i];
		k += (int32_t)u[i];
	}
	radix_sort_mb128x(z, z + n_u);
	for (i = 0; i < n_u>>1; ++i) // reverse, s.t. larger score first
		tmp = z[i], z[i] = z[n_u-1-i], z[n_u-1-i] = tmp;

	// populate r[]
	r = (mb_hit_t*)calloc(n_u, sizeof(mb_hit_t));
	for (i = 0; i < n_u; ++i) {
		mb_hit_t *ri = &r[i];
		ri->id = i;
		ri->parent = MB_PARENT_UNSET;
		ri->score = ri->score0 = z[i].x >> 32;
		ri->hash = (uint32_t)z[i].x;
		ri->cnt = (int32_t)z[i].y;
		ri->as = z[i].y >> 32;
		mb_hit_set_coor(ri, qlen, l2b, a);
		ri->is_alt = l2b->ctg[ri->tid].is_alt;
	}
	kfree(km, z);
	return r;
}

void mb_split_hit(mb_hit_t *r, mb_hit_t *r2, int n, int qlen, mb_anchor_t *a, const l2b_t *l2b)
{
	if (n <= 0 || n >= r->cnt) return;
	*r2 = *r;
	r2->id = -1;
	r2->sam_pri = 0;
	r2->p = 0;
	r2->split_inv = 0;
	r2->cnt = r->cnt - n;
	r2->score = (int32_t)(r->score * ((float)r2->cnt / r->cnt) + .499);
	r2->as = r->as + n;
	if (r->parent == r->id) r2->parent = MB_PARENT_TMP_PRI;
	mb_hit_set_coor(r2, qlen, l2b, a);
	r->cnt -= r2->cnt;
	r->score -= r2->score;
	mb_hit_set_coor(r, qlen, l2b, a);
	r->split |= 1, r2->split |= 2;
}

void mb_sync_hits(void *km, int n_regs, mb_hit_t *regs)
{
	int *tmp, i, max_id = -1, n_tmp;
	if (n_regs <= 0) return;
	for (i = 0; i < n_regs; ++i)
		max_id = max_id > regs[i].id? max_id : regs[i].id;
	n_tmp = max_id + 1;
	tmp = (int*)kmalloc(km, n_tmp * sizeof(int));
	for (i = 0; i < n_tmp; ++i) tmp[i] = -1;
	for (i = 0; i < n_regs; ++i)
		if (regs[i].id >= 0) tmp[regs[i].id] = i;
	for (i = 0; i < n_regs; ++i) {
		mb_hit_t *r = &regs[i];
		r->id = i;
		if (r->parent == MB_PARENT_TMP_PRI)
			r->parent = i;
		else if (r->parent >= 0 && tmp[r->parent] >= 0)
			r->parent = tmp[r->parent];
		else r->parent = MB_PARENT_UNSET;
	}
	kfree(km, tmp);
	mb_set_sam_pri(n_regs, regs, 0); // this flag will be overwritten later anyway
}

/**********************************
 * Set primary and secondary hits *
 **********************************/

static int update_sub(mb_hit_t *ri, mb_hit_t *rp, float mask_level, int mask_len, int sub_diff, int uncov_len)
{
	int si = ri->qs, ei = ri->qe, sj = rp->qs, ej = rp->qe, min, max, ol;
	if (ej <= si || sj >= ei) return 0;
	min = ej - sj < ei - si? ej - sj : ei - si;
	max = ej - sj > ei - si? ej - sj : ei - si;
	ol = ej <= si || sj >= ei? 0 : (ej < ei? ej : ei) - (sj > si? sj : si);
	if ((double)ol / min - (double)uncov_len / max > mask_level && uncov_len <= mask_len) {
		int cnt_sub = 0, sci = ri->score;
		ri->parent = rp->parent;
		rp->subsc = rp->subsc > sci? rp->subsc : sci;
		if (rp->p && ri->p && (rp->tid != ri->tid || rp->ts != ri->ts || rp->te != ri->te || ol != min)) { // the last condition excludes identical hits after DP
			sci = ri->p->dp_max;
			rp->p->dp_max2 = rp->p->dp_max2 > sci? rp->p->dp_max2 : sci;
			if (rp->p->dp_max - ri->p->dp_max <= sub_diff) cnt_sub = 1;
		}
		if (cnt_sub) ++rp->n_sub;
		return 1;
	} else return 0;
}

void mb_set_parent(void *km, float mask_level, int mask_len, int n, mb_hit_t *r, int sub_diff, int hard_mask_level)
{ // TODO: re-examine the logic for variable-length seeds
	int i, j, k, *w;
	uint64_t *cov;
	if (n <= 0) return;
	for (i = 0; i < n; ++i) r[i].id = i;
	cov = Kmalloc(km, uint64_t, n);
	w = Kmalloc(km, int, n);
	w[0] = 0, r[0].parent = 0;
	for (i = 1, k = 1; i < n; ++i) {
		mb_hit_t *ri = &r[i];
		int si = ri->qs, ei = ri->qe, n_cov = 0, uncov_len = 0, max_ol, max_j, n_par = 0;
		if (hard_mask_level) goto skip_uncov;
		for (j = 0; j < k; ++j) {
			const mb_hit_t *rp = &r[w[j]];
			int sj = rp->qs, ej = rp->qe;
			if (ej <= si || sj >= ei) continue;
			if (sj < si) sj = si;
			if (ej > ei) ej = ei;
			cov[n_cov++] = (uint64_t)sj<<32 | ej;
		}
		if (n_cov == 0) {
			goto add_primary;
		} else {
			int j, x = si;
			radix_sort_mb64(cov, cov + n_cov);
			for (j = 0; j < n_cov; ++j) {
				if ((int)(cov[j]>>32) > x) uncov_len += (cov[j]>>32) - x;
				x = (int32_t)cov[j] > x? (int32_t)cov[j] : x;
			}
			if (ei > x) uncov_len += ei - x;
		}
skip_uncov:
		for (j = 0, max_ol = 0, max_j = -1; j < k; ++j) { // find the parent with the maximum overlap
			const mb_hit_t *rp = &r[w[j]];
			int sj = rp->qs, ej = rp->qe;
			int ol = ej <= si || sj >= ei? 0 : (ej < ei? ej : ei) - (sj > si? sj : si);
			if (max_ol < ol) max_ol = ol, max_j = j;
		}
		if (max_j >= 0) {
			n_par += update_sub(ri, &r[w[max_j]], mask_level, mask_len, sub_diff, uncov_len);
			for (j = 0; j < k && n_par == 0; ++j) // if no parent found on the longest overlap, try more
				n_par += update_sub(ri, &r[w[j]], mask_level, mask_len, sub_diff, uncov_len);
		}
add_primary:
		if (n_par == 0) w[k++] = i, ri->parent = i, ri->n_sub = 0;
	}
	kfree(km, cov);
	kfree(km, w);
}

/* Mark the SAM primary among the group representatives (parent==id).
 *
 * Selection is per-read: the 5'-most representative (smallest query start) when
 * is_primary5 is set, otherwise the first representative by index.  The pairing
 * pass does not disambiguate the primary here -- upstream sets sam_pri on the
 * pair-chosen endpoint separately (see the paired branch in pe.c). */
int32_t mb_set_sam_pri(int32_t n, mb_hit_t *r, int32_t is_primary5)
{
	int32_t i, new_pri, n_pri = 0, min_i = -1, min_qs = -1, first_i = -1;
	if (n <= 0) return -1;
	for (i = 0; i < n; ++i) {
		r[i].sam_pri = 0;
		if (r[i].id != r[i].parent) continue;
		if (++n_pri == 1) first_i = i;
		if (min_qs < 0 || r[i].qs < min_qs)
			min_i = i, min_qs = r[i].qs;
	}
	assert(n_pri > 0);
	new_pri = is_primary5? min_i : first_i;
	r[new_pri].sam_pri = 1;
	return new_pri;
}

/* Check whether hit r co-locates with any of the n_kept placements in kpl[].
 * Co-location is the multi-interval test (mb_places_colocate): any sub-interval
 * of r matches any sub-interval of a kept placement (same pri_tid, rev,
 * |Δst| <= lift_tol).  With alt_only set, only a kept placement of an ALT hit
 * (kalt[j]) counts; kalt may be NULL when alt_only is 0. */
static int mb_place_matches_any(const l2b_t *l2b, const mb_hit_t *r,
                                const mb_place_t *kpl, const uint8_t *kalt, int n_kept,
                                int alt_only, int lift_tol)
{
	mb_place_t pl;
	int j;
	if (n_kept == 0) return 0;
	pl = mb_hit_place(l2b, r);   /* coarse: r->p may be NULL (pre-DP) */
	if (!pl.liftable) return 0;
	for (j = 0; j < n_kept; ++j)
		if ((!alt_only || kalt[j]) && mb_places_colocate(&kpl[j], &pl, lift_tol)) return 1;
	return 0;
}

/* Whether two placements could share a liftover group in mb_reconcile_alt():
 * at least one is an ALT hit, their query spans overlap, and they co-locate. */
static inline int mb_place_pair_groups(const mb_place_t *a, int a_alt, int32_t a_qs, int32_t a_qe,
                                       const mb_place_t *b, int b_alt, int32_t b_qs, int32_t b_qe, int lift_tol)
{
	return (a_alt || b_alt) && a_qs < b_qe && b_qs < a_qe && mb_places_colocate(a, b, lift_tol);
}

/* Whether pruned hit r is an alternate placement of its parent's locus: r pairs
 * with the parent and with every other kept placement that pairs with it.
 * mb_reconcile_alt() unites groups only if every cross pair could share a group,
 * and whichever of those placements end up in the parent's group, r then fits
 * all of them.  An ALT hit lifting onto one primary copy of a tandem repeat does
 * not make the other copy, within the tolerance, part of the same locus.
 *
 * Only pairing with the parent itself counts.  A kept group that r could join
 * without its parent may compete for less than r does, for example through a
 * split segment that lifts to where r starts but has a lower DP score or barely
 * overlaps the parent's query bases.  When it competes for as much, recording
 * r's score as well changes nothing, since reconciliation takes the maximum.
 *
 * The kept placements are kpl[0,n_kept); ki[j] is the hit index of placement j.
 * The parent is self-parented, so it is among them if it is liftable. */
static int mb_place_groups_with_parent(const l2b_t *l2b, const mb_hit_t *r,
                                       const mb_place_t *kpl, const uint8_t *kalt,
                                       const int32_t *kqs, const int32_t *kqe, const int32_t *ki, int n_kept, int lift_tol)
{
	mb_place_t pl;
	int j, k;
	for (j = 0; j < n_kept && ki[j] != r->parent; ++j) {}
	if (j == n_kept) return 0;
	pl = mb_hit_place(l2b, r);
	if (!pl.liftable) return 0;
	if (!mb_place_pair_groups(&pl, r->is_alt, r->qs, r->qe, &kpl[j], kalt[j], kqs[j], kqe[j], lift_tol)) return 0;
	for (k = 0; k < n_kept; ++k) {
		if (k == j || !mb_place_pair_groups(&kpl[j], kalt[j], kqs[j], kqe[j], &kpl[k], kalt[k], kqs[k], kqe[k], lift_tol)) continue;
		if (!mb_place_pair_groups(&pl, r->is_alt, r->qs, r->qe, &kpl[k], kalt[k], kqs[k], kqe[k], lift_tol)) return 0;
	}
	return 1;
}

void mb_select_sub(void *km, float pri_ratio, int min_diff, int best_n, int *n_, mb_hit_t *r,
                   const l2b_t *l2b, int lift_tol)
{
	if (pri_ratio > 0.0f && *n_ > 0) {
		int i, k, n = *n_, n_2nd = 0;
		uint8_t *keep = Kcalloc(km, uint8_t, n);
		/* Pass 1: existing keep logic, except that an alternate placement of a
		 * kept locus does not spend the best_n budget, plus record each kept
		 * hit's lifted placement so pass 2 can find kept primaries that sit at
		 * higher indices than their ALT twins. */
		mb_place_t *kept_pl = 0;
		uint8_t *kept_alt = 0;
		int32_t *kept_qs = 0, *kept_qe = 0, *kept_i = 0;
		int n_kept = 0;
		/* The survival guard below can only fire on an ALT hit, and hit->is_alt is
		 * copied from l2b->ctg[tid].is_alt -- so with no .alt loaded no hit is ever
		 * ALT, kept_pl is written but never read, and every mb_hit_place() call is
		 * wasted. Gating on the contig count keeps that cost off the common path;
		 * `l2b` itself is the sequence index and is always present. */
		int use_lift = l2b && l2b->n_alt_ctg > 0;
		if (use_lift) {
			kept_pl = Kmalloc(km, mb_place_t, n); /* worst-case: all kept */
			kept_alt = Kmalloc(km, uint8_t, n);
			kept_qs = Kmalloc(km, int32_t, n);
			kept_qe = Kmalloc(km, int32_t, n);
			kept_i = Kmalloc(km, int32_t, n);
			/* km == NULL (MB_F_NO_KALLOC) is libc malloc, which can fail.
			 * Selecting as without a .alt would drop ALT twins and change the
			 * output, so this is fatal, as in mb_reconcile_alt(). */
			if (!kept_pl || !kept_alt || !kept_qs || !kept_qe || !kept_i) mb_alt_oom(__func__);
		}
		if (use_lift) {
			/* Every self-parented hit is kept unconditionally, so record those
			 * placements first: a twin can sit at a lower index than the
			 * primary it lifts onto. */
			for (i = 0; i < n; ++i) {
				if (r[i].parent == i || r[i].inv) {
					mb_place_t pl = mb_hit_place(l2b, &r[i]);
					if (pl.liftable) kept_i[n_kept] = i, kept_alt[n_kept] = r[i].is_alt, kept_qs[n_kept] = r[i].qs, kept_qe[n_kept] = r[i].qe, kept_pl[n_kept++] = pl;
				}
			}
		}
		for (i = 0; i < n; ++i) {
			int p = r[i].parent;
			if (p == i || r[i].inv) {
				keep[i] = 1;
			} else if (r[i].score >= r[p].score * pri_ratio || r[i].score + min_diff >= r[p].score) {
				if (!(r[i].qs == r[p].qs && r[i].qe == r[p].qe && r[i].tid == r[p].tid && r[i].ts == r[p].ts && r[i].te == r[p].te)) {
					/* An alternate placement of a locus already kept -- an ALT twin
					 * of a kept hit, or a primary-assembly hit whose ALT twin is
					 * kept -- is grouped with it later and adds no competing
					 * locus, so it does not spend the best_n secondary budget.
					 * Spending it would let a locus with many ALT haplotypes crowd
					 * a genuinely distinct near-tied locus out of the hit list, and
					 * with it the only evidence that the read is ambiguous. */
					if (use_lift && mb_place_matches_any(l2b, &r[i], kept_pl, kept_alt, n_kept, !r[i].is_alt, lift_tol))
						keep[i] = 1;
					else if (n_2nd < best_n)
						keep[i] = 1, ++n_2nd;
				}
			}
			if (use_lift && keep[i] && !(p == i || r[i].inv)) {
				/* Record kept secondaries too (self-parented hits were recorded
				 * above).  A non-ALT hit's "lifted" placement is its own position,
				 * which is exactly the target co-location ALT twins must match. */
				mb_place_t pl = mb_hit_place(l2b, &r[i]);
				if (pl.liftable) kept_i[n_kept] = i, kept_alt[n_kept] = r[i].is_alt, kept_qs[n_kept] = r[i].qs, kept_qe[n_kept] = r[i].qe, kept_pl[n_kept++] = pl;
			}
		}
		/* Pass 2 (survival guard): for each not-yet-kept ALT hit, force-keep it
		 * if its lifted placement co-locates with any already-kept hit.  This is
		 * intentionally generous: over-keeping is cheap; the authoritative grouping
		 * happens later.  Never make this tolerance tighter than MB_LIFT_TOL. */
		if (use_lift) {
			/* --dbg-no-alt-survive ablates just this guard (testing), so a fixture
			 * can assert the RED state (twin dropped) as well as the GREEN one. */
			int ablate = (kom_dbg_flag & MB_DBG_NO_ALT_SURVIVE) != 0;
			int n_all = n_kept; /* n_kept plus the hits force-kept here */
			if (!ablate) for (i = 0; i < n; ++i) {
				if (!keep[i] && r[i].is_alt) {
					if (mb_place_matches_any(l2b, &r[i], kept_pl, kept_alt, n_kept, 0, lift_tol)) {
						keep[i] = 1;
						kept_i[n_all] = i, kept_alt[n_all] = 1, kept_qs[n_all] = r[i].qs, kept_qe[n_all] = r[i].qe, kept_pl[n_all++] = mb_hit_place(l2b, &r[i]);
					}
				}
			}
			/* A pruned hit at a locus no kept hit occupies is still evidence that
			 * the read is ambiguous.  mb_set_parent() already counted it in its
			 * parent's subsc/dp_max2, but mb_reconcile_alt() resets those to
			 * rebuild them from the surviving groups, so record it on the parent
			 * for reconciliation to keep.  Without this, -N 0 prunes a distinct
			 * tied locus, keeps the best hit's ALT twin, and the best hit ends up
			 * with no competitor at all.  Only a pruned hit that reconciliation
			 * would have grouped with its parent is not a competitor; sharing a
			 * position with a kept hit is not enough, since that hit may cover
			 * other query bases (a split segment) or be another primary-assembly
			 * hit (a tandem repeat within the tolerance). */
			for (i = 0; i < n; ++i) {
				mb_hit_t *rp;
				if (keep[i] || r[i].parent == i || r[i].parent < 0 || r[i].parent >= n) continue;
				if (mb_place_groups_with_parent(l2b, &r[i], kept_pl, kept_alt, kept_qs, kept_qe, kept_i, n_all, lift_tol)) continue;
				rp = &r[r[i].parent];
				if (r[i].score > rp->xsub_sc) rp->xsub_sc = r[i].score;
				/* as in update_sub(), the same alignment reached twice is not a competitor by DP score */
				if (r[i].tid == rp->tid && r[i].ts == rp->ts && r[i].te == rp->te
				    && ((r[i].qs >= rp->qs && r[i].qe <= rp->qe) || (r[i].qs <= rp->qs && r[i].qe >= rp->qe))) continue;
				if (r[i].p && r[i].p->dp_max > rp->xsub_dp) rp->xsub_dp = r[i].p->dp_max;
			}
			kfree(km, kept_pl); kfree(km, kept_alt); kfree(km, kept_qs); kfree(km, kept_qe); kfree(km, kept_i);
		}
		for (i = k = 0; i < n; ++i) {
			if (keep[i]) r[k++] = r[i];
			else if (r[i].p) free(r[i].p); // r->p is libc-allocated; free here before the pointer is lost
		}
		kfree(km, keep);
		if (k != n) mb_sync_hits(km, k, r);
		*n_ = k;
	}
}

/* True iff any hit is from an ALT contig.  The reconciliation pass is gated on
 * this so non-ALT reads (and any reference with no .alt loaded) pay nothing. */
int mb_any_alt(int n_hit, const mb_hit_t *hit)
{
	int i;
	for (i = 0; i < n_hit; ++i)
		if (hit[i].is_alt) return 1;
	return 0;
}

/* Two hits' DP-adjusted scores (dp_max if extended, else the chaining score). */
static inline int32_t mb_hit_dpscore(const mb_hit_t *h)
{
	return h->p ? h->p->dp_max : h->score;
}

/* Query spans [qs,qe) of two hits overlap (share at least one query base).
 * Non-overlapping spans are chimeric segments of the read, not competitors for
 * the same locus, so they must NOT contribute to one another's suboptimal. */
static inline int mb_qspan_overlap(const mb_hit_t *a, const mb_hit_t *b)
{
	return a->qs < b->qe && b->qs < a->qe;
}

/* mb_set_sam_pri() for a read that may have been through mb_reconcile_alt().
 *
 * mb_set_sam_pri() takes the first representative in array order, which is the
 * best one because hits are sorted by score.  Reconciliation breaks that: a
 * group is reported on its primary-assembly member, which can score below its
 * ALT twin and so sit after a lower-scoring split segment of the read, and the
 * split segment would become the SAM primary.  So, without -5, a read with an
 * ALT hit takes the representative whose group has the best member (the first
 * one on a tie), as the sort order does for a read without one.  -5 and reads
 * with no ALT hit go to mb_set_sam_pri() unchanged.  `grp` must have been set
 * by mb_reconcile_alt(), which runs on every read with an ALT hit. */
int32_t mb_set_sam_pri_alt(int32_t n, mb_hit_t *r, int32_t is_primary5)
{
	int32_t i, k, best = -1, best_sc = 0;
	if (is_primary5 || !mb_any_alt(n, r)) return mb_set_sam_pri(n, r, is_primary5);
	for (i = 0; i < n; ++i) {
		int32_t sc = INT32_MIN;
		r[i].sam_pri = 0;
		if (r[i].id != r[i].parent) continue;
		for (k = 0; k < n; ++k)
			if (r[k].grp == r[i].grp && mb_hit_dpscore(&r[k]) > sc) sc = mb_hit_dpscore(&r[k]);
		if (best < 0 || sc > best_sc) best = i, best_sc = sc;
	}
	assert(best >= 0);
	r[best].sam_pri = 1;
	return best;
}

/* Report that the scratch memory for ALT grouping could not be allocated, and
 * exit with status 1.  Carrying on without the groups would report wrong MAPQs
 * and primaries as if nothing had happened.  _Exit() rather than exit(): this
 * runs on a worker thread while the others are still mapping, so exit handlers
 * must not run under them. */
void mb_alt_oom(const char *func)
{
	fprintf(stderr, "[E::%s] out of memory while grouping ALT hits\n", func);
	_Exit(EXIT_FAILURE);
}

/* Post-extension liftover-group reconciliation (the heart of the ALT feature).
 *
 * Surviving hits are grouped by their lifted PLACEMENT (same pri_tid, same
 * strand on primary, and |Δlifted_st| <= MB_LIFT_TOL).  Each group represents
 * one primary locus; an ALT twin and the primary hit it lifts onto land in the
 * SAME group.  Within a group the representative (grp == id) is the
 * highest-DP-scoring member of the group's non-ALT members, or of its ALT
 * members if it has no non-ALT one: a non-ALT member outranks an ALT member
 * regardless of score (step 3).  The others become subordinates (grp and
 * parent := rep->id) so mb_set_sam_pri/mb_set_mapq treat them as secondary.
 * Group membership (`grp`) is kept apart from SAM classification (`parent`):
 * a competing group's representative stays its own group but is emitted as
 * secondary (step 4a).
 *
 * The MAPQ-critical step is recomputing the group-scoped suboptimal fields so a
 * read's MAPQ reflects the second-best GROUP, not an ALT twin of its own locus.
 * subsc / n_sub / dp_max2 were written by the :778/:784 mb_set_parent run as
 * running maxima/accumulators; here we ZERO them on every (post-grouping)
 * representative and recompute them for representatives ONLY, scoring each
 * OTHER group by its best member whose query span overlaps this rep:
 *   - dp_max2 = the best such group score
 *   - subsc   = the best such group's chain score (stock's unit for subsc, which
 *               mb_set_mapq compares with score0; dp_max2 is a DP score)
 *   - n_sub   = count of other groups whose score is within sub_diff of this rep
 * Intra-group members contribute nothing as competitors, but each member that
 * overlaps the rep passes on the competitors it recorded that are not in the
 * hit list (xsub_sc/xsub_dp: a distinct locus mb_select_sub pruned, or a
 * mate-rescue second peak), which raise subsc and dp_max2 but not n_sub.
 * A hit promoted from subordinate to
 * representative by the new grouping is zeroed too: it still carries stale
 * numbers from when it was a child under the old parent.
 *
 * Running out of memory is fatal: the process prints an error and exits with
 * status 1 (mb_alt_oom()); the function never returns with the hits ungrouped.
 *
 * @param l2b       span-lift index (.alt loaded; used by mb_hit_place)
 * @param n_hit     number of surviving hits
 * @param hit       the hits (modified in place: parent, subsc, n_sub, dp_max2)
 * @param sub_diff  score window for counting near-tied competing groups (n_sub);
 *                  matches the value passed to mb_set_parent in the driver.
 */
void mb_reconcile_alt(void *km, const l2b_t *l2b, int n_hit, mb_hit_t *hit, int sub_diff, int lift_tol)
{
	mb_place_t *pl;
	int *grp;     /* group id (union-find style, flattened) per hit */
	int *rep;     /* representative hit index per hit (== own index if rep) */
	int *opar, *gofs, *gmem;
	int32_t *gbest;
	uint8_t *top;
	int i, j;

	if (n_hit <= 0) return;

	/* Per-thread kalloc arena (lock-free); NOT libc malloc -- on ALT-heavy WGS
	 * this runs per read across all worker threads, and routing it through the
	 * shared allocator serialized them on the mimalloc arena lock (threads parked
	 * in __ulock_wait, parallelism 8.8x->6.8x).  Kmalloc/kfree on km is the
	 * codebase convention and is contention-free.  (km==NULL falls back to libc
	 * via the kalloc macros, preserving the MB_F_NO_KALLOC path.) */
	pl  = Kmalloc(km, mb_place_t, n_hit);
	grp = Kmalloc(km, int, n_hit);
	rep = Kmalloc(km, int, n_hit);
	opar = Kmalloc(km, int, n_hit);
	gbest = Kmalloc(km, int32_t, n_hit);
	top = Kcalloc(km, uint8_t, n_hit);
	gofs = Kcalloc(km, int, n_hit + 1);
	gmem = Kmalloc(km, int, n_hit);
	/* With km!=NULL the arena aborts when out of memory, but the km==NULL
	 * (MB_F_NO_KALLOC) path is libc malloc, which can return NULL. */
	if (!pl || !grp || !rep || !opar || !gbest || !top || !gofs || !gmem) mb_alt_oom(__func__);

	/* 1. lifted placement of every hit. */
	for (i = 0; i < n_hit; ++i)
		pl[i] = mb_hit_place(l2b, &hit[i]);

	/* 2. group by lifted placement via transitive close-up: for each co-locating
	 * pair in different groups, unite the groups -- but only after an all-cross-
	 * pairs guard (the t/u loops below) confirms EVERY member pair co-locates AND
	 * query-overlaps, which is what stops chimeric segments and paralogs from
	 * drifting together.  Unliftable hits never match and stay singletons.
	 *
	 * Complexity: the guard makes a single merge O(n_hit^2), so the loop is
	 * O(n_hit^4) in the worst case, NOT O(n_hit^2).  In practice it stays near
	 * O(n_hit^2): (a) n_hit is small -- mb_select_sub keeps the self-parented
	 * hits, at most best_n (-N) other secondaries, and the ALT twins of loci it
	 * kept, and even a 40-copy segdup measured n_hit=41 (out_n only limits what
	 * is printed, and max_occ only limits seed positions); (b) the
	 * `grp[j]==grp[i]` short-circuit skips within-group pairs, and hits of one
	 * read that co-locate also query-overlap, so they merge on first contact and
	 * collapse to one group instead of re-triggering the guard.  A true union-
	 * find would drop the exponent but cannot express the all-cross-pairs guard
	 * (it unites on a single edge), so it would merge groups this must keep apart.
	 * If a profile ever shows this hot, cap n_hit rather than change the grouping
	 * semantics. */
	for (i = 0; i < n_hit; ++i) grp[i] = i;            /* initially own group */
	for (i = 0; i < n_hit; ++i) {
		if (!pl[i].liftable) continue;
		for (j = 0; j < i; ++j) {
			if (!pl[j].liftable) continue;
			if (grp[j] == grp[i]) continue;
			if (mb_places_colocate(&pl[i], &pl[j], lift_tol)) {
				/* Candidate merge of i's group (old) into j's group (neu).
				 * Two hits are the SAME read alignment on primary vs ALT only
				 * if they CO-LOCATE (share a lifted sub-interval: same pri_tid,
				 * same strand, |Δst| <= MB_LIFT_TOL) AND their query spans
				 * overlap.  Grouping is by transitive relabel for clarity, but
				 * transitivity can drift: A~B and B~C may collapse A,C even when
				 * A,C do not co-locate or have disjoint query spans (chimeric
				 * segments).  Guard by requiring EVERY cross-pair between the two
				 * groups to satisfy BOTH conditions before uniting them.  The
				 * sub-interval co-location requirement preserves paralog safety:
				 * a breakpoint-spanning ALT hit joins via its matching
				 * sub-interval, but two distinct primary loci (single, far-apart
				 * sub-placements) still never share one.
				 *
				 * A group also holds at most one primary-assembly hit.  The
				 * tolerance is for an ALT hit's lift; two primary hits are placed
				 * directly, so two that fall within it (a tandem repeat shorter
				 * than --alt-lift-tol) are distinct loci, as they are without an
				 * ALT file, and must keep competing for MAPQ. */
				int old = grp[i], neu = grp[j], t, u, ok = 1;
				for (t = 0; t < n_hit && ok; ++t) {
					if (grp[t] != old) continue;
					for (u = 0; u < n_hit; ++u) {
						if (grp[u] != neu) continue;
						if ((!hit[t].is_alt && !hit[u].is_alt)
						    || !mb_qspan_overlap(&hit[t], &hit[u])
						    || !mb_places_colocate(&pl[t], &pl[u], lift_tol)) {
							ok = 0; break;
						}
					}
				}
				if (ok) {
					/* merge i's group into j's group: relabel every member. */
					for (t = 0; t < n_hit; ++t)
						if (grp[t] == old) grp[t] = neu;
				}
			}
		}
	}

	/* 3. representative per group -- determined AFTER the new grouping.  Within a
	 *    group every member is the SAME primary locus, so the primary-assembly
	 *    (non-ALT) member is the representative the read is reported on: an ALT
	 *    copy is an ALTERNATE of this locus, never a "better" locus, so a non-ALT
	 *    member outranks an ALT member REGARDLESS of DP score.  DP score (then
	 *    larger hash) decides only between members of the same is_alt class. */
	for (i = 0; i < n_hit; ++i) rep[i] = grp[i];   /* seed with the label index */
	for (i = 0; i < n_hit; ++i) {
		int g = grp[i], r = rep[g];
		int32_t si = mb_hit_dpscore(&hit[i]), sr = mb_hit_dpscore(&hit[r]);
		int better;
		if (hit[i].is_alt != hit[r].is_alt) better = (!hit[i].is_alt); /* prefer non-ALT */
		else if (si != sr) better = (si > sr);
		else better = (hit[i].hash > hit[r].hash);
		if (better) rep[g] = i;
	}

	/* 4a. record group membership, then derive SAM classification (`parent`).
	 *
	 * The two are separate.  `grp` is the liftover group (the representative's
	 * id) and drives MAPQ and pairing; `parent` decides secondary versus
	 * primary/supplementary.  Members wire to their representative.  A
	 * representative stays self-parented only if its group holds a hit that
	 * mb_set_parent() left self-parented (the read's best placement, or a split
	 * segment of it).  Any other representative is a competing placement of the
	 * same read bases: it hangs under the representative of the group that
	 * holds its old parent, so it is emitted as secondary and is kept out of
	 * supplementary records and SA.  mb_set_parent() parents only to
	 * self-parented hits, whose groups are therefore top-level, so this is one
	 * level deep and cannot cycle.
	 *
	 * mb_set_parent() picked which placement is on top by per-hit score, but a
	 * group competes by its best member (4c), so a top-level representative and
	 * the competing representatives under it are re-ranked by (group best,
	 * representative's own score, primary assembly before ALT, hash): on a tie
	 * between groups the read is reported on the representative that fits it
	 * best, and on the primary assembly when that too ties. */
	{
		for (i = 0; i < n_hit; ++i) {
			int p = hit[i].parent;
			/* ids are array indices here (mb_set_parent/mb_sync_hits ran last) */
			opar[i] = p >= 0 && p < n_hit && hit[p].id == p? p : i;
			if (opar[i] == i) top[grp[i]] = 1;
		}
		for (i = 0; i < n_hit; ++i) {
			int g = grp[i], r = rep[g];
			hit[i].grp = hit[r].id;
			if (r != i) hit[i].parent = hit[r].id;
			else if (top[g]) hit[i].parent = hit[i].id;
			else hit[i].parent = hit[rep[grp[opar[i]]]].id;
		}
		for (i = 0; i < n_hit; ++i) gbest[i] = INT32_MIN;
		for (i = 0; i < n_hit; ++i)
			if (mb_hit_dpscore(&hit[i]) > gbest[grp[i]]) gbest[grp[i]] = mb_hit_dpscore(&hit[i]);
		for (i = 0; i < n_hit; ++i) {
			int t = i, b = i, k;
			if (rep[grp[t]] != t || hit[t].parent != hit[t].id) continue;   /* top-level reps */
			for (k = 0; k < n_hit; ++k) {   /* competing reps hanging under t */
				int32_t gk, gb, sk, sb;
				if (k == t || rep[grp[k]] != k || hit[k].parent != hit[t].id) continue;
				gk = gbest[grp[k]], gb = gbest[grp[b]];
				sk = mb_hit_dpscore(&hit[k]), sb = mb_hit_dpscore(&hit[b]);
				if (gk != gb) { if (gk > gb) b = k; }
				else if (sk != sb) { if (sk > sb) b = k; }
				else if (hit[k].is_alt != hit[b].is_alt) { if (!hit[k].is_alt) b = k; }
				else if (hit[k].hash > hit[b].hash) b = k;
			}
			if (b == t) continue;
			for (k = 0; k < n_hit; ++k)
				if (hit[k].parent == hit[t].id) hit[k].parent = hit[b].id;
			hit[b].parent = hit[b].id;
		}
	}

	/* 4b. ZERO the suboptimal fields on every post-grouping representative
	 *     (including ones promoted from subordinate) before recomputing -- the
	 *     :778/:784 run left running maxima/accumulators that must be RESET. */
	for (i = 0; i < n_hit; ++i) {
		if (rep[grp[i]] != i) continue;            /* representatives only */
		hit[i].subsc = 0;
		hit[i].n_sub = 0;
		if (hit[i].p) hit[i].p->dp_max2 = 0;
	}

	/* 4c. recompute over REPRESENTATIVES ONLY: each rep's suboptimal comes from
	 *     every OTHER group, scored as the best member of that group whose query
	 *     span overlaps the rep (chimeric, i.e. non-overlapping, segments are not
	 *     competitors).  A group's reporting representative is its non-ALT
	 *     member, which can score below an ALT twin in the same group; the read
	 *     fits that locus as well as the group's best member, so groups are
	 *     scored by their best member on BOTH sides of the comparison: the rep's
	 *     own group by its best overlapping member (`own`), each competitor
	 *     likewise.  MAPQ reads the rep's own dp_max, so the competing score is
	 *     stored shifted by the rep's deficit to its own group's best (`lead`):
	 *     dp_max - dp_max2 is then the gap between the two groups.  Chain
	 *     scores go to subsc by the same rule, with their own deficit (`cown`,
	 *     `clead`): they are on another scale than DP scores.  Each group
	 *     counts once toward n_sub however many of its members overlap, and
	 *     intra-group members are not competitors (but see xsub below). */
	{
		/* Members of each group, listed once (a counting sort on the group
		 * label), so a representative scans only the members of each competing
		 * group instead of every hit per group: O(R*n_hit) rather than
		 * O(R^2*n_hit) for R representatives.  With a large -N (best_n) R can
		 * reach the hundreds on a read with many exact copies. */
		for (i = 0; i < n_hit; ++i) ++gofs[grp[i] + 1];
		for (i = 0; i < n_hit; ++i) gofs[i + 1] += gofs[i];
		for (i = 0; i < n_hit; ++i) gmem[gofs[grp[i]]++] = i;
		for (i = n_hit; i > 0; --i) gofs[i] = gofs[i - 1];   /* restore the starts */
		gofs[0] = 0;
		for (i = 0; i < n_hit; ++i) {
			mb_hit_t *ri = &hit[i];
			int32_t own, lead, cown, clead, k, m;
			if (rep[grp[i]] != i) continue;            /* ri is a representative */
			for (m = gofs[grp[i]], own = mb_hit_dpscore(ri), cown = ri->score; m < gofs[grp[i] + 1]; ++m) {
				k = gmem[m];
				if (!mb_qspan_overlap(ri, &hit[k])) continue;
				if (mb_hit_dpscore(&hit[k]) > own) own = mb_hit_dpscore(&hit[k]);
				if (hit[k].score > cown) cown = hit[k].score;
			}
			lead = own - mb_hit_dpscore(ri), clead = cown - ri->score;
			for (j = 0; j < n_hit; ++j) {
				int32_t sj = 0, cj = 0, found = 0, s2;
				if (rep[grp[j]] != j) continue;        /* j stands for its group */
				if (grp[j] == grp[i]) continue;        /* same group: not a competitor */
				for (m = gofs[grp[j]]; m < gofs[grp[j] + 1]; ++m) {
					int32_t sk;
					k = gmem[m];
					if (!mb_qspan_overlap(ri, &hit[k])) continue;
					sk = mb_hit_dpscore(&hit[k]);
					if (!found || sk > sj) sj = sk;
					if (!found || hit[k].score > cj) cj = hit[k].score;
					found = 1;
				}
				if (!found) continue;                  /* no member overlaps ri */
				/* competitor relative to this rep's own score; keep it positive so
				 * a present competitor is never mistaken for "none" (dp_max2 == 0) */
				s2 = sj - lead > 0? sj - lead : 1;
				cj = cj - clead > 0? cj - clead : 1;
				if (cj > ri->subsc) ri->subsc = cj;
				if (ri->p && s2 > ri->p->dp_max2) ri->p->dp_max2 = s2;
				/* n_sub counts near-tied competing groups: the competitor is within
				 * sub_diff of this group's best (mirrors the dp_max-dp_max <=
				 * sub_diff test in update_sub). */
				if (own - sj <= sub_diff) ++ri->n_sub;
			}
			/* Competitors that are not in the hit list: a distinct locus
			 * mb_select_sub() pruned, or a mate-rescue window's second peak
			 * (xsub_sc/xsub_dp, recorded on the group's members).  Their scores
			 * are absolute, so shift them like any other competitor's. */
			for (m = gofs[grp[i]]; m < gofs[grp[i] + 1]; ++m) {
				const mb_hit_t *hk = &hit[gmem[m]];
				if (!mb_qspan_overlap(ri, hk)) continue;
				if (hk->xsub_sc > 0) {
					int32_t c2 = hk->xsub_sc - clead > 0? hk->xsub_sc - clead : 1;
					if (c2 > ri->subsc) ri->subsc = c2;
				}
				if (ri->p && hk->xsub_dp > 0) {
					int32_t s2 = hk->xsub_dp - lead > 0? hk->xsub_dp - lead : 1;
					if (s2 > ri->p->dp_max2) ri->p->dp_max2 = s2;
				}
			}
		}
	}

	kfree(km, pl); kfree(km, grp); kfree(km, rep); kfree(km, opar);
	kfree(km, gbest); kfree(km, top); kfree(km, gofs); kfree(km, gmem);
}

void mb_hit_sort(void *km, int *n_regs, mb_hit_t *r)
{
	int32_t i, n_aux, n = *n_regs;
	mb128_t *aux;
	mb_hit_t *t;

	if (n <= 1) return;
	aux = (mb128_t*)kmalloc(km, (size_t)n * 16);
	t = (mb_hit_t*)kmalloc(km, (size_t)n * sizeof(mb_hit_t));
	for (i = n_aux = 0; i < n; ++i) {
		if (r[i].inv || r[i].cnt >= 0) {
			int score = r[i].p? r[i].p->dp_max : r[i].score;
			aux[n_aux].x = (uint64_t)score << 32 | r[i].hash;
			aux[n_aux++].y = i;
		} else if (r[i].p) {
			free(r[i].p);
			r[i].p = 0;
		}
	}
	radix_sort_mb128x(aux, aux + n_aux);
	for (i = n_aux - 1; i >= 0; --i)
		t[n_aux - 1 - i] = r[aux[i].y];
	memcpy(r, t, sizeof(mb_hit_t) * n_aux);
	*n_regs = n_aux;
	kfree(km, aux);
	kfree(km, t);
}

void mb_filter_hits(const mb_opt_t *opt, int qlen, int *n_regs, mb_hit_t *regs)
{
	int i, k;
	for (i = k = 0; i < *n_regs; ++i) {
		mb_hit_t *r = &regs[i];
		int flt = r->flt;
		if (r->p) {
			if (r->mlen < opt->min_chain_score) flt = 1;
			else if (r->p->dp_max < opt->min_dp_max * opt->a) flt = 1;
			if (flt) free(r->p);
		}
		if (!flt) {
			if (k < i) regs[k++] = regs[i];
			else ++k;
		}
	}
	*n_regs = k;
}

int mb_squeeze_a(void *km, int n_regs, mb_hit_t *regs, mb_anchor_t *a)
{
	int i, as = 0;
	uint64_t *aux;
	aux = (uint64_t*)kmalloc(km, (size_t)n_regs * 8);
	for (i = 0; i < n_regs; ++i)
		aux[i] = (uint64_t)regs[i].as << 32 | i;
	radix_sort_mb64(aux, aux + n_regs);
	for (i = 0; i < n_regs; ++i) {
		mb_hit_t *r = &regs[(int32_t)aux[i]];
		if (r->as != as) {
			memmove(&a[as], &a[r->as], (size_t)r->cnt * sizeof(mb_anchor_t));
			r->as = as;
		}
		as += r->cnt;
	}
	kfree(km, aux);
	return as;
}

/*******************
 * Mapping quality *
 *******************/

static void mb_set_inv_mapq(void *km, int n_regs, mb_hit_t *regs)
{
	int i, n_aux;
	mb128_t *aux;
	if (n_regs < 3) return;
	for (i = 0; i < n_regs; ++i)
		if (regs[i].inv) break;
	if (i == n_regs) return; // no inversion hits

	aux = Kmalloc(km, mb128_t, n_regs);
	for (i = n_aux = 0; i < n_regs; ++i)
		if (regs[i].parent == i || regs[i].parent < 0)
			aux[n_aux].y = i, aux[n_aux++].x = (uint64_t)regs[i].tid << 32 | regs[i].ts;
	radix_sort_mb128x(aux, aux + n_aux);

	for (i = 1; i < n_aux - 1; ++i) {
		mb_hit_t *inv = &regs[aux[i].y];
		if (inv->inv) {
			mb_hit_t *l = &regs[aux[i-1].y];
			mb_hit_t *r = &regs[aux[i+1].y];
			inv->mapq = l->mapq < r->mapq? l->mapq : r->mapq;
		}
	}
	kfree(km, aux);
}

void mb_set_mapq(void *km, int32_t qlen, int n_regs, mb_hit_t *regs, int min_chain_sc, int match_sc, int is_sr, int max_sr_len)
{
	const int32_t mapQ_coef_len = 50;
	const double mapQ_coef_fac = 3.0; // should be log(mapQ_coef_len)), but bwa-mem uses 3.0 due to a bug. Let's match bwa-mem
	const double q_coef = 40.0f;
	int i;
	if (n_regs == 0) return;
	for (i = 0; i < n_regs; ++i) {
		mb_hit_t *r = &regs[i];
		if (r->inv) {
			r->mapq = 0;
		} else if (r->parent == r->id) {
			int mapq, mapq_sr, mapq_lr, subsc;
			double pen_chn = r->score > qlen * 0.1? 1.0 : 10.0 * r->score / qlen; // penalize chains with few matching bases
			subsc = r->subsc > min_chain_sc? r->subsc : min_chain_sc;
			if (r->p && r->p->dp_max2 > 0 && r->p->dp_max > 0) {
				double x, identity = (double)r->mlen / r->blen;
				// BWA-MEM formula for short reads
				x = r->blen < mapQ_coef_len? 1. : mapQ_coef_fac / log(r->blen);
				x *= identity * identity;
				mapq_sr = (int)(6.02 * x * x * (r->p->dp_max - r->p->dp_max2) / match_sc + .499f);
				// minimap2 formula for long reads
				x = (double)r->p->dp_max2 / r->p->dp_max;
				if (subsc > r->score0) x *= (double)subsc / r->score0;
				mapq_lr = (int)(pen_chn * identity * q_coef * (1.0 - x * x) * log((double)r->p->dp_max / match_sc));
				// final mapq
				if (is_sr) mapq = mapq_sr;
				else if (max_sr_len < 0) mapq = mapq_lr;
				else mapq = qlen < max_sr_len? mapq_sr : (int32_t)(mapq_lr - (mapq_lr - mapq_sr) * pow(2.0, 1.0 - (double)qlen / max_sr_len) + .499);
			} else { // minimap2 formula
				double x = (double)subsc / r->score0;
				if (r->p) {
					double identity = (double)r->mlen / r->blen;
					mapq = (int)(pen_chn * identity * q_coef * (1.0f - x) * log((double)r->p->dp_max / match_sc));
				} else {
					mapq = (int)(pen_chn * q_coef * (1.0f - x) * log(r->score));
				}
			}
			mapq -= (int)(4.343f * log(r->n_sub + 1) + .499f);
			mapq = mapq > 0? mapq : 0;
			if (r->seed_ratio < 50) mapq *= (double)r->seed_ratio * r->seed_ratio / 2500.0;
			r->mapq = mapq < 60? mapq : 60;
			if (r->p && r->p->dp_max > r->p->dp_max2 && r->mapq == 0) r->mapq = 1;
		} else r->mapq = 0;
	}
	mb_set_inv_mapq(km, n_regs, regs);
}

/************************
 * Core mapping routine *
 ************************/

static void mb_dbg_seed(int64_t n, const mb_sai_t *u, const char *qname)
{
	int64_t i;
	for (i = 0; i < n; ++i) {
		const mb_sai_t *p = &u[i];
		fprintf(stderr, "SD\t%s\t%d\t%d\t%ld\n", qname? qname : "*", (int32_t)(p->info>>32), (int32_t)p->info, (long)p->size);
	}
}

static void mb_dbg_anchor(const mb_idx_t *idx, int qlen, int64_t n, const mb_anchor_t *a, const char *qname)
{
	int64_t i;
	for (i = 0; i < n; ++i) {
		const mb_anchor_t *ai = &a[i];
		int rid = ai->sid >> 1;
		int rev = ai->sid & 1;
		int32_t qs = rev? qlen - 1 - ai->qpos : ai->qpos + 1 - ai->len;
		int64_t ts = ai->tpos + 1 - ai->len;
		fprintf(stderr, "AC\t%s\t%d\t%c\t%s\t%ld\t%d\n", qname? qname : "*", qs, "+-"[rev], idx->l2b->ctg[rid].name, (long)ts, ai->len);
	}
}

mb_hit_t *mb_map_sai(const mb_opt_t *opt, const mb_idx_t *idx, int64_t qlen, const char *seq0, l2b_meth_t mt, mb_sai_v *u, int32_t *n_hit_, mb_tbuf_t *b, const char *qname)
{
	const int32_t min_rechain_len = 1000;
	const double min_rechain_ratio = 0.1;
	uint32_t hash;
	int32_t i, n_hit, hi_cov, is_sr;
	int32_t sub_diff = opt->a + opt->b > opt->q + opt->e? opt->a + opt->b : opt->q + opt->e;
	uint64_t *w;
	double chn_pen_gap, seed_ratio;
	uint8_t *seq;
	mb_anchor_v v = {0,0,0};
	mb_anchor_t *a;
	mb_hit_t *hit;

	if (kom_dbg_flag & MB_DBG_QNAME) fprintf(stderr, "QN\t%s\n", qname);

	*n_hit_ = 0;
	if (u->n == 0) {
		kfree(b->km, u->a);
		return 0;
	}
	hash  = qname? mb_hash_str(qname) : 0;
	hash ^= mb_hash64(qlen) + mb_hash64(opt->seed);
	hash  = mb_hash64(hash);
	seq = kmalloc(b->km, qlen);
	for (i = 0; i < qlen; ++i) seq[i] = kom_nt4_table[(uint8_t)seq0[i]];
	hi_cov = mb_cal_high_cov(b->km, u->n, u->a, opt->max_occ);
	is_sr = mb_is_sr_mode(opt, qlen);

	// collect anchors
	chn_pen_gap = opt->chain_gap_scale * .01 * opt->min_len;
	if (kom_dbg_flag & MB_DBG_SEED) mb_dbg_seed(u->n, u->a, qname);
	seed_ratio = mb_anchor(b->km, idx, u, opt->min_len, qlen, seq, mt, opt->max_occ, &v);
	kfree(b->km, u->a); // no longer needed
	u->n = 0, u->a = 0;

	// initial chaining
	if (kom_dbg_flag & MB_DBG_ANCHOR) mb_dbg_anchor(idx, qlen, v.n, v.a, qname);
	a = mb_lchain_dp(b->km, idx->l2b, opt->max_gap, opt->max_gap, opt->bw, opt->max_chain_skip, opt->max_chain_iter,
					 opt->min_chain_score, chn_pen_gap, v.n, v.a, &n_hit, &w);
	v.a = 0; v.n = v.m = 0; // ownership transferred to a

	// re-chaining
	if (opt->bw_long > opt->bw * 2 && !is_sr && n_hit > 0) {
		int64_t n_a, as, st, en;
		int32_t best;
		// chains in w[] are sorted by tpos of first anchor, not by score; find the best
		for (i = 1, best = 0; i < n_hit; ++i)
			if ((w[i] >> 32) > (w[best] >> 32)) best = i;
		for (i = 0, as = 0; i < best; ++i) as += (int32_t)w[i];
		st = a[as].qpos + 1 - a[as].len;
		en = a[as + (int32_t)w[best] - 1].qpos + 1;
		if (qlen - (en - st) > min_rechain_len && en - st > qlen * min_rechain_ratio) {
			for (i = 0, n_a = 0; i < n_hit; ++i) n_a += (int32_t)w[i];
			kfree(b->km, w);
			mb_anchor_sort(idx->l2b, n_a, a);
			a = mb_lchain_dp(b->km, idx->l2b, opt->max_gap, opt->max_gap, opt->bw_long, opt->max_chain_skip, opt->max_chain_iter,
							 opt->min_chain_score, chn_pen_gap, n_a, a, &n_hit, &w);
		}
	}

	// chain ordering
	hit = mb_gen_hit(b->km, hash, qlen, idx->l2b, n_hit, w, a);
	if (is_sr && n_hit > 0 && !(opt->flag & MB_F_NO_ALN)) mb_hit_prefetch(opt, idx->l2b, hit, a); // start loading the best hit's reference before mb_align_skeleton()
	kfree(b->km, w);
	mb_set_parent(b->km, opt->mask_level, opt->mask_len, n_hit, hit, sub_diff, 0);
	mb_select_sub(b->km, opt->pri_ratio, opt->min_len * 2, opt->best_n, &n_hit, hit, idx->l2b, opt->lift_tol);

	// base alignment
	if (!(opt->flag & MB_F_NO_ALN)) {
		hit = mb_align_skeleton(b->km, opt, idx, qlen, seq, mt, &n_hit, hit, a);
		mb_set_parent(b->km, opt->mask_level, opt->mask_len, n_hit, hit, sub_diff, 0);
		mb_select_sub(b->km, opt->pri_ratio, opt->min_len * 2, opt->best_n, &n_hit, hit, idx->l2b, opt->lift_tol);
		/* Liftover-group reconciliation: group ALT twins with their primary locus
		 * and rescope MAPQ to the second-best GROUP.  Runs before mb_set_sam_pri so
		 * SAM primary/secondary reflect the new grouping; gated so non-ALT reads pay
		 * nothing. */
		if (mb_any_alt(n_hit, hit)) mb_reconcile_alt(b->km, idx->l2b, n_hit, hit, sub_diff, opt->lift_tol);
		mb_set_sam_pri_alt(n_hit, hit, !!(opt->flag & MB_F_PRIMARY5));
	}
	for (i = 0; i < n_hit; ++i) {
		hit[i].frac_high = (int32_t)(255. * hi_cov / qlen);
		hit[i].seed_ratio = (int32_t)(255. * seed_ratio + .499);
		if (hit[i].seed_ratio == 0) hit[i].seed_ratio = 1;
	}
	mb_set_mapq(b->km, qlen, n_hit, hit, opt->min_chain_score, opt->a, is_sr, opt->max_sr_len);

	// clean up
	kfree(b->km, a);
	kfree(b->km, seq);
	*n_hit_ = n_hit;
	return hit;
}

/*************************
 * Public alignment APIs *
 *************************/

mb_hit_t *mb_map(const mb_opt_t *opt, const mb_idx_t *idx, int32_t qlen, const char *seq0, int32_t mt0, int32_t *n_hit_, mb_tbuf_t *b0, const char *qname)
{
	mb_opt_t opt_adap;
	mb_hit_t *ret;
	mb_sai_v u = {0,0,0};
	mb_tbuf_t *b;
	uint8_t *seq;
	int32_t i;
	l2b_meth_t mt = mt0 == 0? L2B_METH_NONE : mt0 == 1? L2B_METH_C2T : L2B_METH_G2A;
	if (mt != L2B_METH_NONE && !idx->is_meth) { *n_hit_ = 0; return 0; }
	b = b0? b0 : mb_tbuf_init(1);
	mb_opt_adap(opt, qlen, &opt_adap);
	if (mt != L2B_METH_NONE) opt_adap.flag |= MB_F_METH; // needed in mb_map_sai()
	seq = Kmalloc(b->km, uint8_t, qlen);
	for (i = 0; i < qlen; ++i)
		seq[i] = kom_nt4_table[(uint8_t)seq0[i]];
	if (mt != L2B_METH_NONE)
		l2b_meth_convert(mt, qlen, seq);
	mb_seed_intv(b->km, idx, qlen, seq, opt->min_len, opt->max_sub_occ, opt->min_sub_occ, &u);
	kfree(b->km, seq);
	ret = mb_map_sai(&opt_adap, idx, qlen, seq0, mt, &u, n_hit_, b, qname);
	if (b0 == 0) mb_tbuf_destroy(b);
	return ret;
}

mb_hit_t **mb_map_batch(const mb_opt_t *opt, const mb_idx_t *idx, int32_t n_seq, const int32_t *qlen, const char **seq, int32_t *n_hit, mb_tbuf_t *b0, const char **qname)
{
	mb_tbuf_t *b;
	mb_hit_t **hit;
	mb_sai_v *sai;
	uint8_t **seq4;
	void *km;
	int32_t i, j, k, sb_st, sb_len, sb_max, is_pe = !!(opt->flag & MB_F_PE), is_meth = !!(opt->flag & MB_F_METH);

	if (n_seq <= 0) return 0;
	if (is_meth && !idx->is_meth) return 0;
	b = b0? b0 : mb_tbuf_init(0);
	km = mb_tbuf_km(b);
	hit = (mb_hit_t**)calloc(n_seq, sizeof(mb_hit_t*));

	// pre-allocate for sub-batch processing
	sb_max = opt->sb_seq < n_seq? opt->sb_seq : n_seq;
	seq4 = Kmalloc(km, uint8_t*, sb_max);
	sai = Kmalloc(km, mb_sai_v, sb_max);

	// process in sub-batches
	for (i = 0, sb_st = 0, sb_len = 0; i <= n_seq; ++i) {
		if (i == n_seq || sb_len >= opt->sb_len || i - sb_st >= opt->sb_seq) {
			int32_t sb_n = i - sb_st;
			if (sb_n == 0) { sb_st = i; sb_len = 0; continue; }

			// convert sub-batch to 4-bit encoding
			for (k = 0; k < sb_n; ++k) {
				int32_t idx_k = sb_st + k;
				l2b_meth_t mt = !is_meth? L2B_METH_NONE : !is_pe || (idx_k&1) == 0? L2B_METH_C2T : L2B_METH_G2A;
				seq4[k] = Kmalloc(km, uint8_t, qlen[idx_k]);
				for (j = 0; j < qlen[idx_k]; ++j)
					seq4[k][j] = kom_nt4_table[(uint8_t)seq[idx_k][j]];
				if (mt != L2B_METH_NONE) l2b_meth_convert(mt, qlen[idx_k], seq4[k]);
			}

			// batch SMEM for sub-batch
			memset(sai, 0, sb_n * sizeof(mb_sai_v));
			mb_seed_intv_batch(km, idx, sb_n, &qlen[sb_st], seq4, opt->min_len, opt->max_sub_occ, opt->min_sub_occ, sai);
			for (k = 0; k < sb_n; ++k) kfree(km, seq4[k]);

			// map each sequence in sub-batch
			for (k = 0; k < sb_n; ++k) {
				int32_t idx_k = sb_st + k;
				mb_opt_t opt_adap;
				l2b_meth_t mt = !is_meth? L2B_METH_NONE : !is_pe || (idx_k&1) == 0? L2B_METH_C2T : L2B_METH_G2A;
				mb_opt_adap(opt, qlen[idx_k], &opt_adap);
				hit[idx_k] = mb_map_sai(&opt_adap, idx, qlen[idx_k], seq[idx_k], mt, &sai[k], &n_hit[idx_k], b, qname? qname[idx_k] : 0);
			}

			sb_st = i;
			sb_len = 0;
		}
		if (i < n_seq) sb_len += qlen[i];
	}

	kfree(km, sai);
	kfree(km, seq4);

	// paired-end processing
	if (is_pe && n_seq >= 2 && !(opt->flag & (MB_F_NO_PAIRING|MB_F_NO_ALN))) {
		mb_pestat_t pes[4];
		for (i = 0; i < 4; ++i) pes[i].failed = 1;
		pes[1].failed = 0;
		pes[1].avg = opt->pe_avg, pes[1].std = opt->pe_std;
		pes[1].lo = opt->pe_lo, pes[1].hi = opt->pe_hi;
		for (i = 0; i + 1 < n_seq; i += 2) {
			int32_t len2[2] = { qlen[i], qlen[i+1] };
			char *seq2[2] = { (char*)seq[i], (char*)seq[i+1] };
			mb_pair(km, opt, idx->l2b, &n_hit[i], &hit[i], pes, len2, seq2);
		}
	}

	if (b0 == 0) mb_tbuf_destroy(b);
	return hit;
}
