#ifndef MBPRIV_H
#define MBPRIV_H

#include "minibwa.h"
#include "l2bit.h"
#include "bwt.h"
#include "kommon.h"
#include "bseq.h"

/* Maximum number of per-block lifted sub-placements retained in mb_place_t.
 * A read footprint (~150 bp pre/post DP) overlaps at most this many .alt lift
 * blocks in practice; if MORE blocks overlap (a pathologically fragmented .alt
 * CIGAR over the footprint) the FIRST MB_MAX_SUBPL are kept and the rest spill
 * (documented in mb_hit_place).  Spilling only ever DROPS candidate co-location
 * intervals -- it can never invent a spurious match -- so it is conservatively
 * safe for paralog isolation. */
#define MB_MAX_SUBPL 8

/* One lifted sub-placement: where a single overlapping .alt lift block maps the
 * footprint onto primary coordinates.
 *   st       representative (min) primary coordinate of this block's lifted span
 *   pri_tid  primary contig this block lands on
 *   rev      strand of this block's footprint on primary (.alt block strand XOR h->rev) */
typedef struct {
	int64_t st;
	int64_t pri_tid;
	uint8_t rev;
} mb_subpl_t;

/* The lifted PLACEMENT of one hit: the primary footprint it occupies over its
 * liftable portion.  Computed by mb_hit_place().
 *
 * MULTI-INTERVAL placement (SV-breakpoint-aware grouping): instead of collapsing
 * every overlapping .alt lift block into a single [lifted_st, lifted_en], the
 * placement records ONE sub-placement per overlapping block in subpl[].  A
 * breakpoint-spanning ALT hit whose footprint straddles an SV-scale indel then
 * exposes BOTH the near-breakpoint primary position AND the far one as separate
 * sub-placements, so it can still co-locate with its primary twin via the
 * matching sub-interval (mb_places_colocate) instead of being dragged thousands
 * of bp away by a min/max collapse.  Co-location requires a SHARED sub-interval,
 * so two distinct primary loci that happen to land in one inflated span are NOT
 * merged (paralog safety).
 *
 *   pri_tid    REPRESENTATIVE primary contig (== subpl[0].pri_tid; == h->tid for
 *              non-ALT hits).  Kept for back-compat readers.
 *   lifted_st  REPRESENTATIVE primary coordinate (== subpl[0].st).  Back-compat
 *              grouping key for any reader not yet on the multi-interval API.
 *   lifted_en  max primary coordinate over all sub-placements (cosmetic: nothing
 *              reads it for grouping decisions).
 *   rev        REPRESENTATIVE strand (== subpl[0].rev; .alt block strand XOR h->rev).
 *   liftable   1 iff n_subpl >= 1 (at least one block of the footprint lifts);
 *              0 iff the ENTIRE footprint falls in holes (ALT-specific -> own group).
 *   n_subpl    number of valid sub-placements (1..MB_MAX_SUBPL; 0 when !liftable).
 *   subpl      the per-block lifted sub-placements (first n_subpl entries valid). */
typedef struct {
	int64_t pri_tid;
	int64_t lifted_st, lifted_en;
	uint8_t rev, liftable;
	int n_subpl;
	mb_subpl_t subpl[MB_MAX_SUBPL];
} mb_place_t;

#define MB_DBG_ALN_SEQ     (0x1LL)
#define MB_DBG_ANCHOR      (0x2LL)
#define MB_DBG_SEED        (0x4LL)
#define MB_DBG_QNAME       (0x8LL)
#define MB_DBG_ALN_PE      (0x10LL)
#define MB_DBG_AN_POS      (0x20LL)
#define MB_DBG_NO_ALT_PROJ (0x40LL)   // --dbg-no-alt-proj: ablate ALT-seed->primary projection (testing)
#define MB_DBG_ALT_PROJ    (0x80LL)   // --dbg-alt-proj: trace projected primary anchors (testing)
#define MB_DBG_NO_ALT_SURVIVE (0x100LL) // --dbg-no-alt-survive: ablate the mb_select_sub survival guard (testing)

#define MB_SEED_LONG_JOIN  0x1
#define MB_SEED_IGNORE     0x2

struct mb_idx_s {
	int32_t is_meth;
	l2b_t *l2b;
	mb_bwt_t *bwt;    // native minibwa FM-index (stock seeding); NULL in b2 mode
	void *b2;         // bwa-mem2/bwa-mem3 cp_occ FM-index seeding backend; NULL for stock
};

typedef struct {
	int32_t sid; // tid<<1|rev
	int32_t len; // length of the anchor
	int32_t qpos; // the query coordinate of the last base in the anchor; the start base is qpos+1-len; flipped by rev
	uint32_t flag:31, flt:1;
	int64_t tpos; // target/contig coordinate
} mb_anchor_t;

typedef struct { int64_t n, m; mb_anchor_t *a; } mb_anchor_v;

typedef struct {
	int lo, hi;      // lower and upper bounds within which a read pair is considered to be properly paired
	int failed;      // non-zero if the orientation is not supported by sufficient data
	double avg, std; // mean and stddev of the insert size distribution
} mb_pestat_t;

typedef struct { uint64_t x, y; } mb128_t;
void radix_sort_mb128x(mb128_t *beg, mb128_t *end);

#ifdef __cplusplus
extern "C" {
#endif

// defined in options.c
void mb_opt_adap(const mb_opt_t *opt0, int32_t len, mb_opt_t *opt);

// defined in bwtgen.c
void mb_bwtgen(const char *fn_pac, const char *fn_bwt, int block_size);

// defined in seed.c  (take mb_idx_t so seeding can dispatch to the b2 backend;
// min_sub_occ from the sub-mem ablation feature gates Pass-2 by SA-interval size)
void mb_seed_intv(void *km, const mb_idx_t *idx, int32_t len, const uint8_t *seq, int32_t min_len, int32_t max_sub_occ, int32_t min_sub_occ, mb_sai_v *v);
void mb_seed_intv_batch(void *km, const mb_idx_t *idx, int32_t n_seq, const int32_t *len, uint8_t *const* seq, int32_t min_len, int32_t max_sub_occ, int32_t min_sub_occ, mb_sai_v *v);
double mb_anchor(void *km, const mb_idx_t *idx, mb_sai_v *u, int32_t min_len, int32_t qlen, const uint8_t *qseq, l2b_meth_t mt, int32_t max_occ, mb_anchor_v *v);
void mb_anchor_sort(const l2b_t *l2b, int64_t n_a, mb_anchor_t *a);

// defined in lchain.c
mb_anchor_t *mb_lchain_dp(void *km, const l2b_t *l2b, int max_dist_x, int max_dist_y, int bw, int max_skip, int max_iter, int min_sc, float chn_pen_gap,
						  int64_t n, mb_anchor_t *a, int *n_u_, uint64_t **_u);

// defined in map-algo.c
void *mb_tbuf_km(mb_tbuf_t *b);
int32_t mb_cal_mblen(int32_t n, const mb_anchor_t *a, int32_t *blen_);
mb_hit_t *mb_gen_hit(void *km, uint32_t hash, int qlen, const l2b_t *l2b, int n_u, uint64_t *u, mb_anchor_t *a);
void mb_sync_high_cov(int32_t n, mb_hit_t *h);
void mb_set_parent(void *km, float mask_level, int mask_len, int n, mb_hit_t *r, int sub_diff, int hard_mask_level);
int32_t mb_set_sam_pri(int32_t n, mb_hit_t *r, int32_t is_primary5);
int32_t mb_set_sam_pri_alt(int32_t n, mb_hit_t *r, int32_t is_primary5);
void mb_hit_sort(void *km, int *n_regs, mb_hit_t *r);
void mb_sync_hits(void *km, int n_regs, mb_hit_t *regs);
void mb_select_sub(void *km, float pri_ratio, int min_diff, int best_n, int *n_, mb_hit_t *r,
                   const l2b_t *l2b, int lift_tol);
int mb_any_alt(int n_hit, const mb_hit_t *hit);
/* Compute the lifted PLACEMENT (primary footprint) of one hit.  For a non-ALT
 * hit this is the identity placement on its own contig.  For an ALT hit it lifts
 * the aligned footprint (the chain interval [ts,te) pre-DP, or the exact CIGAR
 * span post-DP) through the .alt span-lift to primary coordinates.  h->p may be
 * NULL (pre-DP, coarse) or non-NULL (post-DP, exact); liftable==0 if the whole
 * footprint is in holes.  See mb_place_t. */
mb_place_t mb_hit_place(const l2b_t *l2b, const mb_hit_t *h);
int mb_places_colocate(const mb_place_t *a, const mb_place_t *b, int lift_tol);
/* Print an out-of-memory error for ALT grouping and exit with status 1; does not return. */
void mb_alt_oom(const char *func);
/* Exits through mb_alt_oom() if its scratch memory cannot be allocated. */
void mb_reconcile_alt(void *km, const l2b_t *l2b, int n_hit, mb_hit_t *hit, int sub_diff, int lift_tol);
void mb_filter_hits(const mb_opt_t *opt, int qlen, int *n_regs, mb_hit_t *regs);
int mb_squeeze_a(void *km, int n_regs, mb_hit_t *regs, mb_anchor_t *a);
void mb_split_hit(mb_hit_t *r, mb_hit_t *r2, int n, int qlen, mb_anchor_t *a, const l2b_t *l2b);
void mb_set_mapq(void *km, int32_t qlen, int n_regs, mb_hit_t *regs, int min_chain_sc, int match_sc, int is_sr, int max_sr_len);
int mb_meth_bwt_matches(const l2b_t *l2b, const mb_bwt_t *bwt, uint64_t n_probe);

mb_hit_t *mb_map_sai(const mb_opt_t *opt, const mb_idx_t *idx, int64_t qlen, const char *seq, l2b_meth_t mt, mb_sai_v *u, int32_t *n_hit_, mb_tbuf_t *b, const char *qname);

void radix_sort_mb64(uint64_t *st, uint64_t *en);
void radix_sort_mb128x(mb128_t *st, mb128_t *en);
void radix_sort_mb128x_b5(mb128_t *st, mb128_t *en); // 5-byte key: reference coordinate
void radix_sort_mb128x_b4(mb128_t *st, mb128_t *en); // 4-byte key: int32 chain score

// The 5-byte sort keys hold concatenated-reference coordinates: SA/BWT positions
// (up to the index length) and doubled-strand target positions (up to 2*tot_len,
// even in a forward-only `-1` build). The BWT is 2*tot_len long, or 4*tot_len with
// --meth, so every such coordinate stays below 2^MB_COORD_BITS when this returns
// true. The index builders (index, genbwt) reject references that fail it, and the
// index loaders refuse an index built elsewhere that fails it.
#ifndef MB_COORD_BITS // test/idx-len-load.sh lowers it
#define MB_COORD_BITS 40
#endif
#if MB_COORD_BITS > 40
#error "MB_COORD_BITS must fit the 5-byte sort keys"
#endif
static inline int mb_idx_len_ok(uint64_t tot_len, int is_meth)
{
	return tot_len < (1ULL << MB_COORD_BITS) / (is_meth? 4 : 2);
}

static inline uint8_t l2b_c2t(uint8_t b) { return b == 1? 3 : b; } // C(1) -> T(3)
static inline uint8_t l2b_g2a(uint8_t b) { return b == 2? 0 : b; } // G(2) -> A(0)

// Base at position `in` of the (possibly meth-converted) concatenated reference.
// Non-meth: forward copy then its reverse complement. Meth: c2t_f, g2a_f, g2a_r,
// c2t_r. Shared by the parallel seq fill and the parallel BWT inversion, so the
// two stay byte-for-byte consistent with the previous serial fill, and by the
// check of a loaded .meth.mbw.
static inline uint8_t l2b_seqbase(const l2b_t *l2b, int is_meth, int both_strand, int64_t n_fwd, int64_t in)
{
	if (!is_meth)
		return (both_strand && in >= n_fwd)? 3 - l2b_get0(l2b, 2*n_fwd - 1 - in) : l2b_get0(l2b, in);
	if (in < n_fwd)        return l2b_c2t(l2b_get0(l2b, in));                    // c2t forward
	else if (in < 2*n_fwd) return l2b_g2a(l2b_get0(l2b, in - n_fwd));            // g2a forward
	else if (in < 3*n_fwd) return 3 - l2b_g2a(l2b_get0(l2b, 3*n_fwd - 1 - in));  // g2a reverse
	else                   return 3 - l2b_c2t(l2b_get0(l2b, 4*n_fwd - 1 - in));  // c2t reverse
}

// in cs.c
void mb_write_cs_ds(void *km, kstring_t *s, const uint8_t *tseq, const uint8_t *qseq, const mb_hit_t *r, int is_ds);
void mb_write_MD(void *km, kstring_t *s, const uint8_t *tseq, const uint8_t *qseq, const mb_hit_t *r);

// defined in format.c
void mb_fmt_paf(kstring_t *s, const l2b_t *l2b, const mb_bseq1_t *t, const mb_hit_t *p, uint64_t opt_flag, int n_seg, int seg_idx);
int mb_fmt_sam_hdr(kstring_t *str, const l2b_t *idx, const char *rg, const char *ver, int argc, char *argv[]);
void mb_format(void *km, kstring_t *s, const l2b_t *l2b, const mb_bseq1_t *t, int32_t n_seg, const int32_t *n_hit, mb_hit_t *const*hit, int32_t hit_idx, const mb_opt_t *opt, int seg_idx, int32_t mate_qlen);
char *mb_escape(char *s);

// defined in align.c
mb_hit_t *mb_align_skeleton(void *km, const mb_opt_t *opt, const mb_idx_t *mi, int qlen, const uint8_t *seq, l2b_meth_t mt, int *n_regs_, mb_hit_t *regs, mb_anchor_t *a);
void mb_append_cigar(mb_hit_t *r, uint32_t n_cigar, const uint32_t *cigar);
void mb_update_extra(void *km, mb_hit_t *r, const uint8_t *qseq, const uint8_t *tseq, const int8_t *mat, int8_t q, int8_t e, uint64_t opt_flag, int log_gap);

// defined in pe.c
void mb_pestat(void *km, const mb_opt_t *opt, int32_t n_seg, const int32_t *seg_off, const int32_t *seg_cnt, const int32_t *n_hit, mb_hit_t *const *hit, mb_pestat_t pes[4]);
void mb_pair(void *km, const mb_opt_t *opt, const l2b_t *l2b, int32_t n_hit[2], mb_hit_t *hit[2], const mb_pestat_t pes[4], int32_t qlen[2], char *const qseq[2]);

// Fast log2 approximation (from minimap2)
static inline float mb_log2(float x) // NB: this doesn't work when x<2
{
	union { float f; uint32_t i; } z = { x };
	float log_2 = ((z.i >> 23) & 255) - 128;
	z.i &= ~(255 << 23);
	z.i += 127 << 23;
	log_2 += (-0.34484843f * z.f + 2.02466578f) * z.f - 0.67487759f;
	return log_2;
}

static inline uint64_t mb_hash64(uint64_t x)
{
	x ^= x >> 30;
	x *= 0xbf58476d1ce4e5b9ULL;
	x ^= x >> 27;
	x *= 0x94d049bb133111ebULL;
	x ^= x >> 31;
	return x;
}

static inline uint32_t mb_hash_str(const char *s)
{
	uint32_t h = 2166136261U;
	const unsigned char *t = (const unsigned char*)s;
	for (; *t; ++t)
		h ^= *t, h *= 16777619;
	return h;
}

static inline void mb_seq_rev(uint32_t len, uint8_t *seq)
{
	kom_reverse(uint8_t, len, seq);
}

static inline int32_t mb_is_sr_mode(const mb_opt_t *opt, int32_t qlen)
{
	return (opt->flag & MB_F_LONG) || ((opt->flag & MB_F_ADAP) && qlen > opt->max_sr_len)? 0 : 1;
}

static inline void mb_hit_prefetch(const mb_opt_t *opt, const l2b_t *l2b, const mb_hit_t *r, const mb_anchor_t *a)
{ // short reads only: prefetch roughly the reference mb_align1() extracts, from the max left extension of the chain start to te
	int64_t x, st, l = a[r->as].qpos + 1 - a[r->as].len; // query start on the strand of the hit
	l += l * opt->a + opt->end_bonus > opt->q? (l * opt->a + opt->end_bonus - opt->q) / opt->e : 0;
	for (x = st = r->ts - l; x < r->te + 256 && x < st + 2048; x += 256) // 256 bases per 64-byte line; at most 8 lines
		l2b_seq_prefetch(l2b, r->tid, x);
}

#ifdef __cplusplus
}
#endif

#endif
