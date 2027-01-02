#include <string.h>
#include <assert.h>
#include "ksw2.h"

#if defined(__ARM_NEON)
#define __SSE4_1__
#include "s2n-lite.h"
#elif defined(__SSE4_1__)
#include <smmintrin.h>
#elif defined(__SSE2__)
#include <xmmintrin.h>
#else
#error "Missing SSE2 or NEON intrinsics"
#endif

/* d with the k bits taken from g. On arm64 this is one BIT; clang folds the
 * portable spelling back to and/orr, so the instruction is written out. The flag
 * form needs d's k bits already clear; the sel form is a full blend. */
#if defined(__ARM_NEON)
static inline __m128i ksw_bit(__m128i d, __m128i g, __m128i k)
{
	__asm__("bit %0.16b, %1.16b, %2.16b" : "+w"(d) : "w"(g), "w"(k));
	return d;
}
static inline __m128i ksw_bitins_flag(__m128i d, __m128i g, __m128i k) { return ksw_bit(d, g, k); }
static inline __m128i ksw_bitsel(__m128i d, __m128i g, __m128i k) { return ksw_bit(d, g, k); }
#else
static inline __m128i ksw_bitins_flag(__m128i d, __m128i g, __m128i k) { return _mm_or_si128(d, _mm_and_si128(g, k)); }
static inline __m128i ksw_bitsel(__m128i d, __m128i g, __m128i k) { return _mm_blendv_epi8(d, g, k); }
#endif

/* not a general _mm_shuffle_epi8: vqtbl1q_u8 zeroes any index >= 16 where SSSE3
 * only zeroes on bit 7. Every index built below is <= 12, so the two agree. */
#if defined(__ARM_NEON)
static inline __m128i ksw_shuffle_epi8(__m128i a, __m128i b) { return vqtbl1q_u8(a, b); }
static inline __m128i ksw_xor_si128(__m128i a, __m128i b) { return veorq_u8(a, b); }
#else
static inline __m128i ksw_shuffle_epi8(__m128i a, __m128i b) { return _mm_shuffle_epi8(a, b); }
static inline __m128i ksw_xor_si128(__m128i a, __m128i b) { return _mm_xor_si128(a, b); }
#endif

static inline __m128i ksw_alignr15(__m128i cur, __m128i prev) /* {prev[15], cur[0..14]} */
{
#if defined(__ARM_NEON)
	return vextq_u8(prev, cur, 15);
#elif defined(__SSSE3__) || defined(__SSE4_1__)
	return _mm_alignr_epi8(cur, prev, 15);
#else
	return _mm_or_si128(_mm_slli_si128(cur, 1), _mm_srli_si128(prev, 15)); /* only prev[15] survives */
#endif
}

/* sign-extend 16 int8 to four int32 vectors; the i16->i32 step folds into the accumulate */
static inline void ksw_widen_i8x16_pair(const int8_t *p, __m128i *w)
{
#if defined(__ARM_NEON)
	int8x16_t b = vld1q_s8(p);
	int16x8_t lo = vmovl_s8(vget_low_s8(b)), hi = vmovl_s8(vget_high_s8(b));
	w[0] = vreinterpretq_u8_s32(vmovl_s16(vget_low_s16(lo)));
	w[1] = vreinterpretq_u8_s32(vmovl_s16(vget_high_s16(lo)));
	w[2] = vreinterpretq_u8_s32(vmovl_s16(vget_low_s16(hi)));
	w[3] = vreinterpretq_u8_s32(vmovl_s16(vget_high_s16(hi)));
#elif defined(__SSE4_1__)
	__m128i b = _mm_loadu_si128((const __m128i*)p);
	w[0] = _mm_cvtepi8_epi32(b);
	w[1] = _mm_cvtepi8_epi32(_mm_srli_si128(b,  4));
	w[2] = _mm_cvtepi8_epi32(_mm_srli_si128(b,  8));
	w[3] = _mm_cvtepi8_epi32(_mm_srli_si128(b, 12));
#else
	int k;
	for (k = 0; k < 4; ++k) w[k] = ksw_i8x4_to_i32x4(p + k * 4);
#endif
}

static inline __m128i ksw_i8x4_to_i32x4(const int8_t *x)
{
#if defined(__ARM_NEON)
    return vreinterpretq_u8_s32(vmovl_s16(vget_low_s16(vmovl_s8(vcreate_s8((uint64_t)(uint32_t)*(int32_t*)x)))));
#elif defined(__SSE4_1__)
	return _mm_cvtepi8_epi32(_mm_cvtsi32_si128(*(int32_t*)x));
#else
	return _mm_setr_epi32(x[0], x[1], x[2], x[3]);
#endif
}

/* With km == NULL, a call takes its working memory from a block kept per thread rather than allocating it. The block grows to fit
 * and is freed when the thread exits; on the main thread it lasts until the process ends. It is not part of mb_tbuf_t. A call
 * needing more than KSW_SCR_MAX bytes, or given a km, allocates and frees its own. If this code is in a library that gets
 * unloaded, threads that called it with km == NULL must have exited first. */
#include <pthread.h>
#include <stdlib.h>

#define KSW_SCR_MAX ((size_t)4<<20)

static pthread_key_t ksw_scr_key;
static pthread_once_t ksw_scr_once = PTHREAD_ONCE_INIT;
static int ksw_scr_ok;

static void ksw_scr_init(void) { ksw_scr_ok = pthread_key_create(&ksw_scr_key, free) == 0; }

static void *ksw_scr_get(size_t n) // n bytes left as the last call wrote them, or NULL: then the caller allocates
{
	size_t *b, *b0, m = n + (n >> 2); // b[0] is the capacity and b + 2 the memory
	if (n > KSW_SCR_MAX || pthread_once(&ksw_scr_once, ksw_scr_init) != 0 || !ksw_scr_ok) return 0;
	b = b0 = (size_t*)pthread_getspecific(ksw_scr_key);
	if (b0 == 0 || b0[0] < n) {
		if (m > KSW_SCR_MAX) m = KSW_SCR_MAX;
		if ((b = (size_t*)malloc(m + 2 * sizeof(size_t))) == 0) return 0;
		if (pthread_setspecific(ksw_scr_key, b) != 0) { free(b); return 0; }
		free(b0);
		b[0] = m;
	}
	return b + 2;
}

/* On x86, the exact-max block keeps H[] in int16, 8 cells per vector; s2n-lite.h lacks the min, compare and widening that
 * this needs, so NEON keeps the int32 array. The int16 array is exact while every H value written lies within
 * +-KSW_H16_LIM: a new value is an old one plus an int8 difference, so it still fits in int16. After an anti-diagonal with a
 * value outside that range, H moves to the int32 array for the rest of the call. A smaller KSW_H16_LIM forces that move
 * early, and a smaller KSW_H16_BOUND the 32-bit bound, for testing. */
#if !defined(__ARM_NEON)
#define KSW_H16 1
#ifndef KSW_H16_LIM
#define KSW_H16_LIM 32640 // 32767 - 127 and -32768 + 128
#endif
#ifndef KSW_H16_BOUND
#define KSW_H16_BOUND 32000 // ksw_extd2_bound16 needs m * (a + b + 2) below this
#endif

static inline __m128i ksw_i8x8_to_i16x8(__m128i x) // sign-extend the low 8 bytes
{
#if defined(__SSE4_1__)
	return _mm_cvtepi8_epi16(x);
#else
	return _mm_srai_epi16(_mm_unpacklo_epi8(x, x), 8);
#endif
}

static inline int32_t ksw_hmax_i16x8(__m128i x) // the largest lane
{
	x = _mm_max_epi16(x, _mm_srli_si128(x, 8));
	x = _mm_max_epi16(x, _mm_srli_si128(x, 4));
	x = _mm_max_epi16(x, _mm_srli_si128(x, 2));
	return (int16_t)_mm_cvtsi128_si32(x);
}

/* Given the byte mask of the int16 cells t, t+1, ... that hold the maximum, return the first one in a lane below *lane, the lowest
 * lane so far, and lower *lane to it; or max_t if there is none. Cells must come in increasing order and t in lane 0. */
static inline int32_t ksw_extd2_lane_pos(uint32_t mask, int32_t t, int32_t max_t, int32_t *lane)
{
	for (mask &= 0x55555555; mask; mask &= mask - 1) {
		int32_t i = __builtin_ctz(mask) >> 1;
		if ((i & 3) < *lane) *lane = i & 3, max_t = t + i;
	}
	return max_t;
}
#endif

/* Whether ksw_apply_zdrop(ez, 1, max_H, r, max_t, zdrop, e) reads max_t: it stores it when max_H > ez->max, and otherwise
 * uses it only in a Z-drop test that cannot pass unless ez->max - max_H > zdrop (zd_all covers e < 0 and overflow). When
 * this is 0, that call returns 0 and changes nothing, so ksw_extd2_sse finds max_t and makes the call only when it is 1. */
static inline int ksw_extd2_need_max_t(const ksw_extz_t *ez, int32_t max_H, int zdrop, int zd_all)
{
	return zd_all || max_H > (int32_t)ez->max || (zdrop >= 0 && (int32_t)ez->max - max_H > zdrop);
}

#define KSW_BOUND_GAP  64 // KSW_EZ_EXTZ_BOUND: the most anti-diagonals between two tries of the bound
#define KSW_BOUND_DROP 2  // and the fall per anti-diagonal it assumes when spacing them; the result does not depend on either

#define KSW_EXTD2_BOUND_TAIL /* the cells from t on, one at a time */ \
	for (; t <= en; ++t) { \
		p = H[t] + m * (a + t < b - t? a + t : b - t), M = M > p? M : p; \
		p = H[t] - v8[t] + m * (a + 1 + t < b - t? a + 1 + t : b - t), M = M > p? M : p; \
	} \
	if (en < en0) p = H[en0] + m * (a + en0 < b - en0? a + en0 : b - en0), M = M > p? M : p; /* en0 of r only */ \
	if (lo1 < st0) p = H[lo1] + m * (a + 1 + lo1 < b - lo1? a + 1 + lo1 : b - lo1), M = M > p? M : p; /* st0-1 of r-1 only */

/* KSW_EZ_EXTZ_BOUND: the largest H + m * (matches left) over the in-band cells of anti-diagonals r and r-1. A cell (r,t) has
 * a + t query and b - t target bases left, with a = qlen-1-r and b = tlen-1, and every cell's H is at most its diagonal
 * predecessor's plus m, so this bounds every cell those cells lead to by diagonal moves. Cells of r are t in [st0, en0], at
 * H[t]; cells of r-1 are t in [lo1, hi1] (lo1 >= st0-1, hi1 <= en0), at H[t] - v8[t] (the update this anti-diagonal made),
 * except t = st0-1, which this anti-diagonal did not update. In 32-bit lanes, exact while H + m * (a + b + 1) fits. */
static __attribute__((noinline)) int32_t ksw_extd2_bound32(const int32_t *H, const int8_t *v8, int32_t st0, int32_t en0, int32_t lo1, int32_t hi1, int32_t a, int32_t b, int32_t m)
{
	int32_t t = st0, M = KSW_NEG_INF, en = hi1 < en0? hi1 : en0, end = st0 + (en - st0 + 1) / 4 * 4, i, mm[4], p;
	if (t < end) {
		__m128i o_ = _mm_setr_epi32(0, m, 2 * m, 3 * m), m_ = _mm_set1_epi32(m), m4_ = _mm_set1_epi32(4 * m), mx_ = _mm_set1_epi32(KSW_NEG_INF), mx1_ = mx_;
		__m128i A_ = _mm_add_epi32(_mm_set1_epi32(m * (a + t)), o_), B_ = _mm_sub_epi32(_mm_set1_epi32(m * (b - t)), o_);
		for (; t < end; t += 4) { // the cells of r and r-1 at t..t+3
			__m128i h_ = _mm_loadu_si128((const __m128i*)&H[t]), p_;
			p_ = _mm_add_epi32(h_, _mm_min_epi32(A_, B_));
			mx_ = _mm_max_epi32(mx_, p_);
			p_ = _mm_add_epi32(_mm_sub_epi32(h_, ksw_i8x4_to_i32x4(&v8[t])), _mm_min_epi32(_mm_add_epi32(A_, m_), B_));
			mx1_ = _mm_max_epi32(mx1_, p_);
			A_ = _mm_add_epi32(A_, m4_), B_ = _mm_sub_epi32(B_, m4_);
		}
		_mm_storeu_si128((__m128i*)mm, _mm_max_epi32(mx_, mx1_));
		for (i = 0; i < 4; ++i) M = M > mm[i]? M : mm[i];
	}
	KSW_EXTD2_BOUND_TAIL
	return M;
}

#ifdef KSW_H16
/* The same over the int16 H in 8 int16 lanes, for m * (a + b + 2) < KSW_H16_BOUND: the matches-left terms then fit. H + such a
 * term saturates at 32767, which is at least max on the int16 path, so a saturated bound never stops the loop; the exact one,
 * which is larger, would not either. */
static __attribute__((noinline)) int32_t ksw_extd2_bound16(const int16_t *H, const int8_t *v8, int32_t st0, int32_t en0, int32_t lo1, int32_t hi1, int32_t a, int32_t b, int32_t m)
{
	int32_t t = st0, M = KSW_NEG_INF, en = hi1 < en0? hi1 : en0, end = st0 + (en - st0 + 1) / 8 * 8, p;
	if (t < end) {
		__m128i o_ = _mm_setr_epi16(0, m, 2 * m, 3 * m, 4 * m, 5 * m, 6 * m, 7 * m), m_ = _mm_set1_epi16(m), m8_ = _mm_set1_epi16(8 * m);
		__m128i A_ = _mm_add_epi16(_mm_set1_epi16(m * (a + t)), o_), B_ = _mm_sub_epi16(_mm_set1_epi16(m * (b - t)), o_), mx_ = _mm_set1_epi16(-0x8000);
		for (; t < end; t += 8) { // the cells of r and r-1 at t..t+7
			__m128i h_ = _mm_loadu_si128((const __m128i*)&H[t]);
			mx_ = _mm_max_epi16(mx_, _mm_adds_epi16(h_, _mm_min_epi16(A_, B_)));
			h_ = _mm_sub_epi16(h_, ksw_i8x8_to_i16x8(_mm_loadl_epi64((const __m128i*)&v8[t])));
			mx_ = _mm_max_epi16(mx_, _mm_adds_epi16(h_, _mm_min_epi16(_mm_add_epi16(A_, m_), B_)));
			A_ = _mm_add_epi16(A_, m8_), B_ = _mm_sub_epi16(B_, m8_);
		}
		M = ksw_hmax_i16x8(mx_);
	}
	KSW_EXTD2_BOUND_TAIL
	return M;
}
#endif
#undef KSW_EXTD2_BOUND_TAIL

void ksw_extd2_sse(void *km, int qlen, const uint8_t *query, int tlen, const uint8_t *target, int8_t m, const int8_t *mat,
				   int8_t q, int8_t e, int8_t q2, int8_t e2, int w, int zdrop, int end_bonus, int flag, ksw_extz_t *ez)
{
// x1_, v1_ and x21_ carry the previous rail vector, not its last byte, so the
// shift-shift-or collapses to one alignr per rail
#define __dp_code_block1 \
	z = _mm_load_si128(&s[t]); \
	tmp = _mm_load_si128(&x[t]);                     /* tmp <- x[r-1][t..t+15] */ \
	xt1 = ksw_alignr15(tmp, x1_);                   /* xt1 <- x[r-1][t-1..t+14] */ \
	x1_ = tmp; \
	tmp = _mm_load_si128(&v[t]);                     /* tmp <- v[r-1][t..t+15] */ \
	vt1 = ksw_alignr15(tmp, v1_);                   /* vt1 <- v[r-1][t-1..t+14] */ \
	v1_ = tmp; \
	a = _mm_add_epi8(xt1, vt1);                      /* a <- x[r-1][t-1..t+14] + v[r-1][t-1..t+14] */ \
	ut = _mm_load_si128(&u[t]);                      /* ut <- u[t..t+15] */ \
	b = _mm_add_epi8(_mm_load_si128(&y[t]), ut);     /* b <- y[r-1][t..t+15] + u[r-1][t..t+15] */ \
	tmp = _mm_load_si128(&x2[t]); \
	x2t1= ksw_alignr15(tmp, x21_); \
	x21_= tmp; \
	a2= _mm_add_epi8(x2t1, vt1); \
	b2= _mm_add_epi8(_mm_load_si128(&y2[t]), ut);

#define __dp_code_block2 \
	_mm_store_si128(&u[t], _mm_sub_epi8(z, vt1));    /* u[r][t..t+15] <- z - v[r-1][t-1..t+14] */ \
	_mm_store_si128(&v[t], _mm_sub_epi8(z, ut));     /* v[r][t..t+15] <- z - u[r-1][t..t+15] */ \
	tmp = _mm_sub_epi8(z, q_); \
	a = _mm_sub_epi8(a, tmp); \
	b = _mm_sub_epi8(b, tmp); \
	tmp = _mm_sub_epi8(z, q2_); \
	a2= _mm_sub_epi8(a2, tmp); \
	b2= _mm_sub_epi8(b2, tmp);

	int r, t, qe = q + e, n_col_, *off = 0, *off_end = 0, tlen_, qlen_, last_st, last_en, last_st0 = 0, last_en0 = -1, last_max_H = 0, wl, wr, max_sc, min_sc, long_thres, long_diff;
	int with_cigar = !(flag&KSW_EZ_SCORE_ONLY), approx_max = !!(flag&KSW_EZ_APPROX_MAX), zd_all, bound, bnext = 0;
	int32_t eb0 = end_bonus > 0? end_bonus : 0, bmax = -1;
	int32_t *H = 0, H0 = 0, last_H0_t = 0;
	uint8_t *qr, *sf, *mem, *own = 0;
	size_t n_mem, n_H, n_p, n_off;
#ifdef KSW_H16
	int16_t *H16 = 0;
#endif
	__m128i q_, q2_, qe_, qe2_, zero_, sc_mch_, pmat_;
	int use_lut;
	__m128i *u, *v, *x, *y, *x2, *y2, *s, *p = 0;

	ksw_reset_extz(ez);
	if (m <= 1 || qlen <= 0 || tlen <= 0) return;

	if (q2 + e2 < q + e) t = q, q = q2, q2 = t, t = e, e = e2, e2 = t; // make sure q+e no larger than q2+e2

	zero_   = _mm_set1_epi8(0);
	q_      = _mm_set1_epi8(q);
	q2_     = _mm_set1_epi8(q2);
	qe_     = _mm_set1_epi8(q + e);
	qe2_    = _mm_set1_epi8(q2 + e2);
	sc_mch_ = _mm_set1_epi8(mat[0]);
		// XOR-indexed substitution LUT; KSW_EZ_GENERIC_SC keeps the scalar mat[] lookup
	use_lut = !(flag & KSW_EZ_GENERIC_SC);
	if (use_lut) {
		int8_t pmat[16];
		int8_t w_N = mat[m*m-1] == 0? (int8_t)-e2 : mat[m*m-1];
		int lt;
		pmat[0] = mat[0];                                  /* match            */
		pmat[1] = pmat[2] = pmat[3] = mat[1];              /* ACGT mismatch    */
		for (lt = 4; lt < 16; ++lt) pmat[lt] = w_N;        /* anything with N  */
		pmat_ = _mm_loadu_si128((const __m128i*)pmat);
	} else pmat_ = zero_;

	if (w < 0) w = tlen > qlen? tlen : qlen;
	wl = wr = w;
	tlen_ = (tlen + 15) / 16;
	n_col_ = qlen < tlen? qlen : tlen;
	n_col_ = ((n_col_ < w + 1? n_col_ : w + 1) + 15) / 16 + 1;
	qlen_ = (qlen + 15) / 16;
	for (t = 1, max_sc = mat[0], min_sc = mat[1]; t < m * m; ++t) {
		max_sc = max_sc > mat[t]? max_sc : mat[t];
		min_sc = min_sc < mat[t]? min_sc : mat[t];
	}
	if (-min_sc > 2 * (q + e)) return; // otherwise, we won't see any mismatches

	long_thres = e != e2? (q2 - q) / (e - e2) - 1 : 0;
	if (q2 + e2 + long_thres * e2 > q + e + long_thres * e)
		++long_thres;
	long_diff = long_thres * (e - e2) - (q2 - q) - e2;
	// for ksw_extd2_need_max_t: whether zdrop + l * e2, with l <= max(qlen, tlen), can be below zdrop
	zd_all = zdrop >= 0 && (e2 < 0 || zdrop > INT32_MAX - (int64_t)(qlen > tlen? qlen : tlen) * e2);
	// KSW_EZ_EXTZ_BOUND, only where the argument at its stop below holds: gap costs >= 0 and a positive largest score, so that
	// the boundary row and column fall and the differences stay well inside int8; w >= 2 and qlen < tlen + w - 1, so that no
	// anti-diagonal's band is a single cell at the lowest offset, t-i = -w, the one kind of cell whose H the exact-max block takes from
	// a stale H[en0-1]; and lengths for which the bound's int32 sums cannot overflow
	bound = (flag & KSW_EZ_EXTZ_BOUND) && (flag & KSW_EZ_EXTZ_ONLY) && !approx_max && max_sc > 0 && q >= 0 && e >= 0 && q2 >= 0 && e2 >= 0
		&& max_sc + q2 + e2 <= 63 && w >= 2 && (int64_t)tlen + w - 1 > qlen && qlen + tlen < 1<<22;

	// one block holds the rails, H, the backtrack matrix and the row offsets, in this order
	n_mem = (size_t)(tlen_ * 8 + qlen_ + 1) * 16; // 16 more than needed: vector reads can run past qr
	n_H   = approx_max? 0 : (size_t)tlen_ * 16 * 4;
#ifdef KSW_H16
	if (!approx_max) n_H += (size_t)tlen_ * 16 * 2; // the int16 row follows the int32 one
#endif
	n_p   = with_cigar? (size_t)(qlen + tlen - 1) * n_col_ * 16 : 0;
	n_off = with_cigar? (size_t)(qlen + tlen - 1) * sizeof(int) * 2 : 0;
	mem = km == 0? (uint8_t*)ksw_scr_get(n_mem + n_H + n_p + n_off + 15) : 0;
	if (mem == 0) mem = own = (uint8_t*)kmalloc(km, n_mem + n_H + n_p + n_off + 15);
	u = (__m128i*)(((size_t)mem + 15) >> 4 << 4); // 16-byte aligned
	v = u + tlen_, x = v + tlen_, y = x + tlen_, x2 = y + tlen_, y2 = x2 + tlen_;
	s = y2 + tlen_, sf = (uint8_t*)(s + tlen_), qr = sf + tlen_ * 16;
	memset(s, 0, (size_t)(tlen_ * 2 + qlen_ + 1) * 16); // s, sf and qr; the block may hold an earlier call's values
	memset(u,  -q  - e,  tlen_ * 16);
	memset(v,  -q  - e,  tlen_ * 16);
	memset(x,  -q  - e,  tlen_ * 16);
	memset(y,  -q  - e,  tlen_ * 16);
	memset(x2, -q2 - e2, tlen_ * 16);
	memset(y2, -q2 - e2, tlen_ * 16);
	if (!approx_max) {
		H = (int32_t*)((uint8_t*)u + n_mem);
#ifdef KSW_H16
		H16 = (int16_t*)(H + tlen_ * 16); // neither is initialized: only entries 0..en0 are read, and each was written when it was en0
#else
		for (t = 0; t < tlen_ * 16; ++t) H[t] = KSW_NEG_INF;
#endif
	}
	if (with_cigar) {
		p = (__m128i*)((uint8_t*)u + n_mem + n_H);
		off = (int*)((uint8_t*)p + n_p);
		off_end = off + qlen + tlen - 1;
	}

	if (use_lut) {
		/* query-N -> 8, which keeps every sf ^ qrr index <= 12. Confined to the
		 * prepass: qr[] has no other reader. */
		for (t = 0; t < qlen; ++t) {
			uint8_t c = query[qlen - 1 - t];
			qr[t] = c == m - 1? 8 : c;
		}
	} else {
		for (t = 0; t < qlen; ++t) qr[t] = query[qlen - 1 - t];
	}
	memcpy(sf, target, tlen);

	for (r = 0, last_st = last_en = -1; r < qlen + tlen - 1; ++r) {
		int st = 0, en = tlen - 1, st0, en0, st_, en_;
		int8_t x1, x21, v1;
		uint8_t *qrr = qr + (qlen - 1 - r);
		int8_t *u8 = (int8_t*)u, *v8 = (int8_t*)v, *x8 = (int8_t*)x, *x28 = (int8_t*)x2;
		__m128i x1_, x21_, v1_;
		// find the boundaries
		if (st < r - qlen + 1) st = r - qlen + 1;
		if (en > r) en = r;
		if (st < (r-wr+1)>>1) st = (r-wr+1)>>1; // take the ceil
		if (en > (r+wl)>>1) en = (r+wl)>>1; // take the floor
		if (st > en) {
			ez->zdropped = 1;
			break;
		}
		st0 = st, en0 = en;
		st = st / 16 * 16, en = (en + 16) / 16 * 16 - 1;
		// set boundary conditions
		if (st > 0) {
			if (st - 1 >= last_st && st - 1 <= last_en) {
				x1 = x8[st - 1], x21 = x28[st - 1], v1 = v8[st - 1]; // (r-1,s-1) calculated in the last round
			} else {
				x1 = -q - e, x21 = -q2 - e2;
				v1 = -q - e;
			}
		} else {
			x1 = -q - e, x21 = -q2 - e2;
			v1 = r == 0? -q - e : r < long_thres? -e : r == long_thres? long_diff : -e2;
		}
		if (en >= r) {
			((int8_t*)y)[r] = -q - e, ((int8_t*)y2)[r] = -q2 - e2;
			u8[r] = r == 0? -q - e : r < long_thres? -e : r == long_thres? long_diff : -e2;
		}
		// loop fission: set scores first
		if (use_lut) {
			// 5 ops -> 2: one XOR, one byte shuffle
			for (t = st0; t <= en0; t += 16) {
				__m128i sq, st;
				sq = _mm_loadu_si128((__m128i*)&sf[t]);
				st = _mm_loadu_si128((__m128i*)&qrr[t]);
				_mm_storeu_si128((__m128i*)((int8_t*)s + t),
								 ksw_shuffle_epi8(pmat_, ksw_xor_si128(sq, st)));
			}
		} else {
			for (t = st0; t <= en0; ++t)
				((uint8_t*)s)[t] = mat[sf[t] * m + qrr[t]];
		}
		// core loop
		// lane 15: ksw_alignr15() reads the carry from the top byte of the previous vector
		x1_  = _mm_slli_si128(_mm_cvtsi32_si128((uint8_t)x1),  15);
		x21_ = _mm_slli_si128(_mm_cvtsi32_si128((uint8_t)x21), 15);
		v1_  = _mm_slli_si128(_mm_cvtsi32_si128((uint8_t)v1),  15);
		st_ = st / 16, en_ = en / 16;
		assert(en_ - st_ + 1 <= n_col_);
		if (!with_cigar) { // score only
			for (t = st_; t <= en_; ++t) {
				__m128i z, a, b, a2, b2, xt1, x2t1, vt1, ut, tmp;
				__dp_code_block1;
#ifdef __SSE4_1__
				z = _mm_max_epi8(z, a);
				z = _mm_max_epi8(z, b);
				z = _mm_max_epi8(z, a2);
				z = _mm_max_epi8(z, b2);
				z = _mm_min_epi8(z, sc_mch_);
				__dp_code_block2; // save u[] and v[]; update a, b, a2 and b2
				_mm_store_si128(&x[t],  _mm_sub_epi8(_mm_max_epi8(a,  zero_), qe_));
				_mm_store_si128(&y[t],  _mm_sub_epi8(_mm_max_epi8(b,  zero_), qe_));
				_mm_store_si128(&x2[t], _mm_sub_epi8(_mm_max_epi8(a2, zero_), qe2_));
				_mm_store_si128(&y2[t], _mm_sub_epi8(_mm_max_epi8(b2, zero_), qe2_));
#else
				tmp = _mm_cmpgt_epi8(a,  z);
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, a));
				tmp = _mm_cmpgt_epi8(b,  z);
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, b));
				tmp = _mm_cmpgt_epi8(a2, z);
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, a2));
				tmp = _mm_cmpgt_epi8(b2, z);
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, b2));
				tmp = _mm_cmplt_epi8(sc_mch_, z);
				z = _mm_or_si128(_mm_and_si128(tmp, sc_mch_), _mm_andnot_si128(tmp, z));
				__dp_code_block2;
				tmp = _mm_cmpgt_epi8(a, zero_);
				_mm_store_si128(&x[t],  _mm_sub_epi8(_mm_and_si128(tmp, a),  qe_));
				tmp = _mm_cmpgt_epi8(b, zero_);
				_mm_store_si128(&y[t],  _mm_sub_epi8(_mm_and_si128(tmp, b),  qe_));
				tmp = _mm_cmpgt_epi8(a2, zero_);
				_mm_store_si128(&x2[t], _mm_sub_epi8(_mm_and_si128(tmp, a2), qe2_));
				tmp = _mm_cmpgt_epi8(b2, zero_);
				_mm_store_si128(&y2[t], _mm_sub_epi8(_mm_and_si128(tmp, b2), qe2_));
#endif
			}
		} else if (!(flag&KSW_EZ_RIGHT)) { // gap left-alignment
			__m128i *pr = p + (size_t)r * n_col_ - st_;
			off[r] = st, off_end[r] = en;
			for (t = st_; t <= en_; ++t) {
				__m128i d, z, a, b, a2, b2, xt1, x2t1, vt1, ut, tmp;
				__dp_code_block1;
#ifdef __SSE4_1__
				d = _mm_and_si128(_mm_cmpgt_epi8(a, z), _mm_set1_epi8(1));       // d = a  > z? 1 : 0
				z = _mm_max_epi8(z, a);
				d = ksw_bitsel(d, _mm_set1_epi8(2), _mm_cmpgt_epi8(b,  z)); // d = b  > z? 2 : d
				z = _mm_max_epi8(z, b);
				d = _mm_blendv_epi8(d, _mm_set1_epi8(3), _mm_cmpgt_epi8(a2, z)); // d = a2 > z? 3 : d
				z = _mm_max_epi8(z, a2);
				d = _mm_blendv_epi8(d, _mm_set1_epi8(4), _mm_cmpgt_epi8(b2, z)); // d = a2 > z? 3 : d
				z = _mm_max_epi8(z, b2);
				z = _mm_min_epi8(z, sc_mch_);
#else // we need to emulate SSE4.1 intrinsics _mm_max_epi8() and _mm_blendv_epi8()
				tmp = _mm_cmpgt_epi8(a,  z);
				d = _mm_and_si128(tmp, _mm_set1_epi8(1));
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, a));
				tmp = _mm_cmpgt_epi8(b,  z);
				d = _mm_or_si128(_mm_andnot_si128(tmp, d), _mm_and_si128(tmp, _mm_set1_epi8(2)));
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, b));
				tmp = _mm_cmpgt_epi8(a2, z);
				d = _mm_or_si128(_mm_andnot_si128(tmp, d), _mm_and_si128(tmp, _mm_set1_epi8(3)));
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, a2));
				tmp = _mm_cmpgt_epi8(b2, z);
				d = _mm_or_si128(_mm_andnot_si128(tmp, d), _mm_and_si128(tmp, _mm_set1_epi8(4)));
				z = _mm_or_si128(_mm_andnot_si128(tmp, z), _mm_and_si128(tmp, b2));
				tmp = _mm_cmplt_epi8(sc_mch_, z);
				z = _mm_or_si128(_mm_and_si128(tmp, sc_mch_), _mm_andnot_si128(tmp, z));
#endif
				__dp_code_block2;
				tmp = _mm_cmpgt_epi8(a, zero_);
				_mm_store_si128(&x[t],  _mm_sub_epi8(_mm_and_si128(tmp, a),  qe_));
				d = ksw_bitins_flag(d, tmp, _mm_set1_epi8(0x08)); // d = a > 0? 1<<3 : 0
				tmp = _mm_cmpgt_epi8(b, zero_);
				_mm_store_si128(&y[t],  _mm_sub_epi8(_mm_and_si128(tmp, b),  qe_));
				d = ksw_bitins_flag(d, tmp, _mm_set1_epi8(0x10)); // d = b > 0? 1<<4 : 0
				tmp = _mm_cmpgt_epi8(a2, zero_);
				_mm_store_si128(&x2[t], _mm_sub_epi8(_mm_and_si128(tmp, a2), qe2_));
				d = ksw_bitins_flag(d, tmp, _mm_set1_epi8(0x20)); // d = a > 0? 1<<5 : 0
				tmp = _mm_cmpgt_epi8(b2, zero_);
				_mm_store_si128(&y2[t], _mm_sub_epi8(_mm_and_si128(tmp, b2), qe2_));
				d = ksw_bitins_flag(d, tmp, _mm_set1_epi8(0x40)); // d = b > 0? 1<<6 : 0
				_mm_store_si128(&pr[t], d);
			}
		} else { // gap right-alignment
			__m128i *pr = p + (size_t)r * n_col_ - st_;
			off[r] = st, off_end[r] = en;
			for (t = st_; t <= en_; ++t) {
				__m128i d, z, a, b, a2, b2, xt1, x2t1, vt1, ut, tmp;
				__dp_code_block1;
#ifdef __SSE4_1__
				d = _mm_andnot_si128(_mm_cmpgt_epi8(z, a), _mm_set1_epi8(1));    // d = z > a?  0 : 1
				z = _mm_max_epi8(z, a);
				d = _mm_blendv_epi8(_mm_set1_epi8(2), d, _mm_cmpgt_epi8(z, b));  // d = z > b?  d : 2
				z = _mm_max_epi8(z, b);
				d = _mm_blendv_epi8(_mm_set1_epi8(3), d, _mm_cmpgt_epi8(z, a2)); // d = z > a2? d : 3
				z = _mm_max_epi8(z, a2);
				d = _mm_blendv_epi8(_mm_set1_epi8(4), d, _mm_cmpgt_epi8(z, b2)); // d = z > b2? d : 4
				z = _mm_max_epi8(z, b2);
				z = _mm_min_epi8(z, sc_mch_);
#else // we need to emulate SSE4.1 intrinsics _mm_max_epi8() and _mm_blendv_epi8()
				tmp = _mm_cmpgt_epi8(z, a);
				d = _mm_andnot_si128(tmp, _mm_set1_epi8(1));
				z = _mm_or_si128(_mm_and_si128(tmp, z), _mm_andnot_si128(tmp, a));
				tmp = _mm_cmpgt_epi8(z, b);
				d = _mm_or_si128(_mm_and_si128(tmp, d), _mm_andnot_si128(tmp, _mm_set1_epi8(2)));
				z = _mm_or_si128(_mm_and_si128(tmp, z), _mm_andnot_si128(tmp, b));
				tmp = _mm_cmpgt_epi8(z, a2);
				d = _mm_or_si128(_mm_and_si128(tmp, d), _mm_andnot_si128(tmp, _mm_set1_epi8(3)));
				z = _mm_or_si128(_mm_and_si128(tmp, z), _mm_andnot_si128(tmp, a2));
				tmp = _mm_cmpgt_epi8(z, b2);
				d = _mm_or_si128(_mm_and_si128(tmp, d), _mm_andnot_si128(tmp, _mm_set1_epi8(4)));
				z = _mm_or_si128(_mm_and_si128(tmp, z), _mm_andnot_si128(tmp, b2));
				tmp = _mm_cmplt_epi8(sc_mch_, z);
				z = _mm_or_si128(_mm_and_si128(tmp, sc_mch_), _mm_andnot_si128(tmp, z));
#endif
				__dp_code_block2;
				tmp = _mm_cmpgt_epi8(zero_, a);
				_mm_store_si128(&x[t],  _mm_sub_epi8(_mm_andnot_si128(tmp, a),  qe_));
				d = _mm_or_si128(d, _mm_andnot_si128(tmp, _mm_set1_epi8(0x08))); // d = a > 0? 1<<3 : 0
				tmp = _mm_cmpgt_epi8(zero_, b);
				_mm_store_si128(&y[t],  _mm_sub_epi8(_mm_andnot_si128(tmp, b),  qe_));
				d = _mm_or_si128(d, _mm_andnot_si128(tmp, _mm_set1_epi8(0x10))); // d = b > 0? 1<<4 : 0
				tmp = _mm_cmpgt_epi8(zero_, a2);
				_mm_store_si128(&x2[t], _mm_sub_epi8(_mm_andnot_si128(tmp, a2), qe2_));
				d = _mm_or_si128(d, _mm_andnot_si128(tmp, _mm_set1_epi8(0x20))); // d = a > 0? 1<<5 : 0
				tmp = _mm_cmpgt_epi8(zero_, b2);
				_mm_store_si128(&y2[t], _mm_sub_epi8(_mm_andnot_si128(tmp, b2), qe2_));
				d = _mm_or_si128(d, _mm_andnot_si128(tmp, _mm_set1_epi8(0x40))); // d = b > 0? 1<<6 : 0
				_mm_store_si128(&pr[t], d);
			}
		}
		if (!approx_max) { // find the exact max with a 32-bit score array (16-bit while the values fit; KSW_H16)
			// max_t is found only if ksw_apply_zdrop reads it (need_t). It is -1 until then, unless a scalar tail cell raises max_H
			int32_t max_H, max_t, h_en0, h_st0, need_t;
#ifdef KSW_H16
			if (H16) {
				int32_t lo;
				__m128i min_H_ = _mm_setzero_si128();
				if (r > 0) {
					// the 32-bit block's result exactly: its cells st0..en1-1 in 4 lanes (4-lane j = int16 lanes j and j+4, as
					// (t-st0)%4 == (t-st0)%8 % 4), H[en0] seeding the max, each lane's first maximum, lanes 0-3 reduced with
					// strict >, then the same scalar tail
					int32_t en1 = st0 + (en0 - st0) / 4 * 4, en2 = st0 + (en0 - st0) / 8 * 8, M, j;
					__m128i max_H_;
					max_H = H16[en0] = en0 > 0? H16[en0-1] + u8[en0] : H16[en0] + v8[en0]; // special casing the last element
					max_H_ = min_H_ = _mm_set1_epi16(max_H);
					t = st0;
					for (; t < en2; t += 8) { // H[t]+=v8[t]; the lanes' maximum and minimum
						__m128i H1;
						H1 = _mm_loadu_si128((__m128i*)&H16[t]);
						H1 = _mm_add_epi16(H1, ksw_i8x8_to_i16x8(_mm_loadl_epi64((__m128i*)&v8[t])));
						_mm_storeu_si128((__m128i*)&H16[t], H1);
						max_H_ = _mm_max_epi16(max_H_, H1);
						min_H_ = _mm_min_epi16(min_H_, H1);
					}
					if (t < en1) { // four more cells, in lanes 0-3; lanes 4-7 hold 0 (harmless to the minimum) and then -32768 (never a maximum)
						__m128i H1;
						H1 = _mm_loadl_epi64((__m128i*)&H16[t]);
						H1 = _mm_add_epi16(H1, ksw_i8x8_to_i16x8(_mm_cvtsi32_si128(*(int32_t*)&v8[t])));
						_mm_storel_epi64((__m128i*)&H16[t], H1);
						min_H_ = _mm_min_epi16(min_H_, H1);
						H1 = _mm_or_si128(H1, _mm_setr_epi16(0, 0, 0, 0, -0x8000, -0x8000, -0x8000, -0x8000));
						max_H_ = _mm_max_epi16(max_H_, H1);
						t += 4;
					}
					// M: the lanes' maximum (at least H[en0])
					M = ksw_hmax_i16x8(max_H_);
					max_H = M, max_t = -1;
					lo = H16[en0];
					for (; t < en0; ++t) { // for the rest of values that haven't been computed with SSE
						int32_t h = H16[t] + v8[t];
						H16[t] = h;
						if (h > max_H)
							max_H = h, max_t = t;
						lo = lo < h? lo : h;
					}
					need_t = ksw_extd2_need_max_t(ez, max_H, zdrop, zd_all);
					if (need_t && max_t < 0 && M == H16[en0]) max_t = en0; // no lane is above the last element
					else if (need_t && max_t < 0) { // M is the maximum: its first position in the lowest of the 4 lanes that holds it
						__m128i M_ = _mm_set1_epi16(M);
						t = st0, j = 4;
						for (; t < en2 && j > 0; t += 8)
							max_t = ksw_extd2_lane_pos(_mm_movemask_epi8(_mm_cmpeq_epi16(_mm_loadu_si128((__m128i*)&H16[t]), M_)), t, max_t, &j);
						if (t < en1 && j > 0)
							max_t = ksw_extd2_lane_pos(_mm_movemask_epi8(_mm_cmpeq_epi16(_mm_loadl_epi64((__m128i*)&H16[t]), M_)) & 0xff, t, max_t, &j);
					}
				} else {
					H16[0] = v8[0] - qe, max_H = H16[0], max_t = 0, lo = max_H; // special casing r==0
					need_t = ksw_extd2_need_max_t(ez, max_H, zdrop, zd_all);
				}
				if (max_H > KSW_H16_LIM || lo < -KSW_H16_LIM || _mm_movemask_epi8(_mm_cmpgt_epi16(_mm_set1_epi16(-KSW_H16_LIM), min_H_))) {
					// a value near the int16 limits: continue with the 32-bit array, holding what it would hold now
					for (t = 0; t <= en0; ++t) H[t] = H16[t];
					for (; t < tlen_ * 16; ++t) H[t] = KSW_NEG_INF;
					H16 = 0;
				}
			} else
#endif
			if (r > 0) {
				int32_t HH[4], en1 = st0 + (en0 - st0) / 4 * 4, i;
				__m128i max_H_;
				max_H = H[en0] = en0 > 0? H[en0-1] + u8[en0] : H[en0] + v8[en0]; // special casing the last element
				max_H_ = _mm_set1_epi32(max_H);
#define __ksw_hmax_step(HT, W, MAX) do { \
					__m128i H1 = _mm_loadu_si128((__m128i*)(HT)); \
					H1 = _mm_add_epi32(H1, (W)); \
					_mm_storeu_si128((__m128i*)(HT), H1); \
					MAX = _mm_max_epi32(MAX, H1); \
				} while (0)
				{
					// a maximum per step: updating one four times in a row is slow where max takes 2 cycles (Apple silicon)
					int en16 = st0 + (en0 - st0) / 16 * 16;
					__m128i m1_ = max_H_, m2_ = max_H_, m3_ = max_H_;
					for (t = st0; t < en16; t += 16) {
						__m128i w[4];
						ksw_widen_i8x16_pair(&v8[t], w);
						__ksw_hmax_step(&H[t],      w[0], max_H_);
						__ksw_hmax_step(&H[t +  4], w[1], m1_);
						__ksw_hmax_step(&H[t +  8], w[2], m2_);
						__ksw_hmax_step(&H[t + 12], w[3], m3_);
					}
					max_H_ = _mm_max_epi32(_mm_max_epi32(max_H_, m1_), _mm_max_epi32(m2_, m3_));
				}
				for (; t < en1; t += 4) { // this implements: H[t]+=v8[t]-qe; and the lanes' maximum
					__ksw_hmax_step(&H[t], ksw_i8x4_to_i32x4(&v8[t]), max_H_);
				}
#undef __ksw_hmax_step
				_mm_storeu_si128((__m128i*)HH, max_H_);
				for (i = 0; i < 4; ++i)
					max_H = max_H > HH[i]? max_H : HH[i];
				max_t = -1;
				for (; t < en0; ++t) { // for the rest of values that haven't been computed with SSE
					H[t] += (int32_t)v8[t];
					if (H[t] > max_H)
						max_H = H[t], max_t = t;
				}
				need_t = ksw_extd2_need_max_t(ez, max_H, zdrop, zd_all);
				if (need_t && max_t < 0 && max_H == H[en0]) max_t = en0; // no lane is above the last element
				else if (need_t && max_t < 0) { // the first position of the maximum in the lowest lane i that holds it
					for (i = 0; HH[i] != max_H; ++i) {}
					for (max_t = st0 + i; H[max_t] != max_H; max_t += 4) {}
				}
			} else {
				H[0] = v8[0] - qe, max_H = H[0], max_t = 0; // special casing r==0
				need_t = ksw_extd2_need_max_t(ez, max_H, zdrop, zd_all);
			}
#ifdef KSW_H16
			if (H16) h_en0 = H16[en0], h_st0 = H16[st0];
			else
#endif
			h_en0 = H[en0], h_st0 = H[st0];
			// update ez
			if (en0 == tlen - 1 && h_en0 > ez->mte)
				ez->mte = h_en0, ez->mte_q = r - en0;
			if (r - st0 == qlen - 1 && h_st0 > ez->mqe)
				ez->mqe = h_st0, ez->mqe_t = st0;
			if (need_t && ksw_apply_zdrop(ez, 1, max_H, r, max_t, zdrop, e2)) break; // !need_t: it would return 0 and change nothing
			if (r == qlen + tlen - 2 && en0 == tlen - 1)
				ez->score = h_en0; // en0 == tlen - 1
			// early stopping in the extension-only mode; this block should not change the alignment
			if (flag & KSW_EZ_EXTZ_ONLY) {
				int32_t rH = last_max_H > max_H? last_max_H : max_H; // NB: if diagonal r is on the optimal path, r-1 or r+1 is not on the optimal path
				int32_t rq = qlen - (r - st0), rt = tlen - en0;
				// 3 conditions: hitting bottom of the DP matrix, hitting the right boundary of the matrix, and bracketing the diagonal
				int32_t rm = rq >= tlen - st0? tlen - st0 : rt >= qlen - (r - en0)? qlen - (r - en0) : tlen + qlen - 1 - r;
				if (rH + rm * max_sc + end_bonus < ez->max) break;
				// KSW_EZ_EXTZ_BOUND: every in-band cell's H is its diagonal predecessor's plus z, the core's z capped at mat[0] <= max_sc,
				// and that predecessor is in band too (same offset t-i), so a later cell, k diagonal moves after the cell of r or r-1
				// it leads back to, scores at most that cell's H + k * max_sc, k at most the cell's min(query, target bases left);
				// chains that reach row or column -1 after r-2 are bounded by the boundary's -min(q+l*e, q2+l*e2). When none of
				// that, plus end_bonus, reaches max, no later cell changes max, max_t, max_q, reach_end, or mqe/mqe_t if reach_end.
				// The bound is at least rH, so it is tried only below max; it is a scan of two anti-diagonals, so after one that does
				// not stop the loop, the next waits for it to fall by the excess at KSW_BOUND_DROP per anti-diagonal, unless max rises
				if (bound && rH + eb0 < (int32_t)ez->max) {
					if ((int32_t)ez->max > bmax) bmax = ez->max, bnext = r;
					if (r >= bnext) {
						int32_t B, x, g = q + (r + 1) * e < q2 + (r + 1) * e2? q + (r + 1) * e : q2 + (r + 1) * e2;
#ifdef KSW_H16
						if (H16 && max_sc * (qlen + tlen - r) < KSW_H16_BOUND)
							B = ksw_extd2_bound16(H16, v8, st0, en0, last_st0, last_en0, qlen - 1 - r, tlen - 1, max_sc);
						else {
							if (H16) for (t = last_st0 < st0? last_st0 : st0; t <= en0; ++t) H[t] = H16[t]; // H is unused until H16 is dropped
#endif
						B = ksw_extd2_bound32(H, v8, st0, en0, last_st0, last_en0, qlen - 1 - r, tlen - 1, max_sc);
#ifdef KSW_H16
						}
#endif
						if (r + 1 <= w && r + 1 <= tlen - 1) // later cells at offset t-i > r lead back to row -1
							x = -g + max_sc * (qlen < tlen - 1 - r? qlen : tlen - 1 - r), B = B > x? B : x;
						if (r + 1 <= w && r + 1 <= qlen - 1) // later cells at offset t-i < -r lead back to column -1
							x = -g + max_sc * (tlen < qlen - 1 - r? tlen : qlen - 1 - r), B = B > x? B : x;
						if (B + eb0 < (int32_t)ez->max) break;
						x = (B + eb0 - (int32_t)ez->max) / KSW_BOUND_DROP;
						bnext = r + (x < 1? 1 : x < KSW_BOUND_GAP? x : KSW_BOUND_GAP);
					}
				}
			}
			last_max_H = max_H; // need this for calculating rH
		} else { // find approximate max; Z-drop might be inaccurate, too.
			if (r > 0) {
				if (last_H0_t >= st0 && last_H0_t <= en0 && last_H0_t + 1 >= st0 && last_H0_t + 1 <= en0) {
					int32_t d0 = v8[last_H0_t];
					int32_t d1 = u8[last_H0_t + 1];
					if (d0 > d1) H0 += d0;
					else H0 += d1, ++last_H0_t;
				} else if (last_H0_t >= st0 && last_H0_t <= en0) {
					H0 += v8[last_H0_t];
				} else {
					++last_H0_t, H0 += u8[last_H0_t];
				}
			} else H0 = v8[0] - qe, last_H0_t = 0;
			if ((flag & KSW_EZ_APPROX_DROP) && ksw_apply_zdrop(ez, 1, H0, r, last_H0_t, zdrop, e2)) break;
			if (r == qlen + tlen - 2 && en0 == tlen - 1)
				ez->score = H0;
		}
		last_st = st, last_en = en;
		last_st0 = st0, last_en0 = en0;
		//for (t = st0; t <= en0; ++t) printf("(%d,%d)\t(%d,%d,%d,%d)\t%d\n", r, t, ((int8_t*)u)[t], ((int8_t*)v)[t], ((int8_t*)x)[t], ((int8_t*)y)[t], H[t]); // for debugging
	}
	if (with_cigar) { // backtrack
		int rev_cigar = !!(flag & KSW_EZ_REV_CIGAR);
		if (!ez->zdropped && !(flag&KSW_EZ_EXTZ_ONLY)) {
			ksw_backtrack(km, 1, rev_cigar, 0, (uint8_t*)p, off, off_end, n_col_*16, tlen-1, qlen-1, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		} else if ((flag&KSW_EZ_EXTZ_ONLY) && ez->mqe + end_bonus > (int)ez->max) {
			ez->reach_end = 1;
			ksw_backtrack(km, 1, rev_cigar, 0, (uint8_t*)p, off, off_end, n_col_*16, ez->mqe_t, qlen-1, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		} else if (ez->max_t >= 0 && ez->max_q >= 0) {
			ksw_backtrack(km, 1, rev_cigar, 0, (uint8_t*)p, off, off_end, n_col_*16, ez->max_t, ez->max_q, &ez->m_cigar, &ez->n_cigar, &ez->cigar);
		}
	}
	if (own) kfree(km, own);
}
