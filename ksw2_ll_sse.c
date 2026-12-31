#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include "ksw2.h"

#if defined(__ARM_NEON)
#include "s2n-lite.h"
#elif defined(__SSE2__)
#include <xmmintrin.h>
#else
#error "Missing SSE2 or NEON intrinsics"
#endif

#if defined(__x86_64__) && defined(__GNUC__) && !defined(KSW_LL_NO_AVX2) // -DKSW_LL_NO_AVX2 leaves it out
#define KSW_LL_AVX2 // 32-lane ksw_ll_u8_core(), chosen at run time
#include <immintrin.h>
#endif

#if defined(__ARM_NEON) && !defined(KSW_LL_NO_NEON) // -DKSW_LL_NO_NEON leaves it out
// Faster loops for arm64, used if gapo+gape > gape in the width of a score. The 8-bit one also needs a negative lowest score.
// If gapo+gape is too low in a call, the 8-bit profile is changed for the plain loop, and later calls with it use that loop too.
#define KSW_LL_NEON
#define ksw_ll_bias(q) ((q)->sprof? 0 : (q)->shift) // what is added to the scores in the 8-bit profile
#else
#define ksw_ll_bias(q) ((q)->shift)
#endif

#ifndef KSW_LL_SLACK
#define KSW_LL_SLACK 256 // spare bytes in the memory block of kswq_t; test/ll-neon sets fewer, so that sanitizers find an access past the end
#endif

#ifndef KSW_LL_ENTER
#define KSW_LL_ENTER(size) // test/ll-neon counts here the calls that run a CPU-specific loop
#endif

#ifdef __GNUC__
#define LIKELY(x) __builtin_expect((x),1)
#define UNLIKELY(x) __builtin_expect((x),0)
#else
#define LIKELY(x) (x)
#define UNLIKELY(x) (x)
#endif

#ifndef Kgrow
#define Kgrow(km, type, ptr, __i, __m) do { \
		if ((__i) >= (__m)) { \
			(__m) = (__i) + 1; \
			(__m) += ((__m)>>1) + 16; \
			(ptr) = (type*)krealloc(km, ptr, (__m) * sizeof(type)); \
		} \
	} while (0)
#endif

typedef struct {
	int qlen, slen;
	uint8_t shift, mdiff, max, size;
#ifdef KSW_LL_NEON
	int sprof; // 8-bit: the profile holds the signed scores, without the shift; reset to 0 by the fallback
#endif
	__m128i *qp, *H0, *H1, *E, *Hmax;
	__m128i *Y; // AVX2, 32 lanes: H0, H1, E, Hmax, mask, then profile; reset to 0 by the 16-lane fallback
	void *km;
} kswq_t;

/**
 * Initialize the query data structure
 *
 * @param size   Number of bytes used to store a score; valid valures are 1 or 2
 * @param qlen   Length of the query sequence
 * @param query  Query sequence
 * @param m      Size of the alphabet
 * @param mat    Scoring matrix in a one-dimension array
 *
 * @return       Query data structure
 */
void *ksw_ll_qinit(void *km, int size, int qlen, const uint8_t *query, int m, const int8_t *mat)
{
	kswq_t *q;
	int slen, a, tmp, p;
	size_t y = 0; // AVX2 workspace bytes; size_t as it overflows int for qlen > ~214.7M at m=5

	size = size > 1? 2 : 1;
	p = 8 * (3 - size); // # values per __m128i
	slen = (qlen + p - 1) / p; // segmented length
#ifdef KSW_LL_AVX2
	if (size == 1 && __builtin_cpu_supports("avx2"))
		y = 32 * (size_t)((slen + 1) >> 1) * (m + 5) + 32;
#endif
	q = (kswq_t*)kmalloc(km, sizeof(kswq_t) + KSW_LL_SLACK + 16 * slen * (m + 4) + y); // a single block of memory
	q->qp = (__m128i*)(((size_t)q + sizeof(kswq_t) + 15) >> 4 << 4); // align memory
	q->H0 = q->qp + slen * m;
	q->H1 = q->H0 + slen;
	q->E  = q->H1 + slen;
	q->Hmax = q->E + slen;
	q->Y = y? (__m128i*)(((size_t)(q->Hmax + slen) + 31) >> 5 << 5) : 0;
	q->slen = slen; q->qlen = qlen; q->size = size;
	q->km = km;
	// compute shift
	tmp = m * m;
	for (a = 0, q->shift = 127, q->mdiff = 0; a < tmp; ++a) { // find the minimum and maximum score
		if (mat[a] < (int8_t)q->shift) q->shift = mat[a];
		if (mat[a] > (int8_t)q->mdiff) q->mdiff = mat[a];
	}
	q->max = q->mdiff;
	q->shift = 256 - q->shift; // NB: q->shift is uint8_t
	q->mdiff += q->shift; // this is the difference between the min and max scores
#ifdef KSW_LL_NEON
	q->sprof = size == 1 && q->shift >= 1 && q->shift <= 128; // i.e. the minimum score is negative
#endif
	// An example: p=8, qlen=19, slen=3 and segmentation:
	//  {{0,3,6,9,12,15,18,-1},{1,4,7,10,13,16,-1,-1},{2,5,8,11,14,17,-1,-1}}
	if (size == 1) {
		int8_t *t = (int8_t*)q->qp;
		if (y) { // 32 lanes instead; mask: -1 at cells that exist with 16 lanes, 0 at the extra ones
			int i, k, n16 = slen * 16;
			slen = (slen + 1) >> 1, p = 32; // # values per __m256i
			t = (int8_t*)(q->Y + 8 * slen);
			for (i = 0; i < slen; ++i)
				for (k = i; k < slen * 32; k += slen)
					*t++ = k < n16? -1 : 0;
		}
		for (a = 0; a < m; ++a) {
			int i, k, nlen = slen * p;
			const int8_t *ma = mat + a * m;
			for (i = 0; i < slen; ++i)
				for (k = i; k < nlen; k += slen) // p iterations
					*t++ = (k >= qlen? -1 : ma[query[k]]) + ksw_ll_bias(q);
		}
	} else {
		int16_t *t = (int16_t*)q->qp;
		for (a = 0; a < m; ++a) {
			int i, k, nlen = slen * p;
			const int8_t *ma = mat + a * m;
			for (i = 0; i < slen; ++i)
				for (k = i; k < nlen; k += slen) // p iterations
					*t++ = (k >= qlen? -1 : ma[query[k]]);
		}
	}
	return q;
}

static inline int ksw_le_u8(__m128i a, __m128i b)
{
#if defined(__ARM_NEON)
	return vmaxvq_u8(vqsubq_u8(a, b)) == 0;
#elif defined(__SSE2__)
	return _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_subs_epu8(a, b), _mm_setzero_si128())) == 0xffff;
#endif
}

static inline int ksw_max_u8(__m128i x)
{
#if defined(__ARM_NEON)
	return vmaxvq_u8(x);
#elif defined(__SSE2__)
	x = _mm_max_epu8(x, _mm_srli_si128(x, 8));
	x = _mm_max_epu8(x, _mm_srli_si128(x, 4));
	x = _mm_max_epu8(x, _mm_srli_si128(x, 2));
	x = _mm_max_epu8(x, _mm_srli_si128(x, 1));
	return _mm_extract_epi16(x, 0) & 0x00ff;
#endif
}

#ifdef KSW_LL_AVX2
/* ksw_ll_u8_core() with 32 lanes; only used if (uint8_t)(gapo+gape) > (uint8_t)gape, else the lazy-F exit is inexact.
 * E may differ from 16 lanes as lazy-F doesn't update E, but each insertion-deletion has a same-cost deletion-insertion.
 * So H and the output are the same. M zeroes the extra padded cells in the row maxima and in Hmax. */
static __attribute__((target("avx2"))) ksw_llrst_t ksw_ll_u8_avx2(kswq_t *q, int tlen, const uint8_t *target, int _gapo, int _gape, int xtra)
{
	int slen = (q->slen + 1) >> 1, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
	uint64_t *b;
	__m256i gapoe, gape, shift, *H0, *H1, *E, *Hmax, *M;
	ksw_llrst_t r = { 0, -1, -1, -1, -1 };

	KSW_LL_ENTER(1);
	minsc = (xtra&KSW_LL_SUBO)? xtra&0xffff : 0x10000;
	endsc = (xtra&KSW_LL_STOP)? xtra&0xffff : 0x10000;
	m_b = n_b = 0; b = 0;
	gapoe = _mm256_set1_epi8(_gapo + _gape);
	gape = _mm256_set1_epi8(_gape);
	shift = _mm256_set1_epi8(q->shift);
	H0 = (__m256i*)q->Y; H1 = H0 + slen; E = H1 + slen; Hmax = E + slen; M = Hmax + slen;
	memset(E,    0, slen * sizeof(__m256i));
	memset(H0,   0, slen * sizeof(__m256i));
	memset(Hmax, 0, slen * sizeof(__m256i));
	for (i = 0; i < tlen; ++i) {
		int j, k, imax;
		__m256i e, h, t, f, max, *S = M + slen * (target[i] + 1);
		__m128i y;
		f = max = _mm256_setzero_si256();
		h = _mm256_load_si256(H0 + slen - 1);
		h = _mm256_alignr_epi8(h, _mm256_permute2x128_si256(h, h, 0x08), 15); // shift left by one byte
		for (j = 0; LIKELY(j < slen); ++j) {
			h = _mm256_adds_epu8(h, _mm256_load_si256(S + j));
			h = _mm256_subs_epu8(h, shift);
			e = _mm256_load_si256(E + j);
			h = _mm256_max_epu8(h, e);
			h = _mm256_max_epu8(h, f);
			max = _mm256_max_epu8(max, _mm256_and_si256(h, _mm256_load_si256(M + j)));
			_mm256_store_si256(H1 + j, h);
			e = _mm256_subs_epu8(e, gape);
			t = _mm256_subs_epu8(h, gapoe);
			e = _mm256_max_epu8(e, t);
			_mm256_store_si256(E + j, e);
			f = _mm256_subs_epu8(f, gape);
			f = _mm256_max_epu8(f, t);
			h = _mm256_load_si256(H0 + j);
		}
		for (k = 0; LIKELY(k < 32); ++k) {
			f = _mm256_alignr_epi8(f, _mm256_permute2x128_si256(f, f, 0x08), 15);
			for (j = 0; LIKELY(j < slen); ++j) {
				h = _mm256_load_si256(H1 + j);
				h = _mm256_max_epu8(h, f);
				_mm256_store_si256(H1 + j, h);
				h = _mm256_subs_epu8(h, gapoe);
				f = _mm256_subs_epu8(f, gape);
				t = _mm256_subs_epu8(f, h);
				if (UNLIKELY(_mm256_testz_si256(t, t))) goto end_loop_avx2;
			}
		}
end_loop_avx2:
		y = _mm_max_epu8(_mm256_castsi256_si128(max), _mm256_extracti128_si256(max, 1));
		y = _mm_xor_si128(y, _mm_set1_epi8(-1)); // 255 - y, so that the maximum is the minimum
		y = _mm_min_epu8(y, _mm_srli_epi16(y, 8));
		imax = 255 - (_mm_cvtsi128_si32(_mm_minpos_epu16(y)) & 0xffff);
		if (imax >= minsc) {
			if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) {
				if (n_b == m_b) Kgrow(q->km, uint64_t, b, n_b, m_b);
				b[n_b++] = (uint64_t)imax<<32 | i;
			} else if ((int)(b[n_b-1]>>32) < imax) b[n_b-1] = (uint64_t)imax<<32 | i;
		}
		if (imax > gmax) {
			gmax = imax; te = i;
			for (j = 0; LIKELY(j < slen); ++j) // keep H1 without the extra padded cells
				_mm256_store_si256(Hmax + j, _mm256_and_si256(_mm256_load_si256(H1 + j), _mm256_load_si256(M + j)));
			if (gmax + q->shift >= 255 || gmax >= endsc) break;
		}
		S = H1; H1 = H0; H0 = S;
	}
	r.score = gmax + q->shift < 255? gmax : 255;
	r.te = te;
	if (r.score != 255) {
		int max = -1, tmp, low, high, qlen = slen * 32;
		uint8_t *t = (uint8_t*)Hmax;
		for (i = 0; i < qlen; ++i, ++t)
			if ((int)*t > max) max = *t, r.qe = i / 32 + i % 32 * slen;
			else if ((int)*t == max && (tmp = i / 32 + i % 32 * slen) < r.qe) r.qe = tmp;
		if (b) {
			i = (r.score + q->max - 1) / q->max;
			low = te - i; high = te + i;
			for (i = 0; i < n_b; ++i) {
				int e = (int32_t)b[i];
				if ((e < low || e > high) && (int)(b[i]>>32) > r.score2)
					r.score2 = b[i]>>32, r.te2 = e;
			}
		}
	}
	kfree(q->km, b);
	return r;
}
#endif

#ifdef KSW_LL_NEON
// Whether no lane is set in a comparison result, where each byte is 0 or 0xff
static inline int ksw_none(uint8x16_t x)
{
	return vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(x), 4)), 0) == 0;
}

// Add row _i_ with score _sc_ to the list of rows for the 2nd best score; adjacent rows are merged
static inline uint64_t *ksw_ll_add_row(void *km, uint64_t *b, int *n_b, int *m_b, int sc, int i)
{
	if (*n_b == 0 || (int32_t)b[*n_b-1] + 1 != i) {
		if (*n_b == *m_b) Kgrow(km, uint64_t, b, *n_b, *m_b);
		b[(*n_b)++] = (uint64_t)sc<<32 | i;
	} else if ((int)(b[*n_b-1]>>32) < sc) b[*n_b-1] = (uint64_t)sc<<32 | i;
	return b;
}

// Find the 2nd best score, away from the best one, in the list made by ksw_ll_add_row()
static void ksw_ll_2nd(ksw_llrst_t *r, int max_sc, int n_b, const uint64_t *b)
{
	int i = (r->score + max_sc - 1) / max_sc, low = r->te - i, high = r->te + i;
	for (i = 0; i < n_b; ++i) {
		int e = (int32_t)b[i];
		if ((e < low || e > high) && (int)(b[i]>>32) > r->score2)
			r->score2 = b[i]>>32, r->te2 = e;
	}
}

/* ksw_ll_u8_core() for arm64; only used if (uint8_t)(gapo+gape) > (uint8_t)gape and the lowest score is negative, such
 * that the profile has the signed scores (q->sprof). The output is the same because:
 *  - M is H'(i-1,j-1)+S(i,j) in one saturating addition of the signed score. It differs from adding the shift and
 *    subtracting it only above 255-shift, and a row with such a cell ends the loop with score 255 either way.
 *  - F'(i,j+1) reads max(M,E), not H'(i,j): as o>0, F'(i,j)-o-e never exceeds F'(i,j)-e. The row maximum doesn't need F' either.
 *  - F'(i,j+2) comes from F'(i,j) directly. Saturating subtraction distributes over max, so this equals two single steps:
 *      F'(i,j+2) = max{F'(i,j)-2e, max(M,E)(i,j)-o-2e, max(M,E)(i,j+1)-o-e}
 *  - Once the lazy-F test holds, more lazy-F can't change H', so testing every other segment is enough.
 * The main loop loads first and stores last. Apple clang then uses load-pair and store-pair instructions, and on an M3 Ultra
 * the speed varies by at most 4% with the address of the loop, not by up to 20%. GCC 16 doesn't use them here. */
static ksw_llrst_t ksw_ll_u8_neon(kswq_t *q, int tlen, const uint8_t *target, int _gapo, int _gape, int xtra)
{
	int slen = q->slen, i, j, k, m_b = 0, n_b = 0, gmax = 0, minsc, endsc, pending = 0;
	uint64_t *b = 0;
	uint8x16_t gapoe, gape, gape2, hl, *H0, *H1, *E, *Hmax;
	const uint8_t *hm;
	ksw_llrst_t r = { 0, -1, -1, -1, -1 };

	KSW_LL_ENTER(1);
	minsc = (xtra&KSW_LL_SUBO)? xtra&0xffff : 0x10000;
	endsc = (xtra&KSW_LL_STOP)? xtra&0xffff : 0x10000;
	gapoe = vdupq_n_u8(_gapo + _gape);
	gape = vdupq_n_u8(_gape);
	gape2 = vqaddq_u8(gape, gape);
	H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
	memset(H0, 0, slen * sizeof(*H0)); memset(E, 0, slen * sizeof(*E));
	memset(Hmax, 0, slen * sizeof(*Hmax));
	hl = vdupq_n_u8(0); // H'(i-1,slen-1); reading it from H0 in each row was up to 1.4x slower for short queries on an M3 Ultra
	for (i = 0; i < tlen; ++i) {
		const int8_t *S = (const int8_t*)(q->qp + target[i] * slen);
		uint8x16_t h, e, me, t, f, max, *tmp;
		int imax;
		f = max = vdupq_n_u8(0);
		h = _mm_slli_si128(hl, 1); // h=H'(i-1,-1)
		j = 0;
		if (slen & 1) { // the first segment alone, so that the pairs end at slen-1, which is kept in hl
			h = vsqaddq_u8(h, vld1q_s8(S)); // h=M
			e = E[0]; // e=E'(i,0)
			me = max = hl = vmaxq_u8(h, e); // me=max(M,E), which is H'(i,0) as F'(i,0)=0
			t = vqsubq_u8(me, gapoe);
			H1[0] = me, E[0] = vmaxq_u8(vqsubq_u8(e, gape), t);
			f = t; // f=F'(i,1)
			h = H0[0];
			j = 1;
		}
		for (; LIKELY(j < slen); j += 2) {
			uint8x16_t e1, f1, h1, t0;
			e = E[j], e1 = E[j+1]; // e=E'(i,j), e1=E'(i,j+1)
			h = vsqaddq_u8(h, vld1q_s8(S + 16 * j)); // h=M(i,j)
			h1 = vsqaddq_u8(H0[j], vld1q_s8(S + 16 * j + 16)); // h1=M(i,j+1)
			me = vmaxq_u8(h, e); // me=max(M,E)
			h = vmaxq_u8(me, f); // h=H'(i,j)
			max = vmaxq_u8(max, me);
			t0 = vqsubq_u8(me, gapoe);
			f1 = vmaxq_u8(vqsubq_u8(f, gape), t0); // f1=F'(i,j+1)
			me = vmaxq_u8(h1, e1); // the same for j+1
			hl = vmaxq_u8(me, f1); // hl=H'(i,j+1)
			max = vmaxq_u8(max, me);
			t = vmaxq_u8(vqsubq_u8(me, gapoe), vqsubq_u8(t0, gape));
			f = vmaxq_u8(vqsubq_u8(f, gape2), t); // f=F'(i,j+2)
			e = vmaxq_u8(vqsubq_u8(e, gape), vqsubq_u8(h, gapoe)); // e=E'(i+1,j)
			e1 = vmaxq_u8(vqsubq_u8(e1, gape), vqsubq_u8(hl, gapoe)); // e1=E'(i+1,j+1)
			t = H0[j+1]; // H'(i-1,j+1)
			H1[j] = h, H1[j+1] = hl;
			E[j] = e, E[j+1] = e1;
			h = t;
		}
		if (ksw_none(vtstq_u8(f, f))) goto end_loop_neon8; // lazy-F would stop at once and change nothing
		for (k = 0; LIKELY(k < 16); ++k) { // lazy-F; the test takes H' before the update, which is the same as o>0
			f = _mm_slli_si128(f, 1);
			h = H1[0]; // the first segment alone, where most passes end
			H1[0] = vmaxq_u8(h, f);
			f = vqsubq_u8(f, gape);
			if (LIKELY(ksw_none(vcgtq_u8(f, vqsubq_u8(h, gapoe))))) { j = 0; break; }
			for (j = 1; LIKELY(j + 1 < slen); j += 2) {
				H1[j] = vmaxq_u8(H1[j], f);
				f = vqsubq_u8(f, gape);
				h = H1[j+1];
				H1[j+1] = vmaxq_u8(h, f);
				f = vqsubq_u8(f, gape);
				if (UNLIKELY(ksw_none(vcgtq_u8(f, vqsubq_u8(h, gapoe))))) goto end_lazy_neon8;
			}
			if (j < slen) {
				h = H1[j];
				H1[j] = vmaxq_u8(h, f);
				f = vqsubq_u8(f, gape);
				if (UNLIKELY(ksw_none(vcgtq_u8(f, vqsubq_u8(h, gapoe))))) break;
			}
		}
end_lazy_neon8:
		if (k > 0 || j + 2 >= slen) hl = H1[slen-1]; // lazy-F may have changed the last segment
end_loop_neon8:
		imax = vmaxvq_u8(max);
		if (imax >= minsc) b = ksw_ll_add_row(q->km, b, &n_b, &m_b, imax, i);
		if (imax > gmax) {
			gmax = imax; r.te = i;
			pending = 1; // copy H' to Hmax only when the next row isn't better
			if (gmax + q->shift >= 255 || gmax >= endsc) { H0 = H1; break; }
		} else if (pending) {
			for (j = 0; LIKELY(j < slen); ++j) Hmax[j] = H0[j];
			pending = 0;
		}
		tmp = H1; H1 = H0; H0 = tmp;
	}
	if (pending)
		for (j = 0; j < slen; ++j) Hmax[j] = H0[j];
	r.score = gmax + q->shift < 255? gmax : 255;
	if (r.score != 255) {
		int max = -1, tmp;
		for (i = 0, hm = (uint8_t*)Hmax; i < slen * 16; ++i) // as in ksw_ll_u8_core()
			if (hm[i] > max) max = hm[i], r.qe = i / 16 + i % 16 * slen;
			else if (hm[i] == max && (tmp = i / 16 + i % 16 * slen) < r.qe) r.qe = tmp;
		if (b) ksw_ll_2nd(&r, q->max, n_b, b);
	}
	kfree(q->km, b);
	return r;
}
#endif

ksw_llrst_t ksw_ll_u8_core(void *q_, int tlen, const uint8_t *target, int _gapo, int _gape, int xtra)
{
	kswq_t *q = (kswq_t*)q_;
	int slen, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
	uint64_t *b;
	__m128i gapoe, gape, shift, *H0, *H1, *E, *Hmax;
	ksw_llrst_t r = { 0, -1, -1, -1, -1 };

#ifdef KSW_LL_AVX2
	if (q->Y) {
		int k, s = (q->slen + 1) >> 1;
		int8_t *t = (int8_t*)q->qp, *u = (int8_t*)(q->Y + 10 * s);
		if ((uint8_t)(_gapo + _gape) > (uint8_t)_gape)
			return ksw_ll_u8_avx2(q, tlen, target, _gapo, _gape, xtra);
		for (; t < (int8_t*)q->H0; u += s * 32) // otherwise make the 16-lane profile from the 32-lane one
			for (i = 0; i < q->slen; ++i)
				for (k = i; k < q->slen * 16; k += q->slen)
					*t++ = u[k % s * 32 + k / s];
		q->Y = 0; // q is 16-lane from now on
	}
#endif
#ifdef KSW_LL_NEON
	if (q->sprof) {
		uint8_t *t;
		if ((uint8_t)(_gapo + _gape) > (uint8_t)_gape)
			return ksw_ll_u8_neon(q, tlen, target, _gapo, _gape, xtra);
		for (t = (uint8_t*)q->qp; t < (uint8_t*)q->H0; ++t) *t += q->shift; // otherwise add the shift to the profile
		q->sprof = 0;
	}
#endif
	// initialization
	minsc = (xtra&KSW_LL_SUBO)? xtra&0xffff : 0x10000;
	endsc = (xtra&KSW_LL_STOP)? xtra&0xffff : 0x10000;
	m_b = n_b = 0; b = 0;
	gapoe = _mm_set1_epi8(_gapo + _gape);
	gape = _mm_set1_epi8(_gape);
	shift = _mm_set1_epi8(q->shift);
	H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
	slen = q->slen;
	memset(E,    0, slen * sizeof(__m128i));
	memset(H0,   0, slen * sizeof(__m128i));
	memset(Hmax, 0, slen * sizeof(__m128i));
	// the core loop
	for (i = 0; i < tlen; ++i) {
		int j, k, imax;
		__m128i e, h, t, f, max, mf, me, *S = q->qp + target[i] * slen; // s is the 1st score vector
		f = max = _mm_setzero_si128();
		h = _mm_load_si128(H0 + slen - 1); // h={2,5,8,11,14,17,-1,-1} in the above example
		h = _mm_slli_si128(h, 1); // h=H(i-1,-1); << instead of >> because x64 is little-endian
		for (j = 0; LIKELY(j < slen); ++j) {
			/* SW cells are computed in the following order:
			 *   H(i,j)   = max{H(i-1,j-1)+S(i,j), E(i,j), F(i,j)}
			 *   E(i+1,j) = max{H(i,j)-q, E(i,j)-r}
			 *   F(i,j+1) = max{H(i,j)-q, F(i,j)-r}
			 */
			// compute H'(i,j); note that at the beginning, h=H'(i-1,j-1)
			h = _mm_adds_epu8(h, _mm_load_si128(S + j));
			h = _mm_subs_epu8(h, shift); // h=M=H'(i-1,j-1)+S(i,j)
			e = _mm_load_si128(E + j); // e=E'(i,j)
#if defined(__ARM_NEON)
			// reassociate the gap recurrence: as the gap open o>=0, the e/f term of
			// H'-q is dominated by E'-r/F'-r, so E' reads max(M,F) and F' reads
			// max(M,E) in place of the reduced H'(i,j). this shortens the loop-carried
			// f chain; arm64 only -- on x86 there is spare max throughput and it regresses.
			me = _mm_max_epu8(h, e); // me=max(M,E)
			mf = _mm_max_epu8(h, f); // mf=max(M,F)
			h = _mm_max_epu8(me, f); // h=H'(i,j)
#else
			me = mf = h = _mm_max_epu8(_mm_max_epu8(h, e), f); // h=H'(i,j)
#endif
			max = _mm_max_epu8(max, h); // set max
			_mm_store_si128(H1 + j, h); // save to H'(i,j)
			// now compute E'(i+1,j)
			e = _mm_subs_epu8(e, gape); // e=E'(i,j) - e_del
			t = _mm_subs_epu8(mf, gapoe); // max(M,F) - o_del - e_del
			e = _mm_max_epu8(e, t); // e=E'(i+1,j)
			_mm_store_si128(E + j, e); // save to E'(i+1,j)
			// now compute F'(i,j+1)
			f = _mm_subs_epu8(f, gape);
			t = _mm_subs_epu8(me, gapoe); // max(M,E) - o_ins - e_ins
			f = _mm_max_epu8(f, t);
			// get H'(i-1,j) and prepare for the next j
			h = _mm_load_si128(H0 + j); // h=H'(i-1,j)
		}
		// NB: we do not need to set E(i,j) as we disallow adjecent insertion and then deletion
		for (k = 0; LIKELY(k < 16); ++k) { // this block mimics SWPS3; NB: H(i,j) updated in the lazy-F loop cannot exceed max
			f = _mm_slli_si128(f, 1);
			for (j = 0; LIKELY(j < slen); ++j) {
				h = _mm_load_si128(H1 + j);
				h = _mm_max_epu8(h, f); // h=H'(i,j)
				_mm_store_si128(H1 + j, h);
				h = _mm_subs_epu8(h, gapoe);
				f = _mm_subs_epu8(f, gape);
				if (UNLIKELY(ksw_le_u8(f, h))) goto end_loop_u8;
			}
		}
end_loop_u8:
		imax = ksw_max_u8(max); // imax is the maximum number in max
		if (imax >= minsc) { // write the b array; this condition adds branching unfornately
			if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) { // then append
				if (n_b == m_b) Kgrow(q->km, uint64_t, b, n_b, m_b);
				b[n_b++] = (uint64_t)imax<<32 | i;
			} else if ((int)(b[n_b-1]>>32) < imax) b[n_b-1] = (uint64_t)imax<<32 | i; // modify the last
		}
		if (imax > gmax) {
			gmax = imax; te = i; // te is the end position on the target
			for (j = 0; LIKELY(j < slen); ++j) // keep the H1 vector
				_mm_store_si128(Hmax + j, _mm_load_si128(H1 + j));
			if (gmax + q->shift >= 255 || gmax >= endsc) break;
		}
		S = H1; H1 = H0; H0 = S; // swap H0 and H1
	}
	r.score = gmax + q->shift < 255? gmax : 255;
	r.te = te;
	if (r.score != 255) { // get a->qe, the end of query match; find the 2nd best score
		int max = -1, tmp, low, high, qlen = slen * 16;
		uint8_t *t = (uint8_t*)Hmax;
		for (i = 0; i < qlen; ++i, ++t)
			if ((int)*t > max) max = *t, r.qe = i / 16 + i % 16 * slen;
			else if ((int)*t == max && (tmp = i / 16 + i % 16 * slen) < r.qe) r.qe = tmp; 
		if (b) {
			i = (r.score + q->max - 1) / q->max;
			low = te - i; high = te + i;
			for (i = 0; i < n_b; ++i) {
				int e = (int32_t)b[i];
				if ((e < low || e > high) && (int)(b[i]>>32) > r.score2)
					r.score2 = b[i]>>32, r.te2 = e;
			}
		}
	}
	kfree(q->km, b);
	return r;
}

static inline int ksw_le_epi16(__m128i a, __m128i b)
{
#if defined(__ARM_NEON)
	return vmaxvq_u16(vcgtq_s16(vreinterpretq_s16_u8(a), vreinterpretq_s16_u8(b))) == 0;
#elif defined(__SSE2__)
	return _mm_movemask_epi8(_mm_cmpgt_epi16(a, b)) == 0;
#endif
}

static inline int ksw_max_i16(__m128i x)
{
#if defined(__ARM_NEON)
	return vmaxvq_s16(vreinterpretq_s16_u8(x));
#elif defined(__SSE2__)
	x = _mm_max_epi16(x, _mm_srli_si128(x, 8));
	x = _mm_max_epi16(x, _mm_srli_si128(x, 4));
	x = _mm_max_epi16(x, _mm_srli_si128(x, 2));
	return _mm_extract_epi16(x, 0);
#endif
}

#ifdef KSW_LL_NEON
// ksw_ll_i16_core() for arm64; only used if (uint16_t)(gapo+gape) > (uint16_t)gape. See ksw_ll_u8_neon()
static ksw_llrst_t ksw_ll_i16_neon(kswq_t *q, int tlen, const uint8_t *target, int _gapo, int _gape, int xtra)
{
	int slen = q->slen, i, j, k, m_b = 0, n_b = 0, gmax = 0, minsc, endsc, pending = 0;
	uint64_t *b = 0;
	__m128i gapoe, gape, gape2, *H0, *H1, *E, *Hmax;
	const int16_t *hm;
	ksw_llrst_t r = { 0, -1, -1, -1, -1 };

	KSW_LL_ENTER(2);
	minsc = (xtra&KSW_LL_SUBO)? xtra&0xffff : 0x10000;
	endsc = (xtra&KSW_LL_STOP)? xtra&0xffff : 0x10000;
	gapoe = _mm_set1_epi16(_gapo + _gape);
	gape = _mm_set1_epi16(_gape);
	gape2 = vreinterpretq_u8_u16(vqaddq_u16(vreinterpretq_u16_u8(gape), vreinterpretq_u16_u8(gape)));
	H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
	memset(E,    0, slen * sizeof(__m128i));
	memset(H0,   0, slen * sizeof(__m128i));
	memset(Hmax, 0, slen * sizeof(__m128i));
	for (i = 0; i < tlen; ++i) {
		__m128i h, e, me, t, f, max, *S = q->qp + target[i] * slen;
		int imax;
		f = max = _mm_setzero_si128();
		h = _mm_slli_si128(H0[slen-1], 2);
		for (j = 0; LIKELY(j + 1 < slen); j += 2) {
			__m128i e1, f1, h1, t0;
			e = E[j], e1 = E[j+1]; // e=E'(i,j), e1=E'(i,j+1)
			h = _mm_adds_epi16(h, S[j]); // h=M(i,j)
			h1 = _mm_adds_epi16(H0[j], S[j+1]); // h1=M(i,j+1)
			me = _mm_max_epi16(h, e); // me=max(M,E)
			h = _mm_max_epi16(me, f); // h=H'(i,j)
			max = _mm_max_epi16(max, me);
			t0 = _mm_subs_epu16(me, gapoe);
			f1 = _mm_max_epi16(_mm_subs_epu16(f, gape), t0); // f1=F'(i,j+1)
			me = _mm_max_epi16(h1, e1); // the same for j+1
			h1 = _mm_max_epi16(me, f1); // h1=H'(i,j+1)
			max = _mm_max_epi16(max, me);
			t = _mm_max_epi16(_mm_subs_epu16(me, gapoe), _mm_subs_epu16(t0, gape));
			f = _mm_max_epi16(_mm_subs_epu16(f, gape2), t); // f=F'(i,j+2)
			e = _mm_max_epi16(_mm_subs_epu16(e, gape), _mm_subs_epu16(h, gapoe)); // e=E'(i+1,j)
			e1 = _mm_max_epi16(_mm_subs_epu16(e1, gape), _mm_subs_epu16(h1, gapoe)); // e1=E'(i+1,j+1)
			t = H0[j+1]; // H'(i-1,j+1)
			H1[j] = h, H1[j+1] = h1;
			E[j] = e, E[j+1] = e1;
			h = t;
		}
		if (j < slen) { // the last segment when slen is odd
			h = _mm_adds_epi16(h, S[j]);
			e = E[j];
			me = _mm_max_epi16(h, e);
			h = _mm_max_epi16(me, f);
			max = _mm_max_epi16(max, me);
			H1[j] = h;
			E[j] = _mm_max_epi16(_mm_subs_epu16(e, gape), _mm_subs_epu16(h, gapoe));
			f = _mm_max_epi16(_mm_subs_epu16(f, gape), _mm_subs_epu16(me, gapoe));
		}
		if (ksw_none(vtstq_u8(f, f))) goto end_loop_neon16;
		for (k = 0; LIKELY(k < 16); ++k) {
			f = _mm_slli_si128(f, 2);
			for (j = 0; LIKELY(j < slen); ++j) {
				h = H1[j];
				H1[j] = _mm_max_epi16(h, f);
				f = _mm_subs_epu16(f, gape);
				if (UNLIKELY(ksw_none(_mm_cmpgt_epi16(f, _mm_subs_epu16(h, gapoe))))) goto end_loop_neon16;
			}
		}
end_loop_neon16:
		imax = ksw_max_i16(max);
		if (imax >= minsc) b = ksw_ll_add_row(q->km, b, &n_b, &m_b, imax, i);
		if (imax > gmax) {
			gmax = imax; r.te = i;
			pending = 1;
			if (gmax >= endsc) { H0 = H1; break; }
		} else if (pending) {
			memcpy(Hmax, H0, slen * sizeof(__m128i));
			pending = 0;
		}
		S = H1; H1 = H0; H0 = S;
	}
	if (pending) memcpy(Hmax, H0, slen * sizeof(__m128i));
	r.score = gmax;
	{
		int max = -1, tmp;
		for (i = 0, hm = (int16_t*)Hmax; i < slen * 8; ++i) // as in ksw_ll_i16_core()
			if (hm[i] > max) max = hm[i], r.qe = i / 8 + i % 8 * slen;
			else if (hm[i] == max && (tmp = i / 8 + i % 8 * slen) < r.qe) r.qe = tmp;
		if (b) ksw_ll_2nd(&r, q->max, n_b, b);
	}
	kfree(q->km, b);
	return r;
}
#endif

ksw_llrst_t ksw_ll_i16_core(void *q_, int tlen, const uint8_t *target, int _gapo, int _gape, int xtra)
{
	kswq_t *q = (kswq_t*)q_;
	int slen, i, m_b, n_b, te = -1, gmax = 0, minsc, endsc;
	uint64_t *b;
	__m128i gapoe, gape, *H0, *H1, *E, *Hmax;
	ksw_llrst_t r = { 0, -1, -1, -1, -1 };

#ifdef KSW_LL_NEON
	if ((uint16_t)(_gapo + _gape) > (uint16_t)_gape)
		return ksw_ll_i16_neon(q, tlen, target, _gapo, _gape, xtra);
#endif
	// initialization
	minsc = (xtra&KSW_LL_SUBO)? xtra&0xffff : 0x10000;
	endsc = (xtra&KSW_LL_STOP)? xtra&0xffff : 0x10000;
	m_b = n_b = 0; b = 0;
	gapoe = _mm_set1_epi16(_gapo + _gape);
	gape = _mm_set1_epi16(_gape);
	H0 = q->H0; H1 = q->H1; E = q->E; Hmax = q->Hmax;
	slen = q->slen;
	memset(E,    0, slen * sizeof(__m128i));
	memset(H0,   0, slen * sizeof(__m128i));
	memset(Hmax, 0, slen * sizeof(__m128i));
	// the core loop
	for (i = 0; i < tlen; ++i) {
		int j, k, imax;
		__m128i e, t, h, f, max, mf, me, *S = q->qp + target[i] * slen; // s is the 1st score vector
		f = max = _mm_setzero_si128();
		h = _mm_load_si128(H0 + slen - 1); // h={2,5,8,11,14,17,-1,-1} in the above example
		h = _mm_slli_si128(h, 2);
		for (j = 0; LIKELY(j < slen); ++j) {
			h = _mm_adds_epi16(h, _mm_load_si128(S++)); // h=M (match score)
			e = _mm_load_si128(E + j);
#if defined(__ARM_NEON)
			me = _mm_max_epi16(h, e); // me=max(M,E)
			mf = _mm_max_epi16(h, f); // mf=max(M,F); reassociated, see ksw_ll_u8_core
			h = _mm_max_epi16(me, f); // h=H'(i,j)
#else
			me = mf = h = _mm_max_epi16(_mm_max_epi16(h, e), f); // h=H'(i,j)
#endif
			max = _mm_max_epi16(max, h);
			_mm_store_si128(H1 + j, h);
			e = _mm_subs_epu16(e, gape);
			t = _mm_subs_epu16(mf, gapoe); // max(M,F) - gapoe
			e = _mm_max_epi16(e, t);
			_mm_store_si128(E + j, e);
			f = _mm_subs_epu16(f, gape);
			t = _mm_subs_epu16(me, gapoe); // max(M,E) - gapoe
			f = _mm_max_epi16(f, t);
			h = _mm_load_si128(H0 + j);
		}
		for (k = 0; LIKELY(k < 16); ++k) {
			f = _mm_slli_si128(f, 2);
			for (j = 0; LIKELY(j < slen); ++j) {
				h = _mm_load_si128(H1 + j);
				h = _mm_max_epi16(h, f);
				_mm_store_si128(H1 + j, h);
				h = _mm_subs_epu16(h, gapoe);
				f = _mm_subs_epu16(f, gape);
				if (UNLIKELY(ksw_le_epi16(f, h))) goto end_loop_i16;
			}
		}
end_loop_i16:
		imax = ksw_max_i16(max);
		if (imax >= minsc) {
			if (n_b == 0 || (int32_t)b[n_b-1] + 1 != i) {
				if (n_b == m_b) Kgrow(q->km, uint64_t, b, n_b, m_b);
				b[n_b++] = (uint64_t)imax<<32 | i;
			} else if ((int)(b[n_b-1]>>32) < imax) b[n_b-1] = (uint64_t)imax<<32 | i; // modify the last
		}
		if (imax > gmax) {
			gmax = imax; te = i;
			for (j = 0; LIKELY(j < slen); ++j)
				_mm_store_si128(Hmax + j, _mm_load_si128(H1 + j));
			if (gmax >= endsc) break;
		}
		S = H1; H1 = H0; H0 = S;
	}
	r.score = gmax; r.te = te;
	{
		int max = -1, tmp, low, high, qlen = slen * 8;
		uint16_t *t = (uint16_t*)Hmax;
		for (i = 0, r.qe = -1; i < qlen; ++i, ++t)
			if ((int)*t > max) max = *t, r.qe = i / 8 + i % 8 * slen;
			else if ((int)*t == max && (tmp = i / 8 + i % 8 * slen) < r.qe) r.qe = tmp;
		if (b) {
			i = (r.score + q->max - 1) / q->max;
			low = te - i; high = te + i;
			for (i = 0; i < n_b; ++i) {
				int e = (int32_t)b[i];
				if ((e < low || e > high) && (int)(b[i]>>32) > r.score2)
					r.score2 = b[i]>>32, r.te2 = e;
			}
		}
	}
	kfree(q->km, b);
	return r;
}

int ksw_ll_i16(void *q_, int tlen, const uint8_t *target, int _gapo, int _gape, int *qe, int *te)
{
	ksw_llrst_t r;
	r = ksw_ll_i16_core(q_, tlen, target, _gapo, _gape, 0);
	*qe = r.qe, *te = r.te;
	return r.score;
}
