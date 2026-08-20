#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <assert.h>
#include <stdint.h>
#ifdef LIBSAIS_OPENMP
#include <omp.h>
#endif
#include "kommon.h"
#include "kalloc.h"
#include "bwt.h"
#include "l2bit.h"

/********************
 * Basic operations *
 ********************/

mb_bwt_t *mb_bwt_init(void)
{
	mb_bwt_t *bwt;
	bwt = kom_calloc(mb_bwt_t, 1);
	bwt->sa_bit = (uint32_t)-1;
	return bwt;
}

void mb_bwt_destroy(mb_bwt_t *bwt)
{
	if (bwt == 0) return;
	free(bwt->pre); // pre is always heap-allocated (by mb_bwt_cache)
	if (bwt->mmap) kom_munmap(bwt->mmap, bwt->mmap_len); // data/sa point into the mapped file
	else { free(bwt->sa); free(bwt->data); }
	free(bwt);
}

/******************
 * Encode raw BWT *
 ******************/

#define raw_B00(b, k) ((b)[(k)>>4]>>((~(k)&0xf)<<1)&3)

#define BWT_CNT_SHIFT 56
#define BWT_CNT_MASK ((1ULL<<BWT_CNT_SHIFT) - 1)

static uint64_t mb_bwt_data_len(uint64_t len)
{
	uint64_t bwt_len, occ_len;
	bwt_len = (len + 127) / 128 * 4;
	occ_len = ((len + 127) / 128 + 1) * 4; // +1 for the final counts
	return bwt_len + occ_len;
}

/* Upper bound on a trusted-file seq_len (== 2*l_pac for the fwd+RC concatenation).
 * 2^48 bases is ~7 orders of magnitude beyond any real genome, so a value above
 * it is a corrupt/hostile .mbw header. Rejecting it before mb_bwt_data_len keeps
 * the (len+127)/128*4 arithmetic from overflowing into a too-small data_len
 * (which would under-allocate bwt->data while seq_len stays huge -> OOB reads).
 * A file that large could never exist, so the read/mmap-length checks reject it
 * anyway; this just makes the rejection explicit and overflow-safe. */
#define MB_BWT_MAX_SEQ_LEN (1ULL << 48)

/* BWT layout. Each block consists of u64[4]+u32[8], 64 bytes in total. The
 * lower 56 bits of each u64[4] (see BWT_CNT_SHIFT) store the accumulative
 * count of A/C/G/T bases. The higher 8 bits store the count of A/C/G/T in the
 * next 64nt. u32[8] keeps a BWT substring of 128nt in length. Because it
 * follows little endian, it can also be considered as u64[4] etc.
 */
mb_bwt_t *mb_bwt_init_from_raw(int is_byte, const void *raw_, uint64_t len, uint64_t primary)
{
	uint64_t c[4], x[4], i, k, *last_c = 0;
	mb_bwt_t *bwt;
	const uint32_t *raw32 = is_byte? 0 : (const uint32_t*)raw_;
	const uint8_t *raw8 = is_byte? (const uint8_t*)raw_ : 0;

	bwt = mb_bwt_init();
	bwt->primary = primary;
	bwt->seq_len = len;
	bwt->data_len = mb_bwt_data_len(len);
	bwt->data = kom_calloc(uint64_t, bwt->data_len);
	if (len == 0) return bwt; // nothing to encode; avoid the last-block overflow

	memset(c, 0, 32);
	for (i = k = 0; i < len; ++i) {
		uint8_t j, a = is_byte? raw8[i]&3 : raw_B00(raw32, i);
		if ((i & 0x7f) == 0) { // hard coded: each block encodes 128bp
			if (i > 0) {
				memcpy(&bwt->data[k], x, 32);
				k += 4;
			}
			last_c = &bwt->data[k];
			memcpy(&bwt->data[k], c, 32);
			k += 4;
			memset(x, 0, 32);
		} else if ((i & 0x3f) == 0 && last_c) {
			for (j = 0; j < 4; ++j)
				last_c[j] |= (c[j] - last_c[j]) << BWT_CNT_SHIFT;
		}
		++c[a];
		x[(i&0x7f)>>5] |= (uint64_t)a << ((i&0x1f)<<1); // little endian
	}
	// the last block
	memcpy(&bwt->data[k], x, 32);
	k += 4;
	memcpy(&bwt->data[k], c, 32);
	k += 4;
	assert(k == bwt->data_len);
	for (i = 0, bwt->L2[0] = 0; i < 4; ++i)
		bwt->L2[i+1] = bwt->L2[i] + c[i];
	assert(bwt->L2[4] == len);
	return bwt;
}

// Build the rank dict from a byte-packed inverted SA (one BWT char per byte,
// lower 2 bits used). The single k where a[k]==0 is the implicit $
// ('primary') and is skipped here. Distinct from mb_bwt_init_from_raw above
// (which packs 4 chars/byte for the GPL bwtgen path) to keep its hot loop
// branch-free.
//
// Parallel via a 3-phase scan: each thread packs its blocks' BWT bits and a
// local count starting from zero; serial prefix-sum yields per-thread start
// offsets; each thread then adds its start offset to the lower 56 bits of
// every block-count word it owns. The byte-64 delta in the upper 8 bits is
// invariant under that shift, so phase 3 leaves it alone.
mb_bwt_t *mb_bwt_init_from_inverted_sa(const uint8_t *a, int64_t len, int64_t primary, int n_thread)
{
	mb_bwt_t *bwt;
	int64_t total_blocks = (len + 127) / 128;
	uint64_t *delta_c, *start_c;
	int nt, n_used;

	bwt = mb_bwt_init();
	bwt->primary = primary;
	bwt->seq_len = len;
	bwt->data_len = mb_bwt_data_len(len);
	bwt->data = kom_malloc(uint64_t, bwt->data_len);

#ifdef LIBSAIS_OPENMP
	nt = n_thread > 0? n_thread : omp_get_max_threads(); // libsais_omp's rule for a non-positive count
	if (nt <= 0) nt = 1;
#else
	nt = 1;
#endif
	n_used = nt; // real thread count; corrected to omp_get_num_threads() inside the region
	delta_c = kom_malloc(uint64_t, (size_t)nt * 4);
	start_c = kom_calloc(uint64_t, (size_t)(nt + 1) * 4); // start_c[0..3] must be zero for the prefix-scan base

#ifdef LIBSAIS_OPENMP
	#pragma omp parallel num_threads(nt)
#endif
	{
#ifdef LIBSAIS_OPENMP
		int tid = omp_get_thread_num();
		int actual_nt = omp_get_num_threads();
#else
		int tid = 0, actual_nt = 1;
#endif
		int64_t blocks_per_t = (total_blocks + actual_nt - 1) / actual_nt;
		int64_t b_first = (int64_t)tid * blocks_per_t;
		int64_t b_last  = b_first + blocks_per_t;
		if (b_first > total_blocks) b_first = total_blocks;
		if (b_last  > total_blocks) b_last  = total_blocks;
		int64_t out_start = b_first * 128;
		int64_t out_end   = b_last  * 128;
		if (out_end > len) out_end = len;
		uint64_t local_c[4] = {0,0,0,0};
		uint64_t local_x[4] = {0,0,0,0};
		uint64_t *block_count_ptr = 0;
		int64_t k_data = b_first * 8;

		for (int64_t out = out_start; out < out_end; ++out) {
			int64_t in = out + (out >= primary);
			uint8_t b = a[in] & 3;
			int pos = (int)(out & 0x7f);
			if (pos == 0) {
				if (out > out_start) memcpy(&bwt->data[k_data], local_x, 32), k_data += 4;
				block_count_ptr = &bwt->data[k_data];
				memcpy(&bwt->data[k_data], local_c, 32), k_data += 4;
				memset(local_x, 0, 32);
			} else if (pos == 64) {
				for (int j = 0; j < 4; ++j)
					block_count_ptr[j] |= (local_c[j] - block_count_ptr[j]) << BWT_CNT_SHIFT;
			}
			++local_c[b];
			local_x[pos >> 5] |= (uint64_t)b << ((pos & 0x1f) << 1);
		}

		if (b_last > b_first) memcpy(&bwt->data[k_data], local_x, 32), k_data += 4;
		assert(k_data == b_last * 8);
		for (int j = 0; j < 4; ++j) delta_c[(size_t)tid * 4 + j] = local_c[j];

#ifdef LIBSAIS_OPENMP
		#pragma omp barrier
		#pragma omp single
#endif
		{ // OpenMP may give fewer threads than requested; record the real count
			n_used = actual_nt;
			for (int t = 0; t < actual_nt; ++t)
				for (int j = 0; j < 4; ++j)
					start_c[(size_t)(t+1) * 4 + j] = start_c[(size_t)t * 4 + j] + delta_c[(size_t)t * 4 + j];
		}

		uint64_t add[4] = {
			start_c[(size_t)tid * 4 + 0], start_c[(size_t)tid * 4 + 1],
			start_c[(size_t)tid * 4 + 2], start_c[(size_t)tid * 4 + 3]
		};
		for (int64_t b = b_first; b < b_last; ++b) {
			uint64_t *p = &bwt->data[b * 8];
			for (int j = 0; j < 4; ++j) {
				uint64_t low = p[j] & BWT_CNT_MASK, high = p[j] & ~BWT_CNT_MASK;
				p[j] = ((low + add[j]) & BWT_CNT_MASK) | high;
			}
		}
	}

	memcpy(&bwt->data[total_blocks * 8], &start_c[(size_t)n_used * 4], 32);
	bwt->L2[0] = 0;
	for (int j = 0; j < 4; ++j)
		bwt->L2[j+1] = bwt->L2[j] + start_c[(size_t)n_used * 4 + j];
	assert(bwt->L2[4] == (uint64_t)len);
	assert((uint64_t)(total_blocks * 8 + 4) == bwt->data_len);

	free(delta_c);
	free(start_c);
	return bwt;
}

/********
 * Rank *
 ********/

#define bwt_block(b, k) ((b)->data + ((k)>>7<<3))

// retrieve a character from the $-removed BWT string. Note that mb_bwt_t::data is
// not exactly the BWT string and therefore this macro is called bwt_B0 instead of bwt_B
#define bwt_B0(b, k) ((b)->data[((k)>>7<<3) + 4 + (((k)&127)>>5)] >> (((k)&31)<<1) & 3)

static inline __attribute__((always_inline)) void mb_bwt_block_prefetch(const mb_bwt_t *bwt, uint64_t k)
{
	if (k > 0) __builtin_prefetch(bwt_block(bwt, k - 1 - (k - 1 >= bwt->primary)));
}

static inline int rank_aux1(uint64_t y, uint8_t c)
{
	// reduce nucleotide counting to bits counting
	y = ((c&2)? y : ~y) >> 1 & ((c&1)? y : ~y) & 0x5555555555555555ull;
	// count the number of 1s in y
	#if 0
	y = (y & 0x3333333333333333ull) + (y >> 2 & 0x3333333333333333ull);
	return ((y + (y >> 4)) & 0xf0f0f0f0f0f0f0full) * 0x101010101010101ull >> 56;
	#else
	return __builtin_popcountll(y);
	#endif
}

uint64_t mb_bwt_rank11(const mb_bwt_t *bwt, uint64_t k, uint8_t c)
{
	const uint64_t *p, *end;
	uint64_t n, mask;
	if (k == 0) return 0;
	if (k == bwt->seq_len + 1) return bwt->L2[c+1] - bwt->L2[c];
	--k;
	k -= (k >= bwt->primary); // because $ is not in bwt
	mask = (k&0x7f) >= 64? (1ULL << (64 - BWT_CNT_SHIFT)) - 1 : 0;
	p = bwt_block(bwt, k);
	n = (p[c] & BWT_CNT_MASK) + ((p[c] >> BWT_CNT_SHIFT) & mask);
	p += 4; // p points to 2-bit encoded BWT
	end = p + ((k&0x7f) >> 5);
	p += (k&0x7f) >= 64? 2 : 0;
//	for (; p < end; ++p) n += rank_aux1(*p, c); // we go through this loop 0 or 1 time
	if (p < end) n += rank_aux1(*p, c), ++p;
	n += rank_aux1(*p << ((~k&0x1f) << 1), c);
	if (c == 0) n -= ~k&0x1f; // "A" may be overcounted due to the shift above; this line corrects that
	return n;
}

static inline const uint64_t *seek_block(const mb_bwt_t *bwt, uint64_t k, uint64_t cnt[4])
{
	const uint64_t *p = bwt_block(bwt, k);
	uint64_t mask = (k&0x7f) >= 64? (1ULL << (64 - BWT_CNT_SHIFT)) - 1 : 0;
	cnt[0] = (p[0] & BWT_CNT_MASK) + ((p[0] >> BWT_CNT_SHIFT) & mask);
	cnt[1] = (p[1] & BWT_CNT_MASK) + ((p[1] >> BWT_CNT_SHIFT) & mask);
	cnt[2] = (p[2] & BWT_CNT_MASK) + ((p[2] >> BWT_CNT_SHIFT) & mask);
	cnt[3] = (p[3] & BWT_CNT_MASK) + ((p[3] >> BWT_CNT_SHIFT) & mask);
	return p + 4;
}

// cnt[c] = occurrences of c in the $-removed BWT string up to and including position k; valid only when k < seq_len
static inline void rank_half(const mb_bwt_t *bwt, uint64_t k, uint64_t cnt[4])
{
	const uint64_t *q = seek_block(bwt, k, cnt) + (k>>5&2);
	uint64_t m = 0x5555555555555555ull, sh = (~k&0x1f) << 1, x, y, lo, hi;
	int n1, n2, n3;
	x = k&0x20? q[0] : q[0] << sh; // positions after k shifted out; A (=0) shifted in
	y = k&0x20? q[1] << sh : 0;
	lo = (x & m) | (y << 1 & ~m); // low bit of each base (C or T): x on even bits, y on odd
	hi = (x >> 1 & m) | (y & ~m); // high bit (G or T)
	n3 = __builtin_popcountll(lo & hi);
	n1 = __builtin_popcountll(lo) - n3, n2 = __builtin_popcountll(hi) - n3;
	cnt[0] += (k&0x3f) + 1 - n1 - n2 - n3;
	cnt[1] += n1, cnt[2] += n2, cnt[3] += n3;
}

// cntl[] for l1 < k1 or l1 >= seq_len, where rank_half(l1) gives a different answer: counts up to
// the start of k1's 64-base half, plus one per base from there through e = (max(k1,l1)&~15) | (l1&15).
// Only forward-only BWTs (genbwt -1) and "minibwa bench -b 2a" give such intervals; this keeps
// their output byte-identical to earlier versions.
static __attribute__((noinline, cold))
void rank_l_from_k_half(const mb_bwt_t *bwt, uint64_t k1, uint64_t l1, uint64_t cntl[4])
{
	uint64_t i, e = (k1 > l1? k1 : l1) >> 4 << 4 | (l1&0xf);
	seek_block(bwt, k1, cntl);
	for (i = k1>>6<<6; i <= e; ++i) ++cntl[bwt_B0(bwt, i)];
}

void mb_bwt_rank1a(const mb_bwt_t *bwt, uint64_t k, uint64_t cnt[4])
{
	if (k == 0) {
		memset(cnt, 0, 4 * sizeof(uint64_t));
		return;
	}
	--k;
	k -= (k >= bwt->primary); // because $ is not in bwt
	rank_half(bwt, k, cnt);
}

void mb_bwt_rank2a(const mb_bwt_t *bwt, uint64_t k, uint64_t l, uint64_t cntk[4], uint64_t cntl[4])
{
	uint64_t k1 = k - 1, l1 = l - 1;
	k1 -= (k1 >= bwt->primary);
	l1 -= (l1 >= bwt->primary);
	mb_bwt_block_prefetch(bwt, k);
	if (k1>>7 != l1>>7 || k == 0 || l == 0) {
		mb_bwt_block_prefetch(bwt, l);
		mb_bwt_rank1a(bwt, k, cntk);
		mb_bwt_rank1a(bwt, l, cntl);
	} else if (l - k == 1) { // we can use a simpler procedure
		uint64_t z = k - (k > bwt->primary);
		mb_bwt_rank1a(bwt, k, cntk);
		memcpy(cntl, cntk, 4 * sizeof(uint64_t));
		++cntl[bwt_B0(bwt, z)];
	} else {
		rank_half(bwt, k1, cntk);
		if (l1 < k1 || l1 >= bwt->seq_len)
			rank_l_from_k_half(bwt, k1, l1, cntl);
		else rank_half(bwt, l1, cntl);
	}
}

/*********************
 * Bidirectional BWT *
 *********************/

void mb_bwt_extend(const mb_bwt_t *bwt, const mb_sai_t *ik, mb_sai_t ok[4], int is_back)
{
	uint64_t tk[4], tl[4];
	int i;
	mb_bwt_rank2a(bwt, ik->x[!is_back], ik->x[!is_back] + ik->size, tk, tl);
	for (i = 0; i != 4; ++i) {
		ok[i].x[!is_back] = bwt->L2[i] + 1 + tk[i]; // +1 for the missing sentinel
		ok[i].size = (tl[i] -= tk[i]);
	}
	ok[3].x[is_back] = ik->x[is_back] + (ik->x[!is_back] <= bwt->primary && ik->x[!is_back] + ik->size > bwt->primary);
	ok[2].x[is_back] = ok[3].x[is_back] + tl[3];
	ok[1].x[is_back] = ok[2].x[is_back] + tl[2];
	ok[0].x[is_back] = ok[1].x[is_back] + tl[1];
}

// the count of c (*n) and of the symbols above c (*u) up to k in the BWT; branch-free, as both c and k are unpredictable
static inline __attribute__((always_inline)) void se_rank1(const mb_bwt_t *bwt, uint64_t k, int c, uint64_t *n, uint64_t *u)
{
	const uint64_t *p = bwt_block(bwt, k), *q = p + 4 + (k>>5&2), m = 0x5555555555555555ull;
	uint64_t mask = -(k>>6&1) & ((1ULL << (64 - BWT_CNT_SHIFT)) - 1), w = -(k>>5&1); // w: all ones if k is in the second word of its half
	uint64_t sh = (~k&0x1f) << 1, x, y, lo, hi, n1, n2, n3, c0, c1, c2, c3;
	uint64_t e0 = -(uint64_t)(c == 0), e1 = -(uint64_t)(c == 1), e2 = -(uint64_t)(c == 2), e3 = -(uint64_t)(c == 3);
	x = q[0] << (sh & ~w), y = q[1] << sh & w; // as in rank_half()
	lo = (x & m) | (y << 1 & ~m);
	hi = (x >> 1 & m) | (y & ~m);
	n3 = __builtin_popcountll(lo & hi);
	n1 = __builtin_popcountll(lo) - n3, n2 = __builtin_popcountll(hi) - n3;
	c0 = (p[0] & BWT_CNT_MASK) + (p[0] >> BWT_CNT_SHIFT & mask) + ((k&0x3f) + 1 - n1 - n2 - n3);
	c1 = (p[1] & BWT_CNT_MASK) + (p[1] >> BWT_CNT_SHIFT & mask) + n1;
	c2 = (p[2] & BWT_CNT_MASK) + (p[2] >> BWT_CNT_SHIFT & mask) + n2;
	c3 = (p[3] & BWT_CNT_MASK) + (p[3] >> BWT_CNT_SHIFT & mask) + n3;
	*n = (c0 & e0) | (c1 & e1) | (c2 & e2) | (c3 & e3);
	*u = (c3 & ~e3) + (c2 & (e0 | e1)) + (c1 & e0);
}

// mb_bwt_extend() for symbol c only; p is unchanged if the result occurs fewer than min_occ times
static inline __attribute__((always_inline)) int se_extend1(const mb_bwt_t *bwt, mb_sai_t *p, int c, int is_back, uint64_t min_occ)
{
	uint64_t k = p->x[!is_back], l = k + p->size, k1 = k - 1, l1 = l - 1, ck = 0, uk = 0, cl = 0, ul = 0;
	k1 -= (k1 >= bwt->primary);
	l1 -= (l1 >= bwt->primary);
	if (k > 0) se_rank1(bwt, k1, c, &ck, &uk);
	if (k1>>7 == l1>>7 && k > 0 && l - k == 1) { // the same three cases as in mb_bwt_rank2a()
		int b = bwt_B0(bwt, k - (k > bwt->primary));
		cl = ck + (b == c), ul = uk + (b > c);
	} else if (k1>>7 == l1>>7 && k > 0 && l > 0 && (l1 < k1 || l1 >= bwt->seq_len)) {
		uint64_t t[4];
		rank_l_from_k_half(bwt, k1, l1, t);
		cl = t[c], ul = (c < 3? t[3] : 0) + (c < 2? t[2] : 0) + (c < 1? t[1] : 0);
	} else if (l > 0) se_rank1(bwt, l1, c, &cl, &ul);
	if (cl - ck < min_occ) return 0;
	p->x[!is_back] = bwt->L2[c] + 1 + ck; // +1 for the missing sentinel
	p->x[is_back] += (k <= bwt->primary && l > bwt->primary) + (ul - uk);
	p->size = cl - ck;
	return 1;
}

// backward search from pos
static int64_t mb_bwt_back(const mb_bwt_t *f, const uint8_t *q, int64_t st, int64_t pos, int64_t min_occ, mb_sai_t *p)
{
	int64_t i = pos - 1;
	int use_pre = f->pre && pos - st >= f->pre_len;
	mb_sai_t ok[4];
	assert(q[pos] < 4); // the backward pass never involves N
	if (use_pre) { // then use precomputed k-mer index instead of base-by-base extension
		uint64_t z = 0, l = 0;
		for (i = pos; l < f->pre_len; --i, ++l) // get the k-mer
			z = z << 2 | q[i];                  // NB: this loop doesn't check N
		assert(z < 1<<f->pre_len*2);
		*p = f->pre[z];
	}
	if (!use_pre || p->size < min_occ) { // no k-mer loaded (even with min_occ==0) or its interval is too small: use the standard procedure
		mb_bwt_set_intv(f, q[pos], p);
		i = pos - 1;
	}
	for (; i >= st; --i) { // backward extension
		int c = q[i];
		if (c > 3) break;
		mb_bwt_extend(f, p, ok, 1);
		if (ok[c].size < min_occ) break;
		*p = ok[c];
	}
	return i;
}

// find super MEMs (SMEMs). See ropebwt3
int64_t mb_bwt_smem(const mb_bwt_t *f, uint32_t len, const uint8_t *q, int64_t x, int64_t min_len, int64_t min_occ, mb_sai_t *p)
{
	int64_t i, j, xn;
	mb_sai_t ik, ok[4];

	assert(len <= INT32_MAX); // this can be relaxed if we define a new struct for mem
	p->size = ik.size = 0;
	if (len - x < min_len) return len;
	for (i = x, xn = -1; i < x + min_len; ++i) // find the last N in [x,x+min_len)
		if (q[i] > 3) xn = i;
	if (xn >= 0) return xn + 1;
	i = mb_bwt_back(f, q, x, x + min_len - 1, min_occ, &ik);
	if (i >= x) return i + 1; // no MEM found
	for (j = x + min_len; j < len; ++j) { // forward extension
		int c = 3 - q[j];
		if (q[j] > 3) break;
		mb_bwt_extend(f, &ik, ok, 0);
		if (ok[c].size < min_occ) break;
		ik = ok[c];
	}
	*p = ik;
	p->info = (uint64_t)x<<32 | j;
	if (j == len) return len; // reaching end; no need to do another round
	i = q[j] > 3? j : mb_bwt_back(f, q, x + 1, j, min_occ, &ik);
	return i + 1;
}

/**************
 * Batch SMEM *
 **************/

typedef struct { // a simplified version of kdq
	int32_t front, count, cap;
	int32_t *a;
} tiny_queue_t;

static void tq_init(void *km, tiny_queue_t *q, int32_t n)
{
	q->cap = n;
	kom_roundup32(q->cap);
	q->a = Kcalloc(km, int32_t, q->cap);
	q->front = q->count = 0;
}

static inline void tq_push(tiny_queue_t *q, int32_t x)
{
	q->a[((q->count++) + q->front) & (q->cap - 1)] = x;
}

static inline int32_t tq_shift(tiny_queue_t *q)
{
	int32_t x;
	if (q->count == 0) return -1;
	x = q->a[q->front++];
	q->front &= q->cap - 1;
	--q->count;
	return x;
}

static inline void se_one_step_back(const mb_bwt_t *bwt, mb_smem_entry_t *s)
{
	int32_t c = s->q[s->i];
	assert(c < 4); // shouldn't happen
	if (!se_extend1(bwt, &s->p, c, 1, s->min_occ)) { // move back to stage1
		s->x = s->i + 1;
		s->stage = 1;
	} else { // stay in the two backward stages
		s->i--;
		mb_bwt_block_prefetch(bwt, s->p.x[0]); // prefetch for the next backward iteration
		mb_bwt_block_prefetch(bwt, s->p.x[0] + s->p.size);
	}
}

static inline uint64_t bwt_invPsi(const mb_bwt_t *bwt, uint64_t k);

static inline void bwt_prefetch_sa(const mb_bwt_t *bwt, uint64_t k)
{
	if ((k & ((1ULL<<bwt->sa_bit) - 1)) == 0) __builtin_prefetch(&bwt->sa[k >> bwt->sa_bit]);
	else mb_bwt_block_prefetch(bwt, k);
}

// go to the forward pass (stage 4); with pac, first walk a size-1 interval of the first pass to its text position (stages 7-8)
static inline void se_forward(const mb_bwt_t *bwt, const uint64_t *pac, mb_smem_entry_t *s)
{
	if (pac && s->p.size == 1 && s->min_occ == 1) {
		s->p.info = s->p.x[0], s->kmer = 0; // SA row and number of steps
		bwt_prefetch_sa(bwt, s->p.info);
		s->stage = 7;
	} else {
		mb_bwt_block_prefetch(bwt, s->p.x[1]);
		mb_bwt_block_prefetch(bwt, s->p.x[1] + s->p.size);
		s->stage = 4;
	}
}

// compare q[i..en) with the text from t; the text is pac followed by its reverse complement
static inline int32_t se_text_match(const uint64_t *pac, uint64_t len, const uint8_t *q, int32_t i, int32_t en, uint64_t t)
{
	for (; i < en && t < len; ++i, ++t) {
		int c = l2b_pac_get0(pac, t < len>>1? t : len - 1 - t);
		if (q[i] != (t < len>>1? c : 3 - c)) break;
	}
	return i;
}

static void se_start(void *km, tiny_queue_t *tq, mb_smem_entry_t *a, int32_t i)
{
	mb_smem_entry_t *s = &a[i];
	tq_push(tq, i);
	s->stage = 1;
	s->x = s->st;
	if (s->v->m < 64) { // preallocate to avoid frequent krealloc(), which can be slow
		s->v->m = 64;
		s->v->a = Krealloc(km, mb_sai_t, s->v->a, s->v->m);
	}
}

// with feed, slots start empty and feed() refills a slot when its entry finishes; see mb_smem_feed_f. pac: NULL or the forward strand of the text
void mb_bwt_smem_feed(void *km, const mb_bwt_t *bwt, const uint64_t *pac, int32_t n, mb_smem_entry_t *a, mb_smem_feed_f feed, void *data)
{
	int32_t i, n_idle = 0, *idle = 0;
	tiny_queue_t tq;

	// initialize
	tq_init(km, &tq, n);
	if (feed) idle = Kmalloc(km, int32_t, n);
	for (i = 0; i < n; ++i) {
		if (!feed || feed(data, &a[i], 0)) se_start(km, &tq, a, i);
		else idle[n_idle++] = i;
	}

	// core loop
	while (tq.count > 0) {
		int32_t idx;
		mb_smem_entry_t *s;

		idx = tq_shift(&tq);
		s = &a[idx];
		if (s->stage == 1) { // set interval for the first backward pass in smem; require ->x
			int32_t i, xn;
			if (s->en - s->x < s->min_len)
				goto end_entry; // IMPORTANT: this skips the tq_push() at the end of this long while loop
			for (i = s->x, xn = -1; i < s->x + s->min_len; ++i) // find the position of the last N
				if (s->q[i] > 3) xn = i;
			if (xn >= 0) { // skip N and stay in stage 1
				s->x = xn + 1;
			} else {
				s->i = s->x + s->min_len - 1;
				if (bwt->pre && s->min_len >= bwt->pre_len) { // get k-mer for prefetch
					for (i = 0, s->kmer = 0; i < bwt->pre_len; ++i, s->i--)
						s->kmer = s->kmer << 2 | s->q[s->i]; // backward pass shouldn't meet N
					__builtin_prefetch(&bwt->pre[s->kmer]);
					s->stage = 2;
				} else { // skip stage 2
					mb_bwt_set_intv(bwt, s->q[s->i--], &s->p);
					s->stage = 3;
				}
			}
		} else if (s->stage == 2 || s->stage == 5) { // k-mer lookup
			s->p = bwt->pre[s->kmer];
			if (s->p.size < s->min_occ) { // jumped too far with the k-mer cache; revert
				s->i += bwt->pre_len;
				mb_bwt_set_intv(bwt, s->q[s->i--], &s->p);
			}
			mb_bwt_block_prefetch(bwt, s->p.x[0]);
			mb_bwt_block_prefetch(bwt, s->p.x[0] + s->p.size);
			s->stage++;
		} else if (s->stage == 3) { // first backward pass; require ->{i,p}
			if (s->i < s->x) { // move to the next stage
				s->i = s->x + s->min_len;
				se_forward(bwt, pac, s);
			} else se_one_step_back(bwt, s);
		} else if (s->stage == 4) { // forward pass; require ->{i,p}
			if (s->i == s->en) {
				s->p.info = (uint64_t)s->x << 32 | s->i;
				Kgrow(km, mb_sai_t, s->v->a, s->v->n, s->v->m);
				s->v->a[s->v->n++] = s->p; // save the interval
				goto end_entry; // trigger termination as tq_push() at the end of the loop is skipped
			} else {
				int32_t i, c = 3 - (int32_t)s->q[s->i];
				uint64_t size = s->p.size;
				if (c >= 0 && !(s->p.x[1] & MB_SA_KNOWN) && se_extend1(bwt, &s->p, c, 0, s->min_occ)) { // stay in stage 4
					s->i++;
					se_forward(bwt, size > 1? pac : 0, s); // walk to the text only when the size drops to 1
				} else {
					s->p.info = (uint64_t)s->x << 32 | s->i;
					Kgrow(km, mb_sai_t, s->v->a, s->v->n, s->v->m);
					s->v->a[s->v->n++] = s->p; // save the interval
					if (c < 0) { // if N, skip it and move back to stage 1
						s->x = s->i + 1;
						s->stage = 1;
					} else if (bwt->pre && s->i - s->x - 1 >= bwt->pre_len) { // get k-mer
						for (i = 0, s->kmer = 0; i < bwt->pre_len; ++i, s->i--)
							s->kmer = s->kmer << 2 | s->q[s->i];
						__builtin_prefetch(&bwt->pre[s->kmer]);
						s->stage = 5;
					} else { // skip stage 5
						mb_bwt_set_intv(bwt, s->q[s->i--], &s->p);
						s->stage = 6;
					}
				}
			}
		} else if (s->stage == 6) { // second backward pass
			if (s->i < s->x + 1) {
				s->x = s->i + 1;
				s->stage = 1;
			} else se_one_step_back(bwt, s);
		} else if (s->stage == 7) { // walk to a sampled SA row
			if (s->p.info & ((1ULL<<bwt->sa_bit) - 1)) {
				s->p.info = bwt_invPsi(bwt, s->p.info), ++s->kmer;
				bwt_prefetch_sa(bwt, s->p.info);
			} else {
				uint64_t t = s->kmer + bwt->sa[s->p.info >> bwt->sa_bit];
				__builtin_prefetch(&pac[(t < bwt->seq_len>>1? t : bwt->seq_len - 1 - t) >> 5]);
				s->p.info = t;
				s->stage = 8;
			}
		} else if (s->stage == 8) { // forward pass on the text from position s->p.info of q[s->x]
			uint64_t t = s->p.info;
			int32_t i = se_text_match(pac, bwt->seq_len, s->q, s->x, s->en, t);
			if (i >= s->i) { // else x[0] is a false hit from mb_bwt_rank2a() at the primary (lh3#77); stay on the BWT
				s->i = i;
				if (i < s->en && s->q[i] < 4 && t + i - s->x == bwt->seq_len)
					s->p.x[1] = bwt->primary; // the text ends: back to the BWT, reproducing the lh3#77 false hit so the output is unchanged; drop with lh3/minibwa#86
				else s->p.x[1] = t | MB_SA_KNOWN;
			}
			s->stage = 4;
		}
		tq_push(&tq, idx);
		continue;
end_entry: // refill the finished slot, then idle slots, while there are jobs
		if (feed) {
			int fin;
			idle[n_idle++] = idx;
			for (fin = 1; n_idle > 0 && feed(data, &a[idle[n_idle-1]], fin); fin = 0)
				se_start(km, &tq, a, idle[--n_idle]);
		}
	}
	kfree(km, idle);
	kfree(km, tq.a);
}

void mb_bwt_smem_batch(void *km, const mb_bwt_t *bwt, int32_t n, mb_smem_entry_t *a)
{
	mb_bwt_smem_feed(km, bwt, 0, n, a, 0, 0);
}

/***************************
 * Suffix array operations *
 ***************************/

static inline uint64_t bwt_invPsi(const mb_bwt_t *bwt, uint64_t k) // compute inverse CSA
{
	uint64_t x = k - (k > bwt->primary);
	int c = bwt_B0(bwt, x);
	x = bwt->L2[c] + 1 + mb_bwt_rank11(bwt, k, c); // +1 to account for the sentinel
	return k == bwt->primary? 0 : x;
}

// bwt->bwt and bwt->occ must be precalculated
void mb_bwt_gen_sa(mb_bwt_t *bwt, uint32_t sa_bit)
{
	uint64_t isa, sa, i, mask; // S(isa) = sa

	assert(bwt->data);
	if (bwt->sa) free(bwt->sa);
	bwt->sa_bit = sa_bit;
	bwt->n_sa = (bwt->seq_len + (1ULL<<sa_bit)) >> sa_bit;
	bwt->sa = kom_calloc(uint64_t, bwt->n_sa);

	// calculate SA value
	isa = 0, sa = bwt->seq_len, mask = (1ULL<<sa_bit) - 1;
	for (i = 0; i < bwt->seq_len; ++i) {
		if ((isa & mask) == 0) bwt->sa[isa >> bwt->sa_bit] = sa;
		--sa;
		isa = bwt_invPsi(bwt, isa);
	}
	if ((isa & mask) == 0) bwt->sa[isa >> bwt->sa_bit] = sa;
	bwt->sa[0] = (uint64_t)-1; // before this line, bwt->sa[0] = bwt->seq_len
}

uint64_t mb_bwt_sa(const mb_bwt_t *bwt, uint64_t k)
{
	uint64_t sa = 0, mask = (1ULL<<bwt->sa_bit) - 1;
	while (k & mask) {
		++sa;
		k = bwt_invPsi(bwt, k);
	}
	// without setting bwt->sa[0] = -1, the following line should be
	// changed to (sa + bwt->sa[k/bwt->sa_intv]) % (bwt->seq_len + 1)
	return sa + bwt->sa[k >> bwt->sa_bit];
}

void mb_bwt_sa_batch(void *km, const mb_bwt_t *bwt, int64_t n, uint64_t *x)
{
	uint64_t mask = (1ULL<<bwt->sa_bit) - 1;
	int64_t i, step = 0, r;
	kom128_t *z;
	if (n <= 0) return;
	z = Kmalloc(km, kom128_t, n);
	for (i = 0, r = 0; i < n; ++i) {
		if (x[i] & MB_SA_KNOWN) { // already a text position
			x[i] &= ~MB_SA_KNOWN;
			continue;
		}
		z[r].x = x[i], z[r++].y = i;
		bwt_prefetch_sa(bwt, x[i]);
	}
	for (step = 0; r > 0; ++step) {
		int64_t r0 = r;
		for (i = 0, r = 0; i < r0; ++i) {
			if ((z[i].x & mask) == 0)
				x[z[i].y] = step + bwt->sa[z[i].x >> bwt->sa_bit];
			else z[r++] = z[i];
		}
		for (i = 0; i < r; ++i) {
			z[i].x = bwt_invPsi(bwt, z[i].x);
			if ((z[i].x & mask) == 0)
				__builtin_prefetch(&bwt->sa[z[i].x >> bwt->sa_bit]);
			else
				mb_bwt_block_prefetch(bwt, z[i].x);
		}
	}
	kfree(km, z);
}

/******************
 * k-mer counting *
 ******************/

#define KMER_BLK  6  // mb_bwt_count_kmer() extends blocks of k-mers by up to this many bases per job
#define KMER_DIST 16 // prefetch distance

static void kmer_extend(const mb_bwt_t *bwt, int32_t n_base, int64_t n, mb_sai_t *a) // replace n k-mers in a[] by their n<<n_base*2 extensions
{
	for (; n_base > 0; --n_base, n <<= 2) {
		int64_t z;
		for (z = n - 1; z >= 0; --z) { // backward, as a[z] is overwritten only when z is done
			mb_sai_t ok[4];
			if (z >= KMER_DIST) {
				mb_bwt_block_prefetch(bwt, a[z-KMER_DIST].x[0]);
				mb_bwt_block_prefetch(bwt, a[z-KMER_DIST].x[0] + a[z-KMER_DIST].size);
			}
			mb_bwt_extend(bwt, &a[z], ok, 1);
			ok[0].info = ok[1].info = ok[2].info = ok[3].info = 0;
			memcpy(&a[z<<2], ok, sizeof(ok));
		}
	}
}

typedef struct {
	const mb_bwt_t *bwt;
	int32_t n_base;
	const mb_sai_t *p; // the shorter k-mers
	mb_sai_t *a;
} count_aux_t;

static void count_worker(void *data, long i, int tid)
{
	const count_aux_t *t = (const count_aux_t*)data;
	mb_sai_t *a = &t->a[(uint64_t)i << t->n_base*2];
	a[0] = t->p[i];
	kmer_extend(t->bwt, t->n_base, 1, a);
}

void mb_bwt_count_kmer(const mb_bwt_t *bwt, int32_t depth, mb_sai_t *s)
{
	int32_t a, d0 = depth > KMER_BLK? depth - KMER_BLK : 0;
	count_aux_t t;
	mb_sai_t *p;
	assert(depth > 0 && depth <= 15);
	if (d0 == 0) d0 = depth;
	p = d0 < depth? kom_malloc(mb_sai_t, 1LL << d0*2) : s;
	for (a = 0; a < 4; ++a)
		mb_bwt_set_intv(bwt, a, &p[a]), p[a].info = 0;
	kmer_extend(bwt, d0 - 1, 4, p);
	if (d0 == depth) return;
	t.bwt = bwt, t.n_base = depth - d0, t.p = p, t.a = s;
	kom_for(count_worker, &t, 1L << d0*2);
	free(p);
}

void mb_bwt_cache(mb_bwt_t *bwt, int32_t len)
{
	if (bwt->pre) free(bwt->pre);
	bwt->pre_len = len;
	bwt->pre = kom_calloc(mb_sai_t, 1 << len*2);
	if (bwt->pre) mb_bwt_count_kmer(bwt, len, bwt->pre);
	else if (kom_verbose >= 2) // SMEM finding goes base by base
		fprintf(stderr, "[W::%s] failed to allocate %ld MB for the %d-mer table; seeding will be slower\n", __func__, (long)((sizeof(mb_sai_t) << len*2) >> 20), len);
}

/*************************
 * Read/write BWT and SA *
 *************************/

mb_bwt_t *mb_bwt_load_raw(const char *fn)
{
	mb_bwt_t *bwt;
	uint32_t *raw;
	uint64_t L2[5], primary, raw_size;
	FILE *fp;

	fp = fopen(fn, "rb");
	fseek(fp, 0, SEEK_END);
	raw_size = (ftell(fp) - sizeof(uint64_t) * 5) >> 2;
	raw = kom_calloc(uint32_t, raw_size);
	fseek(fp, 0, SEEK_SET);
	fread(&primary, sizeof(uint64_t), 1, fp);
	fread(L2 + 1, sizeof(uint64_t), 4, fp);
	L2[0] = 0;
	kom_fread_huge(fp, raw_size<<2, raw);
	fclose(fp);
	bwt = mb_bwt_init_from_raw(0, raw, L2[4], primary);
	free(raw);
	return bwt;
}

int mb_bwt_save(const char *fn, const mb_bwt_t *bwt)
{
	FILE *fp;
	int ok = 1;
	fp = fopen(fn, "wb");
	if (fp == 0) return -1;
	ok = ok && fwrite(MB_MAGIC, 1, 4, fp) == 4;
	ok = ok && fwrite(&bwt->sa_bit, 4, 1, fp) == 1;
	ok = ok && fwrite(&bwt->primary, 8, 1, fp) == 1;
	ok = ok && fwrite(&bwt->L2[1], 8, 4, fp) == 4;
	ok = ok && fwrite(bwt->data, 8, bwt->data_len, fp) == bwt->data_len;
	ok = ok && fwrite(&bwt->n_sa, 8, 1, fp) == 1;
	if (ok && bwt->sa_bit != (uint32_t)-1 && bwt->n_sa > 0 && bwt->sa)
		ok = ok && fwrite(bwt->sa, 8, bwt->n_sa, fp) == bwt->n_sa;
	if (fclose(fp) != 0) ok = 0;
	if (!ok) {
		fprintf(stderr, "ERROR: failed to write BWT/index file \"%s\" (disk full or write error)\n", fn);
		return -1;
	}
	return 0;
}

mb_bwt_t *mb_bwt_load(const char *fn)
{
	FILE *fp;
	char magic[4];
	uint64_t x[5];
	mb_bwt_t *bwt;

	fp = fopen(fn, "rb");
	if (fp == 0) return 0;
	if (fread(magic, 1, 4, fp) != 4 || strncmp(magic, MB_MAGIC, 4) != 0) {
		fclose(fp);
		return 0;
	}
	bwt = mb_bwt_init();
	// Reject a header that ends short: x[4] (== seq_len) drives the data_len
	// allocation below, so an indeterminate value would size a bogus malloc.
	if (fread(&bwt->sa_bit, 4, 1, fp) != 1 || fread(x, 8, 5, fp) != 5) {
		mb_bwt_destroy(bwt); fclose(fp); return NULL;
	}
	bwt->primary = x[0];
	memcpy(&bwt->L2[1], &x[1], 32);
	bwt->seq_len = bwt->L2[4];
	if (bwt->seq_len > MB_BWT_MAX_SEQ_LEN) { mb_bwt_destroy(bwt); fclose(fp); return NULL; } // corrupt: guards mb_bwt_data_len overflow
	bwt->data_len = mb_bwt_data_len(bwt->seq_len);
	bwt->data = kom_calloc(uint64_t, bwt->data_len);
	if (kom_fread_huge(fp, bwt->data_len << 3, bwt->data) != bwt->data_len << 3 || fread(&bwt->n_sa, 8, 1, fp) != 1) { mb_bwt_destroy(bwt); fclose(fp); return NULL; }
	if (bwt->sa_bit != (uint32_t)-1 && bwt->n_sa > 0) {
		uint64_t expected_n_sa;
		if (bwt->sa_bit >= 32) { mb_bwt_destroy(bwt); fclose(fp); return NULL; } // corrupt: guards 1ULL<<sa_bit
		expected_n_sa = (bwt->seq_len + (1ULL << bwt->sa_bit)) >> bwt->sa_bit;
		if (bwt->n_sa != expected_n_sa) {
			mb_bwt_destroy(bwt);
			fclose(fp);
			return NULL;
		}
		bwt->sa = kom_malloc(uint64_t, bwt->n_sa);
		if (kom_fread_huge(fp, bwt->n_sa << 3, bwt->sa) != bwt->n_sa << 3) { mb_bwt_destroy(bwt); fclose(fp); return NULL; }
	}
	fclose(fp);
	return bwt;
}

int mb_bwt_save_sa(const char *fn, const mb_bwt_t *bwt)
{
	FILE *fp = fopen(fn, "wb");
	int ok = 1;
	if (fp == 0) return -1;
	ok = ok && fwrite(MB_SA_MAGIC, 1, 4, fp) == 4;
	ok = ok && fwrite(&bwt->sa_bit, 4, 1, fp) == 1;
	ok = ok && fwrite(&bwt->n_sa,   8, 1, fp) == 1;
	if (ok && bwt->sa_bit != (uint32_t)-1 && bwt->n_sa > 0 && bwt->sa)
		ok = ok && fwrite(bwt->sa, 8, bwt->n_sa, fp) == bwt->n_sa;
	if (fclose(fp) != 0) ok = 0;
	if (!ok) {
		fprintf(stderr, "ERROR: failed to write SA sidecar file \"%s\" (disk full or write error)\n", fn);
		return -1;
	}
	return 0;
}

int mb_bwt_load_sa(mb_bwt_t *bwt, const char *fn)
{
	FILE *fp;
	char magic[4];
	uint32_t sa_bit;
	uint64_t n_sa, expected;
	uint64_t *sa;

	/* sidecar SA attaches only to heap-loaded BWTs (mb_bwt_load_nosa); an
	 * mmap-loaded bwt->sa, if any, points into the mapped file and must
	 * never be replaced/freed here, so refuse up front. */
	if (bwt->mmap != 0) return -1;

	fp = fopen(fn, "rb");
	if (fp == 0) return -1;
	if (fread(magic,1,4,fp)!=4 || strncmp(magic,MB_SA_MAGIC,4)!=0) { fclose(fp); return -1; }
	if (fread(&sa_bit,4,1,fp)!=1 || fread(&n_sa,8,1,fp)!=1) { fclose(fp); return -1; }
	// A sidecar must carry a real SA: reject the no-SA sentinel and any value
	// outside the supported [0,32) range before the 1ULL<<sa_bit shift below
	// (sa_bit>=64 would be undefined behaviour; >=32 exceeds what the SA sampler
	// ever produces). The sentinel (uint32_t)-1 is itself >=32, so this catches it.
	if (sa_bit == (uint32_t)-1 || sa_bit >= 32) { fclose(fp); return -1; }
	expected = (bwt->seq_len + (1ULL<<sa_bit)) >> sa_bit;
	if (n_sa != expected) { fclose(fp); return -1; }
	sa = kom_malloc(uint64_t, n_sa);
	if (kom_fread_huge(fp, n_sa << 3, sa) != n_sa << 3) { free(sa); fclose(fp); return -1; } // short read: leave bwt untouched
	fclose(fp);
	if (bwt->sa) free(bwt->sa); // safe: mmap case already rejected above
	bwt->sa_bit = sa_bit; bwt->n_sa = n_sa; bwt->sa = sa;
	return 0;
}

mb_bwt_t *mb_bwt_load_nosa(const char *fn)
{
	FILE *fp;
	char magic[4];
	uint64_t x[5];
	mb_bwt_t *bwt;

	fp = fopen(fn, "rb");
	if (fp == 0) return 0;
	if (fread(magic, 1, 4, fp) != 4 || strncmp(magic, MB_MAGIC, 4) != 0) {
		fclose(fp);
		return 0;
	}
	bwt = mb_bwt_init();
	// Reject a truncated header: x[4] (== seq_len) sizes the data allocation
	// below, so a short read must not fall through to malloc on garbage.
	if (fread(&bwt->sa_bit, 4, 1, fp) != 1 || fread(x, 8, 5, fp) != 5) {
		mb_bwt_destroy(bwt); fclose(fp); return 0;
	}
	bwt->primary = x[0];
	memcpy(&bwt->L2[1], &x[1], 32);
	bwt->seq_len = bwt->L2[4];
	if (bwt->seq_len > MB_BWT_MAX_SEQ_LEN) { mb_bwt_destroy(bwt); fclose(fp); return 0; } // corrupt: guards mb_bwt_data_len overflow
	bwt->data_len = mb_bwt_data_len(bwt->seq_len);
	bwt->data = kom_calloc(uint64_t, bwt->data_len);
	// n_sa is read for format completeness but discarded: this loader never
	// attaches the bundled SA (sidecar SA is attached later via mb_bwt_load_sa).
	if (kom_fread_huge(fp, bwt->data_len << 3, bwt->data) != bwt->data_len << 3 || fread(&bwt->n_sa, 8, 1, fp) != 1) { mb_bwt_destroy(bwt); fclose(fp); return 0; }
	bwt->sa = 0; bwt->n_sa = 0; bwt->sa_bit = (uint32_t)-1;
	fclose(fp);
	return bwt;
}

mb_bwt_t *mb_bwt_load_mmap(const char *fn, int preload)
{
	uint8_t *base;
	size_t map_len;
	uint64_t data_off, sa_off, n_sa_off, min_len;
	mb_bwt_t *bwt;

	base = (uint8_t*)kom_mmap_file(fn, &map_len, preload);
	if (base == 0) return 0;
	if (map_len < 48 || strncmp((const char*)base, MB_MAGIC, 4) != 0) { kom_munmap(base, map_len); return 0; }

	bwt = mb_bwt_init();
	bwt->mmap = base;
	bwt->mmap_len = map_len;
	bwt->sa_bit = *(const uint32_t*)(base + 4);
	// A non-sentinel sa_bit outside [0,32) is a corrupt header: reject it before
	// the 1ULL<<sa_bit shift below (>=64 is UB). The sentinel means "no bundled SA".
	if (bwt->sa_bit != (uint32_t)-1 && bwt->sa_bit >= 32) { mb_bwt_destroy(bwt); return 0; }
	bwt->primary = *(const uint64_t*)(base + 8);
	memcpy(&bwt->L2[1], base + 16, 32);
	bwt->seq_len = bwt->L2[4];
	if (bwt->seq_len > MB_BWT_MAX_SEQ_LEN) { mb_bwt_destroy(bwt); return 0; } // corrupt: guards mb_bwt_data_len overflow
	bwt->data_len = mb_bwt_data_len(bwt->seq_len);

	data_off = 48;
	n_sa_off = data_off + bwt->data_len * 8;
	sa_off = n_sa_off + 8;
	min_len = sa_off; // file must at least hold up to n_sa
	if (map_len < min_len) { mb_bwt_destroy(bwt); return 0; }
	bwt->data = (uint64_t*)(base + data_off);
	bwt->n_sa = *(const uint64_t*)(base + n_sa_off);
	if (bwt->sa_bit != (uint32_t)-1 && bwt->n_sa > 0) {
		uint64_t expected_n_sa = (bwt->seq_len + (1ULL << bwt->sa_bit)) >> bwt->sa_bit;
		if (bwt->n_sa != expected_n_sa || map_len < sa_off + bwt->n_sa * 8) {
			mb_bwt_destroy(bwt);
			return 0;
		}
		bwt->sa = (uint64_t*)(base + sa_off);
	}
	return bwt;
}
