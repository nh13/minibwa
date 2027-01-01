// Calls mb_lchain_dp() on random anchors and checks what it returns:
//  - chains ascend by the target position of their first anchor, over all contigs and strands
//  - a chain stays on one strand of one contig, and its anchors ascend on target and query
//  - each returned anchor is an input anchor, used once, and u[] holds a score >= min_sc
// A fixed case covers chains that start at the same target position.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mbpriv.h"
#include "kalloc.h"
#include "ksort.h"

// lchain.c takes these from map-algo.c
#define key_128x(a) ((a).x)
KRADIX_SORT_INIT(mb128x_b5, mb128_t, key_128x, 5)
KRADIX_SORT_INIT(mb128x_b4, mb128_t, key_128x, 4)

#define MAX_N 2000
#define MIN_SC 25

static l2b_ctg_t ctg[3];
static uint64_t rng = 11;

static int rnd(int n) // xorshift64
{
	rng ^= rng << 13, rng ^= rng >> 7, rng ^= rng << 17;
	return rng % n;
}

static int64_t pos(const mb_anchor_t *a) // position on the concatenated, doubled reference
{
	const l2b_ctg_t *c = &ctg[a->sid>>1];
	return c->off * 2 + c->len * (a->sid&1) + a->tpos;
}

static int cmp(const void *x, const void *y)
{
	const mb_anchor_t *a = (const mb_anchor_t*)x, *b = (const mb_anchor_t*)y;
	if (pos(a) != pos(b)) return pos(a) < pos(b)? -1 : 1;
	return (a->qpos > b->qpos) - (a->qpos < b->qpos);
}

// Chains with the same start stay in the order the backtrack finds them: by descending
// score, and for equal scores from the last anchor to the first.
static int check_ties(const l2b_t *l2b)
{
	static const int32_t len[4] = { 30, 50, 40, 40 }, expected[4] = { 1, 3, 2, 0 };
	mb_anchor_t *a = Kcalloc(0, mb_anchor_t, 4), *b;
	uint64_t *u;
	int i, n_u, ok;

	for (i = 0; i < 4; ++i) // on one target position, so no two of them can be chained
		a[i].tpos = 1000, a[i].qpos = 100 * (i + 1), a[i].len = len[i], a[i].flag = i;
	b = mb_lchain_dp(0, l2b, 500, 500, 100, 25, 100, MIN_SC, .1f, 4, a, &n_u, &u);
	ok = (n_u == 4);
	for (i = 0; ok && i < 4; ++i)
		ok = ((int32_t)b[i].flag == expected[i] && u[i] == ((uint64_t)len[expected[i]] << 32 | 1));
	if (!ok) fprintf(stderr, "FAIL: chains with the same start are in the wrong order\n");
	kfree(0, b); kfree(0, u);
	return ok;
}

#define CHECK(cond) do { if (!(cond)) { fprintf(stderr, "FAIL: case %d: %s\n", it, #cond); return 1; } } while (0)

int main(void)
{
	static mb_anchor_t in[MAX_N];
	static char used[MAX_N];
	l2b_t l2b = {0};
	int it, i, n_empty = 0, n_multi = 0;

	for (i = 0; i < 3; ++i)
		ctg[i].len = 20000 << i, ctg[i].off = i? ctg[i-1].off + ctg[i-1].len : 0;
	l2b.ctg = ctg, l2b.n_ctg = 3;
	if (!check_ties(&l2b)) return 1;

	for (it = 0; it < 5000; ++it) {
		int n = it % 50 == 0? 0 : 1 + rnd(it % 20 == 1? MAX_N : 60), n_u = -1;
		int64_t k, last = -1;
		uint64_t *u = 0;
		void *km = it & 1? km_init() : 0;
		mb_anchor_t *a = Kmalloc(km, mb_anchor_t, n), *b;

		for (i = 0; i < n; ++i) { // colinear stretches; some start at the position of the previous anchor
			mb_anchor_t *p = &in[i];
			memset(p, 0, sizeof(*p));
			p->len = 10 + rnd(20);
			if (i == 0 || rnd(8) == 0) p->sid = rnd(6), p->tpos = 30 + rnd(15000), p->qpos = 30 + rnd(2000);
			else *p = in[i-1], p->tpos += rnd(4) * 10, p->qpos += rnd(4) * 10;
			if (p->tpos >= 20000) p->tpos = 19999;
		}
		qsort(in, n, sizeof(*in), cmp);
		for (i = 0; i < n; ++i) in[i].flag = i; // to recognize it in the output
		if (n) memcpy(a, in, n * sizeof(*in));
		memset(used, 0, sizeof(used));

		b = mb_lchain_dp(km, &l2b, 500, 500, 1 + rnd(500), rnd(30), 1 + rnd(200), MIN_SC, .1f, n, a, &n_u, &u);
		CHECK(n_u >= 0 && (n_u > 0) == (b != 0) && (n_u > 0) == (u != 0));
		if (n_u == 0) ++n_empty;
		if (n_u > 1) ++n_multi;
		for (i = 0, k = 0; i < n_u; ++i) {
			int32_t j, m = (int32_t)u[i];
			CHECK(m > 0 && (int32_t)(u[i]>>32) >= MIN_SC);
			CHECK(pos(&b[k]) >= last);
			last = pos(&b[k]);
			for (j = 0; j < m; ++j, ++k) {
				CHECK(b[k].flag < (uint32_t)n && !used[b[k].flag]);
				CHECK(memcmp(&b[k], &in[b[k].flag], sizeof(*b)) == 0);
				used[b[k].flag] = 1;
				if (j > 0) CHECK(b[k].sid == b[k-1].sid && b[k].tpos > b[k-1].tpos && b[k].qpos > b[k-1].qpos);
			}
		}
		kfree(km, b); kfree(km, u);
		if (km) km_destroy(km);
	}
	if (n_empty < 100 || n_multi < 1000) {
		fprintf(stderr, "FAIL: only %d cases without a chain and %d with several\n", n_empty, n_multi);
		return 1;
	}
	printf("PASS: %d cases, %d without a chain, %d with several\n", it, n_empty, n_multi);
	return 0;
}
