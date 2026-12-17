#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "minibwa.h"

#define CHECK(expr) do { \
	if (!(expr)) { \
		fprintf(stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, #expr); \
		exit(EXIT_FAILURE); \
	} \
} while (0)

static void fixture(char ref[2001], char target[327])
{
	uint32_t state = 9876543;
	int i;
	for (i = 0; i < 2000; ++i) {
		state = state * 1664525U + 1013904223U;
		ref[i] = "ACGT"[state >> 30];
	}
	state = 1234567;
	for (i = 0; i < 326; ++i) {
		state = state * 1664525U + 1013904223U;
		target[i] = "ACGT"[state >> 30];
	}
	memcpy(ref + 550, target, 326);
	ref[2000] = target[326] = 0;
}

static void free_hits(mb_hit_t **hit, const int32_t n[2])
{
	int i, j;
	for (i = 0; i < 2; ++i) {
		for (j = 0; j < n[i]; ++j) free(hit[i][j].p);
		free(hit[i]);
	}
	free(hit);
}

static int check(const mb_idx_t *idx, const char *ref, const char *target,
	const char *mode, int qlen, int gap, int expected, int clip)
{
	mb_opt_t opt;
	mb_hit_t **hit, *h;
	char anchor[401], query[327], reverse[327];
	const char *bases = "ACGT", *seq[2] = { anchor, reverse }, *name[2] = { "gap/1", "gap/2" };
	int32_t len[2] = { 400, qlen }, n[2];
	int i, tlen = qlen - gap, score, failed, ret;
	CHECK(gap >= 0 && tlen >= 150 && qlen <= 326 && clip >= 0 && clip <= 150);
	ret = mb_opt_preset(&opt, mode);
	CHECK(ret == 0);
	opt.flag |= MB_F_PE;
	/* Every mate is shorter than the seed; only the 400bp anchor can seed. */
	opt.min_len = 327;
	memcpy(anchor, ref + 100, 400);
	anchor[400] = 0;
	memcpy(query, target, 150);
	for (i = 0; i < gap; ++i) query[150 + i] = "ACGT"[i % 4];
	memcpy(query + 150 + gap, target + 150, tlen - 150);
	for (i = 0; i < clip; ++i) query[i] = "TGCA"[strchr(bases, query[i]) - bases];
	for (i = 0; i < qlen; ++i) {
		const char *base = strchr(bases, query[i]);
		CHECK(base != 0);
		reverse[qlen - 1 - i] = "TGCA"[base - bases];
	}
	reverse[qlen] = 0;
	opt.max_rescue = 0;
	hit = mb_map_batch(&opt, idx, 2, len, seq, n, 0, name);
	CHECK(hit && n[0] == 1 && n[1] == 0);
	free_hits(hit, n);
	opt.max_rescue = 10;
	hit = mb_map_batch(&opt, idx, 2, len, seq, n, 0, name);
	CHECK(hit && n[0] == 1 && n[1] == 1);
	h = &hit[1][0];
	CHECK(h->p && h->rescued && h->rev);
	CHECK(h->qs == 0 && h->qe == qlen - clip && h->ts == 550 + clip && h->te == 550 + tlen);
	CHECK(h->qe - h->qs == qlen - clip);
	score = h->p->dp_max0;
	failed = score != expected || h->p->dp_max != expected;
	ret = printf("%s %s qlen=%d gap=%d clip=%d rescued=%d span=%d..%d target=%ld..%ld ms=%d expected=%d\n",
		failed? "FAIL" : "PASS", mode, qlen, gap, clip, h->rescued, h->qs, h->qe,
		(long)h->ts, (long)h->te, score, expected);
	CHECK(ret >= 0);
	free_hits(hit, n);
	return failed;
}

int main(int argc, char *argv[])
{
	char ref[2001], target[327];
	mb_idx_t *idx;
	int failures = 0, ret;
	fixture(ref, target);
	if (argc == 3 && strcmp(argv[1], "fixture") == 0) {
		FILE *fp = fopen(argv[2], "w");
		CHECK(fp);
		ret = fprintf(fp, ">ref\n%s\n", ref);
		CHECK(ret >= 0);
		ret = fclose(fp);
		CHECK(ret == 0);
		return 0;
	}
	CHECK(argc == 2);
	idx = mb_idx_load(argv[1], 0);
	CHECK(idx);
	failures += check(idx, ref, target, "adap", 325, 10, 616, 0);
	failures += check(idx, ref, target, "adap", 326, 10, 613, 0);
	failures += check(idx, ref, target, "sr", 326, 10, 618, 0);
	failures += check(idx, ref, target, "lr", 326, 10, 613, 0);
	failures += check(idx, ref, target, "adap", 326, 0, 652, 0);
	/* Full read is long-mode, although its clipped alignment is only 316bp. */
	failures += check(idx, ref, target, "adap", 326, 10, 593, 10);
	mb_idx_destroy(idx);
	ret = fflush(stdout);
	CHECK(ret == 0);
	return failures? 1 : 0;
}
