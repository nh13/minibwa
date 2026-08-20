// Shared by the seeding checks in this directory: a small generated genome, reads from it,
// and an index loaded without the aligner. See run.sh for how it is built.
#ifndef SEEDING_COMMON_H
#define SEEDING_COMMON_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mbpriv.h"
#include "kalloc.h"

#ifndef NO_N_RUN // check-b2.c sets it: minibwa and bwa-mem3 fill an N run with different bases
#define NO_N_RUN 0
#endif

static uint64_t rng = 11;

static uint32_t rnd(uint32_t n) // xorshift64*
{
	rng ^= rng >> 12, rng ^= rng << 25, rng ^= rng >> 27;
	return (uint32_t)((rng * 0x2545F4914F6CDD1DULL) >> 32) % n;
}

#define DIE(...) do { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); exit(1); } while (0)

// unique sequence, a unit repeated 400 times with few differences, two-copy sequence and an N run
static int write_genome(const char *fn)
{
	static const char nt[] = "ACGT";
	char unit[300], *s = malloc(400000);
	int i, j, n = 0, half;
	FILE *fp = fopen(fn, "w");
	if (s == 0 || fp == 0) return 1;
	for (i = 0; i < 40000; ++i) s[n++] = nt[rnd(4)];
	for (i = 0; i < 300; ++i) unit[i] = nt[rnd(4)];
	for (j = 0; j < 400; ++j)
		for (i = 0; i < 300; ++i) s[n++] = rnd(500) == 0? nt[rnd(4)] : unit[i];
	for (i = 0; i < 40; ++i) s[n++] = NO_N_RUN? nt[rnd(4)] : 'N';
	for (i = 0; i < 20000; ++i) s[n] = s[i + 1000], n++;
	for (i = 0; i < 20000; ++i) s[n++] = nt[rnd(4)];
	half = n / 2;
	fprintf(fp, ">a\n%.*s\n>b\n%s\n", half, s, (s[n] = 0, s + half));
	free(s);
	return fclose(fp) != 0;
}

static inline int text_base(const l2b_t *l2b, int64_t t) // base t of the text, both strands; random outside it
{
	int64_t tot = l2b->tot_len * 2;
	return t < 0 || t >= tot? (int)rnd(4) : t < tot / 2? l2b_get0(l2b, t) : 3 - l2b_get0(l2b, tot - 1 - t);
}

typedef struct { int32_t n, *len; uint8_t **seq; } reads_t;

// reads of 0-400 bp on both strands with mismatches, some with N, some running off an end of the text; every 500th is
// 3-20 kb with errors, for more than 64 intervals
static inline reads_t make_reads(const l2b_t *l2b, int32_t n)
{
	reads_t r = { n, malloc(n * sizeof(int32_t)), malloc(n * sizeof(uint8_t*)) };
	int64_t tot = l2b->tot_len * 2;
	int32_t i, j;
	for (i = 0; i < n; ++i) {
		int32_t is_long = i % 500 == 3, l = r.len[i] = is_long? 3000 + (int32_t)rnd(17001) : i % 50 == 0? (int32_t)rnd(20) : 20 + (int32_t)rnd(381);
		int64_t st = i % 7 == 0? -(int64_t)rnd(31) : i % 7 == 1? tot - l + (int32_t)rnd(31) : i % 7 == 2? tot / 2 - (int32_t)rnd(l + 1) : (int64_t)rnd(tot - l);
		uint32_t mis = i % 3 == 0 && !is_long? 0 : 40;
		uint8_t *s = r.seq[i] = malloc(l + 1);
		for (j = 0; j < l; ++j) {
			int64_t t = st + j;
			s[j] = text_base(l2b, t);
			if (mis && rnd(mis) == 0) s[j] = rnd(4);
			if (i % 11 == 0 && rnd(60) == 0) s[j] = 4;
		}
	}
	return r;
}

// read pairs of 150 bp, mostly from the repeat and the text ends, as FASTA for the aligner
static inline int write_pairs(const l2b_t *l2b, const char *fn1, const char *fn2, int32_t n)
{
	int64_t tot = l2b->tot_len * 2, st;
	int32_t i, j, k, len = 150, ins = 400;
	FILE *fp[2] = { fopen(fn1, "w"), fopen(fn2, "w") };
	if (fp[0] == 0 || fp[1] == 0) return 1;
	for (i = 0; i < n; ++i) {
		st = i % 9 == 0? 0 : i % 9 == 1? tot - len : (int64_t)rnd(tot - ins);
		for (k = 0; k < 2; ++k) {
			int32_t skip = i % 9 == 0? -(int32_t)rnd(31) : i % 9 == 1? (int32_t)rnd(31) : 0; // run off an end of the text
			fprintf(fp[k], ">r%d\n", i);
			for (j = 0; j < len; ++j) {
				int64_t t = (k == 0? st : tot - st - ins) + j + skip;
				fputc("ACGT"[rnd(70) == 0? rnd(4) : text_base(l2b, t)], fp[k]);
			}
			fputc('\n', fp[k]);
		}
	}
	i = fclose(fp[0]), j = fclose(fp[1]);
	return i != 0 || j != 0;
}

static inline mb_idx_t load_index(const char *prefix)
{
	char fn[4096];
	mb_idx_t idx;
	memset(&idx, 0, sizeof idx);
	snprintf(fn, sizeof fn, "%s.l2b", prefix);
	idx.l2b = l2b_load(fn);
	snprintf(fn, sizeof fn, "%s.mbw", prefix);
	idx.bwt = mb_bwt_load(fn);
	if (idx.l2b == 0 || idx.bwt == 0) DIE("cannot load index %s", prefix);
	return idx;
}

static int cmp_sai(const void *a_, const void *b_)
{
	const mb_sai_t *a = a_, *b = b_;
	if (a->info != b->info) return a->info < b->info? -1 : 1;
	if (a->size != b->size) return a->size < b->size? -1 : 1;
	return a->x[0] < b->x[0]? -1 : a->x[0] > b->x[0];
}

static inline void sort_sai(mb_sai_v *v) { if (v->n > 1) qsort(v->a, v->n, sizeof(mb_sai_t), cmp_sai); }

#endif
