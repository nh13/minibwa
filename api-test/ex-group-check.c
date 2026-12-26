#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>
#include <math.h>
#include <zlib.h>
#include "mbpriv.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

/* Fault injection (-f): make the allocations of ALT grouping fail.  Every call
 * below maps with km == NULL, so kalloc.c and pe.c get their memory from libc.
 * This probe compiles its own copy of the two files with malloc()/calloc()
 * redirected to the functions below; since it then defines all their symbols,
 * the linker does not take kalloc.o and pe.o out of libminibwa.a.
 *   FAIL_CALLOC  fail mb_reconcile_alt()'s group offsets: n+1 ints requested
 *                right after n bytes, a sequence no other code asks for
 *   FAIL_MALLOC  fail every malloc()
 *   FAIL_SELECT  fail mb_select_sub()'s kept placements: n mb_place_t requested
 *                right after n zeroed bytes */
enum { FAIL_NONE, FAIL_CALLOC, FAIL_MALLOC, FAIL_SELECT };
static int fail_mode = FAIL_NONE;
static size_t prev_n, prev_size; /* the last calloc(); 0 if a malloc() came after it */
static void *probe_malloc(size_t n)
{
	int hit = prev_size == 1 && n == prev_n * sizeof(mb_place_t);
	prev_n = prev_size = 0;
	return fail_mode == FAIL_MALLOC || (fail_mode == FAIL_SELECT && hit)? 0 : malloc(n);
}
static void *probe_calloc(size_t n, size_t size)
{
	int hit = size == sizeof(int) && prev_size == 1 && n == prev_n + 1;
	prev_n = n, prev_size = size;
	return fail_mode == FAIL_CALLOC && hit? 0 : calloc(n, size);
}
#define malloc(n)    probe_malloc(n)
#define calloc(n, s) probe_calloc((n), (s))
#include "kalloc.c"
#include "pe.c"
#undef malloc
#undef calloc

/* Probe for Task 4 (mb_reconcile_alt grouping).  mb_map() runs the full SE
 * pipeline, including the gated mb_reconcile_alt pass, so the per-hit `grp`
 * field reflects the FINAL liftover grouping: a hit is its own group
 * representative iff grp == id, otherwise grp is the id of its group's
 * representative.  `parent` is the SAM classification, which is separate: a
 * competing group's representative is its own group (grp == id) yet secondary
 * (parent != id).  For every hit of every read it prints:
 *
 *   <qname> ctg=<ctg> qs=<qs> qe=<qe> rev=<rev> is_alt=<is_alt> \
 *           id=<id> parent=<parent> grp=<grp|.> subsc=<subsc> dp_max2=<dp_max2|.>
 *
 * (grp is "." for a read with no ALT hit: reconciliation did not run) so the
 * test can assert directly on the grouping without depending on SAM-flag
 * heuristics that are insensitive to the merge decision.
 *
 * With a second query file the reads are mapped as pairs: each end through
 * mb_map(), then both through mb_pair() with a fixed FR insert size of 1-1000.
 * "-f calloc", "-f malloc" or "-f select" (see above) injects a failure in the
 * last stage run: mb_map() for single reads, mb_pair() for pairs.  "paired" goes to
 * stderr before each mb_pair() call, so a test can tell the two stages apart. */

static void print_hits(const mb_idx_t *idx, const char *name, int32_t n_hit, mb_hit_t *hit)
{
	int32_t j, any_alt = 0;
	for (j = 0; j < n_hit; ++j) any_alt |= hit[j].is_alt;
	for (j = 0; j < n_hit; ++j) {
		mb_hit_t *h = &hit[j];
		printf("%s\tctg=%s\tqs=%d\tqe=%d\trev=%d\tis_alt=%d\tid=%d\tparent=%d\tgrp=",
			name, mb_idx_ctg_name(idx, h->tid),
			h->qs, h->qe, h->rev, h->is_alt, h->id, h->parent);
		if (any_alt) printf("%d", h->grp);
		else         printf(".");
		printf("\tsubsc=%d\tdp_max2=", h->subsc);
		if (h->p) printf("%d\n", h->p->dp_max2);
		else      printf(".\n");
		free(h->p);
	}
	free(hit);
}

int main(int argc, char *argv[])
{
	mb_opt_t opt;
	int fail_at = FAIL_NONE;
	mb_opt_init(&opt);

	if (argc > 2 && strcmp(argv[1], "-f") == 0) {
		fail_at = strcmp(argv[2], "calloc") == 0? FAIL_CALLOC : strcmp(argv[2], "malloc") == 0? FAIL_MALLOC
			: strcmp(argv[2], "select") == 0? FAIL_SELECT : FAIL_NONE;
		if (fail_at == FAIL_NONE) argc = 0; /* print the usage */
		else argc -= 2, argv += 2;
	}
	if (argc < 3) {
		fprintf(stderr, "Usage: ex-group-check [-f calloc|malloc|select] <idxPrefix> <query.fa> [<mate.fa>]\n");
		return 1;
	}

	gzFile f = gzopen(argv[2], "r");
	assert(f);
	kseq_t *ks = kseq_init(f);
	gzFile f2 = argc > 3? gzopen(argv[3], "r") : 0;
	assert(argc <= 3 || f2);
	kseq_t *ks2 = f2? kseq_init(f2) : 0;

	mb_idx_t *idx = mb_idx_load(argv[1], 0);
	assert(idx);
	/* The loaders never read an .alt; the caller names it.  This probe needs it:
	 * without ALT records every hit is a plain identity placement, and the
	 * output would look valid while testing nothing. */
	char *alt_fn = (char*)malloc(strlen(argv[1]) + 5);
	strcat(strcpy(alt_fn, argv[1]), ".alt");
	if (mb_idx_set_alt(idx, alt_fn) <= 0) {
		fprintf(stderr, "%s: no usable ALT records in '%s'\n", "ex-group-check", alt_fn);
		free(alt_fn);
		mb_idx_destroy(idx);
		kseq_destroy(ks);
		gzclose(f);
		return 1;
	}

	while (kseq_read(ks) >= 0) {
		mb_hit_t *hit[2];
		int32_t n_hit[2], qlen[2];
		char *seq[2];
		if (ks2 == 0) {
			fail_mode = fail_at;
			hit[0] = mb_map(&opt, idx, ks->seq.l, ks->seq.s, 0, &n_hit[0], 0, ks->name.s);
			fail_mode = FAIL_NONE;
		} else {
			mb_pestat_t pes[4];
			int32_t j, ret = kseq_read(ks2);
			assert(ret >= 0);
			memset(pes, 0, sizeof(pes));
			for (j = 0; j < 4; ++j) pes[j].failed = 1;
			pes[1].failed = 0, pes[1].lo = 1, pes[1].hi = 1000, pes[1].avg = 400., pes[1].std = 100.;
			seq[0] = ks->seq.s, qlen[0] = ks->seq.l;
			seq[1] = ks2->seq.s, qlen[1] = ks2->seq.l;
			for (j = 0; j < 2; ++j)
				hit[j] = mb_map(&opt, idx, qlen[j], seq[j], 0, &n_hit[j], 0, ks->name.s);
			fprintf(stderr, "paired %s\n", ks->name.s);
			fail_mode = fail_at;
			mb_pair(0, &opt, idx->l2b, n_hit, hit, pes, qlen, seq);
			fail_mode = FAIL_NONE;
		}
		print_hits(idx, ks->name.s, n_hit[0], hit[0]);
		if (ks2) print_hits(idx, ks->name.s, n_hit[1], hit[1]);
	}
	if (ks2) {
		kseq_destroy(ks2);
		gzclose(f2);
	}
	free(alt_fn);
	mb_idx_destroy(idx);
	kseq_destroy(ks);
	gzclose(f);
	return 0;
}
