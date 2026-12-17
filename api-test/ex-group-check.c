#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <stdio.h>
#include <zlib.h>
#include "minibwa.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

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
 * heuristics that are insensitive to the merge decision. */
int main(int argc, char *argv[])
{
	mb_opt_t opt;
	mb_opt_init(&opt);

	if (argc < 3) {
		fprintf(stderr, "Usage: ex-group-check <idxPrefix> <query.fa>\n");
		return 1;
	}

	gzFile f = gzopen(argv[2], "r");
	assert(f);
	kseq_t *ks = kseq_init(f);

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
		mb_hit_t *hit;
		int32_t j, n_hit;
		hit = mb_map(&opt, idx, ks->seq.l, ks->seq.s, 0, &n_hit, 0, ks->name.s);
		int32_t any_alt = 0;
		for (j = 0; j < n_hit; ++j) any_alt |= hit[j].is_alt;
		for (j = 0; j < n_hit; ++j) {
			mb_hit_t *h = &hit[j];
			printf("%s\tctg=%s\tqs=%d\tqe=%d\trev=%d\tis_alt=%d\tid=%d\tparent=%d\tgrp=",
				ks->name.s, mb_idx_ctg_name(idx, h->tid),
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
	free(alt_fn);
	mb_idx_destroy(idx);
	kseq_destroy(ks);
	gzclose(f);
	return 0;
}
