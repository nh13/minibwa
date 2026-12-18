#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "minibwa.h"
#include "mbpriv.h"
#include "l2bit.h"

/* Probe for mb_select_sub()'s record of pruned competitors (xsub_sc).
 *
 * Loads <idx>.l2b and <idx>.alt (any .alt with at least one record: mb_select_sub
 * looks at lifts only while one is loaded), then runs mb_select_sub with -N 0
 * on hand-built hits on chrP, all extension-free (p == NULL, so placement is
 * the chain's own coordinates):
 *
 *   0  best      chrP:[100,250)  query [0,150)    score 150, self-parented
 *   1  split     chrP:[600,750)  query [150,300)  score 140, self-parented
 *   2  pruned    chrP:[600,750)  query [0,150)    score 145, parent 0
 *
 * Hit 2 competes with hit 0 for the same query bases.  It starts where the
 * kept split segment does, but covers other query bases, so it is a distinct
 * locus, not an alternate placement of a kept hit, and its score must be kept
 * on hit 0 as xsub_sc.  Prints "n=<hits kept> xsub_sc=<hit 0's xsub_sc>". */
int main(int argc, char **argv)
{
	char buf[1024];
	l2b_t *l2b;
	mb_hit_t h[3];
	int64_t tid;
	int i, n = 3;
	if (argc < 2) { fprintf(stderr, "usage: ex-selsub-check <idxprefix>\n"); return 2; }
	snprintf(buf, sizeof buf, "%s.l2b", argv[1]);
	if ((l2b = l2b_load(buf)) == 0) { fprintf(stderr, "no l2b\n"); return 2; }
	snprintf(buf, sizeof buf, "%s.alt", argv[1]);
	if (l2b_set_alt(l2b, buf) <= 0) { fprintf(stderr, "no usable ALT records in %s\n", buf); l2b_destroy(l2b); return 1; }
	for (tid = 0; tid < (int64_t)l2b->n_ctg && strcmp(l2b->ctg[tid].name, "chrP") != 0; ++tid) {}
	if (tid == (int64_t)l2b->n_ctg) { fprintf(stderr, "no chrP\n"); l2b_destroy(l2b); return 2; }
	memset(h, 0, sizeof h);
	for (i = 0; i < 3; ++i) h[i].tid = tid, h[i].id = i, h[i].hash = i + 1, h[i].grp = i;
	h[0].ts = 100, h[0].te = 250, h[0].qs = 0,   h[0].qe = 150, h[0].score = 150, h[0].parent = 0;
	h[1].ts = 600, h[1].te = 750, h[1].qs = 150, h[1].qe = 300, h[1].score = 140, h[1].parent = 1;
	h[2].ts = 600, h[2].te = 750, h[2].qs = 0,   h[2].qe = 150, h[2].score = 145, h[2].parent = 0;
	mb_select_sub(0, 0.8f, 60, 0, &n, h, l2b, MB_LIFT_TOL);
	printf("n=%d xsub_sc=%d\n", n, h[0].xsub_sc);
	l2b_destroy(l2b);
	return 0;
}
