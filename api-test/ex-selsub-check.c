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
 * on hand-built hits, all extension-free (p == NULL, so placement is the
 * chain's own coordinates).  Default mode, on chrP:
 *
 *   0  best      chrP:[100,250)  query [0,150)    score 150, self-parented
 *   1  split     chrP:[600,750)  query [150,300)  score 140, self-parented
 *   2  pruned    chrP:[600,750)  query [0,150)    score 145, parent 0
 *
 * Hit 2 competes with hit 0 for the same query bases.  It starts where the
 * kept split segment does, but covers other query bases, so it is a distinct
 * locus, not an alternate placement of a kept hit, and its score must be kept
 * on hit 0 as xsub_sc.
 *
 * "tandem <lift_tol>" mode, for test-distinct.sh's tandem fixture (chrP holds a
 * 150bp unit at [300,450) and again at [450,600); chrP_alt is chrP[250,500)):
 *
 *   0  P1        chrP:[310,440)      query [0,130)  score 130, self-parented
 *   1  P2        chrP:[460,590)      query [0,130)  score 130, parent 0
 *   2  ALT       chrP_alt:[60,190)   query [0,130)  score 130, parent 0
 *
 * The ALT hit lifts exactly onto P1.  P2 is pruned before the ALT hit is kept,
 * and starts within a tolerance of 150 of the ALT hit's lift, but it is a second
 * primary-assembly locus: reconciliation would not group it with P1, so its
 * score must still be kept on hit 0.
 *
 * "survivor" mode, on chrQ and chrQ_alt (chrQ_alt lifts onto chrQ at offset 0):
 *
 *   0  A100      chrQ_alt:[100,400)  query [0,300)  score 300, self-parented
 *   1  P110      chrQ:[110,410)      query [0,300)  score 200, parent 0
 *   2  S90       chrQ_alt:[90,390)   query [0,300)  score 200, parent 0
 *
 * P110 is pruned on score; S90, an ALT hit, is force-kept despite its score
 * because it co-locates with A100.  P110 co-locates with A100 but not with S90
 * (20bp apart, tolerance 10), so reconciliation could not add it to the group
 * of A100 and S90: its score must be kept on hit 0.
 *
 * "bridge" mode is "survivor" with a fourth hit:
 *
 *   3  A105      chrQ_alt:[105,405)  query [0,300)  score 200, self-parented
 *
 * A105 pairs with P110 and A100 but not with S90, so P110 fits a group of A105
 * and A100, but not one of S90 and A100, which reconciliation may form instead.
 * P110's score must be kept on hit 0.
 *
 * "split" and "disjoint" modes, on chrQ and chrQ_alt:
 *
 *   0  best      chrQ:[300,600)      query [0,300)    score 300, self-parented
 *   1  segment   chrQ_alt:[50,200)   query [s,s+150)  score 150, self-parented
 *   2  pruned    chrQ:[50,350)       query [0,300)    score 230, parent 0
 *
 * The pruned hit starts where the kept segment lifts to and shares query bases
 * with it, so reconciliation would group the two.  In "split" mode (s = 299) that
 * group competes with hit 0 by the segment alone, for 150.  In "disjoint" mode
 * (s = 300, the pruned hit's query is [0,301) and the segment scores 240) the
 * segment does not overlap hit 0, so the group would not compete at all.  Either
 * way the pruned hit's 230 must be kept on hit 0.
 *
 * "dpsplit" mode is "split" with DP results attached and a segment that chains
 * better than the pruned hit (score 240) but aligns worse (dp_max 150 against
 * 220): both of the pruned hit's scores, 230 and 220, must be kept.
 *
 * "duplicate" mode, on chrP, with DP results attached (dp_max 120 each):
 *
 *   0  best      chrP:[100,250)  query [0,150)  score 150, self-parented
 *   1  same      chrP:[100,250)  query [0,150)  score 140, parent 0
 *
 * Two chains can extend to the same alignment.  mb_set_parent() counts the
 * duplicate's chain score in subsc but not its DP score in dp_max2, so
 * xsub_sc is 140 and xsub_dp stays 0.
 *
 * Prints "n=<hits kept> xsub_sc=<hit 0's xsub_sc>", plus " xsub_dp=<hit 0's
 * xsub_dp>" in the dpsplit and duplicate modes. */
static int64_t find_ctg(const l2b_t *l2b, const char *name)
{
	int64_t tid;
	for (tid = 0; tid < (int64_t)l2b->n_ctg; ++tid)
		if (strcmp(l2b->ctg[tid].name, name) == 0) return tid;
	return -1;
}

int main(int argc, char **argv)
{
	char buf[1024];
	l2b_t *l2b;
	mb_hit_t h[4];
	int64_t tid, alt_tid;
	int i, n = 3, tandem = argc == 4 && strcmp(argv[2], "tandem") == 0;
	int bridge = argc == 3 && strcmp(argv[2], "bridge") == 0;
	int survivor = bridge || (argc == 3 && strcmp(argv[2], "survivor") == 0), duplicate = argc == 3 && strcmp(argv[2], "duplicate") == 0;
	int dpsplit = argc == 3 && strcmp(argv[2], "dpsplit") == 0;
	int split = dpsplit || (argc == 3 && strcmp(argv[2], "split") == 0), disjoint = argc == 3 && strcmp(argv[2], "disjoint") == 0;
	if (argc < 2 || (argc > 2 && !tandem && !survivor && !duplicate && !split && !disjoint)) {
		fprintf(stderr, "usage: ex-selsub-check <idxprefix> [tandem <lift_tol>|survivor|bridge|split|disjoint|dpsplit|duplicate]\n");
		return 2;
	}
	snprintf(buf, sizeof buf, "%s.l2b", argv[1]);
	if ((l2b = l2b_load(buf)) == 0) { fprintf(stderr, "no l2b\n"); return 2; }
	snprintf(buf, sizeof buf, "%s.alt", argv[1]);
	if (l2b_set_alt(l2b, buf) <= 0) { fprintf(stderr, "no usable ALT records in %s\n", buf); l2b_destroy(l2b); return 1; }
	if ((tid = find_ctg(l2b, "chrP")) < 0) { fprintf(stderr, "no chrP\n"); l2b_destroy(l2b); return 2; }
	memset(h, 0, sizeof h);
	for (i = 0; i < 4; ++i) h[i].tid = tid, h[i].id = i, h[i].hash = i + 1, h[i].grp = i;
	if (tandem) {
		if ((alt_tid = find_ctg(l2b, "chrP_alt")) < 0 || !l2b->ctg[alt_tid].is_alt) { fprintf(stderr, "no ALT chrP_alt\n"); l2b_destroy(l2b); return 2; }
		for (i = 0; i < 3; ++i) h[i].qs = 0, h[i].qe = 130, h[i].score = 130, h[i].parent = 0;
		h[0].ts = 310, h[0].te = 440;
		h[1].ts = 460, h[1].te = 590;
		h[2].tid = alt_tid, h[2].is_alt = 1, h[2].ts = 60, h[2].te = 190;
		mb_select_sub(0, 0.8f, 60, 0, &n, h, l2b, atoi(argv[3]));
		printf("n=%d xsub_sc=%d\n", n, h[0].xsub_sc);
		l2b_destroy(l2b);
		return 0;
	}
	if (survivor) {
		tid = find_ctg(l2b, "chrQ"), alt_tid = find_ctg(l2b, "chrQ_alt");
		if (tid < 0 || alt_tid < 0 || !l2b->ctg[alt_tid].is_alt) { fprintf(stderr, "no chrQ or ALT chrQ_alt\n"); l2b_destroy(l2b); return 2; }
		if (bridge) n = 4;
		for (i = 0; i < 4; ++i) h[i].tid = alt_tid, h[i].is_alt = 1, h[i].qs = 0, h[i].qe = 300, h[i].score = i == 0? 300 : 200, h[i].parent = 0;
		h[1].tid = tid, h[1].is_alt = 0;
		h[0].ts = 100, h[0].te = 400;
		h[1].ts = 110, h[1].te = 410;
		h[2].ts = 90,  h[2].te = 390;
		h[3].ts = 105, h[3].te = 405, h[3].parent = 3;
		mb_select_sub(0, 0.8f, 60, 0, &n, h, l2b, MB_LIFT_TOL);
		printf("n=%d xsub_sc=%d\n", n, h[0].xsub_sc);
		l2b_destroy(l2b);
		return 0;
	}
	if (split || disjoint) {
		tid = find_ctg(l2b, "chrQ"), alt_tid = find_ctg(l2b, "chrQ_alt");
		if (tid < 0 || alt_tid < 0 || !l2b->ctg[alt_tid].is_alt) { fprintf(stderr, "no chrQ or ALT chrQ_alt\n"); l2b_destroy(l2b); return 2; }
		h[0].tid = tid, h[0].ts = 300, h[0].te = 600, h[0].qs = 0, h[0].qe = 300, h[0].score = 300, h[0].parent = 0;
		h[1].tid = alt_tid, h[1].is_alt = 1, h[1].ts = 50, h[1].te = 200, h[1].parent = 1;
		h[1].qs = split? 299 : 300, h[1].qe = h[1].qs + 150, h[1].score = split? 150 : 240;
		h[2].tid = tid, h[2].ts = 50, h[2].te = 350, h[2].qs = 0, h[2].qe = split? 300 : 301, h[2].score = 230, h[2].parent = 0;
		if (dpsplit) {
			static const int32_t dp[3] = {300, 150, 220};
			h[1].score = 240;
			for (i = 0; i < 3; ++i) {
				if ((h[i].p = (mb_extra_t*)calloc(1, sizeof(mb_extra_t))) == 0) return 2;
				h[i].p->dp_max = dp[i];
			}
		}
		mb_select_sub(0, 0.8f, 60, 0, &n, h, l2b, MB_LIFT_TOL);
		if (dpsplit) {
			printf("n=%d xsub_sc=%d xsub_dp=%d\n", n, h[0].xsub_sc, h[0].xsub_dp);
			for (i = 0; i < n; ++i) free(h[i].p);
		} else printf("n=%d xsub_sc=%d\n", n, h[0].xsub_sc);
		l2b_destroy(l2b);
		return 0;
	}
	if (duplicate) {
		n = 2;
		for (i = 0; i < n; ++i) {
			h[i].ts = 100, h[i].te = 250, h[i].qs = 0, h[i].qe = 150, h[i].score = 150 - 10 * i, h[i].parent = 0;
			if ((h[i].p = (mb_extra_t*)calloc(1, sizeof(mb_extra_t))) == 0) return 2;
			h[i].p->dp_max = 120;
		}
		mb_select_sub(0, 0.8f, 60, 0, &n, h, l2b, MB_LIFT_TOL);
		printf("n=%d xsub_sc=%d xsub_dp=%d\n", n, h[0].xsub_sc, h[0].xsub_dp);
		for (i = 0; i < n; ++i) free(h[i].p);
		l2b_destroy(l2b);
		return 0;
	}
	h[0].ts = 100, h[0].te = 250, h[0].qs = 0,   h[0].qe = 150, h[0].score = 150, h[0].parent = 0;
	h[1].ts = 600, h[1].te = 750, h[1].qs = 150, h[1].qe = 300, h[1].score = 140, h[1].parent = 1;
	h[2].ts = 600, h[2].te = 750, h[2].qs = 0,   h[2].qe = 150, h[2].score = 145, h[2].parent = 0;
	mb_select_sub(0, 0.8f, 60, 0, &n, h, l2b, MB_LIFT_TOL);
	printf("n=%d xsub_sc=%d\n", n, h[0].xsub_sc);
	l2b_destroy(l2b);
	return 0;
}
