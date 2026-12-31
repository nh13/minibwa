// A short-read extension window whose score budget, l*a, exceeds INT32_MAX must still span a deletion.
// The map command rejects a match score this large, so set it through the library. The matrix keeps the
// low byte of a, i.e. 2, so the scores themselves stay small.
// Usage: check-window <idxPrefix> <reads.fq>; in each read, a 30 bp deletion separates a 60 bp anchor from a 110 bp tail.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <zlib.h>
#include "minibwa.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

static int check(const mb_idx_t *idx, const kseq_t *ks, int32_t pen_clip)
{
	mb_opt_t opt;
	mb_hit_t *hit;
	int32_t i, n_hit, ok;
	mb_opt_init(&opt);
	opt.a = 22020098; // 0x1500002; 110 * a > INT32_MAX
	opt.min_dp_max = -20; // this is multiplied by a, so a positive value would drop the hit
	opt.pen_clip5 = opt.pen_clip3 = pen_clip;
	hit = mb_map(&opt, idx, ks->seq.l, ks->seq.s, 0, &n_hit, 0, ks->name.s);
	ok = n_hit == 1 && hit[0].p && hit[0].qs == 0 && hit[0].qe == (int32_t)ks->seq.l && hit[0].p->n_cigar == 3
		&& hit[0].p->cigar[1] == (30<<4 | MB_CIGAR_DEL);
	printf("%s window %s pen_clip=%d ", ok? "ok  " : "FAIL", ks->name.s, pen_clip);
	for (i = 0; i < n_hit; ++i) {
		uint32_t k;
		printf("%d..%d:", hit[i].qs, hit[i].qe);
		for (k = 0; hit[i].p && k < hit[i].p->n_cigar; ++k)
			printf("%d%c", hit[i].p->cigar[k]>>4, MB_CIGAR_STR[hit[i].p->cigar[k]&0xf]);
		free(hit[i].p);
	}
	printf(" (expected the whole read with a 30 bp deletion)\n");
	free(hit);
	return !ok;
}

int main(int argc, char *argv[])
{
	mb_idx_t *idx;
	gzFile fp;
	kseq_t *ks;
	int n_fail = 0, n = 0;
	if (argc != 3 || (idx = mb_idx_load(argv[1], 0)) == 0 || (fp = gzopen(argv[2], "r")) == 0) {
		fprintf(stderr, "Usage: check-window <idxPrefix> <reads.fq>\n");
		return 1;
	}
	ks = kseq_init(fp);
	for (; kseq_read(ks) >= 0; ++n)
		n_fail += check(idx, ks, 0) + check(idx, ks, 100);
	kseq_destroy(ks);
	gzclose(fp);
	mb_idx_destroy(idx);
	if (n != 4) printf("FAIL window: %d reads, expected 4\n", n);
	return n_fail > 0 || n != 4;
}
