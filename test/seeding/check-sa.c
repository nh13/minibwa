// mb_seed_sa() over a batch of reads must give each read the anchors mb_anchor() finds on its own,
// from the rows that stock samples. The other modes write the input of test-sa.sh.
#include "common.h"

// reads of 3.5-20 kb with 0.1-5% errors, as FASTA for the aligner
static int write_long(const l2b_t *l2b, const char *fn, int32_t n)
{
	int64_t tot = l2b->tot_len * 2;
	int32_t i, j;
	FILE *fp = fopen(fn, "w");
	if (fp == 0) return 1;
	for (i = 0; i < n; ++i) {
		int32_t len = 3500 + rnd(16501), mis = i % 3 == 0? 1000 : i % 3 == 1? 100 : 20;
		int64_t st = rnd(tot - len);
		fprintf(fp, ">l%d\n", i);
		for (j = 0; j < len; ++j)
			fputc("ACGT"[rnd(mis) == 0? rnd(4) : text_base(l2b, st + j)], fp);
		fputc('\n', fp);
	}
	return fclose(fp) != 0;
}

int main(int argc, char *argv[])
{
	static const int32_t max_occ[] = { 0, 1, 7, 250, 1000 };
	mb_idx_t idx;
	reads_t r;
	int32_t i, j, n_opt = sizeof max_occ / sizeof max_occ[0];
	int64_t n_split = 0;
	if (argc == 3) return write_genome(argv[2]);
	idx = load_index(argv[1]);
	if (argc == 5) return write_pairs(idx.l2b, argv[2], argv[3], 1500) || write_long(idx.l2b, argv[4], 60);
	mb_bwt_cache(idx.bwt, 10);
	r = make_reads(idx.l2b, 1000);
	for (j = 0; j < n_opt; ++j) {
		void *km = km_init();
		mb_sai_v *v = kcalloc(km, r.n, sizeof(mb_sai_v)), *w = kcalloc(km, r.n, sizeof(mb_sai_v));
		int64_t n_sa, n_exp = 0;
		uint64_t *sa, *p;
		mb_seed_intv_batch(km, idx.bwt, r.n, r.len, r.seq, 19, 10, 1, v);
		mb_seed_intv_batch(km, idx.bwt, r.n, r.len, r.seq, 19, 10, 1, w);
		sa = p = mb_seed_sa(km, idx.bwt, r.n, v, max_occ[j], &n_sa);
		if (n_sa > 4096) ++n_split; // the rows took more than one mb_bwt_sa_batch() call
		for (i = 0; i < r.n; ++i) {
			mb_anchor_v a = { 0, 0, 0 }, b = { 0, 0, 0 };
			int32_t l;
			uint64_t row;
			size_t k;
			for (k = 0; k < v[i].n; ++k) { // sort_dedup() leaves intervals of the same rows next to each other
				const mb_sai_t *t = &v[i].a[k];
				if (k > 0 && t->x[0] == t[-1].x[0] && t->size == t[-1].size) continue;
				for (l = 0, row = 0; row < t->size && l < max_occ[j]; ++l) { // the sampling of stock mb_anchor(): all rows, or max_occ spread over them
					int64_t step = (t->size - row) / (max_occ[j] - l);
					if (sa[n_exp + l] != mb_bwt_sa(idx.bwt, t->x[0] + row)) DIE("-c %d, read %d: wrong text position", max_occ[j], i);
					row += t->size <= max_occ[j] || step < 1? 1 : step;
				}
				n_exp += t->size < max_occ[j]? t->size : max_occ[j];
			}
			mb_anchor(km, &idx, &v[i], &p, 19, r.len[i], r.seq[i], L2B_METH_NONE, max_occ[j], &a);
			mb_anchor(km, &idx, &w[i], 0, 19, r.len[i], r.seq[i], L2B_METH_NONE, max_occ[j], &b);
			if (p != sa + n_exp) DIE("-c %d, read %d: took %ld rows, expected %ld", max_occ[j], i, (long)(p - sa), (long)n_exp);
			if (a.n != b.n || (a.n && memcmp(a.a, b.a, a.n * sizeof(mb_anchor_t)) != 0)) DIE("-c %d, read %d: anchors differ", max_occ[j], i);
			kfree(km, a.a), kfree(km, b.a);
		}
		if (n_exp != n_sa) DIE("-c %d: %ld rows left over", max_occ[j], (long)(n_sa - n_exp));
		km_destroy(km);
	}
	if (n_split == 0) DIE("the reads never fill more than one mb_bwt_sa_batch() call");
	printf("PASS sa-cross-read: %d reads, %d settings of -c\n", r.n, n_opt);
	return 0;
}
