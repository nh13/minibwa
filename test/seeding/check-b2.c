// The cp_occ (bwa-mem3) backend must find the intervals of the native one, and its SA positions must
// spell the seeds. SAM from the aligner shows a lost interval only if it mattered. SA rows are numbered
// differently in the two indexes, so intervals are compared by span and size.
#define NO_N_RUN 1
#include "common.h"
#include "b2idx.h"

static int skip(int32_t i) { return i % 7 < 2; } // reads that run off an end of the text, where the native search has false hits (lh3/minibwa#77)

int main(int argc, char *argv[])
{
	static const int32_t opt[][3] = { // min_len, max_sub_occ, min_sub_occ
		{ 19, 10, 1 }, { 19, 500, 3 }, { 19, 0, 1 }, { 11, 10, 1 }, { 9, 50, 1 }, { 31, 10, 1 }
	};
	static const int32_t max_occ[] = { 500, 50, 7, 1 };
	mb_idx_t idx, idx2;
	reads_t r;
	int32_t i, j, n_opt = sizeof opt / sizeof opt[0], n_split = 0, n_sampled = 0;
	int64_t tot[6] = { 0 }, n_pos = 0;
	if (argc == 3) return write_genome(argv[2]);
	idx = idx2 = load_index(argv[1]);
	mb_bwt_cache(idx.bwt, 10);
	idx2.bwt = 0; // so that nothing falls back to the native index
	idx2.b2 = mb_b2_load(argv[1]);
	if (idx2.b2 == 0) DIE("cannot load the bwa-mem3 index");
	r = make_reads(idx.l2b, 3000);
	for (j = 0; j < n_opt; ++j) {
		mb_sai_v *v = calloc(r.n, sizeof(mb_sai_v)), *w = calloc(r.n, sizeof(mb_sai_v));
		void *km = km_init();
		mb_seed_intv_batch(km, &idx, r.n, r.len, r.seq, opt[j][0], opt[j][1], opt[j][2], v);
		mb_seed_intv_batch(km, &idx2, r.n, r.len, r.seq, opt[j][0], opt[j][1], opt[j][2], w);
		for (i = 0; i < r.n; ++i) {
			size_t k;
			if (skip(i)) continue;
			sort_sai(&v[i]), sort_sai(&w[i]);
			if (v[i].n != w[i].n) DIE("-k %d --max-sub-occ %d, read %d: %d intervals, expected %d", opt[j][0], opt[j][1], i, (int)w[i].n, (int)v[i].n);
			for (k = 0; k < v[i].n; ++k)
				if (v[i].a[k].info != w[i].a[k].info || v[i].a[k].size != w[i].a[k].size) DIE("read %d: interval %d differs", i, (int)k);
			tot[j] += v[i].n;
		}
		free(v), free(w);
		km_destroy(km);
	}
	if (tot[0] - tot[2] < 100) DIE("only %ld sub-SMEMs", (long)(tot[0] - tot[2]));
	for (j = 0; j < 4; ++j) {
		mb_sai_v *v = calloc(r.n, sizeof(mb_sai_v));
		void *km = km_init();
		int64_t n_sa, m = 0;
		uint64_t *sa;
		mb_seed_intv_batch(km, &idx2, r.n, r.len, r.seq, 19, 10, 1, v);
		sa = mb_seed_sa(km, &idx2, r.n, v, max_occ[j], &n_sa);
		if (n_sa > 4096) ++n_split; // the rows took more than one mb_b2_sa_batch() call
		for (i = 0; i < r.n; ++i) {
			size_t k, k0, l;
			for (k0 = 0, k = 1; k <= v[i].n; ++k) { // intervals over the same rows share their SA values
				const mb_sai_t *p = &v[i].a[k0];
				int64_t t, n;
				if (k < v[i].n && v[i].a[k].x[0] == p->x[0] && v[i].a[k].size == p->size) continue;
				n = p->size < (uint64_t)max_occ[j]? (int64_t)p->size : max_occ[j];
				if ((uint64_t)n < p->size) ++n_sampled;
				for (t = m; t < m + n; ++t) {
					int64_t u;
					for (u = m; u < t; ++u)
						if (sa[u] == sa[t]) DIE("-c %d, read %d: position %ld is repeated", max_occ[j], i, (long)sa[t]);
					for (l = k0; l < k; ++l) {
						int32_t q, qs = v[i].a[l].info >> 32, qe = (int32_t)v[i].a[l].info;
						for (q = qs; q < qe; ++q)
							if (text_base(idx.l2b, sa[t] + (q - qs)) != r.seq[i][q]) DIE("-c %d, read %d: position %ld does not spell [%d,%d)", max_occ[j], i, (long)sa[t], qs, qe);
					}
				}
				m += n, k0 = k;
			}
		}
		if (m != n_sa) DIE("-c %d: %ld SA values, expected %ld", max_occ[j], (long)n_sa, (long)m);
		n_pos += n_sa;
		kfree(km, sa), free(v);
		km_destroy(km);
	}
	if (n_split == 0 || n_sampled == 0) DIE("no batch was split or no interval was sampled");
	mb_b2_destroy(idx2.b2);
	printf("PASS cp-occ-backend: %d reads, %ld intervals, %ld SA positions\n", r.n, (long)(tot[0] + tot[1] + tot[2] + tot[3] + tot[4] + tot[5]), (long)n_pos);
	return 0;
}
