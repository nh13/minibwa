// mb_seed_intv_batch() must give each read the intervals of mb_seed_intv(), in any order.
#include "common.h"

int main(int argc, char *argv[])
{
	static const int32_t opt[][3] = { // min_len, max_sub_occ, min_sub_occ
		{ 19, 10, 1 }, { 19, 10, 2 }, { 19, 500, 3 }, { 19, 0, 1 }, { 11, 10, 1 }, { 9, 50, 1 }, { 31, 10, 1 }
	};
	mb_idx_t idx;
	reads_t r;
	int32_t i, j, n_sub = 0, n_many = 0, n_opt = sizeof opt / sizeof opt[0];
	int64_t tot[8] = { 0 };
	if (argc == 3) return write_genome(argv[2]);
	idx = load_index(argv[1]);
	mb_bwt_cache(idx.bwt, 10);
	r = make_reads(idx.l2b, 3000);
	for (j = 0; j < n_opt; ++j) {
		mb_sai_v *v = calloc(r.n, sizeof(mb_sai_v)), u = { 0, 0, 0 };
		void *km = km_init();
		mb_seed_intv_batch(km, idx.bwt, r.n, r.len, r.seq, opt[j][0], opt[j][1], opt[j][2], v);
		for (i = 0; i < r.n; ++i) {
			size_t k;
			mb_seed_intv(0, idx.bwt, r.len[i], r.seq[i], opt[j][0], opt[j][1], opt[j][2], &u);
			sort_sai(&u), sort_sai(&v[i]);
			if (u.n != v[i].n) DIE("-k %d --max-sub-occ %d --min-sub-occ %d, read %d: %d intervals, expected %d", opt[j][0], opt[j][1], opt[j][2], i, (int)v[i].n, (int)u.n);
			for (k = 0; k < u.n; ++k)
				if (cmp_sai(&u.a[k], &v[i].a[k]) != 0) DIE("read %d: interval %d differs", i, (int)k);
			tot[j] += u.n, n_many += u.n > 64;
		}
		free(u.a), free(v);
		km_destroy(km);
	}
	if (n_many == 0) DIE("no read has more intervals than are preallocated");
	n_sub = tot[0] - tot[3];
	if (n_sub <= 0 || tot[1] >= tot[0]) DIE("the reads do not exercise the second pass or --min-sub-occ");
	printf("PASS smem-queue: %d reads, %d settings, %d sub-SMEMs\n", r.n, n_opt, n_sub);
	return 0;
}
