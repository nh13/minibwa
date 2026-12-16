// The k-mer table only sets where the backward pass starts, so any table length, and no table at
// all, must give the same intervals. The 12-mer table is built for genomes far larger than this one.
#include "common.h"
#include "kommon.h"
#include "kthread.h"

static int32_t n_par = 0; // number of parallel loops run

static void seed(const mb_idx_t *idx, const reads_t *r, int32_t min_len, int is_batch, mb_sai_v *v)
{
	int32_t i;
	if (is_batch) mb_seed_intv_batch(0, idx, r->n, r->len, r->seq, min_len, 10, 1, v);
	else for (i = 0; i < r->n; ++i) mb_seed_intv(0, idx->bwt, r->len[i], r->seq[i], min_len, 10, 1, &v[i]);
	for (i = 0; i < r->n; ++i) sort_sai(&v[i]);
}

static void par_for(int n_threads, void (*func)(void*,long,int), void *data, long n) { kt_for(n_threads, func, data, n); ++n_par; }

// compare the table built by one and four threads with extending each k-mer base by base
static void check_table(const mb_bwt_t *bwt, int32_t depth)
{
	int64_t x, n = 1LL << depth*2;
	mb_sai_t *t[2];
	int32_t i, j, n0 = n_par;
	for (j = 0; j < 2; ++j) {
		t[j] = malloc(n * sizeof(mb_sai_t));
		if (t[j] == 0) DIE("out of memory");
		memset(t[j], 0xff, n * sizeof(mb_sai_t));
		kom_for_nt = j == 0? 1 : 4, kom_for_func = par_for;
		mb_bwt_count_kmer(bwt, depth, t[j]);
	}
	kom_for_nt = 1;
	if (depth > 6 && n_par != n0 + 1) DIE("depth %d: %d tables built in parallel, expected 1", depth, n_par - n0);
	for (x = 0; x < n; x += depth < 11? 1 : 7) {
		mb_sai_t p, ok[4];
		mb_bwt_set_intv(bwt, x >> (depth-1)*2 & 3, &p); // the last base of the k-mer is in the highest bits
		for (i = depth - 2; i >= 0; --i)
			mb_bwt_extend(bwt, &p, ok, 1), p = ok[x >> i*2 & 3];
		for (j = 0; j < 2; ++j)
			if (t[j][x].x[0] != p.x[0] || t[j][x].x[1] != p.x[1] || t[j][x].size != p.size || t[j][x].info != 0)
				DIE("depth %d, %d threads: k-mer %ld differs", depth, j == 0? 1 : 4, (long)x);
	}
	free(t[0]), free(t[1]);
}

int main(int argc, char *argv[])
{
	static const int32_t min_len[] = { 19, 12, 11, 9 }, pre_len[] = { 10, 12, 12, 0, 0 }; // 0: the table could not be allocated
	mb_idx_t idx;
	reads_t r;
	int32_t i, j, l;
	int64_t n = 0;
	if (argc == 3) return write_genome(argv[2]);
	if (mb_bwt_pre_len((1ULL<<30) - 1) != 10 || mb_bwt_pre_len(1ULL<<30) != 12) DIE("wrong table length");
	idx = load_index(argv[1]);
	for (i = 1; i <= 12; ++i) check_table(idx.bwt, i);
	r = make_reads(idx.l2b, 1000);
	for (j = 0; j < 4; ++j) {
		mb_sai_v *v[5];
		for (l = 0; l < 5; ++l) { // the scalar search with the 10-mer table, then both searches without it
			if (pre_len[l]) mb_bwt_cache(idx.bwt, pre_len[l]);
			else free(idx.bwt->pre), idx.bwt->pre = 0;
			v[l] = calloc(r.n, sizeof(mb_sai_v));
			seed(&idx, &r, min_len[j], l == 2 || l == 4, v[l]);
			for (i = 0; i < r.n; ++i) {
				size_t k;
				if (v[l][i].n != v[0][i].n) DIE("-k %d, %d-mer table, read %d: %d intervals, expected %d", min_len[j], pre_len[l], i, (int)v[l][i].n, (int)v[0][i].n);
				for (k = 0; k < v[l][i].n; ++k)
					if (cmp_sai(&v[l][i].a[k], &v[0][i].a[k]) != 0) DIE("-k %d, %d-mer table, read %d: interval %d differs", min_len[j], pre_len[l], i, (int)k);
				n += v[l][i].n;
			}
		}
	}
	printf("PASS kmer12-table: %ld intervals\n", (long)n);
	return 0;
}
