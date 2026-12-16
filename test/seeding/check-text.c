// Extending a single-occurrence SMEM along the text must end where the BWT would, and the text
// position kept in x[1] must be the one the SA gives. Indexes that cannot use the text must not.
#include "common.h"

static int64_t compare(const mb_idx_t *idx, const reads_t *r, int32_t min_len, const char *what)
{
	mb_sai_v *v = calloc(r->n, sizeof(mb_sai_v)), u = { 0, 0, 0 };
	void *km = km_init();
	int64_t n_known = 0;
	int32_t i;
	mb_seed_intv_batch(km, idx, r->n, r->len, r->seq, min_len, 10, 1, v);
	for (i = 0; i < r->n; ++i) {
		size_t k;
		mb_seed_intv(0, idx->bwt, r->len[i], r->seq[i], min_len, 10, 1, &u);
		sort_sai(&u), sort_sai(&v[i]);
		if (u.n != v[i].n) DIE("%s, -k %d, read %d: %d intervals, expected %d", what, min_len, i, (int)v[i].n, (int)u.n);
		for (k = 0; k < u.n; ++k) {
			const mb_sai_t *p = &v[i].a[k];
			if (cmp_sai(&u.a[k], p) != 0) DIE("%s, -k %d, read %d: interval %d differs", what, min_len, i, (int)k);
			if (!(p->x[1] & MB_SA_KNOWN)) continue;
			++n_known;
			if (p->size != 1) DIE("%s, read %d: a text position for %d occurrences", what, i, (int)p->size);
			if ((p->x[1] ^ MB_SA_KNOWN) != mb_bwt_sa(idx->bwt, p->x[0])) DIE("%s, read %d: wrong text position", what, i);
		}
	}
	free(u.a), free(v);
	km_destroy(km);
	return n_known;
}

int main(int argc, char *argv[])
{
	static const int32_t min_len[] = { 19, 11, 31, 9 };
	mb_idx_t idx;
	reads_t r;
	int64_t n = 0;
	int32_t j;
	if (argc == 3) return write_genome(argv[2]);
	idx = load_index(argv[1]);
	mb_bwt_cache(idx.bwt, 10);
	r = make_reads(idx.l2b, 3000);
	for (j = 0; j < 4; ++j) n += compare(&idx, &r, min_len[j], "index");
	if (n < 1000) DIE("only %ld SMEMs were extended along the text", (long)n);
	idx.is_meth = 1;
	if (compare(&idx, &r, 19, "methylation index") != 0) DIE("walked to the text of a methylation index");
	idx.is_meth = 0;
	++idx.l2b->tot_len; // the BWT does not hold both strands of the reference, as after genbwt -1
	if (compare(&idx, &r, 19, "one-strand index") != 0) DIE("walked to the text of a one-strand index");
	--idx.l2b->tot_len;
	free(idx.bwt->sa); // as loaded from raw2bwt output
	idx.bwt->sa = 0, idx.bwt->n_sa = 0, idx.bwt->sa_bit = (uint32_t)-1;
	if (compare(&idx, &r, 19, "index without an SA") != 0) DIE("walked to the text without an SA");
	printf("PASS forward-text-ext: %d reads, %ld SMEMs extended along the text\n", r.n, (long)n);
	return 0;
}
