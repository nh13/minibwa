// An index read by several threads must equal the one read by one thread, and a short file must still be rejected.
// test-load.sh builds this with a small KOM_FREAD_BLK, as the generated index is far smaller than one real block.
#include "common.h"
#include "kommon.h"
#include "kthread.h"

static int n_par = 0; // number of parallel loops run

static void count_for(int n_threads, void (*func)(void*,long,int), void *data, long n)
{
	++n_par;
	kt_for(n_threads, func, data, n);
}

static uint8_t *slurp(const char *fn, long *len)
{
	uint8_t *a;
	FILE *fp = fopen(fn, "rb");
	if (fp == 0 || fseek(fp, 0, SEEK_END) != 0 || (*len = ftell(fp)) <= 0) DIE("failed to read %s", fn);
	rewind(fp);
	a = malloc(*len);
	if (a == 0 || fread(a, 1, *len, fp) != (size_t)*len) DIE("failed to read %s", fn);
	fclose(fp);
	return a;
}

static void write_part(const char *fn, const uint8_t *a, long len)
{
	FILE *fp = fopen(fn, "wb");
	if (fp == 0 || fwrite(a, 1, len, fp) != (size_t)len || fclose(fp) != 0) DIE("failed to write %s", fn);
}

// read all but the first and last 3 bytes of a stream in one call, with buffered reads around it
static void check_read(FILE *fp, const uint8_t *a, long len, int want_par, const char *what)
{
	uint8_t *b = calloc(len + 16, 1);
	int n0 = n_par;
	if (fp == 0 || fread(b, 1, 3, fp) != 3) DIE("%s: failed to read", what);
	if (kom_fread_huge(fp, len - 6, b + 3) != (uint64_t)(len - 6)) DIE("%s: short read", what);
	if ((n_par > n0) != want_par) DIE("%s: %s in parallel", what, want_par? "not read" : "read");
	if (fread(b + len - 3, 1, 16, fp) != 3) DIE("%s: wrong position after the read", what);
	if (memcmp(a, b, len) != 0) DIE("%s: wrong bytes", what);
	free(b);
}

int main(int argc, char *argv[])
{
	static const char *ext[] = { ".mbw", ".l2b" };
	char fn[2][1024], bad[1024], cmd[1100];
	mb_bwt_t *b1, *b4;
	l2b_t *l1, *l4;
	long len[2], j;
	int i, k;
	if (argc == 3) return write_genome(argv[2]);
	for (i = 0; i < 2; ++i) snprintf(fn[i], sizeof(fn[i]), "%s%s", argv[1], ext[i]);
	snprintf(bad, sizeof(bad), "%s.bad", argv[1]);

	b1 = mb_bwt_load(fn[0]), l1 = l2b_load(fn[1]);
	if (b1 == 0 || l1 == 0) DIE("failed to load the index");
	kom_for_nt = 4, kom_for_func = count_for;
	b4 = mb_bwt_load(fn[0]);
	if (n_par != 2) DIE("%d of the BWT and the SA were read in parallel", n_par);
	l4 = l2b_load(fn[1]);
	if (n_par != 3) DIE("the reference was not read in parallel");
	if (b4 == 0 || l4 == 0) DIE("failed to load the index with threads");
	if (b1->sa == 0 || b1->primary != b4->primary || b1->seq_len != b4->seq_len || b1->data_len != b4->data_len || b1->n_sa != b4->n_sa || b1->sa_bit != b4->sa_bit
		|| memcmp(b1->L2, b4->L2, sizeof(b1->L2)) != 0 || memcmp(b1->data, b4->data, b1->data_len * 8) != 0 || memcmp(b1->sa, b4->sa, b1->n_sa * 8) != 0)
		DIE("the BWT differs with threads");
	if (l1->tot_len != l4->tot_len || l1->n_pac != l4->n_pac || l1->n_ctg != l4->n_ctg || memcmp(l1->pac, l4->pac, l1->n_pac * 8) != 0 || strcmp(l1->ctg[1].name, l4->ctg[1].name) != 0)
		DIE("the reference differs with threads");

	for (i = 0; i < 2; ++i) {
		uint8_t *a = slurp(fn[i], &len[i]);
		check_read(fopen(fn[i], "rb"), a, len[i], 1, "file");
		snprintf(cmd, sizeof(cmd), "cat '%s'", fn[i]);
		check_read(popen(cmd, "r"), a, len[i], 0, "pipe");
		for (k = 1; k < 4; ++k) { // cut in the first or the last large array
			void *p;
			j = i == 0 && k == 3? len[i] - 1 : len[i] * k / 4;
			write_part(bad, a, j);
			p = i == 0? (void*)mb_bwt_load(bad) : (void*)l2b_load(bad);
			if (p) DIE("%s cut to %ld of %ld bytes was accepted", ext[i], j, len[i]);
		}
		free(a);
	}
	printf("PASS index-load-threads: %d parallel reads\n", n_par);
	return 0;
}
