// Built by idx-len-b2.sh. Loads <prefix> as a cp_occ index, with stand-ins for the bwa-mem3 side, once
// with the .l2b at the prefix and once with the reference rebuilt from .pac/.ann (here: from argv[2]).
#include <stdio.h>
#include <string.h>
#include "mbpriv.h"
#include "regime.h"
#include "b2idx.h"

static const char *fn_ref;
static int fake_b2, n_open, n_rebuilt;

void *mb_b2_load(const char *prefix) { (void)prefix; ++n_open; return &fake_b2; }
void mb_b2_destroy(void *b2) { if (b2) --n_open; }
int mb_b2_load_bns(const char *prefix, void **bns, uint8_t **pac, int64_t *l_pac) { (void)prefix; *bns = 0, *pac = 0, *l_pac = 0; return 0; }
void mb_b2_free_bns(void *bns, uint8_t *pac) { (void)bns, (void)pac; }
l2b_t *l2b_from_bns(const void *bns, const uint8_t *pac, int64_t l_pac) { (void)bns, (void)pac, (void)l_pac; ++n_rebuilt; return l2b_load(fn_ref); } // renamed by idx-len-b2.sh
int mb_b2_check_ref(const char *prefix, const l2b_t *l2b, int check_bases) { (void)prefix, (void)l2b, (void)check_bases; return 0; }
int mb_b2_probe_ref(void *b2, const l2b_t *l2b, const char *prefix) { (void)b2, (void)l2b, (void)prefix; return 0; }
int mb_b2_peek_sa_intv(const char *prefix) { (void)prefix; return 8; }
void mb_b2_load_oom(void) {}
void mb_b2_smem_feed(void *km, void *b2, int32_t n, mb_smem_entry_t *a, mb_smem_feed_f feed, void *data) { (void)km, (void)b2, (void)n, (void)a, (void)feed, (void)data; }
void mb_b2_sa_batch(void *km, void *b2, int64_t n, uint64_t *a) { (void)km, (void)b2, (void)n, (void)a; }

int main(int argc, char *argv[])
{
	mb_regime_t rg;
	mb_idx_t *idx;
	if (argc < 3) return 2;
	fn_ref = argv[2];
	memset(&rg, 0, sizeof rg);
	rg.backend = MB_BACKEND_CP_OCC;
	idx = mb_idx_load_regime(argv[1], &rg, 0, 0);
	printf("%s, %s\n", n_rebuilt? "rebuilt" : ".l2b", idx? "loaded" : "refused");
	mb_idx_destroy(idx);
	if (n_open != 0) { fprintf(stderr, "FAIL: the bwa-mem3 index was not closed\n"); return 1; }
	return 0;
}
