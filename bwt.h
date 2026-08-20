#ifndef MB_BWT_H
#define MB_BWT_H

#include <stdint.h>
#include <stddef.h>

#define MB_MAGIC "MBW\2"
#define MB_SA_KNOWN (1ULL<<63) // x[1]^MB_SA_KNOWN is the text position of row x[0] of a size-1 SMEM; mb_bwt_sa_batch() strips it and skips the walk

typedef struct {
	uint64_t x[2];
	uint64_t size, info;
} mb_sai_t;

typedef struct {
	uint64_t primary; // S^{-1}(0), or the primary index of BWT
	uint64_t L2[5]; // C(), cumulative count
	uint64_t seq_len; // sequence length
	uint64_t data_len;
	uint64_t *data; // BWT
	uint32_t pre_len;
	mb_sai_t *pre;
	// suffix array
	uint32_t sa_bit; // sample rate: 1/(1<<sa_bit)
	uint64_t n_sa;
	uint64_t *sa;
	// mmap
	void *mmap; // mmap pointer
	size_t mmap_len; // mmap length (for munmap)
} mb_bwt_t;

typedef struct { size_t n, m; mb_sai_t *a; } mb_sai_v;

typedef struct {
	// input before calling
	int32_t min_len, min_occ;
	int32_t st, en;
	const uint8_t *q;
	mb_sai_v *v; // output; v->n is not set to 0
	// internal state
	int32_t stage;
	int32_t x, i;
	uint32_t kmer; // for k-mer cache, or the number of SA-walk steps in stage 7
	mb_sai_t p; // x[1]: a text position | MB_SA_KNOWN if that bit is set, otherwise a BWT row; info: an SA row, then a text position, in stages 7-8
} mb_smem_entry_t;

// fill slot s with the next job and return 1, or return 0 if there is none. fin=1 if s holds a job that
// has just finished, which may be read before s is overwritten; fin=0 if s holds no job that has not
// been reported. A slot left empty is offered again, with fin=0, whenever another job finishes.
typedef int (*mb_smem_feed_f)(void *data, mb_smem_entry_t *s, int fin);

#ifdef __cplusplus
extern "C" {
#endif

extern int mb_verbose;

mb_bwt_t *mb_bwt_init(void);
void mb_bwt_destroy(mb_bwt_t *bwt);
mb_bwt_t *mb_bwt_load_raw(const char *fn); // from raw bwt_gen.c output
int mb_bwt_save(const char *fn, const mb_bwt_t *bwt);
mb_bwt_t *mb_bwt_load(const char *fn);
mb_bwt_t *mb_bwt_load_mmap(const char *fn, int preload);
mb_bwt_t *mb_bwt_init_from_raw(int is_byte, const void *raw_, uint64_t len, uint64_t primary);
mb_bwt_t *mb_bwt_init_from_inverted_sa(const uint8_t *a, int64_t len, int64_t primary, int n_thread);

#define MB_SA_MAGIC "MSA\1"   /* 4 bytes: 'M','S','A',0x01 */
int         mb_bwt_save_sa(const char *fn, const mb_bwt_t *bwt);   /* write sidecar from bwt->sa/sa_bit/n_sa */
int         mb_bwt_load_sa(mb_bwt_t *bwt, const char *fn);          /* attach sidecar SA to a loaded BWT (0=ok) */
mb_bwt_t   *mb_bwt_load_nosa(const char *fn);                      /* heap-load BWT only; sa_bit=-1, sa=NULL, n_sa=0 */

void mb_bwt_cache(mb_bwt_t *bwt, int32_t len);
#ifndef MB_PRE12_MIN_LEN // test/seeding/test-kmer.sh lowers it
#define MB_PRE12_MIN_LEN (1ULL<<30)
#endif
static inline int32_t mb_bwt_pre_len(uint64_t seq_len) { return seq_len >= MB_PRE12_MIN_LEN? 12 : 10; } // k-mer length for mb_bwt_cache(); the 12-mer table takes 512MB, the 10-mer one 32MB
uint64_t mb_bwt_rank11(const mb_bwt_t *bwt, uint64_t k, uint8_t c);
void mb_bwt_rank1a(const mb_bwt_t *bwt, uint64_t k, uint64_t cnt[4]);
void mb_bwt_rank2a(const mb_bwt_t *bwt, uint64_t k, uint64_t l, uint64_t cntk[4], uint64_t cntl[4]);

void mb_bwt_extend(const mb_bwt_t *bwt, const mb_sai_t *ik, mb_sai_t ok[4], int is_back);
void mb_bwt_count_kmer(const mb_bwt_t *bwt, int32_t depth, mb_sai_t *a);
int64_t mb_bwt_smem(const mb_bwt_t *f, uint32_t len, const uint8_t *q, int64_t x, int64_t min_len, int64_t min_occ, mb_sai_t *p);
void mb_bwt_smem_batch(void *km, const mb_bwt_t *bwt, int32_t n, mb_smem_entry_t *a);
// pac: NULL, or the packed text to extend size-1 SMEMs along. It needs bwt->sa and a BWT text that is exactly pac followed
// by its reverse complement (so no methylation index); x[1] of a size-1 SMEM may then carry MB_SA_KNOWN.
void mb_bwt_smem_feed(void *km, const mb_bwt_t *bwt, const uint64_t *pac, int32_t n, mb_smem_entry_t *a, mb_smem_feed_f feed, void *data);

void mb_bwt_gen_sa(mb_bwt_t *bwt, uint32_t sa_bit);
uint64_t mb_bwt_sa(const mb_bwt_t *bwt, uint64_t k);
void mb_bwt_sa_batch(void *km, const mb_bwt_t *bwt, int64_t n, uint64_t *x);

static inline void mb_bwt_set_intv(const mb_bwt_t *bwt, int c, mb_sai_t *ik)
{
	ik->x[0] = bwt->L2[c] + 1; // +1 for the missing sentinel
	ik->x[1] = bwt->L2[3-c] + 1;
	ik->size = bwt->L2[c+1] - bwt->L2[c];
	ik->info = 0;
}
#ifdef __cplusplus
}
#endif

#endif
