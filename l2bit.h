#ifndef L2BIT_H
#define L2BIT_H

#include <stdint.h>
#include <stddef.h>

#define L2B_MAGIC "L2B\1"

typedef enum { L2B_METH_NONE=0, L2B_METH_C2T, L2B_METH_G2A } l2b_meth_t;

/* One aligned block from the .alt CIGAR (one M/=/X run).
 * Maps ALT positions [alt_st, alt_en) to primary positions [pri_st, pri_st+len)
 * (forward) or [pri_en-len, pri_en) traversed in reverse (rev). */
typedef struct {
	uint64_t alt_st, alt_en;   /* half-open interval on ALT contig */
	int64_t  pri_tid;           /* primary contig index */
	uint64_t pri_st, pri_en;   /* half-open interval on primary contig */
	uint8_t  rev;               /* 1 = ALT is RC-aligned to primary */
	uint64_t max_en;            /* max alt_en over lift[0..this]; set by l2b_set_alt() after sorting */
} l2b_lift_t;

typedef struct {
	char *name, *comm;
	uint64_t len, off;
	uint8_t  is_alt;            /* 1 if this contig appears as QNAME in the .alt file */
	uint32_t n_lift;            /* number of lift blocks */
	l2b_lift_t *lift;           /* sorted by alt_st; NULL when n_lift==0 */
} l2b_ctg_t;

typedef struct {
	uint64_t st, en;
} l2b_intv_t;

typedef struct {
	uint64_t tot_len;
	uint64_t n_ctg, m_ctg;
	uint32_t n_alt_ctg;         /* contigs with is_alt set; 0 when no .alt was loaded */
	l2b_ctg_t *ctg;
	uint64_t n_pac, m_pac;
	uint64_t n_ambi, m_ambi;
	uint64_t n_mask, m_mask;
	l2b_intv_t *ambi, *mask;
	uint64_t *pac;
	char *cat_name, *cat_comm;
	void *mmap; // mmap pointer
	size_t mmap_len; // mmap length (for munmap)
	uint64_t *bkt_ctg, *bkt_ambi; // per 1Mb bucket: first contig (at most n_ctg-1) and ambiguous interval ending after the bucket start
} l2b_t;

#ifdef __cplusplus
extern "C" {
#endif

l2b_t *l2b_load(const char *fn);
l2b_t *l2b_load_mmap(const char *fn, int preload);
void l2b_destroy(l2b_t *l2b);
int64_t l2b_intv2cid(const l2b_t *l2b, uint64_t st, uint64_t en, int64_t *cst, int *rev);
int64_t l2b_intv2cid_meth(const l2b_t *l2b, uint64_t st, uint64_t en, l2b_meth_t *mt, int64_t *cst, int *rev);
int64_t l2b_getseq(const l2b_t *l2b, int64_t tid, int64_t st, int64_t en, uint8_t *seq);
int64_t l2b_getambi(const l2b_t *l2b, int64_t tid, int64_t st, int64_t en, int32_t *n_ambi);
void l2b_meth_convert(l2b_meth_t mt, int64_t len, uint8_t *seq);

/* Load an ALT file (SAM), set l2b_ctg_t.is_alt and populate lift[] blocks for each
 * ALT contig.  Safe to call multiple times (re-entrant: frees old lift[] first).
 *
 * The file must have been made against this reference; one made against another
 * with the same names and lengths passes unless M5 tells them apart.  Its
 * contig names and lengths are checked against the index: every mapped record's
 * QNAME and RNAME must be index contigs, its CIGAR query length (M/I/S/=/X/H)
 * must equal the ALT contig's length, its reference span must fit the primary
 * contig, and each @SQ header line, if any, must carry SN and LN (and no tag of
 * SN, LN or M5 twice) and give an index contig with its length.  An @SQ line
 * with M5 must also give that contig's MD5 in the index, except that a contig
 * in which the index records ambiguous bases is only warned about (the index
 * keeps them all as N, so it cannot reproduce the FASTA's MD5 when they are
 * other IUPAC codes).  An index built by an older minibwa does not record a run
 * of ambiguous bases at the very end of a contig, so an M5 from the same FASTA
 * is refused for a contig whose only ambiguous bases are such a run, and only
 * warned about for one that has others too; rebuild the index.  The MD5 is
 * computed only for lines with M5, on up to 8 threads.  Every lift must end on
 * a primary (non-ALT) contig.  A file that fails any of these is refused whole.
 * A record that is merely malformed (bad FLAG, POS or CIGAR syntax, a clip
 * between aligned blocks, or no aligned block) is skipped.
 *
 * Returns the number of ALT records loaded (a contig may carry several; the
 * contig count is l2b->n_alt_ctg), -1 on a file error or when out of memory, -2
 * if the file does not match the index, or -3 if it is not a valid ALT file (an
 * @SQ line without SN or LN or with a repeated SN, LN or M5, or a lift onto an
 * ALT contig); the reason is
 * printed to stderr.  On a negative return no ALT table is left loaded. */
int l2b_set_alt(l2b_t *l2b, const char *fn);

/* Map (alt_tid, alt_pos) to (pri_tid, pri_pos).  alt_pos is 0-based.
 * Returns 1 if liftable (fills *pri_tid, *pri_pos, *rev),
 * 0 if in a hole (ALT-only insertion; pri_tid, pri_pos, rev left unchanged). */
int l2b_lift(const l2b_t *l2b, int64_t alt_tid, uint64_t alt_pos,
             int64_t *pri_tid, uint64_t *pri_pos, uint8_t *rev);

/* Read a FASTA or FASTQ file, gzip'd or not; NULL or "-" is stdin. If the file
 * can't be opened or read, its gzip data is cut short or damaged, or a record is
 * malformed, print the reason (if kom_verbose >= 1) and return NULL. A record is
 * malformed if it has a line that starts with '+', and its header starts with
 * '>' or its quality is missing or not as long as the sequence. Not reported:
 * - the cases that gzin.h lists, unless they leave a malformed record;
 * - text before the first header, or after a FASTQ record up to the next header,
 *   which is skipped (without any header, the result has no contigs);
 * - an '@' record with no line that starts with '+', which is read as FASTA.
 * Most failed allocations are not checked. */
l2b_t *l2b_import(const char *fn, uint64_t seed);
int l2b_save(const char *fn, const l2b_t *l2b);
int l2b_save_pac(const char *fn, const l2b_t *l2b, int both_strand);
int l2b_save_pac_meth(const char *fn, const l2b_t *l2b, int both_strand);

#ifdef MB_HAVE_B2
/* Phase-2: build an in-memory l2b_t equivalent to <prefix>.l2b directly from
 * bwa-mem3's bns + packed 2-bit reference, so the cp_occ backend does not
 * need minibwa's own .l2b file. `bns` is the opaque bntseq_t* produced by
 * mb_b2_load_bns (b2idx.h); `pac`/`l_pac` are its packed-reference buffer and
 * base count. Deep-copies everything into freshly allocated buffers, so the
 * caller may free bns/pac (e.g. via mb_b2_free_bns) immediately afterwards.
 * Returns a heap-allocated, non-mmap l2b_t (destroy with l2b_destroy), or
 * NULL with nothing left allocated if an allocation fails. */
l2b_t *l2b_from_bns(const void *bns, const uint8_t *pac, int64_t l_pac);
#endif

static inline int l2b_get0(const l2b_t *l2b, uint64_t i)
{
	return l2b->pac[i>>5] >> ((i&31)<<1) & 3;
}

static inline void l2b_seq_prefetch(const l2b_t *l2b, int64_t tid, int64_t st)
{
	if (tid >= 0 && tid < l2b->n_ctg && st >= 0 && st < l2b->ctg[tid].len)
		__builtin_prefetch(&l2b->pac[(st + l2b->ctg[tid].off) >> 5]);
}

static inline l2b_meth_t l2b_meth_rev(l2b_meth_t mt)
{
	return mt == L2B_METH_NONE? L2B_METH_NONE : mt == L2B_METH_C2T? L2B_METH_G2A : L2B_METH_C2T;
}

#ifdef __cplusplus
}
#endif

#endif
