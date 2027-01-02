#define _DEFAULT_SOURCE // expose fileno() under -std=c99 (glibc)
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <sys/stat.h>
#include <pthread.h>
#include "kommon.h"
#include "l2bit.h"
#include "md5.h"
#include "gzin.h"
#include "kseq.h"

static int l2b_read(mb_gz_t *fp, unsigned char *buf, int len) // kseq.h takes a negative count for a buffer length; l2b_import checks fp->err
{
	int n = mb_gz_read(fp, buf, len);
	return n > 0? n : 0;
}
KSEQ_INIT(mb_gz_t*, l2b_read)

#define L2B_BKT_SHIFT 20

static inline int l2b_take(uint64_t *rest, uint64_t n, uint64_t size) // consume n records of size bytes from rest; 0 if they do not fit
{
	if (n > *rest / size) return 0;
	*rest -= n * size;
	return 1;
}

static char *l2b_take_str(char **p, uint64_t *rest) // return the string at *p and step past it; NULL if it does not end within rest bytes
{
	char *s = *p, *e = *rest? (char*)memchr(s, 0, *rest) : 0;
	if (e == 0) return 0;
	*rest -= e - s + 1;
	*p = e + 1;
	return s;
}

static int l2b_build_bkt(l2b_t *l2b) // index ctg[] and ambi[], both sorted and non-overlapping, by 1Mb buckets; 0 if out of memory
{
	uint64_t b, i, j, n = (l2b->tot_len >> L2B_BKT_SHIFT) + 2;
	if (l2b->tot_len == 0) return 1; // every lookup on an empty reference returns before it reads a bucket
	l2b->bkt_ctg = kom_malloc(uint64_t, n);
	l2b->bkt_ambi = kom_malloc(uint64_t, n);
	if (l2b->bkt_ctg == 0 || l2b->bkt_ambi == 0) return 0; // l2b_destroy frees the other one
	for (b = i = j = 0; b < n; ++b) {
		uint64_t p = b << L2B_BKT_SHIFT;
		while (i + 1 < l2b->n_ctg && l2b->ctg[i].off + l2b->ctg[i].len <= p) ++i;
		while (j < l2b->n_ambi && l2b->ambi[j].en <= p) ++j;
		l2b->bkt_ctg[b] = i, l2b->bkt_ambi[b] = j;
	}
	return 1;
}

static int64_t l2b_pos2cid(const l2b_t *l2b, int64_t s, int64_t len, int64_t *cst)
{
	int64_t lo, hi, mid;
	if (s < 0 || (uint64_t)s >= l2b->tot_len) return -1; // s is in no contig
	lo = l2b->bkt_ctg[s >> L2B_BKT_SHIFT], hi = l2b->bkt_ctg[(s >> L2B_BKT_SHIFT) + 1] + 1;
	while (lo < hi) {
		const l2b_ctg_t *ctg;
		mid = (lo + hi) / 2;
		ctg = &l2b->ctg[mid];
		if (ctg->off <= s && s < ctg->off + ctg->len) {
			*cst = s - ctg->off;
			return s + len <= ctg->off + ctg->len? mid : -1;
		} else if (s < ctg->off) hi = mid;
		else lo = mid + 1;
	}
	return -1; // s is in no contig
}

int64_t l2b_intv2cid(const l2b_t *l2b, uint64_t st, uint64_t en, int64_t *cst, int *rev)
{
	int64_t s;
	assert(st < en);
	if (en > l2b->tot_len * 2) return -3;
	if (st < l2b->tot_len && l2b->tot_len < en) return -2;
	*rev = (st >= l2b->tot_len);
	s = st < l2b->tot_len? st : l2b->tot_len * 2 - en;
	return l2b_pos2cid(l2b, s, en - st, cst);
}

int64_t l2b_intv2cid_meth(const l2b_t *l2b, uint64_t st, uint64_t en, l2b_meth_t *mt, int64_t *cst, int *rev)
{
	int64_t s, len = en - st;
	int32_t copy;
	uint64_t tot_len = l2b->tot_len;

	assert(st < en);
	if (en > tot_len * 4) return -3;
	copy = st / tot_len; // 0: c2t_f, 1: g2a_f, 2: g2a_r, 3: c2t_r
	*mt = (copy == 0 || copy == 3)? L2B_METH_C2T : L2B_METH_G2A;
	*rev = (copy >= 2);
	s = st - tot_len * copy;
	if (copy >= 2) s = tot_len - len - s; // flip for reverse copies
	return s < 0? -2 : l2b_pos2cid(l2b, s, len, cst);
}

#define L2B_D1(x) { (x)&3, (x)>>2&3, (x)>>4&3, (x)>>6&3 }
#define L2B_D4(x) L2B_D1(x), L2B_D1((x)+1), L2B_D1((x)+2), L2B_D1((x)+3)
#define L2B_D16(x) L2B_D4(x), L2B_D4((x)+4), L2B_D4((x)+8), L2B_D4((x)+12)
#define L2B_D64(x) L2B_D16(x), L2B_D16((x)+16), L2B_D16((x)+32), L2B_D16((x)+48)
static const uint8_t l2b_dec4[256][4] = { L2B_D64(0), L2B_D64(64), L2B_D64(128), L2B_D64(192) }; // the 4 bases in a pac byte
#undef L2B_D1
#undef L2B_D4
#undef L2B_D16
#undef L2B_D64

int64_t l2b_getseq(const l2b_t *l2b, int64_t tid, int64_t st, int64_t en, uint8_t *seq)
{
	const l2b_ctg_t *ctg;
	int64_t i, aid;
	int32_t n_ambi;
	if (tid < 0 || tid >= l2b->n_ctg) return -1;
	ctg = &l2b->ctg[tid];
	if (st < 0) st = 0;
	if (en > ctg->len) en = ctg->len;
	st += ctg->off;
	en += ctg->off;
	for (i = st; i < en && (i&3); ++i)
		seq[i - st] = l2b_get0(l2b, i);
	for (; en - i >= 4; i += 4) // 4 bases at a time; same layout as l2b_get0() in l2bit.h
		memcpy(&seq[i - st], l2b_dec4[l2b->pac[i>>5] >> ((i&31)<<1) & 0xff], 4);
	for (; i < en; ++i)
		seq[i - st] = l2b_get0(l2b, i);
	// retrieve ambiguous bases
	aid = l2b_getambi(l2b, tid, st - ctg->off, en - ctg->off, &n_ambi);
	if (aid >= 0) {
		for (i = 0; i < n_ambi; ++i) {
			const l2b_intv_t *iv = &l2b->ambi[aid + i];
			int64_t s = iv->st, e = iv->en;
			if (s < st) s = st;
			if (e > en) e = en;
			if (s < e) memset(&seq[s - st], 4, e - s);
		}
	}
	return en - st;
}

void l2b_meth_convert(l2b_meth_t mt, int64_t len, uint8_t *seq)
{
	int64_t i;
	if (mt == L2B_METH_C2T) {
		for (i = 0; i < len; ++i)
			if (seq[i] == 1) seq[i] = 3;
	} else if (mt == L2B_METH_G2A) {
		for (i = 0; i < len; ++i)
			if (seq[i] == 2) seq[i] = 0;
	}
}

int64_t l2b_getambi(const l2b_t *l2b, int64_t tid, int64_t st, int64_t en, int32_t *n_ambi)
{
	int64_t g_beg, g_end, lo, hi, mid, i_st, i_en;
	*n_ambi = 0;
	if (tid < 0 || tid >= l2b->n_ctg) return -1;
	if (st < 0) st = 0;
	if (en > l2b->ctg[tid].len) en = l2b->ctg[tid].len;
	if (st >= en) return -1;
	g_beg = l2b->ctg[tid].off + st;
	g_end = l2b->ctg[tid].off + en;

	lo = l2b->bkt_ambi[g_beg >> L2B_BKT_SHIFT], hi = l2b->bkt_ambi[(g_beg >> L2B_BKT_SHIFT) + 1];
	while (lo < hi) {
		mid = (lo + hi) / 2;
		if (l2b->ambi[mid].en > g_beg) hi = mid;
		else lo = mid + 1;
	}
	i_st = lo;
	for (i_en = i_st; i_en < l2b->n_ambi && l2b->ambi[i_en].st < g_end; ++i_en) {} // linear: the caller walks these intervals anyway

	*n_ambi = i_en - i_st;
	if (*n_ambi == 0) return -1;
	return i_st;
}

static void l2b_format_seq(uint64_t len, char *seq, uint64_t *rng)
{
	uint64_t i;
	for (i = 0; i < len; ++i) {
		int b = (uint8_t)seq[i];
		uint8_t c = kom_nt4_table[b];
		if (c > 4) c = 4;
		if (c == 4) c |= kom_splitmix64(rng) & 3;
		if (b < 'A' || b > 'Z') c |= 1<<3;
		seq[i] = c;
	}
}

static void l2b_add_seq(l2b_t *l2b, uint64_t len, const char *seq, const char *name, const char *comm, uint64_t *rng)
{
	uint64_t i, ambi_len, mask_len, off, m_pac_old;
	l2b_ctg_t *ctg;

	off = l2b->tot_len;
	kom_grow(l2b_ctg_t, l2b->ctg, l2b->n_ctg, l2b->m_ctg);
	ctg = &l2b->ctg[l2b->n_ctg++];
	ctg->name = kom_strdup(name);
	ctg->comm = comm? kom_strdup(comm) : 0;
	ctg->len = len;
	ctg->off = l2b->tot_len;
	/* kom_grow() uses realloc(), which does NOT zero new slots, so the ALT fields
	 * must be initialized explicitly here.  Without this, l2b_destroy() frees an
	 * uninitialized ctg->lift on the plain `minibwa index` path (l2b_set_alt is
	 * never called there), which crashes on any multi-contig reference. */
	ctg->is_alt = 0;
	ctg->n_lift = 0;
	ctg->lift = 0;
	l2b->tot_len += len;

	m_pac_old = l2b->m_pac;
	l2b->n_pac = (l2b->tot_len + 31) / 32;
	kom_grow(uint64_t, l2b->pac, l2b->n_pac, l2b->m_pac);
	if (m_pac_old < l2b->m_pac) // zero out newly allocated part
		memset(&l2b->pac[m_pac_old], 0, (l2b->m_pac - m_pac_old) * 8);

	for (i = 0, ambi_len = mask_len = 0; i <= len; ++i) { // i == len closes runs at the contig end
		uint64_t c = i < len? (uint8_t)seq[i] : 0, x = off + i;
		if (c & 1<<3) { // soft-masked base
			++mask_len;
		} else if (mask_len > 0) {
			kom_grow(l2b_intv_t, l2b->mask, l2b->n_mask, l2b->m_mask);
			l2b->mask[l2b->n_mask].st = x - mask_len;
			l2b->mask[l2b->n_mask].en = x;
			l2b->n_mask++;
			mask_len = 0;
		}
		if (c & 1<<2) { // ambiguous base
			++ambi_len;
		} else if (ambi_len > 0) {
			kom_grow(l2b_intv_t, l2b->ambi, l2b->n_ambi, l2b->m_ambi);
			l2b->ambi[l2b->n_ambi].st = x - ambi_len;
			l2b->ambi[l2b->n_ambi].en = x;
			l2b->n_ambi++;
			ambi_len = 0;
		}
		if (i < len) l2b->pac[x>>5] |= (c&3) << (x&0x1f)*2;
	}
}

static void l2b_collate_str(l2b_t *l2b) // if out of memory, leaves cat_name/cat_comm NULL and every ctg[] string as it was
{
	uint64_t i, tot_name = 0, tot_comm = 0;
	char *p_name, *p_comm;
	if (l2b->cat_name || l2b->cat_comm) return;
	if (!l2b_build_bkt(l2b)) return; // import and reference reconstruction both end here; first, so that a failure leaves the strings alone
	for (i = 0; i < l2b->n_ctg; ++i) {
		l2b_ctg_t *ctg = &l2b->ctg[i];
		tot_name += strlen(ctg->name) + 1;
		tot_comm += ctg->comm? strlen(ctg->comm) + 1 : 1;
	}
	p_name = l2b->cat_name = kom_calloc(char, tot_name);
	p_comm = l2b->cat_comm = kom_calloc(char, tot_comm);
	if (tot_name && (p_name == 0 || p_comm == 0)) { // tot_comm is 0 only when tot_name is
		free(p_name); free(p_comm);
		l2b->cat_name = l2b->cat_comm = 0;
		return;
	}
	for (i = 0; i < l2b->n_ctg; ++i) {
		l2b_ctg_t *ctg = &l2b->ctg[i];
		uint64_t len;
		len = strlen(ctg->name);
		memcpy(p_name, ctg->name, len + 1);
		free(ctg->name);
		ctg->name = p_name;
		p_name += len + 1;
		if (ctg->comm) {
			len = strlen(ctg->comm);
			memcpy(p_comm, ctg->comm, len + 1);
			free(ctg->comm);
			ctg->comm = p_comm;
		} else len = 0;
		p_comm += len + 1;
	}
}

static void l2b_destroy_uncollated(l2b_t *l2b) // l2b_destroy for an l2b whose ctg[] strings are still individually allocated
{
	uint64_t i;
	for (i = 0; l2b->ctg && i < l2b->n_ctg; ++i) { free(l2b->ctg[i].name); free(l2b->ctg[i].comm); }
	l2b_destroy(l2b);
}

l2b_t *l2b_import(const char *fn, uint64_t seed)
{
	mb_gz_t *fp;
	kseq_t *ks;
	l2b_t *l2b;
	uint64_t rng = seed;
	const char *malformed = 0;

	fp = mb_gz_open(fn);
	if (fp == 0) {
		if (kom_verbose >= 1) fprintf(stderr, "ERROR: failed to open file '%s': %s\n", fn? fn : "stdin", strerror(errno));
		return 0;
	}
	fp->strict = 1;
	ks = kseq_init(fp);
	l2b = kom_calloc(l2b_t, 1);
	for (;;) {
		ssize_t ret;
		int c = ks->last_char; // the first character of the next header; 0 at the start and after a record with a '+' line
		if (c == 0) // then find it as kseq_read() would, which doesn't tell which one it found
			while ((c = ks_getc(ks->f)) != -1 && c != '>' && c != '@') {}
		if (c == -1) break;
		ks->last_char = c;
		if ((ret = kseq_read(ks)) == -1) break;
		// kseq_read() takes the lines after a '+' line for quality in a FASTA record too, and would lose those bases
		if (c == '>' && (ret < 0 || ks->last_char == 0)) malformed = "'+' line in a FASTA record";
		else if (ret < 0) malformed = "quality is missing or not as long as the sequence";
		if (malformed) break;
		l2b_format_seq(ks->seq.l, ks->seq.s, &rng);
		l2b_add_seq(l2b, ks->seq.l, ks->seq.s, ks->name.s, ks->comment.l? ks->comment.s : 0, &rng);
	}
	while (mb_gz_read(fp, ks->f->buf, ks->f->bufsize) > 0) {} // after a malformed record, find any read error in the rest: it comes first
	if (fp->err || malformed) { // l2b holds what came before the error
		if (kom_verbose >= 1) {
			if (fp->err) fprintf(stderr, "ERROR: failed to read file: %s\n", fp->err); // err has the file name
			else if (ks->name.l == 0) fprintf(stderr, "ERROR: failed to read file: %s: malformed record %ld: %s\n", fp->fn, (long)l2b->n_ctg + 1, malformed);
			else fprintf(stderr, "ERROR: failed to read file: %s: malformed record %ld, '%s': %s\n", fp->fn, (long)l2b->n_ctg + 1, ks->name.s, malformed);
		}
		kseq_destroy(ks);
		mb_gz_close(fp);
		l2b_destroy_uncollated(l2b);
		return 0;
	}
	kseq_destroy(ks);
	mb_gz_close(fp);
	l2b_collate_str(l2b);
	if (l2b->n_ctg && l2b->cat_name == 0) {
		if (kom_verbose >= 1) fprintf(stderr, "ERROR: out of memory\n");
		l2b_destroy_uncollated(l2b);
		return 0;
	}
	return l2b;
}

#ifdef MB_HAVE_B2
/* bntseq.h is bwa-mem3's reference-sequence API; found via the
 * -I$(BWAMEM3_DIR)/src path this translation unit's compile rule adds under
 * `make B2=1` (Makefile). Guarded by MB_HAVE_B2 so a native (no-B2) build
 * never needs that path and l2bit.o's command line is unchanged. */
#include "bntseq.h"

/* Phase-2: reconstruct an l2b_t from bwa-mem3's bns+pac instead of reading
 * <prefix>.l2b. `bns_` is the opaque bntseq_t* from mb_b2_load_bns (b2idx.h);
 * `pac`/`l_pac` are its packed 2-bit reference buffer and base count.
 *
 * Converts bwa's high-bit-first packed reference (_get_pac) to minibwa's
 * low-bit-first uint64 word layout (l2b_get0/l2b_pac's convention: base i
 * lives at bit offset (i&31)*2 within pac[i>>5]), and bwa's N-run holes
 * (bns->ambs[], offset+len) into l2b's ambi[] (st/en), which is how
 * l2b_getseq marks N bases (the base value packed at those pac positions is
 * irrelevant -- l2b_getseq overwrites them with 4 via ambi -- matching the
 * benign N-substitution difference already characterized between the two
 * indexes' pac content).
 *
 * bns has no soft-mask concept, so l->mask/n_mask stay empty (kom_calloc
 * zeroes the whole struct); nothing downstream of seeding+chaining+extension
 * consults l2b's mask table. Deep-copies everything, so the caller may free
 * bns/pac immediately after this returns. */
static char *l2b_strdup_or_null(const char *s) // kom_strdup does not check malloc
{
	size_t len = strlen(s);
	char *d = (char*)malloc(len + 1);
	if (d) memcpy(d, s, len + 1);
	return d;
}

l2b_t *l2b_from_bns(const void *bns_, const uint8_t *pac, int64_t l_pac)
{
	const bntseq_t *bns = (const bntseq_t*)bns_;
	l2b_t *l = kom_calloc(l2b_t, 1);
	int64_t i;
	int t;

	if (l == 0) return 0;
	l->tot_len = l_pac;
	l->n_ctg = l->m_ctg = bns->n_seqs;
	l->ctg = kom_calloc(l2b_ctg_t, l->n_ctg? l->n_ctg : 1);
	if (l->ctg == 0) goto from_bns_failure;
	for (t = 0; t < bns->n_seqs; ++t) {
		const bntann1_t *ann = &bns->anns[t];
		l->ctg[t].name = l2b_strdup_or_null(ann->name);
		l->ctg[t].comm = (ann->anno && ann->anno[0])? l2b_strdup_or_null(ann->anno) : 0;
		if (l->ctg[t].name == 0 || (ann->anno && ann->anno[0] && l->ctg[t].comm == 0)) goto from_bns_failure;
		l->ctg[t].len  = ann->len;
		l->ctg[t].off  = ann->offset;
	}

	l->n_pac = l->m_pac = (l_pac + 31) >> 5; // 32 bases per uint64
	l->pac = kom_calloc(uint64_t, l->n_pac? l->n_pac : 1);
	if (l->pac == 0) goto from_bns_failure;
	for (i = 0; i < l_pac; ++i) { // bit-order conversion: high-bit-first -> low-bit-first
		int c = _get_pac(pac, i);
		l->pac[i>>5] |= (uint64_t)c << ((i & 31) << 1);
	}

	l->n_ambi = l->m_ambi = bns->n_holes;
	l->ambi = kom_calloc(l2b_intv_t, l->n_ambi? l->n_ambi : 1);
	if (l->ambi == 0) goto from_bns_failure;
	for (t = 0; t < bns->n_holes; ++t) {
		l->ambi[t].st = bns->ambs[t].offset;
		l->ambi[t].en = bns->ambs[t].offset + bns->ambs[t].len;
	}

	l->n_mask = l->m_mask = 0; // bns has no soft-mask
	l2b_collate_str(l); // collate ctg[].name/comm into cat_name/cat_comm (matches l2b_import)
	if (l->n_ctg && l->cat_name == 0) goto from_bns_failure;
	return l;

from_bns_failure: // l2b_collate_str has not run, or failed and left the strings alone
	l2b_destroy_uncollated(l);
	return 0;
}
#endif

void l2b_destroy(l2b_t *l2b)
{
	uint64_t i;
	free(l2b->bkt_ctg); free(l2b->bkt_ambi);
	// lift[] is built by l2b_set_alt() with realloc() after the index is loaded,
	// so it is heap-allocated in the mmap case too (ctg[] itself always is).
	// ctg is NULL when a loader failed to allocate it after reading n_ctg.
	for (i = 0; l2b->ctg && i < l2b->n_ctg; ++i)
		free(l2b->ctg[i].lift);
	if (l2b->mmap) { // ambi/mask/pac/cat_name/cat_comm point into the mapped file
		free(l2b->ctg); // ctg[] is always heap-allocated
		kom_munmap(l2b->mmap, l2b->mmap_len);
	} else {
		free(l2b->cat_name); free(l2b->cat_comm);
		free(l2b->pac); free(l2b->ambi); free(l2b->mask); free(l2b->ctg);
	}
	free(l2b);
}

/****************************
 * ALT liftover index       *
 ****************************/

/* Order lift blocks by ALT-forward start (then end) so l2b_lift()'s binary
 * search over [alt_st, alt_en) is valid.  Blocks are appended in file order,
 * which is non-monotonic for reverse records (emitted descending after the
 * RC->forward remap) and for ALT contigs carrying multiple .alt records. */
static int l2b_lift_cmp(const void *a, const void *b)
{
	const l2b_lift_t *x = (const l2b_lift_t*)a, *y = (const l2b_lift_t*)b;
	if (x->alt_st != y->alt_st) return x->alt_st < y->alt_st? -1 : 1;
	if (x->alt_en != y->alt_en) return x->alt_en < y->alt_en? -1 : 1;
	/* qsort is not stable, so equal keys would reorder arbitrarily between libc
	 * implementations and make the lift -- and therefore the SAM -- differ across
	 * platforms. Two records CAN tie on the ALT span and differ in target, which
	 * multi-record ALT contigs make reachable. Break every tie. */
	if (x->pri_tid != y->pri_tid) return x->pri_tid < y->pri_tid? -1 : 1;
	if (x->pri_st != y->pri_st) return x->pri_st < y->pri_st? -1 : 1;
	if (x->rev != y->rev) return x->rev < y->rev? -1 : 1;
	return 0;
}

/* Free every lift block and clear every ALT flag: the state of "no .alt". */
static void l2b_clear_alt(l2b_t *l2b)
{
	uint64_t i;
	for (i = 0; i < l2b->n_ctg; ++i) {
		free(l2b->ctg[i].lift);
		l2b->ctg[i].lift = 0;
		l2b->ctg[i].n_lift = 0;
		l2b->ctg[i].is_alt = 0;
	}
	l2b->n_alt_ctg = 0;
}

/* Parse a SAM integer field that must be a plain unsigned decimal: one or more
 * digits and nothing else -- no sign, no whitespace, no suffix -- with a value
 * of at most max.  strtol() would accept " 0", "-0" and "+101".  Returns 0 and
 * sets *v on success, -1 otherwise; overflow is checked before it can happen. */
static int l2b_parse_udec(const char *s, uint64_t max, uint64_t *v)
{
	uint64_t x = 0;
	if (*s == '\0') return -1;
	for (; *s; ++s) {
		if (*s < '0' || *s > '9') return -1;
		if (x > (max - (uint64_t)(*s - '0')) / 10) return -1;
		x = x * 10 + (uint64_t)(*s - '0');
	}
	*v = x;
	return 0;
}

/* Index of the contig named `name`, or -1. */
static int64_t l2b_ctg_id(const l2b_t *l2b, const char *name)
{
	uint64_t i;
	for (i = 0; i < l2b->n_ctg; ++i)
		if (strcmp(l2b->ctg[i].name, name) == 0) return (int64_t)i;
	return -1;
}

/* MD5 of contig tid as the index holds it: the M5 of the SAM spec (uppercase,
 * no whitespace) for a contig of A, C, G, T and N.  It differs from the FASTA's
 * M5 where the contig has other IUPAC codes, since the index keeps every
 * ambiguous base as N.  An index built before l2b_add_seq() closed runs at contig
 * ends also lacks a run of ambiguous bases at the very end of a contig and holds
 * random bases there.  Sets *has_ambi to whether the index records any ambiguous
 * base in the contig.  The sequence is decoded a chunk at a time, so this needs
 * no contig-sized buffer.  Returns 0, or -1 if the chunk buffer cannot be
 * allocated (hex is then left unset). */
static int l2b_ctg_md5(const l2b_t *l2b, int64_t tid, char hex[33], int *has_ambi)
{
	enum { CHUNK = 1 << 16 };
	const l2b_ctg_t *ctg = &l2b->ctg[tid];
	char lut[256][4], *buf;
	uint8_t digest[16];
	int64_t st, en, i, n, aid, len = (int64_t)ctg->len;
	int32_t k, n_ambi;
	mb_md5_t ctx;
	for (i = 0; i < 256; ++i) /* a pac byte holds 4 bases, the first in the low bits */
		for (k = 0; k < 4; ++k)
			lut[i][k] = "ACGT"[i >> (k * 2) & 3];
	l2b_getambi(l2b, tid, 0, len, &n_ambi);
	*has_ambi = n_ambi > 0;
	buf = kom_malloc(char, CHUNK);
	if (buf == 0) return -1;
	mb_md5_init(&ctx);
	for (st = 0; st < len; st = en) {
		en = len - st > CHUNK? st + CHUNK : len;
		n = en - st;
		for (i = 0; i < n;) {
			uint64_t x = ctg->off + st + i;
			if ((x & 3) == 0 && n - i >= 4) {
				memcpy(&buf[i], lut[l2b->pac[x >> 5] >> ((x & 31) << 1) & 0xff], 4);
				i += 4;
			} else buf[i++] = "ACGT"[l2b_get0(l2b, x)];
		}
		aid = l2b_getambi(l2b, tid, st, en, &n_ambi);
		for (k = 0; aid >= 0 && k < n_ambi; ++k) {
			const l2b_intv_t *iv = &l2b->ambi[aid + k];
			int64_t s = (int64_t)iv->st - (int64_t)ctg->off, e = (int64_t)iv->en - (int64_t)ctg->off;
			if (s < st) s = st;
			if (e > en) e = en;
			if (s < e) memset(&buf[s - st], 'N', e - s);
		}
		mb_md5_update(&ctx, buf, (size_t)n);
	}
	free(buf);
	mb_md5_final(&ctx, digest);
	mb_md5_hex(digest, hex);
	return 0;
}

/* An @SQ line's M5, to be checked against the index once the file is read. */
typedef struct {
	int64_t tid;
	char m5[33];    /* from the @SQ line, lower-cased */
	char hex[33];   /* computed from the index */
	int has_ambi;
	int failed;     /* the MD5 could not be computed (out of memory) */
} l2b_m5_t;

typedef struct {
	const l2b_t *l2b;
	l2b_m5_t *a;
	int n, next;
} l2b_m5_pool_t;

static void *l2b_m5_worker(void *data)
{
	l2b_m5_pool_t *p = (l2b_m5_pool_t*)data;
	int i;
	while ((i = __atomic_fetch_add(&p->next, 1, __ATOMIC_RELAXED)) < p->n)
		p->a[i].failed = l2b_ctg_md5(p->l2b, p->a[i].tid, p->a[i].hex, &p->a[i].has_ambi) != 0;
	return 0;
}

/* Hashing hg38's 24 chromosomes takes ~5 s on one thread, and the MD5 of one
 * contig is serial, so contigs are hashed in parallel.  l2b_set_alt() is not
 * told the mapper's thread count; this small fixed cap bounds the burst. */
#define L2B_M5_MAX_THREADS 8

/* Check the M5 of each @SQ line that carries one against the index.  The index
 * cannot always reproduce the FASTA's MD5 (see l2b_ctg_md5()): a differing MD5
 * is a mismatch for a contig in which the index records no ambiguous base, while
 * for one with ambiguous bases it is reported as not checked and does not fail.
 * Returns 0 if every M5 matches or cannot be checked, -1 after printing each
 * mismatch, or -2 if a contig could not be hashed for lack of memory. */
static int l2b_alt_check_m5(const l2b_t *l2b, const char *fn, l2b_m5_t *a, int n)
{
	pthread_t th[L2B_M5_MAX_THREADS];
	l2b_m5_pool_t pool;
	int i, n_th, n_ok = 0, n_unk = 0, ret = 0;
	if (n == 0) return 0;
	pool.l2b = l2b, pool.a = a, pool.n = n, pool.next = 0;
	/* The calling thread hashes too; if a thread cannot be started, the
	 * threads that did start (or this one alone) do the rest. */
	for (n_th = 1; n_th < L2B_M5_MAX_THREADS && n_th < n; ++n_th)
		if (pthread_create(&th[n_th], 0, l2b_m5_worker, &pool) != 0) break;
	l2b_m5_worker(&pool);
	for (i = 1; i < n_th; ++i) pthread_join(th[i], 0);
	for (i = 0; i < n; ++i)
		if (a[i].failed) {
			fprintf(stderr, "[E::%s] %s: out of memory computing the MD5 of '%s'\n", __func__, fn, l2b->ctg[a[i].tid].name);
			return -2;
		}
	for (i = 0; i < n; ++i) {
		const char *name = l2b->ctg[a[i].tid].name;
		if (strcmp(a[i].hex, a[i].m5) == 0) {
			++n_ok;
		} else if (a[i].has_ambi) {
			++n_unk;
			if (kom_verbose >= 2)
				fprintf(stderr, "[W::%s] %s: M5 of @SQ '%s' cannot be checked: it differs from the MD5 in the index, %s, "
					"but the index keeps IUPAC codes as N, and one built by an older minibwa lacks those at the end of a contig, "
					"so the sequence may still be the same\n", __func__, fn, name, a[i].hex);
		} else {
			fprintf(stderr, "[E::%s] %s: @SQ '%s' has M5:%s, but '%s' has MD5 %s in the index "
				"(an index built by an older minibwa lacks a run of N or other IUPAC codes at the end of a contig; "
				"if '%s' ends in one, rebuild the index)\n", __func__, fn, name, a[i].m5, name, a[i].hex, name);
			ret = -1;
		}
	}
	if (ret == 0 && kom_verbose >= 3)
		fprintf(stderr, "[M::%s] %s: M5 of %d @SQ contig(s) matches the index; %d could not be checked\n",
			__func__, fn, n_ok, n_unk);
	return ret;
}

/* Check one @SQ header line against the index.  The SAM header of an .alt
 * names the reference it was made against, so a contig it lists must be in the
 * index with the same length, and, if the line carries M5, with the same MD5.
 * A well-formed M5 is appended to *m5 for l2b_alt_check_m5(); nothing is hashed
 * for a line without one.  SN and LN are required on every @SQ line (SAM spec
 * 1.3): a line without them cannot be checked, so it is refused rather than let
 * an M5 on it pass unchecked.  Returns 0 if the line passes, -1 after printing
 * why it does not match the index, -3 after printing why it is malformed, or -2
 * if out of memory. */
static int l2b_alt_check_sq(const l2b_t *l2b, const char *fn, char *line, int *n_m5, int *m_m5, l2b_m5_t **m5)
{
	char *p, *save = 0, *sn = 0, *ln = 0, *m = 0, **tag;
	uint64_t len;
	int64_t tid;
	int i;
	/* strtok_r: strtok's cursor is shared by every thread in the process, so
	 * two indexes loading their .alt files at once could read each other's
	 * fields. */
	for (p = strtok_r(line, "\t", &save); p; p = strtok_r(0, "\t", &save)) {
		if (strncmp(p, "SN:", 3) == 0) tag = &sn;
		else if (strncmp(p, "LN:", 3) == 0) tag = &ln;
		else if (strncmp(p, "M5:", 3) == 0) tag = &m;
		else continue;
		/* A tag appears at most once per line (SAM spec 1.2).  Keeping the last
		 * copy would check one value and silently ignore the other. */
		if (*tag) {
			fprintf(stderr, "[E::%s] %s: an @SQ line has more than one %.2s tag\n", __func__, fn, p);
			return -3;
		}
		*tag = p + 3;
	}
	if (sn == 0 || ln == 0) {
		fprintf(stderr, "[E::%s] %s: an @SQ line lacks %s\n", __func__, fn,
			sn == 0 && ln == 0? "SN and LN" : sn == 0? "SN" : "LN");
		return -3;
	}
	tid = l2b_ctg_id(l2b, sn);
	if (tid < 0) {
		fprintf(stderr, "[E::%s] %s: @SQ '%s' is not in the index\n", __func__, fn, sn);
		return -1;
	}
	if (l2b_parse_udec(ln, UINT64_MAX, &len) != 0 || len != l2b->ctg[tid].len) {
		fprintf(stderr, "[E::%s] %s: @SQ '%s' has LN:%s, but '%s' is %llu bp in the index\n",
			__func__, fn, sn, ln, sn, (unsigned long long)l2b->ctg[tid].len);
		return -1;
	}
	if (m == 0) return 0;
	/* M5 is 32 hex digits; accept either case. */
	for (i = 0; i < 32; ++i)
		if (!((m[i] >= '0' && m[i] <= '9') || (m[i] >= 'a' && m[i] <= 'f') || (m[i] >= 'A' && m[i] <= 'F')))
			break;
	if (i != 32 || m[32] != '\0') {
		fprintf(stderr, "[E::%s] %s: @SQ '%s' has M5:%s, which is not 32 hex digits\n", __func__, fn, sn, m);
		return -1;
	}
	if (*n_m5 == *m_m5) {
		int m_new = *m_m5? *m_m5 << 1 : 16;
		l2b_m5_t *t = (l2b_m5_t*)realloc(*m5, m_new * sizeof(l2b_m5_t));
		if (t == 0) return -2;
		*m5 = t, *m_m5 = m_new;
	}
	(*m5)[*n_m5].tid = tid;
	for (i = 0; i < 32; ++i)
		(*m5)[*n_m5].m5[i] = m[i] >= 'A' && m[i] <= 'F'? m[i] - 'A' + 'a' : m[i];
	(*m5)[*n_m5].m5[32] = '\0';
	++*n_m5;
	return 0;
}

int l2b_set_alt(l2b_t *l2b, const char *fn)
{
	FILE *fp;
	char *line = 0;
	size_t line_cap = 0;
	ssize_t line_len;
	int n_alt = 0, mismatch = 0, oom = 0, n_m5 = 0, m_m5 = 0;
	l2b_m5_t *m5 = 0;
	uint64_t i;

	l2b_clear_alt(l2b); /* re-entrant: drop any previously loaded table */

	fp = fopen(fn, "r");
	if (fp == 0) return -1;

	while ((line_len = getline(&line, &line_cap, fp)) > 0) {
		char *p, *q;
		char *fields[12];
		int nf;
		int64_t alt_tid, pri_tid;
		uint64_t pos1, num, cap, qlen, rlen;
		uint64_t pri_pos, alt_cursor, pri_cursor;
		uint32_t flag;
		uint8_t rev;
		uint32_t m_lift;
		int bad, clip, aligned;
		l2b_ctg_t *ctg;

		/* Trim trailing newline. */
		if (line_len > 0 && line[line_len-1] == '\n') line[--line_len] = '\0';
		if (line_len > 0 && line[line_len-1] == '\r') line[--line_len] = '\0';

		/* SAM header: an @SQ line records a contig of the reference the .alt was
		 * made against, so it must match the index.  Other header lines are
		 * skipped. */
		if (line[0] == '@') {
			if (strncmp(line, "@SQ", 3) == 0 && (line[3] == '\t' || line[3] == '\0')) {
				int ret = l2b_alt_check_sq(l2b, fn, line, &n_m5, &m_m5, &m5);
				if (ret == -2) { oom = 1; break; }
				if (ret != 0) { mismatch = ret == -3? 2 : 1; break; }
			}
			continue;
		}

		/* Split into at least 12 tab-delimited fields. */
		for (nf = 0, p = line; nf < 12; ++nf) {
			fields[nf] = p;
			q = strchr(p, '\t');
			if (q) { *q = '\0'; p = q + 1; }
			else { ++nf; break; }
		}
		if (nf < 6) { /* need QNAME, FLAG, RNAME, POS, MAPQ, CIGAR */
			if (line[0] != '\0' && kom_verbose >= 2) /* a blank line is not a record */
				fprintf(stderr, "[W::%s] QNAME '%s' has fewer than 6 fields, skipping\n", __func__, fields[0]);
			continue;
		}

		/* FLAG must be a plain decimal number in the SAM range: atol() would read
		 * "abc" as 0 (a forward, mapped record) and "16x" as 16. */
		if (l2b_parse_udec(fields[1], 0xffff, &num) != 0) {
			if (kom_verbose >= 2)
				fprintf(stderr, "[W::%s] QNAME '%s' has invalid FLAG '%s', skipping\n", __func__, fields[0], fields[1]);
			continue;
		}
		flag = (uint32_t)num;

		/* Unmapped ALT/decoy entries (FLAG 0x4 or RNAME '*') carry no primary
		 * span; a standard hs38DH .alt ships ~2400 such decoy lines. They were
		 * never loadable, so skip them silently — warning on each is just noise
		 * and would flood stderr on every real run. */
		if ((flag & 0x4) || strcmp(fields[2], "*") == 0)
			continue;

		/* A mapped record names two contigs of the reference it was made
		 * against.  Either one missing from the index means the .alt belongs to
		 * another reference. */
		alt_tid = l2b_ctg_id(l2b, fields[0]);
		if (alt_tid < 0) {
			fprintf(stderr, "[E::%s] %s: ALT contig '%s' is not in the index\n", __func__, fn, fields[0]);
			mismatch = 1;
			break;
		}
		pri_tid = l2b_ctg_id(l2b, fields[2]);
		if (pri_tid < 0) {
			fprintf(stderr, "[E::%s] %s: primary contig '%s' (record '%s') is not in the index\n", __func__, fn, fields[2], fields[0]);
			mismatch = 1;
			break;
		}

		rev  = (flag & 0x10) ? 1 : 0;

		/* POS is 1-based; a valid mapped record has POS >= 1.  A malformed POS=0
		 * would underflow to a garbage primary coordinate, and "101junk", "+101"
		 * or " 101" is not a plain position, so skip them all. */
		if (l2b_parse_udec(fields[3], INT64_MAX, &pos1) != 0 || pos1 < 1) {
			if (kom_verbose >= 2)
				fprintf(stderr, "[W::%s] QNAME '%s' has invalid POS '%s', skipping\n", __func__, fields[0], fields[3]);
			continue;
		}
		pri_pos = (uint64_t)(pos1 - 1);
		ctg = &l2b->ctg[alt_tid];

		/* First pass over the CIGAR: syntax, then the two lengths it implies.  A
		 * malformed CIGAR is a bad record and is skipped.  A well-formed one must
		 * fit the index exactly: its query length (M/I/S/=/X/H) is the length of
		 * the ALT contig it was made against, and its reference span from POS
		 * must lie within the primary contig.  Each op length saturates at
		 * `cap`, which is already past both contigs, so the sums stay far from
		 * overflow and an over-long op still reads as a mismatch. */
		cap = ctg->len + l2b->ctg[pri_tid].len + 1;
		qlen = rlen = 0;
		bad = aligned = 0;
		/* Clips may only flank the alignment, H outermost (SAM spec 1.4.6):
		 * 0 leading H, 1 leading S, 2 body, 3 trailing S, 4 trailing H.  An
		 * internal clip ("50M50S50M") adds up to the right query length but
		 * leaves a hole in the lift where the ALT contig is aligned. */
		clip = 0;
		p = fields[5];
		if (*p == '\0') bad = 1;
		while (*p) {
			uint64_t len = 0;
			int op;
			if (*p < '0' || *p > '9') { bad = 1; break; } /* expected an op length */
			while (*p >= '0' && *p <= '9') {
				len = len * 10 + (*p++ - '0');
				if (len > cap) len = cap;
			}
			if (*p == '\0') { bad = 1; break; } /* length with no operator (ran off the field) */
			if (len == 0) { bad = 1; break; }   /* a zero-length op ("0M") describes nothing */
			op = *p++;
			if (op == 'H') {
				if (clip == 1) { bad = 1; break; }   /* H inside a leading S */
				clip = clip == 0? 0 : 4;
			} else if (op == 'S') {
				if (clip == 4) { bad = 1; break; }   /* S outside a trailing H */
				clip = clip <= 1? 1 : 3;
			} else {
				if (clip > 2) { bad = 1; break; }    /* an op after a trailing clip */
				clip = 2;
			}
			if (op == 'M' || op == '=' || op == 'X') qlen += len, rlen += len, aligned = 1;
			else if (op == 'I' || op == 'S' || op == 'H') qlen += len;
			else if (op == 'D' || op == 'N') rlen += len;
			else if (op != 'P') { bad = 1; break; } /* unknown CIGAR operator */
		}
		if (bad) {
			if (kom_verbose >= 2)
				fprintf(stderr, "[W::%s] QNAME '%s' has an unparsable CIGAR '%s', skipping record\n", __func__, fields[0], fields[5]);
			continue;
		}
		/* A record must contribute at least one aligned block: an all-clip
		 * CIGAR ("150S", "149S") describes no correspondence to lift through,
		 * and must not mark the contig ALT or count as a loaded record.  It is
		 * skipped whatever its length; only a record that would load is held to
		 * the index's contig lengths. */
		if (!aligned) {
			if (kom_verbose >= 2)
				fprintf(stderr, "[W::%s] QNAME '%s' has a CIGAR '%s' with no aligned (M/=/X) block, skipping record\n", __func__, fields[0], fields[5]);
			continue;
		}
		if (qlen != ctg->len) {
			fprintf(stderr, "[E::%s] %s: record '%s' has a CIGAR covering %llu bp of '%s', but '%s' is %llu bp in the index\n",
				__func__, fn, fields[0], (unsigned long long)qlen, fields[0], fields[0], (unsigned long long)ctg->len);
			mismatch = 1;
			break;
		}
		if (pri_pos >= l2b->ctg[pri_tid].len || rlen > l2b->ctg[pri_tid].len - pri_pos) {
			fprintf(stderr, "[E::%s] %s: record '%s' runs from POS %s past the end of '%s' (%llu bp in the index)\n",
				__func__, fn, fields[0], fields[3], fields[2], (unsigned long long)l2b->ctg[pri_tid].len);
			mismatch = 1;
			break;
		}

		/* Second pass: build the lift blocks.  The lengths were checked above, so
		 * every block lies inside both contigs.  alt_cursor tracks the position
		 * along the CIGAR's query axis: for a forward record this IS the
		 * ALT-forward coordinate; for a reverse record it is the
		 * reverse-complement coordinate, so each M block is remapped to
		 * ALT-forward below.  A final sort over all of the contig's blocks
		 * restores the alt_st ordering l2b_lift() needs. */
		alt_cursor = 0;
		pri_cursor = pri_pos;
		m_lift = ctg->n_lift;
		for (p = fields[5]; *p; ) {
			uint64_t len = 0;
			int op;
			while (*p >= '0' && *p <= '9') len = len * 10 + (*p++ - '0');
			op = *p++;
			if (op == 'M' || op == '=' || op == 'X') {
				/* Emit one lift block. */
				l2b_lift_t blk;
				blk.alt_st  = alt_cursor;
				blk.alt_en  = alt_cursor + len;
				blk.pri_tid = pri_tid;
				blk.pri_st  = pri_cursor;
				blk.pri_en  = pri_cursor + len;
				blk.rev     = rev;
				blk.max_en  = 0; /* set once every record is loaded and sorted */

				/* Reverse record: the CIGAR walks the reverse-complement of the ALT
				 * contig, so [alt_st, alt_en) is in RC coordinates.  Remap to
				 * ALT-forward ([len_alt-alt_en, len_alt-alt_st)) while leaving
				 * pri_st/pri_en unchanged; l2b_lift()'s reverse branch then maps the
				 * forward query position back with its decreasing correspondence.
				 * The query length equals ctg->len, so alt_en <= ctg->len and the
				 * subtraction cannot wrap. */
				if (rev) {
					uint64_t fst = ctg->len - blk.alt_en;
					uint64_t fen = ctg->len - blk.alt_st;
					blk.alt_st = fst;
					blk.alt_en = fen;
				}

				if (ctg->n_lift == m_lift) {
					uint32_t m_new = m_lift? m_lift << 1 : 16;
					l2b_lift_t *t = (l2b_lift_t*)realloc(ctg->lift, m_new * sizeof(l2b_lift_t));
					if (t == 0) { oom = 1; break; }
					ctg->lift = t, m_lift = m_new;
				}
				ctg->lift[ctg->n_lift++] = blk;

				alt_cursor += len;
				pri_cursor += len;
			} else if (op == 'I' || op == 'S' || op == 'H') {
				/* Query/ALT-consuming ops with no primary footprint.  A hard clip
				 * removes bases from SEQ but they still occupy the ALT contig, so
				 * (like S and I) it advances the ALT axis -- essential for a
				 * supplementary .alt record whose leading H is its offset into the
				 * ALT contig. */
				alt_cursor += len;
			} else if (op == 'D' || op == 'N') {
				/* Deletion from ALT: advance only pri_cursor. */
				pri_cursor += len;
			} /* P: padding consumes neither coordinate */
		}
		if (oom) break;

		/* Shrink the lift array to exact size; if that fails, keep the larger
		 * one, which is still valid. */
		if (ctg->n_lift > 0 && ctg->n_lift < m_lift) {
			l2b_lift_t *t = kom_realloc(l2b_lift_t, ctg->lift, ctg->n_lift);
			if (t) ctg->lift = t;
		}

		/* Classify only now that the record parsed: a rejected record must not mark
		 * the contig ALT or count toward the load.  n_alt_ctg counts contigs (a
		 * contig may carry several records via supplementary lines), so only the
		 * first accepted record for a contig advances it. */
		if (!ctg->is_alt) ++l2b->n_alt_ctg;
		ctg->is_alt = 1;
		++n_alt;
	}

	free(line);
	/* A lift must end on the primary assembly: with A->B and B->P, a hit on A
	 * would lift onto B, another ALT contig, and be placed by a coordinate that
	 * is itself an alternate.  Checked once every record is read, so the order
	 * of the records does not matter. */
	for (i = 0; !mismatch && !oom && i < l2b->n_ctg; ++i) {
		const l2b_ctg_t *c = &l2b->ctg[i];
		uint32_t b;
		for (b = 0; b < c->n_lift; ++b)
			if (l2b->ctg[c->lift[b].pri_tid].is_alt) {
				fprintf(stderr, "[E::%s] %s: ALT contig '%s' lifts onto '%s', which is itself an ALT contig\n",
					__func__, fn, c->name, l2b->ctg[c->lift[b].pri_tid].name);
				mismatch = 2;
				break;
			}
	}
	/* The M5s are checked once the file is read, so that a mismatch found by the
	 * cheaper checks above costs no hashing, and so the contigs can be hashed in
	 * parallel. */
	if (!mismatch && !oom && feof(fp) && !ferror(fp)) {
		int ret = l2b_alt_check_m5(l2b, fn, m5, n_m5);
		if (ret == -2) oom = 1;
		else if (ret != 0) mismatch = 1;
	}
	free(m5);
	if (oom) {
		fclose(fp);
		l2b_clear_alt(l2b);
		fprintf(stderr, "[E::%s] out of memory while loading %s\n", __func__, fn);
		return -1;
	}
	/* A record or @SQ line that does not fit the index means the .alt was made
	 * against another reference.  Lifting through it would place reads by
	 * coordinates that mean something else here, so refuse the whole file.  So
	 * too for an @SQ line without SN or LN or with a repeated tag, or a lift onto
	 * another ALT contig:
	 * the file is not a usable .alt for any reference. */
	if (mismatch) {
		fclose(fp);
		l2b_clear_alt(l2b);
		if (mismatch == 2) {
			fprintf(stderr, "[E::%s] %s is not a valid ALT file\n", __func__, fn);
			return -3;
		}
		fprintf(stderr, "[E::%s] %s does not match the index; it was made against a different reference\n", __func__, fn);
		return -2;
	}
	/* getline() returns -1 on EOF and on a read error alike, and some libcs
	 * (glibc 2.27, when growing the line buffer fails) return it with neither
	 * the EOF nor the error indicator set.  Anything short of a clean EOF means
	 * only a prefix of the table loaded, so discard everything and report the
	 * failure rather than run on a partial lift table. */
	if (!feof(fp) || ferror(fp)) {
		fclose(fp);
		l2b_clear_alt(l2b);
		return -1;
	}
	fclose(fp);

	/* Blocks were appended in file order.  Reverse records and multi-record ALT
	 * contigs make lift[] non-monotonic in alt_st, but l2b_lift()'s binary search
	 * requires it sorted.  Sort each ALT contig's blocks now that every record is
	 * loaded. */
	for (i = 0; i < l2b->n_ctg; ++i) {
		l2b_ctg_t *c = &l2b->ctg[i];
		uint32_t b;
		if (c->n_lift > 1)
			qsort(c->lift, c->n_lift, sizeof(l2b_lift_t), l2b_lift_cmp);
		/* Overlapping records (e.g. 200M plus 50H50M100H on one ALT) leave alt_en
		 * non-monotonic after the alt_st sort; the running maximum lets
		 * l2b_lift() find an enclosing block with one binary search. */
		for (b = 0; b < c->n_lift; ++b) {
			uint64_t prev = b > 0? c->lift[b-1].max_en : 0;
			c->lift[b].max_en = c->lift[b].alt_en > prev? c->lift[b].alt_en : prev;
		}
	}

	return n_alt;
}

int l2b_lift(const l2b_t *l2b, int64_t alt_tid, uint64_t alt_pos,
             int64_t *pri_tid, uint64_t *pri_pos, uint8_t *rev)
{
	const l2b_ctg_t *ctg;
	int64_t lo, hi, mid, hit;

	if (alt_tid < 0 || alt_tid >= (int64_t)l2b->n_ctg) return 0;
	ctg = &l2b->ctg[alt_tid];
	if (!ctg->is_alt || ctg->n_lift == 0) return 0;

	/* max_en is the running maximum of alt_en, so it is non-decreasing: binary
	 * search for the first block whose max_en exceeds alt_pos.  That block's
	 * own alt_en is what lifted the maximum past alt_pos, and every earlier
	 * block ends at or before alt_pos.  It covers alt_pos iff it starts at or
	 * before it; otherwise every later block starts after alt_pos too (lift[]
	 * is sorted by alt_st) and alt_pos is in a hole.  When several blocks
	 * enclose alt_pos this finds the lowest index (smallest alt_st), and it
	 * stays O(log n) when one long block encloses many short ones. */
	lo = 0; hi = ctg->n_lift;
	while (lo < hi) {
		mid = (lo + hi) / 2;
		if (ctg->lift[mid].max_en <= alt_pos) lo = mid + 1;
		else hi = mid;
	}
	hit = lo < (int64_t)ctg->n_lift && ctg->lift[lo].alt_st <= alt_pos? lo : -1;
	if (hit < 0) return 0; /* in a hole */
	{
		const l2b_lift_t *blk = &ctg->lift[hit];
		*pri_tid = blk->pri_tid;
		*rev      = blk->rev;
		if (!blk->rev) {
			/* Forward: primary coord increases with alt coord. */
			*pri_pos = blk->pri_st + (alt_pos - blk->alt_st);
		} else {
			/* Reverse: primary coord decreases as alt coord increases. */
			*pri_pos = blk->pri_en - 1 - (alt_pos - blk->alt_st);
		}
	}
	return 1;
}

int l2b_save(const char *fn, const l2b_t *l2b)
{
	FILE *fp;
	uint64_t i, len_name = 0, len_comm = 0;
	uint32_t dummy = 0;
	fp = fn == 0 || strcmp(fn, "-") == 0? stdout : fopen(fn, "wb");
	if (fp == 0) return -1;
	for (i = 0; i < l2b->n_ctg; ++i) {
		const l2b_ctg_t *ctg = &l2b->ctg[i];
		len_name += strlen(ctg->name) + 1;
		len_comm += ctg->comm? strlen(ctg->comm) + 1 : 1;
	}
	fwrite(L2B_MAGIC, 1, 4, fp);
	fwrite(&dummy, 4, 1, fp);
	fwrite(&l2b->n_ctg, 8, 1, fp);
	fwrite(&l2b->tot_len, 8, 1, fp);
	fwrite(&l2b->n_ambi, 8, 1, fp);
	fwrite(&l2b->n_mask, 8, 1, fp);
	fwrite(&len_name, 8, 1, fp);
	fwrite(&len_comm, 8, 1, fp);
	fwrite(&l2b->n_pac, 8, 1, fp);
	for (i = 0; i < l2b->n_ctg; ++i)
		fwrite(&l2b->ctg[i].len, 8, 1, fp);
	fwrite(l2b->ambi, 16, l2b->n_ambi, fp);
	fwrite(l2b->mask, 16, l2b->n_mask, fp);
	fwrite(l2b->pac, 8, l2b->n_pac, fp);
	fwrite(l2b->cat_name, 1, len_name, fp); // put strings at the end to make sure uint64_t are all aligned
	fwrite(l2b->cat_comm, 1, len_comm, fp);
	fclose(fp);
	return 0;
}

l2b_t *l2b_load(const char *fn)
{
	FILE *fp;
	char magic[4], *p_name, *p_comm;
	uint32_t dummy;
	uint64_t off, i, len_name, len_comm, rest;
	struct stat st;
	l2b_t *l2b;
	fp = fn == 0 || strcmp(fn, "-") == 0? stdin : fopen(fn, "rb");
	if (fp == 0) return 0;
	if (fread(magic, 1, 4, fp) != 4 || strncmp(magic, L2B_MAGIC, 4) != 0) {
		if (fp != stdin) fclose(fp);
		return 0;
	}
	l2b = kom_calloc(l2b_t, 1);
	if (l2b == 0) {
		if (fp != stdin) fclose(fp);
		return 0;
	}
	if (fread(&dummy, 4, 1, fp) != 1 || fread(&l2b->n_ctg, 8, 1, fp) != 1 || fread(&l2b->tot_len, 8, 1, fp) != 1
		|| fread(&l2b->n_ambi, 8, 1, fp) != 1 || fread(&l2b->n_mask, 8, 1, fp) != 1 || fread(&len_name, 8, 1, fp) != 1
		|| fread(&len_comm, 8, 1, fp) != 1 || fread(&l2b->n_pac, 8, 1, fp) != 1)
		goto load_failure;
	rest = fp != stdin && fstat(fileno(fp), &st) == 0 && S_ISREG(st.st_mode)? (st.st_size > 64? st.st_size - 64 : 0) : UINT64_MAX; // bytes after the header
	if (!l2b_take(&rest, l2b->n_ctg, 8) || !l2b_take(&rest, l2b->n_ambi, 16) || !l2b_take(&rest, l2b->n_mask, 16)
		|| !l2b_take(&rest, l2b->n_pac, 8) || !l2b_take(&rest, len_name, 1) || !l2b_take(&rest, len_comm, 1))
		goto load_failure;
	l2b->ctg = kom_calloc(l2b_ctg_t, l2b->n_ctg);
	if (l2b->n_ctg && l2b->ctg == 0) goto load_failure;
	for (i = 0, off = 0; i < l2b->n_ctg; ++i) { // read contig lengths
		if (fread(&l2b->ctg[i].len, 8, 1, fp) != 1) goto load_failure;
		if (l2b->ctg[i].len > l2b->tot_len - off) goto load_failure; // checked one by one because the sum can wrap
		l2b->ctg[i].off = off;
		off += l2b->ctg[i].len;
	}
	if (off != l2b->tot_len || l2b->n_pac != l2b->tot_len / 32 + (l2b->tot_len % 32 != 0)) goto load_failure;
	l2b->ambi = kom_malloc(l2b_intv_t, l2b->n_ambi);
	l2b->mask = kom_malloc(l2b_intv_t, l2b->n_mask);
	l2b->pac = kom_malloc(uint64_t, l2b->n_pac);
	l2b->cat_name = kom_malloc(char, len_name);
	l2b->cat_comm = kom_malloc(char, len_comm);
	if ((l2b->n_ambi && l2b->ambi == 0) || (l2b->n_mask && l2b->mask == 0) || (l2b->n_pac && l2b->pac == 0)
		|| (len_name && l2b->cat_name == 0) || (len_comm && l2b->cat_comm == 0))
		goto load_failure;
	if (fread(l2b->ambi, 16, l2b->n_ambi, fp) != l2b->n_ambi || fread(l2b->mask, 16, l2b->n_mask, fp) != l2b->n_mask
		|| fread(l2b->pac, 8, l2b->n_pac, fp) != l2b->n_pac || fread(l2b->cat_name, 1, len_name, fp) != len_name
		|| fread(l2b->cat_comm, 1, len_comm, fp) != len_comm)
		goto load_failure;
	p_name = l2b->cat_name, p_comm = l2b->cat_comm;
	for (i = 0; i < l2b->n_ctg; ++i) { // synchronize contig names and comments
		l2b_ctg_t *ctg = &l2b->ctg[i];
		if ((ctg->name = l2b_take_str(&p_name, &len_name)) == 0 || (ctg->comm = l2b_take_str(&p_comm, &len_comm)) == 0) goto load_failure;
		if (*ctg->comm == 0) ctg->comm = 0;
	}
	if (len_name != 0 || len_comm != 0 || !l2b_build_bkt(l2b)) goto load_failure;
	if (fp != stdin) fclose(fp);
	return l2b;
load_failure:
	if (fp != stdin) fclose(fp);
	l2b_destroy(l2b);
	return 0;
}

l2b_t *l2b_load_mmap(const char *fn, int preload)
{
	uint8_t *base;
	const uint64_t *hdr, *lens;
	uint64_t off, i, len_name, len_comm, foff, rest;
	size_t map_len;
	char *p_name, *p_comm;
	l2b_t *l2b;

	base = (uint8_t*)kom_mmap_file(fn, &map_len, preload);
	if (base == 0) return 0;
	if (map_len < 64 || strncmp((const char*)base, L2B_MAGIC, 4) != 0) { kom_munmap(base, map_len); return 0; }

	l2b = kom_calloc(l2b_t, 1);
	if (l2b == 0) { kom_munmap(base, map_len); return 0; }
	l2b->mmap = base;
	l2b->mmap_len = map_len;
	hdr = (const uint64_t*)base; // hdr[0] is magic+dummy; fields start at hdr[1]
	l2b->n_ctg   = hdr[1];
	l2b->tot_len = hdr[2];
	l2b->n_ambi  = hdr[3];
	l2b->n_mask  = hdr[4];
	len_name     = hdr[5];
	len_comm     = hdr[6];
	l2b->n_pac   = hdr[7];
	rest = map_len - 64; // bytes after the header; bound every count before it is multiplied
	if (!l2b_take(&rest, l2b->n_ctg, 8) || !l2b_take(&rest, l2b->n_ambi, 16) || !l2b_take(&rest, l2b->n_mask, 16)
		|| !l2b_take(&rest, l2b->n_pac, 8) || !l2b_take(&rest, len_name, 1) || !l2b_take(&rest, len_comm, 1) || rest != 0)
		goto mmap_failure;

	l2b->ctg = kom_calloc(l2b_ctg_t, l2b->n_ctg); // ctg[] is not stored in the file
	if (l2b->n_ctg && l2b->ctg == 0) goto mmap_failure;
	lens = &hdr[8]; // contig lengths follow the 64-byte header
	for (i = 0, off = 0; i < l2b->n_ctg; ++i) {
		if (lens[i] > l2b->tot_len - off) goto mmap_failure; // checked one by one because the sum can wrap
		l2b->ctg[i].len = lens[i];
		l2b->ctg[i].off = off;
		off += lens[i];
	}
	if (off != l2b->tot_len || l2b->n_pac != l2b->tot_len / 32 + (l2b->tot_len % 32 != 0)) goto mmap_failure;

	foff = 64 + l2b->n_ctg * 8; // point large arrays into the mapped file
	l2b->ambi = (l2b_intv_t*)(base + foff); foff += l2b->n_ambi * 16;
	l2b->mask = (l2b_intv_t*)(base + foff); foff += l2b->n_mask * 16;
	l2b->pac  = (uint64_t*)  (base + foff); foff += l2b->n_pac  * 8;
	l2b->cat_name = (char*)(base + foff);   foff += len_name;
	l2b->cat_comm = (char*)(base + foff);

	p_name = l2b->cat_name, p_comm = l2b->cat_comm;
	for (i = 0; i < l2b->n_ctg; ++i) { // synchronize contig names and comments
		l2b_ctg_t *ctg = &l2b->ctg[i];
		if ((ctg->name = l2b_take_str(&p_name, &len_name)) == 0 || (ctg->comm = l2b_take_str(&p_comm, &len_comm)) == 0) goto mmap_failure;
		if (*ctg->comm == 0) ctg->comm = 0;
	}
	if (len_name != 0 || len_comm != 0 || !l2b_build_bkt(l2b)) goto mmap_failure;
	return l2b;
mmap_failure:
	l2b_destroy(l2b);
	return 0;
}

/******************************
 * Save .paf files for bwtgen *
 ******************************/

int l2b_save_pac(const char *fn, const l2b_t *l2b, int both_strand)
{
	FILE *fp;
	uint64_t n_pac, x;
	int64_t i;
	uint8_t *pac, ct;

	fp = fn == 0 || strcmp(fn, "-") == 0? stdout : fopen(fn, "wb");
	if (fp == 0) return -1;

	// fill pac[]
	n_pac = ((both_strand? l2b->tot_len * 2 : l2b->tot_len) + 3) / 4;
	pac = kom_calloc(uint8_t, n_pac);
	for (i = 0, x = 0; i < l2b->tot_len; ++i, ++x)
		pac[x>>2] |= l2b_get0(l2b, i) << (~x&3) * 2;
	if (both_strand)
		for (i = l2b->tot_len - 1; i >= 0; --i, ++x)
			pac[x>>2] |= (3 - l2b_get0(l2b, i)) << (~x&3) * 2;

	// write pac
	fwrite(pac, 1, (x>>2) + ((x&3) == 0? 0 : 1), fp);
	// the following codes make the pac file size always (x/4+1+1)
	if (x % 4 == 0) {
		ct = 0;
		fwrite(&ct, 1, 1, fp);
	}
	ct = x % 4;
	fwrite(&ct, 1, 1, fp);

	fclose(fp);
	free(pac);
	return 0;
}

static inline uint8_t l2b_c2t(uint8_t b) { return b == 1? 3 : b; } // C(1) -> T(3)
static inline uint8_t l2b_g2a(uint8_t b) { return b == 2? 0 : b; } // G(2) -> A(0)

int l2b_save_pac_meth(const char *fn, const l2b_t *l2b, int both_strand)
{
	FILE *fp;
	uint64_t n_pac, x, len;
	int64_t i;
	uint8_t *pac, ct, b;

	fp = fn == 0 || strcmp(fn, "-") == 0? stdout : fopen(fn, "wb");
	if (fp == 0) return -1;

	len = l2b->tot_len * 2; // c2t + g2a
	if (both_strand) len *= 2; // forward + reverse
	n_pac = (len + 3) / 4;
	pac = kom_calloc(uint8_t, n_pac);

	// c2t forward
	for (i = 0, x = 0; i < l2b->tot_len; ++i, ++x) {
		b = l2b_c2t(l2b_get0(l2b, i));
		pac[x>>2] |= b << ((~x&3) * 2);
	}
	// g2a forward
	for (i = 0; i < l2b->tot_len; ++i, ++x) {
		b = l2b_g2a(l2b_get0(l2b, i));
		pac[x>>2] |= b << ((~x&3) * 2);
	}
	if (both_strand) {
		// g2a reverse (reverse complement of g2a converted sequence)
		for (i = l2b->tot_len - 1; i >= 0; --i, ++x) {
			b = 3 - l2b_g2a(l2b_get0(l2b, i));
			pac[x>>2] |= b << ((~x&3) * 2);
		}
		// c2t reverse (reverse complement of c2t converted sequence)
		for (i = l2b->tot_len - 1; i >= 0; --i, ++x) {
			b = 3 - l2b_c2t(l2b_get0(l2b, i));
			pac[x>>2] |= b << ((~x&3) * 2);
		}
	}

	fwrite(pac, 1, (x>>2) + ((x&3) == 0? 0 : 1), fp);
	if (x % 4 == 0) {
		ct = 0;
		fwrite(&ct, 1, 1, fp);
	}
	ct = x % 4;
	fwrite(&ct, 1, 1, fp);

	fclose(fp);
	free(pac);
	return 0;
}
