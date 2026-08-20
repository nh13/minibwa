#define _DEFAULT_SOURCE // expose fileno() under -std=c99 (glibc)
#include <zlib.h>
#include <stdio.h>
#include <assert.h>
#include <sys/stat.h>
#include "kommon.h"
#include "l2bit.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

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
	if (!l2b_build_bkt(l2b)) return; // every reference not read from a .l2b ends here; first, so that a failure leaves the strings alone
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
	gzFile fp;
	kseq_t *ks;
	l2b_t *l2b;
	uint64_t rng = seed;

	fp = fn == 0 || strcmp(fn, "-") == 0? gzdopen(0, "r") : gzopen(fn, "r");
	if (fp == 0) return 0;
	ks = kseq_init(fp);
	l2b = kom_calloc(l2b_t, 1);
	while (kseq_read(ks) >= 0) {
		l2b_format_seq(ks->seq.l, ks->seq.s, &rng);
		l2b_add_seq(l2b, ks->seq.l, ks->seq.s, ks->name.s, ks->comment.l? ks->comment.s : 0, &rng);
	}
	kseq_destroy(ks);
	gzclose(fp);
	l2b_collate_str(l2b);
	if (l2b->n_ctg && l2b->cat_name == 0) { l2b_destroy_uncollated(l2b); return 0; }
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
	free(l2b->bkt_ctg); free(l2b->bkt_ambi);
	if (l2b->mmap) { // ambi/mask/pac/cat_name/cat_comm point into the mapped file
		free(l2b->ctg); // ctg[] is always heap-allocated
		kom_munmap(l2b->mmap, l2b->mmap_len);
	} else {
		free(l2b->cat_name); free(l2b->cat_comm);
		free(l2b->pac); free(l2b->ambi); free(l2b->mask); free(l2b->ctg);
	}
	free(l2b);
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
		|| kom_fread_huge(fp, l2b->n_pac << 3, l2b->pac) != l2b->n_pac << 3 || fread(l2b->cat_name, 1, len_name, fp) != len_name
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
