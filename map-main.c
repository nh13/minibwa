#define _DEFAULT_SOURCE // expose lstat() under -std=c99 (glibc >= 2.19)
#define _BSD_SOURCE     // ditto on older glibc (e.g. CentOS 7 / glibc 2.17)
#include <stdio.h>
#include <assert.h>
#include <stdlib.h>
#include <ctype.h>
#include <errno.h>
#include <string.h>
#include <pthread.h>
#include <sys/stat.h>
#include <zlib.h>
#include "kommon.h"
#include "mbpriv.h"
#include "bseq.h"
#include "kalloc.h"
#include "kthread.h"
#include "ketopt.h"
#include "kseq.h"
#include "regime.h"
KSTREAM_INIT(gzFile, gzread, 0x10000)

#define MB_MAX_PEN_CLIP 32767 // upper bound for -L

#define MB_N_RAMP 4

// Read the k-th batch, from 0. Batch boundaries don't affect how single-end reads are
// mapped, so there the first MB_N_RAMP batches are opt->mb_size/16, /8, /4 and /2 bases: mapping starts early, not after
// the first full batch, which can hold most of a small long-read run. Pairs keep full batches, as the insert size is
// estimated from each batch.
static mb_bseq1_t *mb_read_batch(const mb_opt_t *opt, int32_t n_fp, mb_bseq_file_t **fp, int64_t k, int *n_seq)
{
	int min_cnt = 40000; // should be smaller than opt->mb_size / (read_len * 2) for typical paired-end reads
	int with_qual = !(opt->flag & MB_F_PAF);
	int with_comment = !!(opt->flag & MB_F_COPY_COMMENT);
	int is_pe = !!(opt->flag & MB_F_PE);
	int64_t size = opt->mb_size;
	mb_bseq1_t *seq;
	if (n_fp > 1) return mb_bseq_read_frag(n_fp, fp, size, with_qual, with_comment, n_seq);
	if (!is_pe && k < MB_N_RAMP) size >>= MB_N_RAMP - k, min_cnt = 0;
	do { // a malformed record ends a batch; if it is the first one, the batch is empty but there may be more reads
		seq = mb_bseq_read(fp[0], size, with_qual, with_comment, is_pe, min_cnt, opt->max_mb_size, n_seq);
	} while (seq == 0 && !mb_bseq_eof(fp[0]) && mb_bseq_error(fp[0]) == 0);
	return seq;
}

// The input files. With 2+ threads, another thread reads the first batch while the index loads.
typedef struct {
	mb_opt_t opt;
	int32_t n, n_open, err; // n_open < n if fn[n_open] could not be opened, with errno in err
	const char **fn;
	mb_bseq_file_t **fp;
	int32_t is_running; // whether the thread is to be joined; until then, it owns fp[], seq and n_seq
	pthread_t tid;
	mb_bseq1_t *seq; // the first batch
	int n_seq;
} mb_input_t;

static void *mb_input_worker(void *data)
{
	mb_input_t *in = (mb_input_t*)data;
	in->seq = mb_read_batch(&in->opt, in->n, in->fp, 0, &in->n_seq);
	return 0;
}

// Open the files and start reading. An error here is kept for mb_map_file(), so that one in the index comes first.
static mb_input_t *mb_input_start(const mb_opt_t *opt, int32_t n, const char **fn)
{
	mb_input_t *in = kom_calloc(mb_input_t, 1); // on the heap, as an error can end main() while the thread runs
	in->opt = *opt, in->n = n, in->fn = fn;
	in->fp = kom_calloc(mb_bseq_file_t*, n);
	for (in->n_open = 0; in->n_open < n; ++in->n_open)
		if ((in->fp[in->n_open] = mb_bseq_open(fn[in->n_open])) == 0) {
			in->err = errno;
			break;
		}
	if (in->n_open == n && opt->n_thread > 1)
		in->is_running = pthread_create(&in->tid, 0, mb_input_worker, in) == 0;
	return in;
}

static void mb_input_join(mb_input_t *in)
{
	if (in->is_running) pthread_join(in->tid, 0);
	in->is_running = 0;
}

static void mb_input_destroy(mb_input_t *in)
{
	int32_t i;
	for (i = 0; i < in->n_open; ++i)
		mb_bseq_close(in->fp[i]);
	free(in->fp); free(in);
}

typedef struct {
	int32_t n_fp, n_threads;
	int64_t n_base, n_seq, n_batch;
	const mb_opt_t *opt;
	mb_bseq_file_t **fp;
	mb_input_t *in;
	const mb_idx_t *idx;
	FILE *fp_out;
	char *last_name;       // if reads are paired by name, the name of the last read of the last batch
	int32_t n_last;        // how many reads in a row had that name, up to 2
	char *err_name;        // the name of a read after two others with the same name; no reads are mapped from there on
	const char *err_fn;    // the file with that read
} pipeline_t;

typedef struct {
	const pipeline_t *p;
    int32_t n_seq, n_frag, n_sb, n_pe;
	int32_t *n_hit, *seg_off, *seg_cnt;
	int32_t *sb_off, *sb_cnt;
	mb_pestat_t pes[4];
	mb_bseq1_t *seq;
	mb_hit_t **hit;
	mb_tbuf_t **tbuf;
	kstring_t *str;       // per-superbatch SAM/PAF text, built in parallel (step 1), written in order (step 2)
	void **fmt_km;        // per-thread kalloc pools for the parallel format pass
} step_t;

static void worker_for_se_batch(void *data, long i, int tid)
{
	step_t *s = (step_t*)data;
	const mb_opt_t *opt = s->p->opt;
	const mb_idx_t *idx = s->p->idx;
	mb_tbuf_t *b = s->tbuf[tid];
	void *km;
	int64_t tot;
	int32_t n, j, k, l, p, *len;
	uint8_t **seq, *buf;
	mb_sai_v *sai;

	km = mb_tbuf_km(b);
	for (k = 0, n = 0, tot = 0; k < s->sb_cnt[i]; ++k) {
		n += s->seg_cnt[s->sb_off[i] + k];
		int32_t off = s->seg_off[s->sb_off[i] + k];
		int32_t cnt = s->seg_cnt[s->sb_off[i] + k];
		for (j = 0; j < cnt; ++j)
			tot += s->seq[off + j].l_seq;
	}
	buf = Kmalloc(km, uint8_t, tot);
	len = Kmalloc(km, int32_t, n);
	seq = Kmalloc(km, uint8_t*, n);
	sai = Kcalloc(km, mb_sai_v, n);
	for (k = p = 0, tot = 0; k < s->sb_cnt[i]; ++k) {
		int32_t off = s->seg_off[s->sb_off[i] + k];
		int32_t cnt = s->seg_cnt[s->sb_off[i] + k];
		for (j = 0; j < cnt; ++j) {
			const mb_bseq1_t *t = &s->seq[off + j];
			l2b_meth_t mt = !idx->is_meth? L2B_METH_NONE : (j&1) == 0? L2B_METH_C2T : L2B_METH_G2A;
			len[p] = t->l_seq;
			seq[p] = &buf[tot], tot += t->l_seq;
			for (l = 0; l < t->l_seq; ++l)
				seq[p][l] = kom_nt4_table[(uint8_t)t->seq[l]];
			if (mt != L2B_METH_NONE) l2b_meth_convert(mt, len[p], seq[p]);
			++p;
		}
	}
	assert(p == n);
	mb_seed_intv_batch(km, idx, n, len, seq, opt->min_len, opt->max_sub_occ, opt->min_sub_occ, sai);
	kfree(km, seq);
	kfree(km, len);
	kfree(km, buf);

	for (k = p = 0; k < s->sb_cnt[i]; ++k) {
		int32_t off = s->seg_off[s->sb_off[i] + k];
		int32_t cnt = s->seg_cnt[s->sb_off[i] + k];
		for (j = 0; j < cnt; ++j) {
			const mb_bseq1_t *t = &s->seq[off + j];
			mb_opt_t opt_adap;
			l2b_meth_t mt = !idx->is_meth? L2B_METH_NONE : (j&1) == 0? L2B_METH_C2T : L2B_METH_G2A;
			mb_opt_adap(opt, t->l_seq, &opt_adap);
			s->hit[off+j] = mb_map_sai(&opt_adap, idx, t->l_seq, t->seq, mt, &sai[p], &s->n_hit[off+j], b, t->name);
			++p;
		}
	}
	kfree(km, sai);
	mb_tbuf_reset(b, opt->cap_kalloc);
}

static void worker_for_pe(void *data, long i, int tid)
{
	step_t *s = (step_t*)data;
	mb_tbuf_t *b = s->tbuf[tid];
	int32_t off, r, len[2];
	char *seq[2];
	if (s->seg_cnt[i] != 2) return;
	off = s->seg_off[i];
	if (kom_dbg_flag & MB_DBG_QNAME) fprintf(stderr, "QP\t%s\t%d\n", s->seq[off].name, tid);
	for (r = 0; r < 2; ++r) {
		seq[r] = s->seq[off + r].seq;
		len[r] = s->seq[off + r].l_seq;
	}
	mb_pair(mb_tbuf_km(b), s->p->opt, s->p->idx->l2b, &s->n_hit[off], &s->hit[off], s->pes, len, seq);
}

// Format one superbatch worth of fragments into its own kstring. Each worker
// touches only s->str[i], so the pass is thread-safe; the SAM/PAF text that was
// previously built serially in step 2 is produced here in parallel instead.
static void worker_for_format(void *data, long i, int tid)
{
	step_t *s = (step_t*)data;
	const mb_opt_t *opt = s->p->opt;
	const mb_idx_t *idx = s->p->idx;
	kstring_t *out = &s->str[i];
	void *km = s->fmt_km[tid]; // per-thread kalloc pool, reused across this thread's superbatches
	int64_t est = 0;
	int32_t b, k, j;
	out->l = 0;
	// pre-size from the superbatch's bases (SEQ+QUAL ~ 2*l_seq) plus a fixed
	// per-record allowance for the name and fields, so the per-field appends do
	// not grow the buffer up from zero (which also rounds up to ~1.7x the size)
	for (b = 0; b < s->sb_cnt[i]; ++b) {
		int32_t frag = s->sb_off[i] + b;
		for (k = s->seg_off[frag]; k < s->seg_off[frag] + s->seg_cnt[frag]; ++k)
			est += 2 * (int64_t)s->seq[k].l_seq + 128;
	}
	if (est + 1 > (int64_t)out->m) { out->m = est + 1; out->s = kom_realloc(char, out->s, out->m); }
	for (b = 0; b < s->sb_cnt[i]; ++b) {
		int32_t frag = s->sb_off[i] + b;
		int32_t seg_st = s->seg_off[frag], seg_en = s->seg_off[frag] + s->seg_cnt[frag];
		for (k = seg_st; k < seg_en; ++k) {
			mb_bseq1_t *t = &s->seq[k];
			int32_t mate_qlen = 0; // mate's l_seq for MC:Z; 0 suppresses MC/MQ
			if (seg_en - seg_st > 1) {
				int32_t mate_idx = k != seg_en - 1? k + 1 : seg_st; // wrap around if k is the last segment
				mate_qlen = s->seq[mate_idx].l_seq;
			}
			if (s->n_hit[k] > 0) { // the query has at least one hit
				int32_t n_sec = 0, alt_rec;
				for (j = 0; j < s->n_hit[k]; ++j) {
					const mb_hit_t *h = &s->hit[k][j];
					/* --alt-records emits every ALT hit, so it also bypasses the
					 * secondary score-ratio filter upstream added below. */
					alt_rec = (opt->flag & MB_F_ALT_RECORDS) && h->is_alt;
					if (h->parent == h->id || n_sec < opt->out_n || alt_rec) {
						if (h->parent != h->id && !alt_rec) {
							const mb_hit_t *p = &s->hit[k][h->parent];
							if (p->p && h->p) {
								if (h->p->dp_max < (double)opt->out_s * p->p->dp_max) continue;
							} else {
								if (h->score < (double)opt->out_s * p->score) continue;
							}
						}
						mb_format(km, out, idx->l2b, t, seg_en - seg_st, &s->n_hit[seg_st], &s->hit[seg_st], j, opt, k - seg_st, mate_qlen);
						/* An --alt-records hit is emitted as an extra and bypasses
						 * the out_n cap, so it must not consume the non-ALT
						 * secondary budget either -- otherwise it can crowd out
						 * genuine secondaries the user asked for with -h/out_n. */
						n_sec += (h->parent != h->id) && !alt_rec;
					}
				}
			} else if (!(opt->flag & MB_F_NO_UNMAP)) {
				mb_format(km, out, idx->l2b, t, seg_en - seg_st, &s->n_hit[seg_st], &s->hit[seg_st], -1, opt, k - seg_st, mate_qlen);
			}
		}
	}
}

static void mb_free_reads(mb_bseq1_t *seq, int32_t st, int32_t en)
{
	int32_t i;
	for (i = st; i < en; ++i) {
		free(seq[i].seq); free(seq[i].name);
		free(seq[i].qual); free(seq[i].comment);
	}
}

// Find the first read after two others with the same name, and drop the reads from there on. Return the number of reads
// left. The names at the end of the last batch count too, as a batch may end between two reads with the same name.
static int32_t mb_check_names(pipeline_t *p, int32_t n_seq, mb_bseq1_t *seq)
{
	int32_t i;
	const char *last = p->last_name;
	for (i = 0; i < n_seq; last = seq[i++].name) {
		p->n_last = last && mb_qname_same(last, seq[i].name)? p->n_last + 1 : 1;
		if (p->n_last > 2) {
			p->err_name = kom_strdup(seq[i].name);
			p->err_fn = p->in->fn[i % p->n_fp]; // a batch has the same number of reads from each file
			mb_free_reads(seq, i, n_seq);
			return i;
		}
	}
	free(p->last_name);
	p->last_name = kom_strdup(seq[n_seq - 1].name); // a copy, as the batch may be freed before the next one is read
	return n_seq;
}

static void *worker_pipeline(void *shared, int step, void *in)
{
	int i, j, k;
    pipeline_t *p = (pipeline_t*)shared;
	const mb_opt_t *opt = p->opt;
    if (step == 0) { // step 0: read sequences
		int frag_mode = (p->n_fp > 1 || !!(opt->flag & MB_F_PE));
        step_t *s;
		if (ferror(p->fp_out) || p->err_name) return 0; // stop reading if the output or the last batch has failed
        s = kom_calloc(step_t, 1);
		if (p->n_batch == 0 && p->in->is_running) {
			mb_input_join(p->in);
			s->seq = p->in->seq, s->n_seq = p->in->n_seq;
		} else s->seq = mb_read_batch(opt, p->n_fp, p->fp, p->n_batch, &s->n_seq);
		++p->n_batch;
		if (s->seq && frag_mode && (s->n_seq = mb_check_names(p, s->n_seq, s->seq)) == 0) {
			free(s->seq);
			s->seq = 0;
		}
		if (s->seq) {
			int32_t sb_len, sb_off;
			s->p = p;
			for (i = 0; i < 4; ++i) s->pes[i].failed = 1;
			for (i = 0; i < s->n_seq; ++i)
				s->seq[i].id = p->n_seq++;
			s->tbuf = kom_calloc(mb_tbuf_t*, opt->n_thread);
			for (i = 0; i < opt->n_thread; ++i)
				s->tbuf[i] = mb_tbuf_init(opt->flag&MB_F_NO_KALLOC);
			s->n_hit = kom_calloc(int32_t, 5 * s->n_seq); // maybe over allocation as the following 4 members may not need this much
			s->seg_off = s->n_hit   + s->n_seq;
			s->seg_cnt = s->seg_off + s->n_seq;
			s->sb_off  = s->seg_cnt + s->n_seq;
			s->sb_cnt  = s->sb_off  + s->n_seq;
			s->hit = kom_calloc(mb_hit_t*, s->n_seq);
			// set seg_cnt[] and seg_off[]
			for (i = 1, j = 0; i <= s->n_seq; ++i) {
				if (i == s->n_seq || !frag_mode || !mb_qname_same(s->seq[i-1].name, s->seq[i].name)) {
					assert(i - j <= 2);
					s->seg_cnt[s->n_frag] = i - j;
					s->seg_off[s->n_frag++] = j;
					if (i - j == 2) s->n_pe++;
					j = i;
				}
			}
			if (s->n_pe > 0) { // trim trailing "/[12]" for paired-end reads
				for (i = 0; i < s->n_frag; ++i) {
					int32_t j0, j1, l0, l1;
					if (s->seg_cnt[i] != 2) continue;
					j0 = s->seg_off[i] + 0, l0 = strlen(s->seq[j0].name);
					j1 = s->seg_off[i] + 1, l1 = strlen(s->seq[j1].name);
					if (l0 < 3 || l0 != l1) continue;
					if (s->seq[j0].name[l0 - 1] != s->seq[j1].name[l1 - 1] && s->seq[j0].name[l0 - 2] == '/')
						s->seq[j0].name[l0 - 2] = s->seq[j1].name[l1 - 2] = 0; // truncate
				}
			}
			// set sb_cnt[] and sb_off[]
			for (i = 0, sb_len = sb_off = 0; i < s->n_frag; ++i) {
				if (sb_len >= opt->sb_len || i - sb_off >= opt->sb_seq) {
					s->sb_off[s->n_sb] = sb_off;
					s->sb_cnt[s->n_sb++] = i - sb_off;
					sb_len = 0;
					sb_off = i;
				}
				for (j = 0; j < s->seg_cnt[i]; ++j)
					sb_len += s->seq[s->seg_off[i] + j].l_seq;
			}
			s->sb_off[s->n_sb] = sb_off;
			s->sb_cnt[s->n_sb++] = i - sb_off;
			s->str = kom_calloc(kstring_t, s->n_sb); // per-superbatch output buffers, filled in step 1
			return s;
		} else free(s);
    } else if (step == 1) { // step 1: map
		step_t *s = (step_t*)in;
		kt_for(opt->n_thread, worker_for_se_batch, in, s->n_sb);
		if ((opt->flag & MB_F_PE) && s->n_frag < s->n_seq && !(opt->flag & (MB_F_NO_PAIRING|MB_F_NO_ALN))) { // PE mode
			if ((opt->flag & MB_F_PE_PREDEF) || s->n_pe < 20) { // use predefined PE stats
				s->pes[1].failed = 0;
				s->pes[1].avg = opt->pe_avg, s->pes[1].std = opt->pe_std;
				s->pes[1].lo = opt->pe_lo, s->pes[1].hi = opt->pe_hi;
			} else { // estimate PE stats from data
				void *km;
				km = opt->flag & MB_F_NO_KALLOC? 0 : km_init();
				mb_pestat(km, opt, s->n_frag, s->seg_off, s->seg_cnt, s->n_hit, s->hit, s->pes);
				if (km) km_destroy(km);
			}
			kt_for(opt->n_thread, worker_for_pe, in, s->n_frag);
		}
		// build SAM/PAF text in parallel so step 2 is pure ordered I/O. one kalloc
		// pool per thread (reused across superbatches) keeps mb_format off the
		// shared allocator without per-superbatch init/destroy churn.
		s->fmt_km = kom_calloc(void*, opt->n_thread);
		for (i = 0; i < opt->n_thread; ++i)
			s->fmt_km[i] = opt->flag & MB_F_NO_KALLOC? 0 : km_init();
		kt_for(opt->n_thread, worker_for_format, in, s->n_sb);
		for (i = 0; i < opt->n_thread; ++i)
			if (s->fmt_km[i]) km_destroy(s->fmt_km[i]);
		free(s->fmt_km);
		return in;
    } else if (step == 2) { // step 2: output (pure ordered I/O; text was built in step 1)
        step_t *s = (step_t*)in;
		int64_t tot_len = 0;

		for (i = 0; i < opt->n_thread; ++i)
			mb_tbuf_destroy(s->tbuf[i]);
		free(s->tbuf);

		// write the prebuilt per-superbatch buffers in input order, then free them
		for (i = 0; i < s->n_sb; ++i) {
			if (s->str[i].l) fwrite(s->str[i].s, 1, s->str[i].l, s->p->fp_out);
			free(s->str[i].s);
		}
		free(s->str);

		// free per-read mapping results and sequences
		for (k = 0; k < s->n_frag; ++k) {
			int32_t seg_st = s->seg_off[k], seg_en = s->seg_off[k] + s->seg_cnt[k];
			for (i = seg_st; i < seg_en; ++i) {
				tot_len += s->seq[i].l_seq;
				for (j = 0; j < s->n_hit[i]; ++j) free(s->hit[i][j].p);
				free(s->hit[i]);
			}
		}
		mb_free_reads(s->seq, 0, s->n_seq);

		free(s->hit); free(s->n_hit); free(s->seq);
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::%s::%.3f*%.2f] mapped %ld bp in %ld sequences\n", __func__, kom_realtime(), kom_percent_cpu(), (long)tot_len, (long)s->n_seq);
		free(s);
	}
    return 0;
}

// has_pe_opt: whether the command has option --pe, for an error message
static int32_t mb_map_file(const mb_opt_t *opt, const mb_idx_t *idx, mb_input_t *in, const char *hdr, const char *fn_out, int has_pe_opt)
{
	int32_t i, n = in->n, pl_thread, err;
	pipeline_t pl;
	if (in->n_open < n) {
		if (kom_verbose >= 1)
			fprintf(stderr, "ERROR: failed to open file '%s': %s\n", in->fn[in->n_open], strerror(in->err));
		mb_input_destroy(in);
		return -1;
	}
	memset(&pl, 0, sizeof(pipeline_t));
	pl.n_fp = n;
	pl.fp = in->fp;
	pl.in = in;
	pl.fp_out = fn_out == 0 || strcmp(fn_out, "-") == 0? stdout : fopen(fn_out, "wb");
	if (pl.fp_out == 0) {
		if (kom_verbose >= 1)
			fprintf(stderr, "ERROR: failed to open output file '%s': %s\n", fn_out, strerror(errno));
		if (!in->is_running) mb_input_destroy(in); // otherwise leave it; waiting for the thread could take forever on a pipe
		return -1;
	}
	if (hdr) fputs(hdr, pl.fp_out);
	pl.opt = opt, pl.idx = idx;
	pl_thread = opt->n_thread <= 2? opt->n_thread : 3;

	kt_pipeline(pl_thread, worker_pipeline, &pl, 3);

	errno = 0; // drop any stale errno; report only what fflush() or fclose() sets
	err = fflush(pl.fp_out) != 0 || ferror(pl.fp_out);
	if (pl.fp_out != stdout && fclose(pl.fp_out) != 0) err = 1;
	if (err && kom_verbose >= 1)
		fprintf(stderr, "ERROR: failed to write output file '%s': %s\n", fn_out && strcmp(fn_out, "-")? fn_out : "stdout", errno? strerror(errno) : "write error");
	if (pl.err_name) {
		err = 1;
		if (kom_verbose >= 1)
			fprintf(stderr, "ERROR: failed to read file: %s: more than two reads in a row are named '%.*s'%s\n",
					strcmp(pl.err_fn, "-")? pl.err_fn : "stdin", mb_qname_len(pl.err_name), pl.err_name, // without /1 or /2
					has_pe_opt && n == 1? "; use --pe=no if the reads are not paired" : ""); // it has no effect here with 2+ files
	}
	free(pl.err_name); free(pl.last_name);
	if (in->is_running) return -1; // the output failed before the first batch was needed; as above, don't wait
	for (i = 0; i < n; ++i) {
		const char *msg = mb_bseq_error(pl.fp[i]);
		if (msg) {
			err = 1;
			if (kom_verbose >= 1)
				fprintf(stderr, "ERROR: failed to read file: %s\n", msg); // msg has the file name
		}
	}
	mb_input_destroy(in);
	return err? -1 : 0;
}

/********************
 * Arbitrary header *
 ********************/

static void mb_insert_hdr(kstring_t *out, const char *str)
{
	out->l = 0;
	if (str[0] == '@' && strlen(str) > 4) {
		char *dup;
		dup = mb_escape(kom_strdup(str));
		kom_sprintf_lite(out, "%s\n", dup);
		free(dup);
	} else if (str[0] != '@') {
		int dret;
		kstring_t tmp = {0,0,0};
		gzFile fp;
		kstream_t *ks;
		fp = gzopen(str, "r");
		if (fp == 0) return;
		gzbuffer(fp, KOM_GZ_BUFSIZE);
		ks = ks_init(fp);
		while (ks_getuntil(ks, KS_SEP_LINE, &tmp, &dret) >= 0)
			if (tmp.s[0] == '@' && tmp.l > 4 && tmp.s[3] == '\t')
				kom_sprintf_lite(out, "%s\n", tmp.s);
		free(tmp.s);
		ks_destroy(ks);
		gzclose(fp);
	}
}

/*******
 * CLI *
 *******/

static ko_longopt_t long_options[] = {
	{ "kalloc",       ko_no_argument,       301 },
	{ "outn",         ko_required_argument, 302 },
	{ "rescue",       ko_required_argument, 304 },
	{ "eqx",          ko_no_argument,       305 },
	{ "pe",           ko_required_argument, 306 },
	{ "long",         ko_optional_argument, 307 },
	{ "adap",         ko_required_argument, 308 },
	{ "chain-only",   ko_no_argument,       309 },
	{ "meth",         ko_no_argument,       310 },
	{ "hic",          ko_no_argument,       311 },
	{ "xa",           ko_required_argument, 312 },
	{ "mmap",         ko_optional_argument, 313 },
	{ "xa-ratio",     ko_required_argument, 314 },
	{ "outs",         ko_required_argument, 315 },
	{ "meth-tags",    ko_required_argument, 322 },
	{ "max-sub-occ",  ko_required_argument, 320 }, // ablation: 0 disables Pass-2 sub-SMEM reseeding
	{ "min-sub-occ",  ko_required_argument, 321 }, // ablation: skip Pass-2 for SMEMs with SA-interval size < N (default 1)
	{ "index-regime", ko_required_argument, 323 },
	{ "index-mem",    ko_required_argument, 324 },
	{ "list-regimes", ko_no_argument,       325 },
	{ "alt",          ko_required_argument, 316 },
	{ "no-alt",       ko_no_argument,       319 },
	{ "alt-records",  ko_no_argument,       317 },
	{ "alt-lift-tol", ko_required_argument, 318 },
	{ "dbg-aln-seq",  ko_no_argument,       601 },
	{ "dbg-anchor",   ko_no_argument,       602 },
	{ "dbg-seed",     ko_no_argument,       603 },
	{ "dbg-qname",    ko_no_argument,       604 },
	{ "dbg-aln-pe",   ko_no_argument,       605 },
	{ "dbg-an-pos",   ko_no_argument,       606 }, // anchor position
	{ "dbg-no-alt-proj", ko_no_argument,    607 }, // ablate ALT->primary projection (testing)
	{ "dbg-alt-proj", ko_no_argument,       608 }, // trace projected primary anchors (testing)
	{ "dbg-no-alt-survive", ko_no_argument, 609 }, // ablate the mb_select_sub survival guard (testing)
	{ "version",      ko_no_argument,       901 },
	{ "help",         ko_no_argument,       902 },
	{ 0, 0, 0 }
};

static int usage_map(FILE *fp, const mb_opt_t *opt)
{
	fprintf(fp, "Usage: minibwa map [options] <in.idx> <in.fastq>\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  Common:\n");
	fprintf(fp, "    -f               output PAF (SAM by default)\n");
	fprintf(fp, "    -t INT           number of worker threads [%d]\n", opt->n_thread);
	fprintf(fp, "    -l NUM           treat reads <NUM as short reads in the default adaptive mode [%d]\n", opt->max_sr_len);
	fprintf(fp, "    -R STR           SAM read group line in a format like '@RG\\tID:foo\\tSM:bar' []\n");
	fprintf(fp, "    -b STR           output a base alignment tag: cs, ds or MD []\n");
	fprintf(fp, "    --hic            map Hi-C reads; equivalent to option -5P\n");
	fprintf(fp, "    --meth           map *directional* bisulfite sequencing reads\n");
	fprintf(fp, "    --meth-tags=STR  with --meth, emit these tags: all, none, a list like XR,XG,\n");
	fprintf(fp, "                     or ^ then a list to exclude, e.g. ^XM [all]\n");
	fprintf(fp, "  Mapping:\n");
	fprintf(fp, "    -k INT           min seed length [%d]\n", opt->min_len);
	fprintf(fp, "    -c NUM           max seed occurrences [%d]\n", opt->max_occ);
	fprintf(fp, "    -g NUM           max gap size, controlling extension and chain breaking [%d]\n", opt->max_gap);
	fprintf(fp, "    -w NUM           bandwidth [%d]\n", opt->bw);
	fprintf(fp, "    -W NUM           long bandwidth (for long reads or the adaptive mode) [%d]\n", opt->bw_long);
    fprintf(fp, "    -m INT           min chaining score [%d]\n", opt->min_chain_score);
	fprintf(fp, "    -p FLOAT         min secondary-to-primary score ratio [%g]\n", opt->pri_ratio);
	fprintf(fp, "    -N INT           retain at most INT secondary alignments [%d]\n", opt->best_n);
	fprintf(fp, "    --chain-only     perform chaining only without base alignment; force -fP\n");
	fprintf(fp, "    --max-sub-occ=INT  reseed Pass-2 sub-SMEMs only when SA-interval size <= INT (0 disables Pass-2) [%d]\n", opt->max_sub_occ);
	fprintf(fp, "    --min-sub-occ=INT  skip Pass-2 reseeding when SA-interval size < INT [%d]\n", opt->min_sub_occ);
	fprintf(fp, "    -x STR           preset (sr, lr or adap for mixed short/long reads) [adap]\n");
	fprintf(fp, "  Alignment:\n");
	fprintf(fp, "    -A INT           matching score [%d]\n", opt->a);
	fprintf(fp, "    -B INT           mismatching openalty [%d]\n", opt->b);
	fprintf(fp, "    -O INT1[,INT2]   gap open penalty [%d,%d]\n", opt->q, opt->q2);
	fprintf(fp, "    -E INT1[,INT2]   gap extension penalty [%d,%d]\n", opt->e, opt->e2);
	fprintf(fp, "    -s INT           suppress alignment with DP score lower than INT*{-A} [%d]\n", opt->min_dp_max);
	fprintf(fp, "    -L INT[,INT]     5'/3' soft-clip penalty (extend through noisy ends if `mqe + end_bonus + L > max`) [%d,%d]\n", opt->pen_clip5, opt->pen_clip3);
	fprintf(fp, "  Paired-end:\n");
	fprintf(fp, "    -P               skip pairing and mate rescue\n");
	fprintf(fp, "    --rescue=INT     mate rescue for up to INT candidates; 0 to skip rescue [%d]\n", opt->max_rescue);
	fprintf(fp, "    -I INT[,INT[,INT[,INT]]]\n");
	fprintf(fp, "                     mean, stddev, max and min of isize distribution [inferred]\n");
	fprintf(fp, "  Input/Output:\n");
	fprintf(fp, "    -o FILE          output file name [stdout]\n");
	fprintf(fp, "    -u               don't output unmapped reads\n");
	fprintf(fp, "    --outn=NUM       output up to {NUM,-N} secondary alignments [0]\n");
	fprintf(fp, "    --outs=FLOAT     output a secondary hit if score at least FLOAT*bestScore [%g]\n", opt->out_s);
	fprintf(fp, "    --xa=NUM         if <=NUM hits with score >%g%% of the best hit, output them to XA [%d]\n", opt->out_s*100.0, opt->xa_max);
	fprintf(fp, "    --alt FILE       turn on ALT-aware mapping with this .alt file [off]; it must\n");
	fprintf(fp, "                     match the index (contig names, lengths and any @SQ M5)\n");
	fprintf(fp, "    --no-alt         ignore --alt; align as if no ALT file exists\n");
	fprintf(fp, "    --alt-records    emit every retained ALT-contig alignment (in SAM, with full SEQ)\n");
	fprintf(fp, "    --alt-lift-tol INT  bp tolerance for grouping ALT twins by lifted locus [%d]\n", MB_LIFT_TOL);
	fprintf(fp, "    -y               copy FASTA/Q comments to output\n");
	fprintf(fp, "    -Y               use soft clipping for supplementary alignments\n");
	fprintf(fp, "    -H STR           if STR starts with @, insert to header; or insert lines in file STR []\n");
	fprintf(fp, "    -5               take the alignment with the smallest query position as primary\n");
	fprintf(fp, "    -K NUM1[,NUM2]   process NUM1-NUM2 bp of query sequences in a batch [100m,1g]\n");
	fprintf(fp, "    --mmap[=lite]    load the index via memory mapped files (slower mapping) []\n");
	fprintf(fp, "    --index-regime=STR  force a specific on-disk SA regime (e.g. sa8, sa16) []\n");
	fprintf(fp, "    --index-mem=NUM  cap the memory budget used to auto-select an SA regime []\n");
	fprintf(fp, "    --list-regimes   list the SA regimes available in <in.idx> and exit\n");
#ifdef MB_HAVE_B2
	fprintf(fp, "                     cp_occ regimes (sa*-b2, from a bwa-mem3 index at the same prefix) are opt-in:\n");
	fprintf(fp, "                     auto-selection never picks one; name it with --index-regime, and use -x sr\n");
#endif
	fprintf(fp, "    --version        print version number\n");
	fprintf(fp, "    --help           print this help message\n");
	return fp == stdout? 0 : 1;
}

static inline void yes_or_no(mb_opt_t *opt, uint64_t flag, int long_idx, const char *arg, int yes_to_set)
{
	if (yes_to_set) {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) opt->flag |= flag;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) opt->flag &= ~flag;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	} else {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) opt->flag &= ~flag;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) opt->flag |= flag;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	}
}

// Case-insensitive whole-string comparison; 1 if equal.
static int str_ieq(const char *a, const char *b)
{
	for (; *a && *b; ++a, ++b)
		if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
	return *a == 0 && *b == 0;
}

// Map one --meth-tags name to its MB_METH_TAG_* bit; 0 if it is not a tag name.
static int32_t meth_tag_bit(const char *name, size_t len)
{
	if (len != 2 || (name[0] != 'X' && name[0] != 'x')) return 0;
	if (name[1] == 'R' || name[1] == 'r') return MB_METH_TAG_XR;
	if (name[1] == 'G' || name[1] == 'g') return MB_METH_TAG_XG;
	if (name[1] == 'M' || name[1] == 'm') return MB_METH_TAG_XM;
	return 0;
}

/* Parse a --meth-tags spec into an MB_METH_TAG_* mask, or -1 if malformed.
 *
 * Accepted: "all", "none", a comma-separated inclusion list of tag names, or a
 * single leading '^' followed by a comma-separated exclusion list. Names are
 * case-insensitive, and a list is a set: order and repetition do not matter.
 * "all" and "none" are whole-spec keywords, not list members.
 *
 * The two list forms cannot be mixed. "XR,^XM" has no obvious reading -- "only
 * XR" or "everything but XM"? -- so it is rejected instead of resolved
 * arbitrarily. A '^' anywhere but the first character makes its token fail
 * meth_tag_bit(), which is what enforces this.
 *
 * The separator is a comma and never whitespace, so a spec is always a single
 * argv entry; a space-separated form would let the option swallow the next
 * argument, which on this command line is a FASTQ. */
static int32_t parse_meth_tags(const char *spec)
{
	int is_excl = (*spec == '^');
	const char *p = is_excl? spec + 1 : spec;
	int32_t mask = 0;

	if (!is_excl) {
		if (str_ieq(p, "all")) return MB_METH_TAG_ALL;
		if (str_ieq(p, "none")) return 0;
	}
	if (*p == 0) return -1; // an empty spec or a bare "^"
	while (*p) {
		const char *q = p;
		int32_t bit;
		while (*q != 0 && *q != ',') ++q;
		bit = meth_tag_bit(p, (size_t)(q - p));
		if (bit == 0) return -1; // an empty, unknown or '^'-prefixed token
		mask |= bit;
		if (*q == 0) break;
		p = q + 1;
		if (*p == 0) return -1; // a trailing comma
	}
	return is_excl? (MB_METH_TAG_ALL & ~mask) : mask;
}

/* `mem`'s own long options: exactly the knobs it implements. Sharing map's
 * table instead would make `mem` PARSE every option map has while handling only
 * these, so one it has no arm for -- --outn, --xa, --rescue, --adap -- would take
 * the next word as its argument and then be dropped. Stock `mem` knows no long
 * option and ignores only the switch itself, so `--outn 5` would map differently.
 * Codes are shared with long_options[] so the two parsers cannot drift on what a
 * number means. */
static ko_longopt_t mem_long_options[] = {
	{ "alt",          ko_required_argument, 316 },
	{ "no-alt",       ko_no_argument,       319 },
	{ "alt-records",  ko_no_argument,       317 },
	{ "alt-lift-tol", ko_required_argument, 318 },
	{ "dbg-no-alt-proj", ko_no_argument,    607 },
	{ "dbg-alt-proj", ko_no_argument,       608 },
	{ "dbg-no-alt-survive", ko_no_argument, 609 },
	{ "version",      ko_no_argument,       901 },
	{ "help",         ko_no_argument,       902 },
	{ 0, 0, 0 }
};

static void set_ins_size(mb_opt_t *opt, const char *arg)
{
	char *q;
	opt->pe_avg = (int32_t)(.499 + strtod(arg, &q));
	opt->pe_std = (int32_t)(.499 + (*q == ','? strtod(q + 1, &q) : opt->pe_avg * 0.1));
	opt->pe_hi = *q == ','? strtol(q + 1, &q, 10) : opt->pe_avg + opt->pe_std * 4;
	opt->pe_lo = *q == ','? strtol(q + 1, &q, 10) : opt->pe_avg - opt->pe_std * 4;
	if (opt->pe_lo < 1) opt->pe_lo = 1;
	opt->flag |= MB_F_PE_PREDEF;
}

// Validate a --max-sub-occ/--min-sub-occ value: a whole decimal number in [0, max_val].
// main_map() runs this in its first option pass, so the atoi() that later stores the
// value only ever sees a checked number.
static int check_sub_occ(const char *arg, const char *name, long max_val)
{
	char *end;
	long v;
	errno = 0;
	v = strtol(arg, &end, 10);
	if (end == arg || *end != '\0' || errno == ERANGE || v < 0 || v > max_val) {
		fprintf(stderr, "[ERROR] %s must be an integer between 0 and %ld; got '%s'\n", name, max_val, arg);
		return -1;
	}
	return 0;
}

/* Parse --alt-lift-tol, shared by `map` and `mem`.  Accepts a non-negative
 * decimal integer that fits in int32_t; rejects an empty string, trailing
 * characters (e.g. "10bp") and out-of-range values rather than silently reading
 * them as some other tolerance.  Returns 0 and sets *tol on success, 1 (after
 * printing an error) otherwise. */
static int mb_parse_lift_tol(const char *arg, int32_t *tol)
{
	char *end;
	long v;
	errno = 0;
	v = strtol(arg, &end, 10);
	if (end == arg || *end != '\0' || errno == ERANGE || v < 0 || v > INT32_MAX) {
		fprintf(stderr, "[ERROR] invalid --alt-lift-tol '%s': expected a non-negative integer\n", arg);
		return 1;
	}
	*tol = (int32_t)v;
	return 0;
}

/* ketopt hands an ALT switch the text after "--switch=" in o->arg though the
 * switch takes no argument.  Ignoring it would read "--no-alt=false" as
 * --no-alt, so refuse it.  Returns 0 if there is no argument, 1 after printing
 * an error otherwise. */
static int mb_alt_noarg(const ketopt_t *o, const ko_longopt_t *longopts)
{
	if (o->arg == 0) return 0;
	fprintf(stderr, "[ERROR] option '--%s' takes no argument\n", longopts[o->longidx].name);
	return 1;
}

/* Load the .alt named by --alt, shared by `map` and `mem` so their ALT surface
 * stays consistent.  ALT mode is opt-in: without --alt nothing is loaded, even
 * when <prefix>.alt sits beside the index, and the output is that of a
 * reference with no .alt.  That adjacent file gets a warning, so a run that
 * used to pick it up does not lose ALT mode without a word.  --no-alt overrides
 * --alt.  Returns 0 on success, 1 on a hard error: an --alt that will not load,
 * or one made against a different reference than the index. */
static int mb_load_alt(mb_idx_t *idx, const char *prefix, const char *alt_fn, int no_alt)
{
	int nr;
	if (no_alt) {
		if (alt_fn)
			fprintf(stderr, "[W::%s] --alt '%s' is ignored because --no-alt was also given\n", __func__, alt_fn);
		return 0;
	}
	if (alt_fn == 0) {
		struct stat st;
		size_t l_fn = strlen(prefix) + 5;
		char *fn = kom_calloc(char, l_fn);
		if (fn == 0) return 0; /* this only decides whether to warn */
		snprintf(fn, l_fn, "%s.alt", prefix);
		/* lstat(), not stat(): a dangling link is still a file someone put there */
		if (lstat(fn, &st) == 0 && kom_verbose >= 2)
			fprintf(stderr, "[W::%s] '%s' is not loaded: ALT-aware mapping needs --alt\n", __func__, fn);
		free(fn);
		return 0;
	}
	nr = mb_idx_set_alt(idx, alt_fn);
	if (nr == -2) {
		fprintf(stderr, "[ERROR] the ALT file '%s' does not match the index '%s'\n", alt_fn, prefix);
		return 1;
	} else if (nr == -3) {
		fprintf(stderr, "[ERROR] the ALT file '%s' is not valid\n", alt_fn);
		return 1;
	} else if (nr < 0) {
		fprintf(stderr, "[ERROR] failed to load the ALT file '%s'\n", alt_fn);
		return 1;
	}
	if (nr == 0)
		fprintf(stderr, "[W::%s] --alt '%s' loaded 0 usable ALT records; running as if without a .alt\n", __func__, alt_fn);
	return 0;
}

// Parse -c, shared by `map` and `mem`. mb_anchor() compares it with an unsigned interval size, so a negative value,
// or one that wraps to a negative, would lift the cap and overrun its buffers.
static int set_max_occ(mb_opt_t *opt, const char *arg)
{
	char *num, *end;
	double x = strtod(arg, &num); // kom_parse_num() rounds -1 to 0 and reads a bare "k" as 0
	int64_t v = num > arg && x >= 0 && x <= INT32_MAX? kom_parse_num(arg, &end) : -1; // NaN gives -1 too
	if (v < 0 || v > INT32_MAX || *end != '\0') {
		fprintf(stderr, "[ERROR] -c must be a number between 0 and %d; got '%s'\n", INT32_MAX, arg);
		return -1;
	}
	opt->max_occ = v;
	return 0;
}

int main_map(int argc, char *argv[])
{
	const char *opt_str = "x:o:k:c:m:p:A:B:U:b:O:E:L:t:K:N:PyYR:H:aul:w:W:g:5s:fI:";
	int32_t c, use_mmap = 0, mmap_preload = 1, is_meth = 0, ret;
	mb_idx_t *idx;
	mb_input_t *in;
	mb_opt_t mo;
	char *fn_out = 0, *rg_line = 0, *s;
	const char *forced_regime = 0;
	uint64_t index_mem_cap = 0;
	int list_regimes = 0;
	int is_hic = 0;
	const char *alt_fn = 0;
	int32_t no_alt = 0;
	ketopt_t o = KETOPT_INIT;
	kstring_t hdr_ins = {0,0,0}, hdr = {0,0,0};

	mb_opt_init(&mo);
	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) { // test command line options and apply option -x/preset first
		if (c == 'x') {
			if (mb_opt_preset(&mo, o.arg) < 0) {
				fprintf(stderr, "[ERROR] unknown preset '%s'\n", o.arg);
				return 1;
			}
		} else if (c == ':') {
			fprintf(stderr, "[ERROR] missing option argument\n");
			return 1;
		} else if (c == '?') {
			fprintf(stderr, "[ERROR] unknown option in \"%s\"\n", argv[o.erri]);
			return 1;
		} else if (c == 320) { // --max-sub-occ; below INT32_MAX as Pass-2 asks the batch seeder for size+1 occurrences in an int32_t
			if (check_sub_occ(o.arg, "--max-sub-occ", INT32_MAX - 1) < 0) return 1;
		} else if (c == 321) { // --min-sub-occ
			if (check_sub_occ(o.arg, "--min-sub-occ", INT32_MAX) < 0) return 1;
		}
	}
	o = KETOPT_INIT;
	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) {
		if (c == 'k') mo.min_len = atoi(o.arg);
		else if (c == 'c') { if (set_max_occ(&mo, o.arg) < 0) return 1; }
		else if (c == 'p') mo.pri_ratio = atof(o.arg);
		else if (c == 'm') mo.min_chain_score = atoi(o.arg);
		else if (c == 'N') mo.best_n = atoi(o.arg);
		else if (c == 'A') mo.a = atoi(o.arg);
		else if (c == 'B') mo.b = atoi(o.arg);
		else if (c == 'U') mo.pen_unpair = atoi(o.arg);
		else if (c == 'l') mo.max_sr_len = kom_parse_num(o.arg, 0);
		else if (c == 'g') mo.max_gap = kom_parse_num(o.arg, 0);
		else if (c == 'w') mo.bw = kom_parse_num(o.arg, 0);
		else if (c == 'W') mo.bw_long = kom_parse_num(o.arg, 0);
		else if (c == 'a') mo.flag &= ~MB_F_PAF;
		else if (c == 'f') mo.flag |= MB_F_PAF;
		else if (c == 'u') mo.flag |= MB_F_NO_UNMAP;
		else if (c == 'y') mo.flag |= MB_F_COPY_COMMENT;
		else if (c == 'Y') mo.flag |= MB_F_SUPP_SOFT;
		else if (c == '5') mo.flag |= MB_F_PRIMARY5;
		else if (c == 'P') mo.flag |= MB_F_NO_PAIRING;
		else if (c == 's') mo.min_dp_max = atoi(o.arg);
		else if (c == 'L') {
			long l5, l3;
			char *s0;
			int bad;
			l5 = l3 = strtol(o.arg, &s, 10);
			bad = (s == o.arg);
			if (*s == ',') {
				s0 = s + 1;
				l3 = strtol(s0, &s, 10);
				bad |= (s == s0);
			}
			bad |= (*s != '\0');
			if (bad || l5 < 0 || l5 > MB_MAX_PEN_CLIP || l3 < 0 || l3 > MB_MAX_PEN_CLIP) { // bounded so end_bonus + L cannot overflow
				fprintf(stderr, "[ERROR] -L expects INT[,INT] with each value in [0, %d]; got '%s'\n", MB_MAX_PEN_CLIP, o.arg);
				return 1;
			}
			mo.pen_clip5 = l5, mo.pen_clip3 = l3;
		}
		else if (c == 'o') fn_out = o.arg;
		else if (c == 't') mo.n_thread = atoi(o.arg);
		else if (c == 'R') rg_line = o.arg;
		else if (c == 'H') mb_insert_hdr(&hdr_ins, o.arg);
		else if (c == 'I') set_ins_size(&mo, o.arg);
		else if (c == 301) { // --kalloc
			yes_or_no(&mo, MB_F_NO_KALLOC, o.longidx, o.arg, 0);
		} else if (c == 302) { // --outn
			mo.out_n = kom_parse_num(o.arg, 0);
		} else if (c == 304) { // --rescue
			mo.max_rescue = atoi(o.arg);
		} else if (c == 305) { // --eqx
			mo.flag |= MB_F_EQX;
		} else if (c == 306) { // --pe
			yes_or_no(&mo, MB_F_PE, o.longidx, o.arg, 1);
		} else if (c == 307) { // --long
			if (o.arg == 0) mo.flag |= MB_F_LONG;
			else yes_or_no(&mo, MB_F_LONG, o.longidx, o.arg, 1);
		} else if (c == 308) { // --adap
			yes_or_no(&mo, MB_F_ADAP, o.longidx, o.arg, 1);
		} else if (c == 309) { // --chain-only
			mo.flag |= MB_F_NO_ALN;
		} else if (c == 310) { // --meth
			mo.flag |= MB_F_METH;
		} else if (c == 311) { // --hic
			mo.flag |= MB_F_PRIMARY5 | MB_F_NO_PAIRING;
		} else if (c == 312) { // --xa
			mo.xa_max = kom_parse_num(o.arg, 0);
		} else if (c == 313) { // --mmap
			use_mmap = 1;
			if (o.arg != 0 && strcmp(o.arg, "lite") == 0) mmap_preload = 0;
		} else if (c == 314 || c == 315) { // --outs or --xa-ratio
			mo.out_s = atof(o.arg);
		} else if (c == 322) { // --meth-tags
			int32_t tags = parse_meth_tags(o.arg);
			if (tags < 0) {
				fprintf(stderr, "[ERROR] malformed --meth-tags spec '%s'; expected 'all', 'none', "
						"a comma-separated list of XR/XG/XM, or '^' followed by such a list\n", o.arg);
				return 1;
			}
			mo.meth_tags = tags;
		} else if (c == 320) { // --max-sub-occ
			mo.max_sub_occ = atoi(o.arg);
		} else if (c == 321) { // --min-sub-occ
			mo.min_sub_occ = atoi(o.arg);
		} else if (c == 323) { // --index-regime
			// "auto" is the default automatic selection, not a regime name: keep it NULL
			forced_regime = strcmp(o.arg, "auto") == 0 ? NULL : o.arg;
		} else if (c == 324) { // --index-mem
			index_mem_cap = kom_parse_num(o.arg, 0);
		} else if (c == 325) { // --list-regimes
			list_regimes = 1;
		} else if (c == 316) { // --alt
			alt_fn = o.arg;
		} else if (c == 317) { // --alt-records
			if (mb_alt_noarg(&o, long_options)) return 1;
			mo.flag |= MB_F_ALT_RECORDS;
		} else if (c == 318) { // --alt-lift-tol
			if (mb_parse_lift_tol(o.arg, &mo.lift_tol) != 0) return 1;
		} else if (c == 319) { // --no-alt
			if (mb_alt_noarg(&o, long_options)) return 1;
			no_alt = 1;
		} else if (c == 601) { // --dbg-aln-seq
			kom_dbg_flag |= MB_DBG_ALN_SEQ;
		} else if (c == 602) { // --dbg-anchor
			kom_dbg_flag |= MB_DBG_ANCHOR;
		} else if (c == 603) { // --dbg-seed
			kom_dbg_flag |= MB_DBG_SEED;
		} else if (c == 604) { // --dbg-qname
			kom_dbg_flag |= MB_DBG_QNAME;
		} else if (c == 605) { // --dbg-aln-pe
			kom_dbg_flag |= MB_DBG_ALN_PE;
		} else if (c == 606) { // --dbg-an-pos
			kom_dbg_flag |= MB_DBG_AN_POS;
		} else if (c == 607) { // --dbg-no-alt-proj
			if (mb_alt_noarg(&o, long_options)) return 1;
			kom_dbg_flag |= MB_DBG_NO_ALT_PROJ;
		} else if (c == 608) { // --dbg-alt-proj
			if (mb_alt_noarg(&o, long_options)) return 1;
			kom_dbg_flag |= MB_DBG_ALT_PROJ;
		} else if (c == 609) { // --dbg-no-alt-survive
			if (mb_alt_noarg(&o, long_options)) return 1;
			kom_dbg_flag |= MB_DBG_NO_ALT_SURVIVE;
		} else if (c == 'K') {
			mo.mb_size = mo.max_mb_size = kom_parse_num(o.arg, &s);
			if (*s == ',') mo.max_mb_size = kom_parse_num(s + 1, &s);
			if (mo.max_mb_size < mo.mb_size)
				mo.max_mb_size = mo.mb_size;
		} else if (c == 'O') {
			mo.q = mo.q2 = strtol(o.arg, &s, 10);
			if (*s == ',') mo.q2 = strtol(s + 1, &s, 10);
		} else if (c == 'E') {
			mo.e = mo.e2 = strtol(o.arg, &s, 10);
			if (*s == ',') mo.e2 = strtol(s + 1, &s, 10);
		} else if (c == 'b') {
			mo.flag &= ~(MB_F_WRITE_CS|MB_F_WRITE_DS|MB_F_WRITE_MD);
			if (strcmp(o.arg, "cs") == 0) mo.flag |= MB_F_WRITE_CS;
			else if (strcmp(o.arg, "ds") == 0) mo.flag |= MB_F_WRITE_DS;
			else if (strcmp(o.arg, "MD") == 0 || strcmp(o.arg, "md") == 0) mo.flag |= MB_F_WRITE_MD;
			else if (kom_verbose >= 2) {
				mo.flag |= MB_F_WRITE_CS;
				fprintf(stderr, "[WARNING]\033[1;31m -b only takes 'cs', 'ds' or 'MD'. Invalid values are assumed to be 'cs'.\033[0m\n");
			}
		} else if (c == 901) { // --version
			if (hdr_ins.s) free(hdr_ins.s);
			puts(MB_VERSION);
			exit(0);
		} else if (c == 902) { // --help
			if (hdr_ins.s) free(hdr_ins.s);
			return usage_map(stdout, &mo);
		}
	}
	/* Hi-C is --hic or an explicit -5P; record it before --chain-only adds
	 * MB_F_NO_PAIRING below, so -5 --chain-only is not mistaken for Hi-C. */
	is_hic = (mo.flag & (MB_F_PRIMARY5|MB_F_NO_PAIRING)) == (MB_F_PRIMARY5|MB_F_NO_PAIRING);
	if (mo.flag & MB_F_NO_ALN) mo.flag |= MB_F_NO_PAIRING | MB_F_PAF;
	if (mo.max_sub_occ > 0 && mo.min_sub_occ > mo.max_sub_occ) {
		fprintf(stderr, "[ERROR] --min-sub-occ (%d) must not exceed --max-sub-occ (%d)\n", mo.min_sub_occ, mo.max_sub_occ);
		return 1;
	}
	// --list-regimes only needs the index prefix; every other mode also needs >=1 read file
	if (argc - o.ind < (list_regimes? 1 : 2)) {
		if (hdr_ins.s) free(hdr_ins.s);
		return usage_map(stderr, &mo);
	}
	if (mo.a <= 0 || mo.e <= 0 || mo.e2 <= 0) { // both are used as divisors
		fprintf(stderr, "[ERROR] -A and -E must be positive\n");
		return 1;
	}
	if (mo.q < 0 || mo.q2 < 0 || (int64_t)mo.a + mo.q + mo.e + mo.q2 + mo.e2 > 127) { // ksw2 uses 8-bit scores
		fprintf(stderr, "[ERROR] -O must be non-negative and the sum of -A and both -O,-E pairs must not exceed 127\n");
		return 1;
	}
	if (mo.q + mo.e > mo.q2 + mo.e2 || (mo.q + mo.e == mo.q2 + mo.e2 && mo.e > mo.e2)) { // order the pairs as ksw2 does
		int32_t t;
		t = mo.q, mo.q = mo.q2, mo.q2 = t;
		t = mo.e, mo.e = mo.e2, mo.e2 = t;
	}
	if (mo.e <= mo.e2) mo.q2 = mo.q, mo.e2 = mo.e; // the second pair is never cheaper; ksw_extd2_sse() needs E1>E2
	if (mo.b <= 0 || mo.b > 2 * (mo.q + mo.e) || mo.b > 2 * (mo.q2 + mo.e2)) { // otherwise no CIGAR from ksw2, or wrong NM
		fprintf(stderr, "[ERROR] -B must be within [1,2*(O+E)] for each -O,-E pair\n");
		return 1;
	}

	is_meth = !!(mo.flag & MB_F_METH);
	{
		/* Room for every native regime an incremental -u build can leave (bundled
		 * plus sidecars) and a co-located cp_occ index, so neither crowds out the other. */
		mb_regime_t rgs[64];
		/* Pick the mode bit that the regime's mode_mask must satisfy. cp_occ
		 * regimes advertise MB_MODE_SRPE only, so anything that is not plain
		 * short-read/paired-end must map to a non-SRPE bit to exclude them
		 * (native BWT regimes carry all four bits and stay eligible). The
		 * default "adap" preset sets MB_F_PE|MB_F_ADAP (never MB_F_LONG), so
		 * it stays SRPE here; a named cp_occ regime is still refused under it
		 * below, because adap maps reads longer than max_sr_len in long mode
		 * and cp_occ requires -x sr. */
		uint32_t mode;
		if (is_meth)                        mode = MB_MODE_METH;
		else if (mo.flag & MB_F_LONG)       mode = MB_MODE_LR;   /* -x lr / --long */
		/* --hic sets both bits (-5P); require both so plain -5 (with or without
		 * --chain-only) stays SR/PE and keeps the cp_occ regimes eligible (they
		 * advertise MB_MODE_SRPE only). */
		else if (is_hic)
			mode = MB_MODE_HIC;  /* --hic (-5P) */
		else                                mode = MB_MODE_SRPE;
#ifdef MB_HAVE_B2
		int b2_available = 1;
#else
		int b2_available = 0;
#endif
		int nrg = mb_regime_discover(argv[o.ind], is_meth, b2_available, rgs, (int)(sizeof rgs / sizeof rgs[0]));
		if (list_regimes) {
			if (nrg == 0) {
				fprintf(stderr, "[ERROR] index not found (missing .l2b/.mbw); build one with 'minibwa index'\n");
				if (hdr_ins.s) free(hdr_ins.s);
				return 1;
			}
			mb_regime_list_print(stdout, rgs, nrg);
#ifdef MB_HAVE_B2
			for (int i = 0; i < nrg; ++i)
				if (rgs[i].backend == MB_BACKEND_CP_OCC) {
					printf("# cp_occ (-b2) regimes are opt-in: auto-selection never picks them; use --index-regime NAME with -x sr\n");
					break;
				}
#endif
			if (hdr_ins.s) free(hdr_ins.s);
			return 0;
		}
		kom_assert(nrg > 0, "index not found (missing .l2b/.mbw); build one with 'minibwa index'");
#ifdef MB_HAVE_B2
		/* cp_occ is opt-in: it differs from native for a small fraction of reads,
		 * so auto-selection (no --index-regime) never considers it, whatever
		 * bwa-mem3 index happens to sit at the prefix. Drop those regimes from
		 * the candidates; --list-regimes above still shows them. */
		if (!forced_regime) {
			int i, k, n_b2 = 0;
			for (i = k = 0; i < nrg; ++i) {
				if (rgs[i].backend == MB_BACKEND_CP_OCC) { ++n_b2; continue; }
				rgs[k++] = rgs[i];
			}
			nrg = k;
			if (nrg == 0 && n_b2 > 0) {
				fprintf(stderr, "[ERROR] '%s' has only a bwa-mem3 (cp_occ) index; cp_occ regimes are opt-in, so name one with --index-regime and use -x sr (see --list-regimes)\n", argv[o.ind]);
				if (hdr_ins.s) free(hdr_ins.s);
				return 1;
			}
		}
		/* A named cp_occ regime requires a non-adaptive short-read mode (-x sr,
		 * or --adap=no). The adaptive mode (the default
		 * "adap" preset, or --adap=yes) maps reads longer than max_sr_len in
		 * long-read mode but would still seed them on cp_occ, which is validated
		 * on short reads only. --long/-x lr, --hic and --meth are excluded by
		 * the regime's mode mask in mb_regime_pick below. */
		if (forced_regime && (mo.flag & MB_F_ADAP)) {
			int i;
			for (i = 0; i < nrg; ++i)
				if (rgs[i].backend == MB_BACKEND_CP_OCC && strcmp(rgs[i].name, forced_regime) == 0) break;
			if (i < nrg) {
				fprintf(stderr, "[ERROR] cp_occ regime '%s' requires a non-adaptive short-read mode (-x sr, or --adap=no); the adaptive mode (default preset, or --adap=yes) would seed reads longer than -l on it\n", forced_regime);
				if (hdr_ins.s) free(hdr_ins.s);
				return 1;
			}
		}
#endif
		/* Always compute the real budget. mb_regime_pick applies it correctly per
		 * regime under --mmap: a bundled regime is demand-paged (budget-exempt),
		 * but a sidecar regime heap-loads its SA even under mmap and stays gated,
		 * so auto-select can't pick a dense sidecar under --mmap and OOM. */
		uint64_t budget = mb_mem_budget(index_mem_cap);
		int pick = mb_regime_pick(rgs, nrg, budget, mode, use_mmap, forced_regime);
		if (pick < 0 && forced_regime) {
			fprintf(stderr, "[ERROR] unknown or unavailable index regime '%s' (see 'minibwa map --list-regimes <idx>' for available regimes)\n", forced_regime);
			if (hdr_ins.s) free(hdr_ins.s);
			return 1;
		}
		/* mb_regime_pick returns -1 when a real memory budget is set and no regime
		 * fits it -- a user/config condition, not a bug, so report it cleanly
		 * rather than aborting through kom_assert. */
		if (pick < 0) {
			fprintf(stderr, "[ERROR] no index regime fits the memory budget (try --index-mem, --mmap, or build a sparser -u)\n");
			if (hdr_ins.s) free(hdr_ins.s);
			return 1;
		}
		/* The cp_occ loader always reads the index onto the heap, so a --mmap
		 * request cannot share one mapped copy across processes; say so rather
		 * than let the run look like a mapped load. */
		if (use_mmap && rgs[pick].backend == MB_BACKEND_CP_OCC && kom_verbose >= 1)
			fprintf(stderr, "[WARNING] cp_occ regime '%s' is loaded onto the heap; --mmap is ignored for it\n", rgs[pick].name);
		if (kom_verbose >= 3)
			fprintf(stderr, "[M::regime] selected '%s' (est %.1f GB; budget %.1f GB)\n",
			        rgs[pick].name, rgs[pick].est_ram/1e9, budget/1e9);
		in = mb_input_start(&mo, argc - (o.ind + 1), (const char**)&argv[o.ind+1]);
		idx = mb_idx_load_regime(argv[o.ind], &rgs[pick], use_mmap, mmap_preload);
	}
	kom_assert(idx, "failed to load the index.");
	/* Resolve the .alt here rather than inside the loaders, so that --mmap and the
	 * normal path cannot disagree about whether this index is ALT-aware.  --no-alt
	 * loads nothing at all, which leaves every ALT code path inert -- is_alt is set
	 * only by l2b_set_alt(), never stored in the index. */
	if (mb_load_alt(idx, argv[o.ind], alt_fn, no_alt) != 0) {
		mb_idx_destroy(idx);
		free(hdr_ins.s);
		return 1;
	}
	if (kom_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] index loaded\n", __func__, kom_realtime(), kom_percent_cpu());

	if (!(mo.flag & MB_F_PAF)) {
		ret = mb_fmt_sam_hdr(&hdr, idx->l2b, rg_line, MB_VERSION, argc, argv);
		if (ret < 0) return 1; // TODO: free idx and out.s
		if (hdr_ins.l > 0) kom_sprintf_lite(&hdr, "%s", hdr_ins.s);
	}
	if (hdr_ins.s) free(hdr_ins.s);

	ret = mb_map_file(&mo, idx, in, hdr.s, fn_out, 1);
	free(hdr.s);
	mb_idx_destroy(idx);
	return ret < 0? 1 : 0;
}

static int usage_mem(FILE *fp, const mb_opt_t *opt)
{
	fprintf(fp, "Usage: minibwa mem [options] <in.idx> <in.fastq>\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  Algorithm:\n");
	fprintf(fp, "    -t INT         number of threads [%d]\n", opt->n_thread);
	fprintf(fp, "    -k INT         minimum seed length [%d]\n", opt->min_len);
	fprintf(fp, "    -w NUM         bandwidth [%d]\n", opt->bw);
	fprintf(fp, "    *r FLOAT       inside seed ratio []\n");
	fprintf(fp, "    *y INT         seed occurrence for the 3rd round seeding []\n");
	fprintf(fp, "    -c NUM         max seed occurrences [%d]\n", opt->max_occ);
	fprintf(fp, "    -D FLOAT       mask level [%g]\n", opt->mask_level);
	fprintf(fp, "    -W INT         min chaining score [%d]\n", opt->min_chain_score);
	fprintf(fp, "    -m INT         mate rescue for up to INT candidates; 0 to skip rescue [%d]\n", opt->max_rescue);
	fprintf(fp, "    -S             skip mate rescue\n");
	fprintf(fp, "    -P             skip pairing\n");
	fprintf(fp, "  Scoring:\n");
	fprintf(fp, "    *A INT         matching score []\n");
	fprintf(fp, "    *B INT         mismatching penalty []\n");
	fprintf(fp, "    *O INT         gap open penalty []\n");
	fprintf(fp, "    *E INT         gap extension penalty []\n");
	fprintf(fp, "    *L INT         end bonus []\n");
	fprintf(fp, "    *U INT         penalty for an unpaired read pair []\n");
	fprintf(fp, "    *d INT         off-diagonal X-dropoff []\n");
	fprintf(fp, "    *x STR         preset []\n");
	fprintf(fp, "  Input/output:\n");
	fprintf(fp, "    *p             smart pairing\n");
	fprintf(fp, "    -R STR         SAM read group line in a format like '@RG\\tID:foo\\tSM:bar' []\n");
	fprintf(fp, "    -H STR         if STR starts with @, insert to header; or insert lines in file STR []\n");
	fprintf(fp, "    -o FILE        output file name [stdout]\n");
	fprintf(fp, "    --alt FILE     turn on ALT-aware mapping with this .alt file [off]; it must\n");
	fprintf(fp, "                   match the index (contig names, lengths and any @SQ M5)\n");
	fprintf(fp, "    --no-alt       ignore --alt; align as if no ALT file exists\n");
	fprintf(fp, "    --alt-records  emit ALT-contig alignments with full SEQ\n");
	fprintf(fp, "    --alt-lift-tol INT  bp tolerance for grouping ALT twins by lifted locus [%d]\n", MB_LIFT_TOL);
	fprintf(fp, "    *j             (bwa) treat ALT as primary; minibwa uses the liftover-group scheme above instead\n");
	fprintf(fp, "    -5             take the alignment with the smallest query position as primary\n");
	fprintf(fp, "    *q             don't modify mapQ of supplementary alignments\n");
	fprintf(fp, "    *K NUM         batch size []\n");
	fprintf(fp, "    -v INT         verbose level: 1=error, 2=warning, 3=message, 4+=debugging [%d]\n", kom_verbose);
	fprintf(fp, "    -T INT         suppress alignment with DP score lower than INT*{-A} [%d]\n", opt->min_dp_max);
	fprintf(fp, "    -h INT         max secondary alignments at the XA tag [%d]\n", opt->xa_max);
	fprintf(fp, "    -z FLOAT       skip XA if score < FLOAT*bestScore [%g]\n", opt->out_s);
	fprintf(fp, "    -a             output all alignments\n");
	fprintf(fp, "    -C             copy FASTA/Q comments to output\n");
	fprintf(fp, "    *V             output the reference FASTA header in the XR tag\n");
	fprintf(fp, "    -Y             use soft clipping for supplementary alignments\n");
	fprintf(fp, "    *M             mark shorter split hits as secondary\n");
	fprintf(fp, "    -I INT[,INT[,INT[,INT]]]\n");
	fprintf(fp, "                   mean, stddev, max and min of isize distribution [inferred]\n");
	fprintf(fp, "    *u             output XB instead of XA\n");
	fprintf(fp, "Notes:\n");
	fprintf(fp, "  - \"minibwa mem\" aims to match the \"bwa mem\" command-line interface\n");
	fprintf(fp, "  - '*' options are ignored as they are missing or incompatible with minibwa\n");
	fprintf(fp, "  - ALT-aware mapping is off unless --alt names the .alt file; an adjacent\n");
	fprintf(fp, "    <idx>.alt is not loaded on its own\n");
	fprintf(fp, "  - minibwa and bwa-mem may output different alignments\n");
	return fp == stdout? 0 : 1;
}

int main_mem(int argc, char *argv[])
{
	int32_t c, ret;
	ketopt_t o = KETOPT_INIT;
	mb_opt_t mo;
	char *fn_out = 0, *rg_line = 0;
	const char *alt_fn = 0;
	int32_t no_alt = 0, info = 0;
	kstring_t hdr_ins = {0,0,0}, hdr = {0,0,0};
	mb_idx_t *idx;
	mb_input_t *in;

	mb_opt_init(&mo);
	mo.flag |= MB_F_WRITE_MD; // bwa-mem always writes MD
	/* mem_long_options carries minibwa's ALT knobs (--alt/--no-alt/--alt-records/
	 * --alt-lift-tol and the --dbg-* diagnostics), so `mem` exposes the same ALT
	 * surface as `map` -- but only those; any other switch is ignored below, as
	 * stock `mem` ignores it. */
	while ((c = ketopt(&o, argc, argv, 1, "t:k:w:d:r:y:c:D:W:m:SPA:B:O:E:L:U:x:pR:H:o:j5qK:v:T:h:z:aCVYMuI:", mem_long_options)) >= 0) {
		// algorithm
		if (c == 't') mo.n_thread = atoi(o.arg);
		else if (c == 'k') mo.min_len = atoi(o.arg);
		else if (c == 'w') mo.bw = kom_parse_num(o.arg, 0);
		else if (c == 'r' || c == 'y') {}
		else if (c == 'W') mo.min_chain_score = atoi(o.arg);
		else if (c == 'c') { if (set_max_occ(&mo, o.arg) < 0) return 1; }
		else if (c == 'D') mo.mask_level = atof(o.arg);
		else if (c == 'm') mo.max_rescue = atoi(o.arg);
		else if (c == 'S') mo.max_rescue = 0;
		else if (c == 'P') mo.flag |= MB_F_NO_PAIRING;
		// scoring
		else if (c == 'A' || c == 'B' || c == 'O' || c == 'E' || c == 'L' || c == 'U' || c == 'd' || c == 'x') {}
		// input/output
		else if (c == 'p' || c == 'j' || c == 'q' || c == 'K' || c == 'V' || c == 'M' || c == 'u') {}
		else if (c == 'a') mo.out_n = 1000000;
		else if (c == 'h') mo.xa_max = atoi(o.arg);
		else if (c == 'z') mo.out_s = atof(o.arg);
		else if (c == 'R') rg_line = o.arg;
		else if (c == 'H') mb_insert_hdr(&hdr_ins, o.arg);
		else if (c == 'o') fn_out = o.arg;
		else if (c == '5') mo.flag |= MB_F_PRIMARY5;
		else if (c == 'v') kom_verbose = atoi(o.arg);
		else if (c == 'T') mo.min_dp_max = atoi(o.arg);
		else if (c == 'C') mo.flag |= MB_F_COPY_COMMENT;
		else if (c == 'Y') mo.flag |= MB_F_SUPP_SOFT;
		else if (c == 'I') set_ins_size(&mo, o.arg);
		// ALT liftover-group knobs (same option codes as `map`'s long_options)
		else if (c == 316) alt_fn = o.arg;               // --alt
		else if (c == 317 || c == 319 || c == 607 || c == 608 || c == 609) { // ALT switches
			if (mb_alt_noarg(&o, mem_long_options)) return 1;
			if (c == 317) mo.flag |= MB_F_ALT_RECORDS;                 // --alt-records
			else if (c == 319) no_alt = 1;                             // --no-alt
			else if (c == 607) kom_dbg_flag |= MB_DBG_NO_ALT_PROJ;     // --dbg-no-alt-proj
			else if (c == 608) kom_dbg_flag |= MB_DBG_ALT_PROJ;        // --dbg-alt-proj
			else kom_dbg_flag |= MB_DBG_NO_ALT_SURVIVE;                // --dbg-no-alt-survive
		}
		else if (c == 318) { if (mb_parse_lift_tol(o.arg, &mo.lift_tol) != 0) return 1; } // --alt-lift-tol
		else if (c == 901 || c == 902) { if (info == 0) info = c; } // --version or --help; see below
		/* Stock `mem` ignores a switch it does not know, or one missing its
		 * argument, and so does this one: without --alt, `mem` stays a drop-in
		 * replacement. Refuse only a misuse of its own long options -- --alt or
		 * --alt-lift-tol with no argument, or an abbreviation that names more
		 * than one of them (ketopt matches unique prefixes) -- since ignoring
		 * that would drop an ALT switch the user meant to give. */
		else if (c == ':' && o.longidx >= 0) {
			fprintf(stderr, "[ERROR] option '--%s' requires an argument\n", mem_long_options[o.longidx].name);
			return 1;
		} else if (c == '?' && o.erri >= 0 && argv[o.erri][0] == '-' && argv[o.erri][1] == '-') {
			const char *nm = argv[o.erri] + 2;
			size_t l = strcspn(nm, "=");
			int k, n_pre = 0;
			for (k = 0; mem_long_options[k].name; ++k)
				n_pre += strncmp(nm, mem_long_options[k].name, l) == 0;
			if (l > 0 && n_pre > 1) {
				fprintf(stderr, "[ERROR] ambiguous option \"%s\"\n", argv[o.erri]);
				return 1;
			}
			if (l == 0) { /* "--=x": ketopt calls it ambiguous and returns early; finish its bookkeeping */
				ketopt_permute(argv, o.erri, o.n_args);
				o.pos = 0, o.ind = o.i - o.n_args;
			}
		}
	}
	/* Stock `mem` has neither --version nor --help and ignores both, so they act
	 * only when there is nothing to map: no operand at all. */
	if (info != 0 && argc == o.ind) {
		if (info == 902) return usage_mem(stdout, &mo);
		puts(MB_VERSION);
		return 0;
	}
	if (argc - o.ind < 2) return usage_mem(stderr, &mo);

	in = mb_input_start(&mo, argc - (o.ind + 1), (const char**)&argv[o.ind+1]);
	idx = mb_idx_load(argv[o.ind], !!(mo.flag & MB_F_METH));
	kom_assert(idx, "failed to load the index.");
	if (mb_load_alt(idx, argv[o.ind], alt_fn, no_alt) != 0) {
		mb_idx_destroy(idx);
		free(hdr_ins.s);
		return 1;
	}
	if (kom_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] index loaded\n", __func__, kom_realtime(), kom_percent_cpu());

	ret = mb_fmt_sam_hdr(&hdr, idx->l2b, rg_line, MB_VERSION, argc, argv);
	if (ret < 0) return 1; // TODO: free idx and out.s
	if (hdr_ins.l > 0) kom_sprintf_lite(&hdr, "%s", hdr_ins.s);
	if (hdr_ins.s) free(hdr_ins.s);
	ret = mb_map_file(&mo, idx, in, hdr.s, fn_out, 0);
	free(hdr.s);
	mb_idx_destroy(idx);
	return ret < 0? 1 : 0;
}
