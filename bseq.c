#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#define __STDC_LIMIT_MACROS
#include "bseq.h"
#include "kommon.h"
#include "fr_fastq.h"
#include <errno.h>
#include <fcntl.h>
#include <unistd.h>
#include <zlib.h>

#define kvec_t(type) struct { size_t n, m; type *a; }

#define kv_resize(type, v, s) do { \
		if ((v).m < (s)) { \
			(v).m = (s); \
			(v).a = (type*)realloc((v).a, sizeof(type) * (v).m); \
		} \
	} while (0)

#define kv_push(type, v, x) do { \
		if ((v).n == (v).m) { \
			(v).m += ((v).m>>1) + 16; \
			(v).a = (type*)realloc((v).a, sizeof(type) * (v).m); \
		} \
		(v).a[(v).n++] = (x); \
	} while (0)

#define kv_pushp(type, v, p) do { \
		if ((v).n == (v).m) { \
			(v).m += ((v).m>>1) + 16; \
			(v).a = (type*)realloc((v).a, sizeof(type) * (v).m); \
		} \
		*(p) = &(v).a[(v).n++]; \
	} while (0)

#define CHECK_PAIR_THRES 1000000

#define MB_GZ_BUF 0x20000

/* Byte source for the fr_fastq parser: gzip'd input, or plain text as it is.
 *
 * This calls inflate() rather than gzread(), because no use of gzread() reports
 * all the truncated files and no others. Since zlib 1.3.2, the gzread() after a
 * truncation clears the error, and the last gzread() of an intact file sets the
 * same error if the file's size is a multiple of zlib's buffer size. */
typedef struct {
	int fd;
	int8_t eof;    // no more bytes in fd
	int8_t state;  // MB_GZ_*
	int8_t is_bad; // damaged, or not readable; not set if the input is only truncated
	z_stream z;    // z.next_in and z.avail_in are the unused part of buf[]
	char *fn;
	char *err;     // file name and message of the first error; nothing is read after it
	uint8_t buf[MB_GZ_BUF];
} mb_gz_t;

enum { MB_GZ_START, MB_GZ_PLAIN, MB_GZ_BETWEEN, MB_GZ_MEMBER, MB_GZ_END };

static void mb_gz_fail(mb_gz_t *g, const char *msg, int is_bad)
{
	kstring_t s = {0,0,0};
	kom_sprintf_lite(&s, "%s: %s", g->fn, msg);
	g->err = s.s, g->is_bad = is_bad;
	g->state = MB_GZ_END;
}

static void mb_gz_fill(mb_gz_t *g) // read once from fd, keeping the unused bytes
{
	ssize_t n;
	if (g->z.avail_in > 0) memmove(g->buf, g->z.next_in, g->z.avail_in);
	g->z.next_in = g->buf;
	do n = read(g->fd, g->buf + g->z.avail_in, MB_GZ_BUF - g->z.avail_in);
	while (n < 0 && errno == EINTR);
	if (n < 0) mb_gz_fail(g, strerror(errno), 1);
	if (n <= 0) g->eof = 1;
	else g->z.avail_in += n;
}

/* Return less than len only at the end or on an error. What was read before an
 * error is returned first. If the input is truncated, the next call returns 0,
 * as gzread() does; after other errors it returns -1, and the parser drops the
 * record it is in, which may be wrong. */
static int mb_gz_read(void *ctx, unsigned char *out, int len)
{
	mb_gz_t *g = (mb_gz_t*)ctx;
	g->z.next_out = out, g->z.avail_out = len;
	while (g->z.avail_out > 0 && g->state != MB_GZ_END) {
		if (g->state == MB_GZ_START || g->state == MB_GZ_BETWEEN) { // is there a gzip member next?
			while (g->z.avail_in < 2 && !g->eof) mb_gz_fill(g);
			if (g->err) break;
			if (g->z.avail_in >= 2 && g->z.next_in[0] == 0x1f && g->z.next_in[1] == 0x8b) {
				if (inflateReset(&g->z) != Z_OK) mb_gz_fail(g, "failed to reset zlib", 1);
				else g->state = MB_GZ_MEMBER;
			} else if (g->state == MB_GZ_START) g->state = MB_GZ_PLAIN;
			else if (g->z.avail_in == 1 && g->z.next_in[0] == 0x1f) mb_gz_fail(g, "unexpected end of file", 0);
			else g->state = MB_GZ_END; // like gzread(), ignore other bytes after a member
		} else {
			if (g->z.avail_in == 0 && !g->eof) mb_gz_fill(g);
			if (g->err) break;
			if (g->state == MB_GZ_PLAIN) {
				uInt n = g->z.avail_in < g->z.avail_out? g->z.avail_in : g->z.avail_out;
				if (n == 0) { g->state = MB_GZ_END; break; }
				memcpy(g->z.next_out, g->z.next_in, n);
				g->z.next_in += n, g->z.avail_in -= n;
				g->z.next_out += n, g->z.avail_out -= n;
			} else {
				int ret = inflate(&g->z, Z_NO_FLUSH);
				if (ret == Z_STREAM_END) g->state = MB_GZ_BETWEEN;
				else if (ret == Z_BUF_ERROR && g->z.avail_in == 0 && g->eof) mb_gz_fail(g, "unexpected end of file", 0);
				else if (ret != Z_OK && ret != Z_BUF_ERROR) mb_gz_fail(g, g->z.msg? g->z.msg : ret == Z_MEM_ERROR? "out of memory" : "invalid gzip data", 1);
			}
		}
	}
	len -= (int)g->z.avail_out;
	return len == 0 && g->is_bad? -1 : len;
}

static mb_gz_t *mb_gz_open(const char *fn)
{
	mb_gz_t *g;
	int is_stdin = fn == 0 || strcmp(fn, "-") == 0;
	int fd = is_stdin? 0 : open(fn, O_RDONLY);
	if (fd < 0) return 0;
	g = (mb_gz_t*)calloc(1, sizeof(mb_gz_t));
	g->fd = fd;
	if (inflateInit2(&g->z, 15 + 16) != Z_OK) { // +16: gzip only
		close(fd); free(g);
		errno = ENOMEM;
		return 0;
	}
	g->fn = kom_strdup(is_stdin? "stdin" : fn);
	return g;
}

static void mb_gz_close(mb_gz_t *g)
{
	inflateEnd(&g->z);
	close(g->fd);
	free(g->fn); free(g->err); free(g);
}

struct mb_bseq_file_s {
	mb_gz_t *fp;
	fr_fastq_t *parser;
	mb_bseq1_t s;
	// for mb_bseq_read_frag() only
	int64_t n_rec;   // records read
	int8_t is_done;  // set in the first file: don't read from any of them again
	char *malformed; // file name and message, if there was a malformed record
};

mb_bseq_file_t *mb_bseq_open(const char *fn)
{
	mb_bseq_file_t *fp;
	mb_gz_t *g = mb_gz_open(fn);
	if (g == 0) return 0;
	fp = (mb_bseq_file_t*)calloc(1, sizeof(mb_bseq_file_t));
	fp->fp = g;
	fp->parser = fr_fastq_init(mb_gz_read, g);
	return fp;
}

void mb_bseq_close(mb_bseq_file_t *fp)
{
	fr_fastq_destroy(fp->parser);
	mb_gz_close(fp->fp);
	free(fp->s.name); free(fp->s.seq); free(fp->s.qual); free(fp->s.comment);
	free(fp->malformed);
	free(fp);
}

const char *mb_bseq_error(mb_bseq_file_t *fp)
{
	return fp->malformed? fp->malformed : fp->fp->err; // reading ended at a malformed record, so that comes first
}

/* Length-aware dup: malloc len+1 and NUL-terminate (fr_fastq slices are not
 * NUL-terminated). Mirrors the storage kstrdup produced from a kstring_t. */
static inline char *fr_dup(const char *s, size_t l)
{
	char *t = (char*)malloc(l + 1);
	memcpy(t, s, l);
	t[l] = 0;
	return t;
}

/* Copy one parsed record into mb_bseq1_t. Byte-for-byte the same as the old
 * kseq2bseq: warn on empty name, own all strings, convert U->T via the same
 * `--c` decrement ('U'->'T', 'u'->'t'), and store comment/qual only when
 * present and requested. */
static inline void fr_rec_to_bseq1(const fr_fastq_rec_t *r, mb_bseq1_t *s, int with_qual, int with_comment)
{
	int i;
	if (r->name_l == 0)
		fprintf(stderr, "[WARNING]\033[1;31m empty sequence name in the input.\033[0m\n");
	s->name = fr_dup(r->name, r->name_l);
	s->seq = fr_dup(r->seq, r->seq_l);
	for (i = 0; i < (int)r->seq_l; ++i) // convert U to T
		if (s->seq[i] == 'u' || s->seq[i] == 'U')
			--s->seq[i];
	s->qual = with_qual && r->qual_l? fr_dup(r->qual, r->qual_l) : 0;
	s->comment = with_comment && r->comment_l? fr_dup(r->comment, r->comment_l) : 0;
	s->l_seq = r->seq_l;
}

mb_bseq1_t *mb_bseq_read(mb_bseq_file_t *fp, int64_t chunk_size, int with_qual, int with_comment, int frag_mode, int min_cnt, int64_t max_chunk_size, int *n_)
{
	int64_t size = 0;
	int ret;
	fr_fastq_rec_t rec;
	kvec_t(mb_bseq1_t) a = {0,0,0};
	fr_fastq_t *parser = fp->parser;
	*n_ = 0;
	if (fp->s.seq) {
		kv_resize(mb_bseq1_t, a, 256);
		kv_push(mb_bseq1_t, a, fp->s);
		size = fp->s.l_seq;
		memset(&fp->s, 0, sizeof(mb_bseq1_t));
	}
	if (max_chunk_size < chunk_size)
		max_chunk_size = chunk_size;
	for (;;) {
		ret = fr_fastq_next(parser, &rec);
		if (ret <= 0) break;
		int32_t to_stop = 0;
		mb_bseq1_t *s;
		assert(rec.seq_l <= INT32_MAX);
		if (a.m == 0) kv_resize(mb_bseq1_t, a, 256);
		kv_pushp(mb_bseq1_t, a, &s);
		fr_rec_to_bseq1(&rec, s, with_qual, with_comment);
		size += rec.seq_l;
		if (chunk_size <= 0 || max_chunk_size <= 0) to_stop = 1;
		else if (size >= max_chunk_size) to_stop = 1;
		else if (size >= chunk_size && a.n >= min_cnt) to_stop = 1;
		if (to_stop) {
			if (frag_mode && a.a[a.n-1].l_seq < CHECK_PAIR_THRES) {
				while ((ret = fr_fastq_next(parser, &rec)) == 1) {
					fr_rec_to_bseq1(&rec, &fp->s, with_qual, with_comment);
					size += rec.seq_l;
					if (mb_qname_same(fp->s.name, a.a[a.n-1].name)) {
						kv_push(mb_bseq1_t, a, fp->s);
						memset(&fp->s, 0, sizeof(mb_bseq1_t));
					} else break;
				}
			}
			break;
		}
	}
	if (ret == -2) {
		if (a.n) fprintf(stderr, "[WARNING]\033[1;31m failed to parse the FASTA/FASTQ record next to '%s'. Continue anyway.\033[0m\n", a.a[a.n-1].name);
		else fprintf(stderr, "[WARNING]\033[1;31m failed to parse a FASTA/FASTQ record at the start of a batch. Continue anyway.\033[0m\n");
	}
	*n_ = a.n;
	return a.a;
}

/* Keep an error for the record that fr_fastq_next() has just failed to parse,
 * unless the cause is an error of the byte source: then the record could not be
 * read, or it is cut short by the end of a truncated file. If the gzip data is
 * already known to be damaged, say so too, as that may be why the record is
 * malformed. */
static void mb_bseq_set_malformed(mb_bseq_file_t *fp, const fr_fastq_rec_t *r)
{
	kstring_t s = {0,0,0};
	char *name;
	if (r->name == 0 || (fr_fastq_eof(fp->parser) && mb_bseq_error(fp))) return;
	name = fr_dup(r->name, r->name_l);
	kom_sprintf_lite(&s, "%s: malformed record %ld", fp->fp->fn, (long)fp->n_rec + 1);
	if (*name) kom_sprintf_lite(&s, ", '%s'", name);
	free(name);
	kom_sprintf_lite(&s, ": quality is missing or not as long as the sequence");
	if (fp->fp->is_bad) kom_sprintf_lite(&s, " (the file is also damaged: %s)", fp->fp->err + strlen(fp->fp->fn) + 2); // +2: skip "<fn>: "
	fp->malformed = s.s;
}

mb_bseq1_t *mb_bseq_read_frag(int n_fp, mb_bseq_file_t **fp, int64_t chunk_size, int with_qual, int with_comment, int *n_)
{
	int i;
	int64_t size = 0;
	fr_fastq_rec_t *rec;
	kvec_t(mb_bseq1_t) a = {0,0,0};
	*n_ = 0;
	if (n_fp < 1 || fp[0]->is_done) return 0;
	/* One record slot per file: each file has its own parser, so the slices
	 * stay valid across the per-file reads until we copy them out below. */
	rec = (fr_fastq_rec_t*)calloc(n_fp, sizeof(fr_fastq_rec_t));
	while (1) {
		int n_read = 0, n_err = 0;
		for (i = 0; i < n_fp; ++i) {
			int ret = fr_fastq_next(fp[i]->parser, &rec[i]);
			if (ret == 1) {
				++n_read, ++fp[i]->n_rec;
				continue;
			}
			if (ret == -2) mb_bseq_set_malformed(fp[i], &rec[i]);
			if (mb_bseq_error(fp[i])) ++n_err;
		}
		if (n_read < n_fp) {
			/* Don't read on: after a malformed record, the files may be out of step. */
			fp[0]->is_done = 1;
			if (n_read > 0 && n_err == 0) // the caller reports errors
				fprintf(stderr, "[W::%s]\033[1;31m query files have different number of records; extra records skipped.\033[0m\n", __func__);
			break; // some file reaches the end or has an error
		}
		if (a.m == 0) kv_resize(mb_bseq1_t, a, 256);
		for (i = 0; i < n_fp; ++i) {
			mb_bseq1_t *s;
			kv_pushp(mb_bseq1_t, a, &s);
			fr_rec_to_bseq1(&rec[i], s, with_qual, with_comment);
			size += s->l_seq;
		}
		if (size >= chunk_size) break;
	}
	free(rec);
	*n_ = a.n;
	return a.a;
}

int mb_bseq_eof(mb_bseq_file_t *fp)
{
	return (fr_fastq_eof(fp->parser) && fp->s.seq == 0);
}
