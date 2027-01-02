/*
 * gzin.h -- read a gzip'd or plain file with inflate(), as static functions.
 *
 * bseq.c and fastmap.c read the query files with it, l2bit.c the reference FASTA and map-main.c the file of -H.
 */
#ifndef MB_GZIN_H
#define MB_GZIN_H

#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <zlib.h>
#include "kommon.h"

#define MB_GZ_BUF 0x20000

/* Byte source for a FASTA/FASTQ parser: gzip'd input, or plain text as it is.
 *
 * This calls inflate() rather than gzread(), because no use of gzread() reports
 * all the truncated files and no others. Since zlib 1.3.2, the gzread() after a
 * truncation clears the error, and the last gzread() of an intact file sets the
 * same error if the file's size is a multiple of zlib's buffer size.
 *
 * Some bad input can't be told from good input, so it is not an error here:
 * gzip'd input cut exactly between two members (such as BGZF blocks) or to
 * nothing, plain text that is cut short, and gzip'd input with damage to its
 * first two bytes, which is taken for plain text. */
typedef struct {
	int fd;
	int8_t eof;    // no more bytes in fd
	int8_t state;  // MB_GZ_*
	int8_t strict; // set by the caller after opening: after the last member, accept only zero bytes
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
			} else if (g->z.avail_in == 1 && g->z.next_in[0] == 0x1f) mb_gz_fail(g, "unexpected end of file", 0);
			else if (g->state == MB_GZ_START) g->state = MB_GZ_PLAIN;
			else if (!g->strict) g->state = MB_GZ_END; // like gzread(), ignore other bytes after a member
			else { // they could be a member with a damaged header
				while (!g->err) {
					while (g->z.avail_in > 0 && g->z.next_in[0] == 0) ++g->z.next_in, --g->z.avail_in;
					if (g->z.avail_in > 0) mb_gz_fail(g, "unexpected data after a gzip member", 1);
					else if (g->eof) break;
					else mb_gz_fill(g);
				}
				g->state = MB_GZ_END;
			}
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

// mb_gz_read() for kseq.h, which takes a negative count for a buffer length: 0 on an error. Check mb_gz_drain() or g->err at the end.
static inline int mb_gz_read_ks(mb_gz_t *g, unsigned char *out, int len)
{
	int n = mb_gz_read(g, out, len);
	return n > 0? n : 0;
}

// A parser can stop before the end, at a malformed record. Read what is left, and return the first error of the whole input.
static inline const char *mb_gz_drain(mb_gz_t *g)
{
	unsigned char buf[0x4000];
	while (mb_gz_read(g, buf, sizeof(buf)) > 0) {}
	return g->err;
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

#endif
