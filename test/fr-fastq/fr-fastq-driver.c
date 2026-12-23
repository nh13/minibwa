/* Test driver for fr_fastq: parse the bytes of a file named on the command line
 * through a fresh parser, printing one line per fr_fastq_next() call:
 * "<ret> <name> <seq> <qual>", or "<ret>" for a non-record return. With -r, print
 * instead the record count and the largest read the parser asked the byte
 * source for: "<n_records> <max_request>".
 *
 * fr_fastq.c is compiled into this file with memcpy replaced by a checked copy
 * that aborts on a NULL pointer. C99 makes such a call undefined even for zero
 * bytes, but common libcs and sanitizers let it pass silently, so it has to be
 * checked by hand. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *checked_memcpy(void *dst, const void *src, size_t n)
{
	if (dst == NULL || src == NULL) {
		fprintf(stderr, "memcpy with a NULL %s (n=%zu)\n", dst == NULL? "destination" : "source", n);
		abort();
	}
	return memcpy(dst, src, n);
}
#define memcpy checked_memcpy
#include "../../fr_fastq.c"
#undef memcpy

static int max_request = 0;

static int read_file(void *ctx, unsigned char *buf, int len)
{
	size_t n;
	if (len > max_request) max_request = len;
	n = fread(buf, 1, (size_t)len, (FILE *)ctx);
	return ferror((FILE *)ctx)? -1 : (int)n;
}

int main(int argc, char *argv[])
{
	FILE *fp;
	fr_fastq_t *p;
	fr_fastq_rec_t r;
	int ret, report_reads = 0;
	long n_rec = 0;
	if (argc == 3 && strcmp(argv[1], "-r") == 0) report_reads = 1, ++argv, --argc;
	if (argc != 2 || (fp = fopen(argv[1], "rb")) == NULL) {
		fprintf(stderr, "usage: fr-fastq-driver [-r] <in.fq>\n");
		return 2;
	}
	p = fr_fastq_init(read_file, fp);
	while ((ret = fr_fastq_next(p, &r)) != 0) {
		if (report_reads) n_rec += ret == 1;
		else if (ret == 1) printf("%d %.*s %.*s %.*s\n", ret, (int)r.name_l, r.name, (int)r.seq_l, r.seq, (int)r.qual_l, r.qual);
		else printf("%d\n", ret);
		if (ret < 0 && fr_fastq_eof(p)) break;
	}
	if (report_reads) printf("%ld %d\n", n_rec, max_request);
	fr_fastq_destroy(p);
	fclose(fp);
	return 0;
}
