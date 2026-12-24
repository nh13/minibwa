// Both .l2b loaders must reject a truncated or inconsistent index, and neither they nor
// l2b_import may crash when an allocation fails.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include "l2bit.h"

static const char *dir;
static long n_alloc, fail_alloc = -1; // allocations made by l2bit.c so far; the one to fail, counting from 0

// test-load.sh compiles l2bit.c with malloc and calloc renamed to these
void *l2b_test_malloc(size_t size) { return n_alloc++ == fail_alloc? 0 : malloc(size); }
void *l2b_test_calloc(size_t cnt, size_t size) { return n_alloc++ == fail_alloc? 0 : calloc(cnt, size); }

static void require(int ok, const char *label, const char *message)
{
	if (!ok) {
		fprintf(stderr, "FAIL %s: %s\n", label, message);
		exit(1);
	}
}

// write a 64-byte header with fields hdr[1..7], followed by n_extra zero bytes
static void write_header(const char *path, const uint64_t f[7], size_t n_extra)
{
	FILE *fp = fopen(path, "wb");
	uint32_t dummy = 0;
	require(fp != 0, path, "open crafted index");
	require(fwrite(L2B_MAGIC, 1, 4, fp) == 4 && fwrite(&dummy, 4, 1, fp) == 1 && fwrite(f, 8, 7, fp) == 7, path, "write header");
	while (n_extra-- > 0) require(fputc(0, fp) != EOF, path, "write padding");
	require(fclose(fp) == 0, path, "close crafted index");
}

static void require_rejected(const char *path, const char *label)
{
	require(l2b_load(path) == 0, label, "heap loader accepted a crafted index");
	require(l2b_load_mmap(path, 0) == 0, label, "mmap loader accepted a crafted index");
	require(freopen(path, "rb", stdin) != 0, label, "reopen stdin");
	require(l2b_load("-") == 0, label, "heap loader accepted a crafted index from stdin"); // no file size to bound against: allocation and read checks must catch it
}

// fields: n_ctg, tot_len, n_ambi, n_mask, len_name, len_comm, n_pac
static void check_rejected(const char *label, uint64_t n_ctg, uint64_t n_ambi, uint64_t n_mask, size_t n_extra)
{
	char path[4096];
	uint64_t f[7] = { n_ctg, 0, n_ambi, n_mask, 0, 0, 0 };
	snprintf(path, sizeof(path), "%s/%s.l2b", dir, label);
	write_header(path, f, n_extra);
	require_rejected(path, label);
}

// a header followed by contig lengths, packed bases, names and comments; expect_ok says whether the index is valid
static void check_body(const char *label, uint64_t n_ctg, const uint64_t *len, uint64_t tot_len, const char *name, uint64_t len_name, const char *comm, uint64_t len_comm, int expect_ok)
{
	char path[4096];
	uint64_t i, pac = 0, n_pac = (tot_len + 31) / 32, f[7] = { n_ctg, tot_len, 0, 0, len_name, len_comm, n_pac };
	FILE *fp;
	snprintf(path, sizeof(path), "%s/%s.l2b", dir, label);
	write_header(path, f, 0);
	fp = fopen(path, "ab");
	require(fp != 0 && fwrite(len, 8, n_ctg, fp) == n_ctg, label, "write contig lengths");
	for (i = 0; i < n_pac; ++i) require(fwrite(&pac, 8, 1, fp) == 1, label, "write packed bases");
	require(fwrite(name, 1, len_name, fp) == len_name && fwrite(comm, 1, len_comm, fp) == len_comm && fclose(fp) == 0, label, "write strings");
	if (expect_ok) {
		l2b_t *heap = l2b_load(path), *map = l2b_load_mmap(path, 0);
		require(heap != 0 && map != 0, label, "loader rejected a valid index");
		require(strcmp(heap->ctg[0].name, name) == 0 && strcmp(map->ctg[0].name, name) == 0, label, "contig name mismatch");
		l2b_destroy(heap); l2b_destroy(map);
	} else require_rejected(path, label);
}

static void check_strings(void)
{
	const uint64_t one = 10, two[2] = { 5, 5 }, wrap[2] = { 0x8000000000000005ULL, 0x8000000000000005ULL };
	check_body("control", 1, &one, 10, "abc", 4, "", 1, 1);
	check_body("len-wrap", 2, wrap, 10, "a\0b", 4, "\0", 2, 0);       // the lengths wrap to exactly tot_len
	check_body("name-open", 1, &one, 10, "ABCD", 4, "", 1, 0);         // no terminator within the name section
	check_body("name-none", 1, &one, 10, "", 0, "", 1, 0);             // a contig but an empty name section
	check_body("name-few", 2, two, 10, "abc", 4, "\0", 2, 0);          // one name for two contigs
	check_body("name-extra", 1, &one, 10, "a\0b", 4, "", 1, 0);        // two names for one contig
	check_body("comm-open", 1, &one, 10, "abc", 4, "ABCD", 4, 0);      // no terminator within the comment section
	check_body("comm-none", 1, &one, 10, "abc", 4, "", 0, 0);          // a contig but an empty comment section
}

// every proper prefix of a header must be rejected, whatever the stack held before the call
static void check_short_header(void)
{
	char path[4096], label[32];
	unsigned char hdr[64] = { 0 };
	size_t n;
	memcpy(hdr, L2B_MAGIC, 4);
	for (n = 0; n < sizeof(hdr); ++n) {
		FILE *fp;
		snprintf(label, sizeof(label), "header-%d", (int)n);
		snprintf(path, sizeof(path), "%s/%s.l2b", dir, label);
		fp = fopen(path, "wb");
		require(fp != 0 && fwrite(hdr, 1, n, fp) == n && fclose(fp) == 0, label, "write short header");
		require_rejected(path, label);
	}
}

static l2b_t *load_mmap(const char *fn) { return l2b_load_mmap(fn, 0); }
static l2b_t *import(const char *fn) { return l2b_import(fn, 11); }

// fail each of the last n_last allocations in turn (all if n_last is 0); each must be reported as a NULL return
static void check_alloc(const char *label, l2b_t *(*open)(const char*), const char *fn, long n_last)
{
	long i, n;
	l2b_t *l2b;
	n_alloc = 0;
	l2b = open(fn);
	require(l2b != 0, label, "control failed");
	l2b_destroy(l2b);
	n = n_alloc;
	require(n >= (n_last? n_last : 1), label, "too few allocations counted");
	for (i = n_last? n - n_last : 0; i < n; ++i) {
		n_alloc = 0, fail_alloc = i;
		l2b = open(fn);
		fail_alloc = -1;
		require(l2b == 0, label, "returned an index after an allocation failure");
	}
}

// Import of a FASTA with no bases must not depend on the bucket arrays: a failed allocation past those kseq and
// the l2b_t need gives NULL or an index whose lookups all return without reading a bucket.
static void check_empty_import(const char *label, const char *text, long n_setup)
{
	char fa[4096];
	long i;
	FILE *fp;
	snprintf(fa, sizeof(fa), "%s/%s.fa", dir, label);
	fp = fopen(fa, "w");
	require(fp != 0 && fputs(text, fp) >= 0 && fclose(fp) == 0, label, "write FASTA");
	for (i = -1; i < 4; ++i) { // -1: the control, with no failure
		int64_t cst;
		int32_t n_ambi, rev;
		l2b_t *l2b;
		n_alloc = 0, fail_alloc = i < 0? -1 : n_setup + i;
		l2b = import(fa);
		fail_alloc = -1;
		require(l2b != 0 || i >= 0, label, "control failed");
		if (l2b == 0) continue;
		require(l2b->tot_len == 0 && l2b->bkt_ctg == 0 && l2b->bkt_ambi == 0, label, "built buckets for an empty reference");
		require(l2b_intv2cid(l2b, 0, 1, &cst, &rev) < 0 && l2b_getambi(l2b, 0, 0, 1, &n_ambi) < 0 && n_ambi == 0, label, "lookup on an empty reference");
		l2b_destroy(l2b);
	}
}

static void check_oom(void)
{
	long n_setup;
	char fa[4096], idx[4096];
	FILE *fp;
	l2b_t *ref;
	snprintf(fa, sizeof(fa), "%s/oom.fa", dir);
	snprintf(idx, sizeof(idx), "%s/oom.l2b", dir);
	fp = fopen(fa, "w");
	require(fp != 0 && fputs(">a first\nACGTNNacgtACGT\n>b\nGGGG\n", fp) >= 0 && fclose(fp) == 0, "oom", "write FASTA"); // no section is empty
	ref = l2b_import(fa, 11);
	require(ref != 0 && ref->n_ambi > 0 && ref->n_mask > 0 && l2b_save(idx, ref) == 0, "oom", "import and save");
	l2b_destroy(ref);
	check_alloc("oom-heap", l2b_load, idx, 0);
	check_alloc("oom-mmap", load_mmap, idx, 0);
	check_alloc("oom-import", import, fa, 4); // both bucket arrays, then both string tables; kseq does not check its own
	n_alloc = 0;
	ref = l2b_import(fa, 11);
	require(ref != 0, "oom", "import");
	l2b_destroy(ref);
	n_setup = n_alloc - 4; // less the bucket arrays and the string tables
	check_empty_import("empty", "", n_setup);
	check_empty_import("no-bases", ">a\n>b\n", n_setup);
}

static void check_valid(void)
{
	char fa[4096], idx[4096];
	FILE *fp;
	l2b_t *ref, *heap, *map;
	snprintf(fa, sizeof(fa), "%s/valid.fa", dir);
	snprintf(idx, sizeof(idx), "%s/valid.l2b", dir);
	fp = fopen(fa, "w");
	require(fp != 0, "valid", "open FASTA");
	fputs(">a first\nACGTNNACGTACGTAC\n>b\nGGGGCCCCNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNACGT\n", fp);
	require(fclose(fp) == 0, "valid", "close FASTA");
	ref = l2b_import(fa, 11);
	require(ref != 0 && l2b_save(idx, ref) == 0, "valid", "import and save");
	heap = l2b_load(idx);
	map = l2b_load_mmap(idx, 0);
	require(heap != 0 && map != 0, "valid", "loader rejected a valid index");
	require(heap->n_ctg == ref->n_ctg && map->n_ctg == ref->n_ctg && heap->tot_len == ref->tot_len && map->tot_len == ref->tot_len, "valid", "header mismatch");
	require(heap->n_ambi == ref->n_ambi && map->n_ambi == ref->n_ambi && heap->n_ambi > 0, "valid", "ambiguity count mismatch");
	require(memcmp(heap->ambi, ref->ambi, ref->n_ambi * sizeof(l2b_intv_t)) == 0 && memcmp(map->ambi, ref->ambi, ref->n_ambi * sizeof(l2b_intv_t)) == 0, "valid", "ambiguity records mismatch");
	require(memcmp(heap->pac, ref->pac, ref->n_pac * 8) == 0 && memcmp(map->pac, ref->pac, ref->n_pac * 8) == 0, "valid", "packed bases mismatch");
	l2b_destroy(ref); l2b_destroy(heap); l2b_destroy(map);
}

int main(int argc, char *argv[])
{
	require(argc == 2, "usage", "check-load <tmpdir>");
	dir = argv[1];
	check_valid();
	check_rejected("ambi-wrap", 0, 1ULL << 60, 0, 0);  // n_ambi * 16 wraps to 0
	check_rejected("mask-wrap", 0, 0, 1ULL << 60, 0);  // n_mask * 16 wraps to 0
	check_rejected("ctg-huge", 1ULL << 61, 0, 0, 0);   // n_ctg far beyond the file
	check_rejected("ambi-short", 0, 1, 0, 8);          // one ambiguity record declared, 8 bytes present
	check_short_header();
	check_strings();
	check_oom();
	printf("PASS l2b-load\n");
	return 0;
}
