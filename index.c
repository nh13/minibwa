#define _DEFAULT_SOURCE // expose lstat() and realpath() under -std=c99 (glibc >= 2.19)
#define _BSD_SOURCE     // ditto on older glibc (e.g. CentOS 7 / glibc 2.17)
#include <stdlib.h>
#include <assert.h>
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <errno.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include "libsais.h"
#include "libsais64.h"
#ifdef LIBSAIS_OPENMP
#include <omp.h>
#endif
#include "kommon.h"
#include "ketopt.h"
#include "mbpriv.h"

void mb_bwtgen(const char *fn_pac, const char *fn_bwt, int block_size);

static ko_longopt_t long_opts[] = { // common long options shared across all index-related functions
	{ "help", ko_no_argument, 901 },
	{ "meth", ko_no_argument, 902 },
	{ 0, 0, 0 }
};

// reject a reference too long for the 5-byte coordinate sort keys (see mb_idx_len_ok() in mbpriv.h)
static int mb_check_idx_len(const l2b_t *l2b, int is_meth)
{
	if (mb_idx_len_ok(l2b->tot_len, is_meth)) return 1;
	if (kom_verbose >= 1)
		fprintf(stderr, "ERROR: the reference is %llu bp long; minibwa supports at most %llu bp%s\n",
				(unsigned long long)l2b->tot_len, (unsigned long long)((1ULL << MB_COORD_BITS) / (is_meth? 4 : 2) - 1),
				is_meth? " with --meth" : "");
	return 0;
}

static inline uint8_t l2b_c2t(uint8_t b) { return b == 1? 3 : b; } // C(1) -> T(3)
static inline uint8_t l2b_g2a(uint8_t b) { return b == 2? 0 : b; } // G(2) -> A(0)

// Base at position `in` of the (possibly meth-converted) concatenated reference.
// Non-meth: forward copy then its reverse complement. Meth: c2t_f, g2a_f, g2a_r,
// c2t_r. Shared by the parallel seq fill and the parallel BWT inversion so the
// two stay byte-for-byte consistent with the previous serial fill.
static inline uint8_t l2b_seqbase(const l2b_t *l2b, int is_meth, int both_strand, int64_t n_fwd, int64_t in)
{
	if (!is_meth)
		return (both_strand && in >= n_fwd)? 3 - l2b_get0(l2b, 2*n_fwd - 1 - in) : l2b_get0(l2b, in);
	if (in < n_fwd)        return l2b_c2t(l2b_get0(l2b, in));                    // c2t forward
	else if (in < 2*n_fwd) return l2b_g2a(l2b_get0(l2b, in - n_fwd));            // g2a forward
	else if (in < 3*n_fwd) return 3 - l2b_g2a(l2b_get0(l2b, 3*n_fwd - 1 - in));  // g2a reverse
	else                   return 3 - l2b_c2t(l2b_get0(l2b, 4*n_fwd - 1 - in));  // c2t reverse
}

// Build the FM-index from the libsais suffix array, parallelised across threads
// when compiled with -DLIBSAIS_OPENMP (no-op otherwise). Pipeline: parallel seq
// fill -> libsais -> free seq -> fused SSA sampling + BWT inversion (reads bases
// via l2b so seq[] is already gone) -> compact the wide SA to one byte per BWT
// char -> mb_bwt_init_from_inverted_sa. A 32-bit suffix array is used when the
// concatenated length fits in int32_t, halving SA memory and bandwidth. The
// output is byte-identical to the serial mb_bwt_init_from_raw path for any
// thread count.
static mb_bwt_t *mb_bwt_libsais(const l2b_t *l2b, int sa_bit, int both_strand, int is_meth, int n_thread)
{
	const int fs = 10000;
	uint8_t *seq, *bwt_byte;
	int64_t primary, len, n_fwd;
	mb_bwt_t *bwt;
	uint64_t *ssa, n_ssa, mask;
	void *a;
	int use_int32;

#ifdef LIBSAIS_OPENMP
	// a non-positive count (`index -t 0`, `genbwt -t 0`) means all cores, the way
	// libsais_omp resolves it; done before any num_threads() clause and before
	// the rank builder sizes its buffers
	if (n_thread <= 0) n_thread = omp_get_max_threads();
	if (n_thread <= 0) n_thread = 1;
	if (kom_verbose >= 3) fprintf(stderr, "[M::%s] building the BWT with %d thread(s)\n", __func__, n_thread);
#endif
	n_fwd = l2b->tot_len;
	len = n_fwd * (is_meth? 2 : 1) * (both_strand? 2 : 1);
	// use a 32-bit suffix array (half the memory) when the concatenated length fits in int32_t
	use_int32 = (len + fs + 1 <= INT32_MAX);

	seq = kom_malloc(uint8_t, len);
	a = use_int32? (void*)kom_malloc(int32_t, len + fs + 1)
	             : (void*)kom_malloc(int64_t, len + fs + 1);

#ifdef LIBSAIS_OPENMP
	#pragma omp parallel for num_threads(n_thread) schedule(static)
#endif
	for (int64_t k = 0; k < len; ++k)
		seq[k] = l2b_seqbase(l2b, is_meth, both_strand, n_fwd, k);

	if (use_int32) {
		int32_t *a32 = a;
#ifdef LIBSAIS_OPENMP
		libsais_omp(seq, a32 + 1, (int32_t)len, fs, 0, n_thread);
#else
		libsais(seq, a32 + 1, (int32_t)len, fs, 0);
#endif
		a32[0] = (int32_t)len; // libsais doesn't write a[0], which always equals to len
	} else {
		int64_t *a64 = a;
#ifdef LIBSAIS_OPENMP
		libsais64_omp(seq, a64 + 1, len, fs, 0, n_thread);
#else
		libsais64(seq, a64 + 1, len, fs, 0);
#endif
		a64[0] = len;
	}
	free(seq); // freed early; the fused inversion below reads bases via l2b (4x denser)

	n_ssa = (len + (1ULL<<sa_bit)) >> sa_bit;
	ssa = kom_malloc(uint64_t, n_ssa);
	mask = (1ULL << sa_bit) - 1;
	primary = -1;

	// Fused SSA sampling + BWT inversion. Reads the BWT character via l2b so
	// seq[] could be freed above. Exactly one iteration sees a[k]==0 (libsais's
	// $-marker); the atomic makes that single store well-defined under OpenMP.
	if (use_int32) {
		int32_t *a32 = a;
#ifdef LIBSAIS_OPENMP
		#pragma omp parallel for num_threads(n_thread) schedule(static)
#endif
		for (int64_t k = 0; k <= len; ++k) {
			int32_t v = a32[k];
			if (((uint64_t)k & mask) == 0) ssa[(uint64_t)k >> sa_bit] = (uint64_t)(uint32_t)v;
			if (v == 0) {
#ifdef LIBSAIS_OPENMP
				#pragma omp atomic write
#endif
				primary = k;
			} else {
				a32[k] = l2b_seqbase(l2b, is_meth, both_strand, n_fwd, v - 1);
			}
		}
	} else {
		int64_t *a64 = a;
#ifdef LIBSAIS_OPENMP
		#pragma omp parallel for num_threads(n_thread) schedule(static)
#endif
		for (int64_t k = 0; k <= len; ++k) {
			int64_t v = a64[k];
			if (((uint64_t)k & mask) == 0) ssa[(uint64_t)k >> sa_bit] = (uint64_t)v;
			if (v == 0) {
#ifdef LIBSAIS_OPENMP
				#pragma omp atomic write
#endif
				primary = k;
			} else {
				a64[k] = l2b_seqbase(l2b, is_meth, both_strand, n_fwd, v - 1);
			}
		}
	}
	ssa[0] = (uint64_t)-1;
	assert(primary != -1);

	// Compact a[] (BWT chars now in the lower 2 bits) into one byte per char,
	// then free the wide a[] before building the rank dict.
	bwt_byte = kom_malloc(uint8_t, len + 1);
	if (use_int32) {
		int32_t *a32 = a;
#ifdef LIBSAIS_OPENMP
		#pragma omp parallel for num_threads(n_thread) schedule(static)
#endif
		for (int64_t k = 0; k <= len; ++k) bwt_byte[k] = (uint8_t)(a32[k] & 3);
	} else {
		int64_t *a64 = a;
#ifdef LIBSAIS_OPENMP
		#pragma omp parallel for num_threads(n_thread) schedule(static)
#endif
		for (int64_t k = 0; k <= len; ++k) bwt_byte[k] = (uint8_t)(a64[k] & 3);
	}
	free(a);

	bwt = mb_bwt_init_from_inverted_sa(bwt_byte, len, primary, n_thread);
	bwt->sa_bit = sa_bit, bwt->n_sa = n_ssa, bwt->sa = ssa;
	free(bwt_byte);
	return bwt;
}

static int usage_fa2bit(FILE *fp, uint64_t seed)
{
	fprintf(fp, "Usage: minibwa fa2bit [options] <in.fa> <out.l2b>\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  -s INT    random seed [%lu]\n", (unsigned long)seed);
	fprintf(fp, "  -p        output the BWA pac format\n");
	fprintf(fp, "  -2        output both strands (effective with -p)\n");
	fprintf(fp, "  --help    print this help message\n");
	return fp == stdout? 0 : 1;
}

int main_fa2bit(int argc, char *argv[])
{
	l2b_t *l2b;
	int out_pac = 0, both_strand = 0;
	uint64_t seed = 11;
	ketopt_t o = KETOPT_INIT;
	int c, rc;
	while ((c = ketopt(&o, argc, argv, 1, "s:p2", long_opts)) >= 0) {
		if (c == 's') seed = atol(o.arg);
		else if (c == 'p') out_pac = 1;
		else if (c == '2') both_strand = 1;
		else if (c == 901) return usage_fa2bit(stdout, seed);
	}
	if (argc - o.ind < 2) return usage_fa2bit(stderr, seed);
	l2b = l2b_import(argv[o.ind], seed);
	kom_assert(l2b, "failed to read the genome FASTA.");
	// no mb_check_idx_len() here: conversion does not use the 5-byte sort keys, and
	// both output formats hold longer references. genbwt, index and the index
	// loaders enforce the mapping limit.
	if (out_pac)
		rc = l2b_save_pac(argv[o.ind+1], l2b, both_strand);
	else
		rc = l2b_save(argv[o.ind+1], l2b);
	l2b_destroy(l2b);
	return rc != 0; // writer already reported the error
}

#ifdef USE_GPL
static int usage_genraw(FILE *fp)
{
	fprintf(fp, "Usage: minibwa genraw [options] <in.pac> <out.raw-bwt>\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  -b NUM      block size [10m]\n");
	fprintf(fp, "  --help      print this help message\n");
	return fp == stdout? 0 : 1;
}
#endif

int main_genraw(int argc, char *argv[])
{
#ifdef USE_GPL
	ketopt_t o = KETOPT_INIT;
	int c, block_size = 10000000;
	while ((c = ketopt(&o, argc, argv, 1, "b:", long_opts)) >= 0) {
		if (c == 'b') block_size = kom_parse_num(o.arg, 0);
		else if (c == 901) return usage_genraw(stdout);
	}
	if (argc - o.ind < 2) return usage_genraw(stderr);
	mb_bwtgen(argv[o.ind], argv[o.ind+1], block_size);
	return 0;
#else
	(void)argc; (void)argv;
	if (kom_verbose >= 1) fprintf(stderr, "ERROR: genraw not compiled as it depends on GPL'd code\n");
	return 1;
#endif
}

static int usage_raw2bwt(FILE *fp)
{
	fprintf(fp, "Usage: minibwa raw2bwt <raw.bwt> <recode.bwt>\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  --help    print this help message\n");
	return fp == stdout? 0 : 1;
}

int main_raw2bwt(int argc, char *argv[])
{
	mb_bwt_t *bwt;
	int i;
	for (i = 1; i < argc; ++i)
		if (strcmp(argv[i], "--help") == 0) return usage_raw2bwt(stdout);
	if (argc < 3) return usage_raw2bwt(stderr);
	bwt = mb_bwt_load_raw(argv[1]);
	if (mb_bwt_save(argv[2], bwt) != 0) { mb_bwt_destroy(bwt); return 1; } // writer already reported the error
	mb_bwt_destroy(bwt);
	return 0;
}

static int usage_genbwt(FILE *fp, int sa_bit, int n_thread)
{
	(void)n_thread;
	fprintf(fp, "Usage: minibwa genbwt [options] <in.l2b> <out.bwt>\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  -u INT      SA sample rate at 1/(1<<INT) [%d]\n", sa_bit);
	fprintf(fp, "  -1          forward strand only\n");
#ifdef LIBSAIS_OPENMP
	fprintf(fp, "  -t INT      number of threads; 0 or less for all cores [%d]\n", n_thread);
#endif
	fprintf(fp, "  --help      print this help message\n");
	return fp == stdout? 0 : 1;
}

int main_genbwt(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c, n_thread = 4, both_strand = 1, sa_bit = 3;
	mb_bwt_t *bwt;
	l2b_t *l2b;
	while ((c = ketopt(&o, argc, argv, 1, "1u:t:", long_opts)) >= 0) {
		if (c == 't') n_thread = atoi(o.arg);
		else if (c == '1') both_strand = 0;
		else if (c == 'u') sa_bit = atoi(o.arg);
		else if (c == 901) return usage_genbwt(stdout, sa_bit, n_thread);
	}
	// -u reaches 1ULL<<sa_bit in mb_bwt_libsais(); reject out-of-range before then (>=32 exceeds any density; >=64 is UB)
	if (sa_bit < 0 || sa_bit >= 32) { fprintf(stderr, "ERROR: -u must be in [0,32)\n"); return 1; }
	if (argc - o.ind < 2) return usage_genbwt(stderr, sa_bit, n_thread);
	l2b = l2b_load(argv[o.ind]);
	kom_assert(l2b, "failed to open the input file.");
	if (!mb_check_idx_len(l2b, 0)) {
		l2b_destroy(l2b);
		return 1;
	}
	bwt = mb_bwt_libsais(l2b, sa_bit, both_strand, 0, n_thread);
	l2b_destroy(l2b);
	if (mb_bwt_save(argv[o.ind+1], bwt) != 0) { mb_bwt_destroy(bwt); return 1; } // writer already reported the error
	mb_bwt_destroy(bwt);
	return 0;
}

static int usage_gensa(FILE *fp, int sa_bit)
{
	fprintf(fp, "Usage: minibwa gensa [options] <in.bwt> <out.bwt>\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  -u INT    sample rate at 1/(1<<INT) [%d]\n", sa_bit);
	fprintf(fp, "  -r        input BWT in the raw BWA format\n");
	fprintf(fp, "  --help    print this help message\n");
	return fp == stdout? 0 : 1;
}

int main_gensa(int argc, char *argv[])
{
	mb_bwt_t *bwt;
	int c, sa_bit = 3, is_raw = 0;
	ketopt_t o = KETOPT_INIT;
	while ((c = ketopt(&o, argc, argv, 1, "ru:", long_opts)) >= 0) {
		if (c == 'u') sa_bit = atoi(o.arg);
		else if (c == 'r') is_raw = 1;
		else if (c == 901) return usage_gensa(stdout, sa_bit);
	}
	// -u reaches 1ULL<<sa_bit in mb_bwt_gen_sa(); reject out-of-range before then (>=32 exceeds any density; >=64 is UB)
	if (sa_bit < 0 || sa_bit >= 32) { fprintf(stderr, "ERROR: -u must be in [0,32)\n"); return 1; }
	if (argc - o.ind < 2) return usage_gensa(stderr, sa_bit);
	bwt = is_raw? mb_bwt_load_raw(argv[o.ind]) : mb_bwt_load(argv[o.ind]);
	// mb_bwt_load() returns NULL for a missing/unreadable/corrupt BWT; guard before
	// mb_bwt_gen_sa() dereferences it. (mb_bwt_load_raw has a different contract.)
	if (bwt == NULL) { fprintf(stderr, "ERROR: failed to load the input BWT file \"%s\"\n", argv[o.ind]); return 1; }
	mb_bwt_gen_sa(bwt, sa_bit);
	if (mb_bwt_save(argv[o.ind+1], bwt) != 0) { mb_bwt_destroy(bwt); return 1; } // writer already reported the error
	mb_bwt_destroy(bwt);
	return 0;
}

static int usage_index(FILE *fp, uint64_t seed, int sa_bit, int n_thread)
{
	(void)n_thread;
	fprintf(fp, "Usage: minibwa index [options] <in.fasta> [out.prefix]\n");
	fprintf(fp, "Options:\n");
	fprintf(fp, "  -s INT    random seed for amibiguous bases [%ld]\n", (unsigned long)seed);
	fprintf(fp, "  -u INT[,INT]  SA sample rate(s) at 1/(1<<INT); a comma list builds several densities, densest bundled [%d]\n", sa_bit);
	fprintf(fp, "  -l        low-memory GPL'd algorithm for BWT construction\n");
	fprintf(fp, "  -b NUM    block size (effective with -l) [10m]\n");
#ifdef LIBSAIS_OPENMP
	fprintf(fp, "  -t INT    number of threads (effective w/o -l); 0 or less for all cores [%d]\n", n_thread);
#endif
	fprintf(fp, "  --meth    build FM-index for BS-seq mapping\n");
	fprintf(fp, "  --help    print this help message\n");
	return fp == stdout? 0 : 1;
}

// parse a comma-separated list of integers in [0,32) (e.g. "3,4,2") into sa_bits[],
// capped at max_n values; empty tokens are skipped. Returns the number of values parsed,
// or -1 on a malformed (non-numeric) or out-of-range token. If `truncated` is non-NULL,
// it is set to 1 when the list held more than max_n values (the extras were dropped),
// else 0.
static int parse_sa_bits(const char *arg, int *sa_bits, int max_n, int *truncated)
{
	const char *p = arg;
	int n = 0;
	if (truncated) *truncated = 0;
	while (*p && n < max_n) {
		char *end;
		long v;
		if (*p == ',') { ++p; continue; } // skip empty tokens, e.g. "3,,4"
		v = strtol(p, &end, 10);
		if (end == p) return -1; // no digits consumed: malformed token
		if (v < 0 || v >= 32) return -1; // out of range: 1<<sa_bit would be UB
		sa_bits[n++] = (int)v;
		p = end;
		if (*p == ',') ++p;
		else if (*p != '\0') return -1; // junk after the number
	}
	if (truncated && n == max_n) {
		while (*p == ',') ++p; // skip trailing/empty separators before checking for real leftovers
		if (*p != '\0') *truncated = 1;
	}
	return n;
}

static int cmp_int(const void *a, const void *b)
{
	return *(const int*)a - *(const int*)b;
}

// peek the SA density bundled into an existing .mbw (the 4-byte sa_bit field
// right after the magic, offset 4) without fully loading it. Needed because
// mb_bwt_load_nosa() deliberately resets bwt->sa_bit to the "no SA attached"
// sentinel (-1) after reading it, so the bundled density can't be recovered
// from the returned bwt. Returns 0 on success (with *out set), -1 on any
// I/O error or magic mismatch.
static int peek_bundled_sa_bit(const char *fn, uint32_t *out)
{
	FILE *fp = fopen(fn, "rb");
	char magic[4];
	if (fp == 0) return -1;
	if (fread(magic, 1, 4, fp) != 4 || strncmp(magic, MB_MAGIC, 4) != 0) { fclose(fp); return -1; }
	if (fread(out, 4, 1, fp) != 1) { fclose(fp); return -1; }
	fclose(fp);
	return 0;
}

/* --- Reference-fingerprint guard for incremental .mbw reuse ------------------
 * The non-low-mem index path reuses an existing <prefix>.mbw (skipping the BWT
 * rebuild) so that a later `-u` run can add SA densities cheaply. But the .l2b
 * is rewritten from the *current* FASTA every run, so reusing a .mbw built from
 * a DIFFERENT reference silently pairs a new .l2b with an old BWT -> wrong
 * mapping coordinates. We guard reuse with a fingerprint of l2b->pac (the exact
 * bits mb_bwt_libsais() reads to build the BWT), stored beside the .mbw in a
 * <prefix>.mbw.fp sidecar. Hashing pac (not the raw FASTA) is deliberate: N
 * bases are resolved with a -s-seeded RNG (l2bit.c:l2b_format_seq), so pac also
 * changes on a same-FASTA/different-seed rebuild, which must invalidate reuse. */
#define MB_FP_MAGIC "MFP\1"

// 64-bit content hash of the just-encoded reference (l2b->pac), salted with the
// total length. Changes iff the BWT that would be built from `l2b` now differs.
static uint64_t mb_fp_hash_pac(const l2b_t *l2b)
{
	uint64_t h = mb_hash64(l2b->tot_len ^ 0x4D42574649443031ULL); // "MBWFID01" salt
	uint64_t i;
	for (i = 0; i < l2b->n_pac; ++i)
		h = mb_hash64(h ^ (l2b->pac[i] + i)); // +i keeps the mix order-sensitive
	return h;
}

// Write <fn> = MB_FP_MAGIC(4) + seq_len(8) + hash(8). Plain write with checked
// returns, matching mb_bwt_save/l2b_save; a torn/short file reads back as a
// mismatch (below) and forces a rebuild, so no temp+rename is needed. Must be
// called only after the matching .mbw was saved, and mb_fp_clear() before its
// first byte was written. Returns 0 on success, -1 else.
static int mb_fp_write(const char *fn, uint64_t seq_len, uint64_t hash)
{
	FILE *fp = fopen(fn, "wb");
	int ok = 1;
	if (fp == 0) { fprintf(stderr, "ERROR: cannot open fingerprint sidecar \"%s\" for writing\n", fn); return -1; }
	ok = ok && fwrite(MB_FP_MAGIC, 1, 4, fp) == 4;
	ok = ok && fwrite(&seq_len, 8, 1, fp) == 1;
	ok = ok && fwrite(&hash,    8, 1, fp) == 1;
	if (fclose(fp) != 0) ok = 0;
	if (!ok) { fprintf(stderr, "ERROR: failed to write fingerprint sidecar \"%s\" (disk full or write error)\n", fn); return -1; }
	return 0;
}

// Returns 1 iff <fn> exists, parses as a valid MFP record, AND both (seq_len,
// hash) match. Any I/O error, magic mismatch, or short read reads as "no match"
// (never a false accept), so a missing/corrupt fingerprint conservatively
// forces a rebuild rather than trusting an unverifiable .mbw.
static int mb_fp_matches(const char *fn, uint64_t seq_len, uint64_t hash)
{
	FILE *fp = fopen(fn, "rb");
	char magic[4];
	uint64_t stored_len, stored_hash;
	int ok;
	if (fp == 0) return 0;
	ok = fread(magic, 1, 4, fp) == 4 && strncmp(magic, MB_FP_MAGIC, 4) == 0
		&& fread(&stored_len, 8, 1, fp) == 1 && fread(&stored_hash, 8, 1, fp) == 1;
	fclose(fp);
	return ok && stored_len == seq_len && stored_hash == hash;
}

// Remove every <prefix>.sa.u<N> sidecar (N in [0,32), the range index accepts).
// Called before every rebuild of the .mbw: those sidecars were built against
// the old BWT and must not be paired with the rebuilt one. Returns 0 on success;
// -1 if any sidecar could not be removed (other than not existing) -- the caller
// must then abort rather than publish a new BWT beside a stale sidecar, which
// mb_bwt_load_sa would accept by count and attach with wrong SA coordinates.
static int mb_fp_remove_stale_sidecars(const char *prefix)
{
	char *side = kom_calloc(char, strlen(prefix) + 32);
	struct stat st;
	int i, rc = 0;
	for (i = 0; i < 32; ++i) { // unlink() can't remove a directory; find it before the others are gone
		sprintf(side, "%s.sa.u%d", prefix, i);
		if (lstat(side, &st) == 0 && S_ISDIR(st.st_mode)) {
			fprintf(stderr, "ERROR: cannot remove stale SA sidecar \"%s\": %s\n", side, strerror(EISDIR));
			rc = -1;
		}
	}
	for (i = 0; i < 32 && rc == 0; ++i) {
		sprintf(side, "%s.sa.u%d", prefix, i);
		if (unlink(side) != 0 && errno != ENOENT) {
			fprintf(stderr, "ERROR: cannot remove stale SA sidecar \"%s\": %s\n", side, strerror(errno));
			rc = -1;
		}
	}
	free(side);
	return rc;
}

// Check that <prefix><ext> can be written, or created if it is missing, and leave it as it was.
// Returns 0 on success, -1 else, after printing an error.
static int mb_check_output(const char *prefix, const char *ext)
{
	char *fn = kom_calloc(char, strlen(prefix) + strlen(ext) + 1), *path;
	int fd, rc = 0;
	strcat(strcpy(fn, prefix), ext);
	fd = open(fn, O_WRONLY);
	if (fd < 0 && errno == ENOENT && (fd = open(fn, O_WRONLY | O_CREAT, 0666)) >= 0) {
		// remove what was just created; if fn is a dangling symlink, that is its target, not the link
		path = realpath(fn, 0);
		if (path == 0 || unlink(path) != 0) {
			fprintf(stderr, "ERROR: cannot remove the empty file \"%s\": %s\n", fn, strerror(errno));
			rc = -1;
		}
		free(path);
	}
	if (fd < 0) {
		fprintf(stderr, "ERROR: cannot open \"%s\" for writing: %s\n", fn, strerror(errno));
		rc = -1;
	} else close(fd);
	free(fn);
	return rc;
}

// Call this before anything of an old index is overwritten, emptied or removed: if the run can't write
// one of its files, it must stop while that index is still usable. sa_bits has the densities of the
// sidecars to be written. With rebuild, .mbw and its fingerprint are checked too, and then the stale
// sidecars are removed. Returns 0 on success, -1 else, after printing an error.
static int mb_prepare_outputs(const char *prefix, int is_meth, int rebuild, int n_sa_bits, const int *sa_bits)
{
	int i;
	if (mb_check_output(prefix, ".l2b") != 0) return -1;
	if (is_meth && mb_check_output(prefix, ".meth.mbw") != 0) return -1;
	if (rebuild && (mb_check_output(prefix, ".mbw") != 0 || mb_check_output(prefix, ".mbw.fp") != 0)) return -1;
	for (i = 0; i < n_sa_bits; ++i) {
		char ext[32];
		sprintf(ext, ".sa.u%d", sa_bits[i]);
		if (rebuild) { // an old one is removed below, so it doesn't matter if it can be written
			char *side = kom_calloc(char, strlen(prefix) + 32);
			struct stat st;
			int found = lstat(strcat(strcpy(side, prefix), ext), &st) == 0;
			free(side);
			if (found) continue;
		}
		if (mb_check_output(prefix, ext) != 0) return -1;
	}
	return rebuild? mb_fp_remove_stale_sidecars(prefix) : 0;
}

// Truncate a file. Unlike unlink(), this needs no write access to the directory and keeps a symlink in
// place. Returns 0 on success, -1 else, with errno set.
static int mb_truncate(const char *fn)
{
	FILE *fp = fopen(fn, "wb");
	return fp == 0 || fclose(fp) != 0? -1 : 0;
}

// Empty the fingerprint. Call this right before the first byte of a new .mbw is written, so that however
// the run ends, the old fingerprint can't vouch for the new file. Returns 0 on success, -1 else; the
// caller must then not write the .mbw.
static int mb_fp_clear(const char *fn)
{
	if (mb_truncate(fn) == 0) return 0;
	fprintf(stderr, "ERROR: cannot empty fingerprint sidecar \"%s\": %s\n", fn, strerror(errno));
	return -1;
}

// Empty a BWT file that this run wrote, so that no loader accepts it; the next index run rebuilds it.
// This is done on purpose even if the .l2b beside it is of the same reference, which is not checked.
static void mb_empty_file(const char *fn)
{
	if (mb_truncate(fn) != 0)
		fprintf(stderr, "ERROR: cannot empty \"%s\", which may not match the .l2b file beside it; delete it: %s\n", fn, strerror(errno));
	else
		fprintf(stderr, "WARNING: emptied \"%s\" because indexing failed; run index again\n", fn);
}

int main_index(int argc, char *argv[])
{
	ketopt_t o = KETOPT_INIT;
	int c, low_mem = 0, n_thread = 4, is_meth = 0, rc = 0;
	int new_bwt = 0, new_meth_bwt = 0; // set once a run without -l has written .mbw or .meth.mbw
	int sa_bits[8] = {3}, n_sa_bits = 0; // sa_bits[0] carries the -u default until a -u arg overrides it; single source for both --help and the build
	int64_t block_size = 10000000;
	uint64_t seed = 11;
	// fn_l2b/fn_bwt/fn_meth_bwt/fn_fp/l2b/bwt/side are hoisted to function scope (rather
	// than declared where first assigned) so the single `cleanup:` label below can unwind
	// whichever of them are live regardless of which branch/save call failed.
	char *prefix, *fn_l2b = 0, *fn_bwt = 0, *fn_meth_bwt = 0, *fn_fp = 0, *side = 0;
	l2b_t *l2b = 0;
	mb_bwt_t *bwt = 0;

	while ((c = ketopt(&o, argc, argv, 1, "ls:u:b:t:", long_opts)) >= 0) {
		if (c == 't') {
			n_thread = atoi(o.arg);
#ifdef LIBSAIS_OPENMP
			if (n_thread <= 0) n_thread = omp_get_max_threads(); // 0 or less: all cores, as for genbwt
#endif
		}
		else if (c == 'l') low_mem = 1;
		else if (c == 'b') block_size = kom_parse_num(o.arg, 0);
		else if (c == 'u') {
			int truncated = 0;
			n_sa_bits = parse_sa_bits(o.arg, sa_bits, 8, &truncated);
			if (n_sa_bits <= 0) {
				fprintf(stderr, "ERROR: -u expects a comma-separated list of non-negative integers (e.g. -u 3,4), got \"%s\"\n", o.arg);
				return 1;
			}
			if (truncated)
				fprintf(stderr, "WARNING: -u accepts at most 8 SA densities; extra values in \"%s\" were ignored\n", o.arg);
		}
		else if (c == 's') seed = atol(o.arg);
		else if (c == 901) return usage_index(stdout, seed, sa_bits[0], n_thread);
		else if (c == 902) is_meth = 1;
	}
	if (n_thread < 1) n_thread = 1;
	if (n_sa_bits == 0) n_sa_bits = 1; // -u absent: keep the default already in sa_bits[0]
	qsort(sa_bits, n_sa_bits, sizeof(int), cmp_int); // ascending: sa_bits[0] is densest (smallest sa_bit) -> bundled in .mbw
	if (n_sa_bits > 1 && is_meth) {
		fprintf(stderr, "ERROR: multi-density -u (comma list) is not supported together with --meth\n");
		return 1;
	}
	if (low_mem && n_sa_bits > 1) {
		fprintf(stderr, "ERROR: multi-density -u (comma list) is not supported together with -l\n");
		return 1;
	}
	if (argc - o.ind == 0) return usage_index(stderr, seed, sa_bits[0], n_thread);

	prefix = o.ind + 1 < argc? argv[o.ind+1] : argv[o.ind];
	fn_l2b = kom_calloc(char, strlen(prefix) + 10);
	strcat(strcpy(fn_l2b, prefix), ".l2b");
	fn_bwt = kom_calloc(char, strlen(prefix) + 10);
	strcat(strcpy(fn_bwt, prefix), ".mbw");
	fn_fp = kom_calloc(char, strlen(prefix) + 10);
	strcat(strcpy(fn_fp, prefix), ".mbw.fp");
	if (is_meth) {
		fn_meth_bwt = kom_calloc(char, strlen(prefix) + 10);
		strcat(strcpy(fn_meth_bwt, prefix), ".meth.mbw");
	}

	l2b = l2b_import(argv[o.ind], seed);
	kom_assert(l2b, "failed to read the genome FASTA.");
	if (!mb_check_idx_len(l2b, is_meth)) {
		l2b_destroy(l2b);
		free(fn_meth_bwt); free(fn_bwt); free(fn_l2b);
		return 1;
	}
	if (low_mem) {
#ifdef USE_GPL
		if (mb_prepare_outputs(prefix, is_meth, 1, 0, 0) != 0) { rc = 1; goto cleanup; }
		if (l2b_save_pac(fn_l2b, l2b, 1) != 0) { rc = 1; goto cleanup; } // writer already reported the error
		if (mb_fp_clear(fn_fp) != 0) { rc = 1; goto cleanup; }
		mb_bwtgen(fn_l2b, fn_bwt, block_size);
		if (l2b_save(fn_l2b, l2b) != 0) { rc = 1; goto cleanup; }
		bwt = mb_bwt_load_raw(fn_bwt);
		mb_bwt_gen_sa(bwt, sa_bits[0]);
		if (mb_bwt_save(fn_bwt, bwt) != 0) { rc = 1; goto cleanup; } // writer already reported the error
		mb_bwt_destroy(bwt); bwt = 0;
		// -l always rebuilds the .mbw, so pair it with a matching fingerprint
		// (l2b->pac is not mutated by the save_pac* calls, so hashing it here is the ref identity).
		if (mb_fp_write(fn_fp, l2b->tot_len, mb_fp_hash_pac(l2b)) != 0) { rc = 1; goto cleanup; }
		if (is_meth) {
			if (l2b_save_pac_meth(fn_l2b, l2b, 1) != 0) { rc = 1; goto cleanup; }
			mb_bwtgen(fn_l2b, fn_meth_bwt, block_size);
			if (l2b_save(fn_l2b, l2b) != 0) { rc = 1; goto cleanup; } // restore the real .l2b; the meth pac above overwrote it (cf. the regular pass)
			bwt = mb_bwt_load_raw(fn_meth_bwt);
			mb_bwt_gen_sa(bwt, sa_bits[0]);
			if (mb_bwt_save(fn_meth_bwt, bwt) != 0) { rc = 1; goto cleanup; }
			mb_bwt_destroy(bwt); bwt = 0;
		}
#else
		if (kom_verbose >= 1) fprintf(stderr, "ERROR: option -l not compiled as it depends on GPL'd code\n");
		abort();
#endif
	} else {
		int reused, have_mbw, i;
		uint32_t bundled_sa_bit = (uint32_t)-1; // valid only when reused is true
		uint64_t cur_hash;
		cur_hash = mb_fp_hash_pac(l2b); // l2b is resident; one cheap pass over pac
		// NB: .l2b is written last (end of this branch), not here, so a run that stops
		// before it saves the .mbw leaves the old .l2b beside the old .mbw rather than a
		// new .l2b paired with a stale BWT (which map would silently mis-coordinate).
		// If a write fails after that, the cleanup below empties the new .mbw. A run that
		// is killed or crashes in between can still leave it beside the old .l2b.
		// incremental: reuse an existing .mbw ONLY if its fingerprint sidecar proves it
		// was built from the reference we just encoded. A missing/corrupt/mismatched .fp
		// forces a full rebuild -- reusing an unverifiable .mbw is exactly the bug this
		// guards against (a new .l2b silently paired with a stale BWT).
		have_mbw = (access(fn_bwt, R_OK) == 0);
		reused = have_mbw && mb_fp_matches(fn_fp, l2b->tot_len, cur_hash);
		if (have_mbw && !reused)
			fprintf(stderr, "WARNING: \"%s\" exists but its fingerprint is missing, unreadable, or "
				"doesn't match the current reference; rebuilding the BWT from scratch\n", fn_bwt);
		if (reused) peek_bundled_sa_bit(fn_bwt, &bundled_sa_bit); // best-effort; a failure here just disables the dedup below
		bwt = reused? mb_bwt_load_nosa(fn_bwt) : NULL;
		if (bwt == NULL) {
			if (reused)
				fprintf(stderr, "WARNING: \"%s\" is incomplete or unreadable; rebuilding the BWT from scratch "
					"and removing existing .sa.u<N> files\n", fn_bwt);
			reused = 0;
			// Any pre-existing .sa.u<N> sidecars were sampled from the BWT that is replaced here
			// and must not survive beside the new one, or mb_bwt_load_sa would attach them with
			// wrong SA coordinates. This goes for every rebuild, even if there is no .mbw: a
			// deleted .mbw or a partially-copied index dir can leave sidecars behind.
			if (mb_prepare_outputs(prefix, is_meth, 1, n_sa_bits - 1, sa_bits + 1) != 0) { rc = 1; goto cleanup; }
			bwt = mb_bwt_libsais(l2b, sa_bits[0], 1, 0, n_thread);
		} else {
			int new_bits[8], n_new = 0;
			for (i = 0; i < n_sa_bits; ++i)
				if ((uint32_t)sa_bits[i] != bundled_sa_bit) new_bits[n_new++] = sa_bits[i];
			if (mb_prepare_outputs(prefix, is_meth, 0, n_new, new_bits) != 0) { rc = 1; goto cleanup; }
		}
		if (!reused) { // fresh build: densest requested density is bundled into the .mbw
			// mb_bwt_libsais() already returned bwt with its SA sampled at sa_bits[0]
			// (bwt->sa/sa_bit/n_sa are set there), so no mb_bwt_gen_sa is needed here --
			// regenerating it would repeat a full large-index pass and allocation.
			if (mb_fp_clear(fn_fp) != 0) { rc = 1; goto cleanup; }
			if (mb_bwt_save(fn_bwt, bwt) != 0) { rc = 1; goto cleanup; }
			new_bwt = 1;
			if (mb_fp_write(fn_fp, l2b->tot_len, cur_hash) != 0) { rc = 1; goto cleanup; } // record identity; must follow the .mbw save
		}
		// on an incremental run the .mbw's bundled density is fixed and left untouched, so every
		// requested density becomes a sidecar; on a fresh build only sa_bits[1..] do (sa_bits[0] is bundled above)
		side = kom_calloc(char, strlen(prefix) + 32);
		for (i = reused? 0 : 1; i < n_sa_bits; ++i) {
			if (reused && (uint32_t)sa_bits[i] == bundled_sa_bit) continue; // redundant: already bundled in .mbw
			sprintf(side, "%s.sa.u%d", prefix, sa_bits[i]);
			mb_bwt_gen_sa(bwt, sa_bits[i]);
			if (mb_bwt_save_sa(side, bwt) != 0) { rc = 1; goto cleanup; }
		}
		free(side); side = 0;
		mb_bwt_destroy(bwt); bwt = 0;
		if (is_meth) {
			bwt = mb_bwt_libsais(l2b, sa_bits[0], 1, 1, n_thread);
			if (mb_bwt_save(fn_meth_bwt, bwt) != 0) { rc = 1; goto cleanup; }
			new_meth_bwt = 1;
			mb_bwt_destroy(bwt); bwt = 0;
		}
		// Publish the reference layer only now that the .mbw/sidecars/meth writes
		// have all succeeded (see the note where cur_hash is computed).
		if (l2b_save(fn_l2b, l2b) != 0) { rc = 1; goto cleanup; }
	}
cleanup:
	// The old .l2b is still there if a write failed before this run opened .l2b, and map would
	// load it with the new BWT. A run that is killed or crashes does not get here. With -l, an
	// old .l2b can't be left beside a new BWT, because .l2b is overwritten first.
	if (rc != 0 && new_bwt) mb_empty_file(fn_bwt);
	if (rc != 0 && new_meth_bwt) mb_empty_file(fn_meth_bwt);
	if (bwt) mb_bwt_destroy(bwt);
	free(side);
	if (l2b) l2b_destroy(l2b);
	free(fn_meth_bwt); free(fn_bwt); free(fn_fp); free(fn_l2b);
	return rc;
}
