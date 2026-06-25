/*
 * md5.h -- the MD5 message digest (RFC 1321), as static functions.
 *
 * Minibwa uses it to check the M5 tag of an @SQ line (the MD5 of a contig's
 * sequence, as the SAM spec defines it) against a loaded index.  It is not used
 * for anything that needs a secure hash.
 *
 * Origin: the public-domain MD5 written by Alexander Peslyak (Solar Designer)
 * in 2001,
 *   https://openwall.info/wiki/people/solar/software/public-domain-source-code/md5
 * whose notice reads:
 *
 *   This software was written by Alexander Peslyak in 2001.  No copyright is
 *   claimed, and the software is hereby placed in the public domain.
 *   In case this attempt to disclaim copyright and place the software in the
 *   public domain is deemed null and void, then the software is
 *   Copyright (c) 2001 Alexander Peslyak and it is hereby released to the
 *   general public under the following terms:
 *
 *   Redistribution and use in source and binary forms, with or without
 *   modification, are permitted.
 *
 *   There's ABSOLUTELY NO WARRANTY, express or implied.
 *
 * Changes from the original: the functions are static and prefixed mb_md5_,
 * the state uses uint32_t, input words are always assembled byte by byte (the
 * unaligned-load shortcut is dropped), and mb_md5_hex() is added.
 */
#ifndef MINIBWA_MD5_H
#define MINIBWA_MD5_H

#include <stdint.h>
#include <stddef.h>
#include <string.h>

typedef struct {
	uint32_t lo, hi;
	uint32_t a, b, c, d;
	uint8_t buffer[64];
	uint32_t block[16];
} mb_md5_t;

#define MB_MD5_F(x, y, z)  ((z) ^ ((x) & ((y) ^ (z))))
#define MB_MD5_G(x, y, z)  ((y) ^ ((z) & ((x) ^ (y))))
#define MB_MD5_H(x, y, z)  (((x) ^ (y)) ^ (z))
#define MB_MD5_H2(x, y, z) ((x) ^ ((y) ^ (z)))
#define MB_MD5_I(x, y, z)  ((y) ^ ((x) | ~(z)))

#define MB_MD5_STEP(f, a, b, c, d, x, t, s) \
	(a) += f((b), (c), (d)) + (x) + (t); \
	(a) = ((a) << (s)) | ((a) >> (32 - (s))); \
	(a) += (b);

#define MB_MD5_SET(n) \
	(ctx->block[(n)] = (uint32_t)ptr[(n) * 4] | \
		((uint32_t)ptr[(n) * 4 + 1] << 8) | \
		((uint32_t)ptr[(n) * 4 + 2] << 16) | \
		((uint32_t)ptr[(n) * 4 + 3] << 24))
#define MB_MD5_GET(n) (ctx->block[(n)])

/* Process one or more 64-byte blocks; size must be a positive multiple of 64.
 * Does not update the bit counters. */
static const uint8_t *mb_md5_body(mb_md5_t *ctx, const uint8_t *ptr, size_t size)
{
	uint32_t a = ctx->a, b = ctx->b, c = ctx->c, d = ctx->d;
	uint32_t sa, sb, sc, sd;
	do {
		sa = a, sb = b, sc = c, sd = d;
		/* Round 1 */
		MB_MD5_STEP(MB_MD5_F, a, b, c, d, MB_MD5_SET(0), 0xd76aa478, 7)
		MB_MD5_STEP(MB_MD5_F, d, a, b, c, MB_MD5_SET(1), 0xe8c7b756, 12)
		MB_MD5_STEP(MB_MD5_F, c, d, a, b, MB_MD5_SET(2), 0x242070db, 17)
		MB_MD5_STEP(MB_MD5_F, b, c, d, a, MB_MD5_SET(3), 0xc1bdceee, 22)
		MB_MD5_STEP(MB_MD5_F, a, b, c, d, MB_MD5_SET(4), 0xf57c0faf, 7)
		MB_MD5_STEP(MB_MD5_F, d, a, b, c, MB_MD5_SET(5), 0x4787c62a, 12)
		MB_MD5_STEP(MB_MD5_F, c, d, a, b, MB_MD5_SET(6), 0xa8304613, 17)
		MB_MD5_STEP(MB_MD5_F, b, c, d, a, MB_MD5_SET(7), 0xfd469501, 22)
		MB_MD5_STEP(MB_MD5_F, a, b, c, d, MB_MD5_SET(8), 0x698098d8, 7)
		MB_MD5_STEP(MB_MD5_F, d, a, b, c, MB_MD5_SET(9), 0x8b44f7af, 12)
		MB_MD5_STEP(MB_MD5_F, c, d, a, b, MB_MD5_SET(10), 0xffff5bb1, 17)
		MB_MD5_STEP(MB_MD5_F, b, c, d, a, MB_MD5_SET(11), 0x895cd7be, 22)
		MB_MD5_STEP(MB_MD5_F, a, b, c, d, MB_MD5_SET(12), 0x6b901122, 7)
		MB_MD5_STEP(MB_MD5_F, d, a, b, c, MB_MD5_SET(13), 0xfd987193, 12)
		MB_MD5_STEP(MB_MD5_F, c, d, a, b, MB_MD5_SET(14), 0xa679438e, 17)
		MB_MD5_STEP(MB_MD5_F, b, c, d, a, MB_MD5_SET(15), 0x49b40821, 22)
		/* Round 2 */
		MB_MD5_STEP(MB_MD5_G, a, b, c, d, MB_MD5_GET(1), 0xf61e2562, 5)
		MB_MD5_STEP(MB_MD5_G, d, a, b, c, MB_MD5_GET(6), 0xc040b340, 9)
		MB_MD5_STEP(MB_MD5_G, c, d, a, b, MB_MD5_GET(11), 0x265e5a51, 14)
		MB_MD5_STEP(MB_MD5_G, b, c, d, a, MB_MD5_GET(0), 0xe9b6c7aa, 20)
		MB_MD5_STEP(MB_MD5_G, a, b, c, d, MB_MD5_GET(5), 0xd62f105d, 5)
		MB_MD5_STEP(MB_MD5_G, d, a, b, c, MB_MD5_GET(10), 0x02441453, 9)
		MB_MD5_STEP(MB_MD5_G, c, d, a, b, MB_MD5_GET(15), 0xd8a1e681, 14)
		MB_MD5_STEP(MB_MD5_G, b, c, d, a, MB_MD5_GET(4), 0xe7d3fbc8, 20)
		MB_MD5_STEP(MB_MD5_G, a, b, c, d, MB_MD5_GET(9), 0x21e1cde6, 5)
		MB_MD5_STEP(MB_MD5_G, d, a, b, c, MB_MD5_GET(14), 0xc33707d6, 9)
		MB_MD5_STEP(MB_MD5_G, c, d, a, b, MB_MD5_GET(3), 0xf4d50d87, 14)
		MB_MD5_STEP(MB_MD5_G, b, c, d, a, MB_MD5_GET(8), 0x455a14ed, 20)
		MB_MD5_STEP(MB_MD5_G, a, b, c, d, MB_MD5_GET(13), 0xa9e3e905, 5)
		MB_MD5_STEP(MB_MD5_G, d, a, b, c, MB_MD5_GET(2), 0xfcefa3f8, 9)
		MB_MD5_STEP(MB_MD5_G, c, d, a, b, MB_MD5_GET(7), 0x676f02d9, 14)
		MB_MD5_STEP(MB_MD5_G, b, c, d, a, MB_MD5_GET(12), 0x8d2a4c8a, 20)
		/* Round 3 */
		MB_MD5_STEP(MB_MD5_H, a, b, c, d, MB_MD5_GET(5), 0xfffa3942, 4)
		MB_MD5_STEP(MB_MD5_H2, d, a, b, c, MB_MD5_GET(8), 0x8771f681, 11)
		MB_MD5_STEP(MB_MD5_H, c, d, a, b, MB_MD5_GET(11), 0x6d9d6122, 16)
		MB_MD5_STEP(MB_MD5_H2, b, c, d, a, MB_MD5_GET(14), 0xfde5380c, 23)
		MB_MD5_STEP(MB_MD5_H, a, b, c, d, MB_MD5_GET(1), 0xa4beea44, 4)
		MB_MD5_STEP(MB_MD5_H2, d, a, b, c, MB_MD5_GET(4), 0x4bdecfa9, 11)
		MB_MD5_STEP(MB_MD5_H, c, d, a, b, MB_MD5_GET(7), 0xf6bb4b60, 16)
		MB_MD5_STEP(MB_MD5_H2, b, c, d, a, MB_MD5_GET(10), 0xbebfbc70, 23)
		MB_MD5_STEP(MB_MD5_H, a, b, c, d, MB_MD5_GET(13), 0x289b7ec6, 4)
		MB_MD5_STEP(MB_MD5_H2, d, a, b, c, MB_MD5_GET(0), 0xeaa127fa, 11)
		MB_MD5_STEP(MB_MD5_H, c, d, a, b, MB_MD5_GET(3), 0xd4ef3085, 16)
		MB_MD5_STEP(MB_MD5_H2, b, c, d, a, MB_MD5_GET(6), 0x04881d05, 23)
		MB_MD5_STEP(MB_MD5_H, a, b, c, d, MB_MD5_GET(9), 0xd9d4d039, 4)
		MB_MD5_STEP(MB_MD5_H2, d, a, b, c, MB_MD5_GET(12), 0xe6db99e5, 11)
		MB_MD5_STEP(MB_MD5_H, c, d, a, b, MB_MD5_GET(15), 0x1fa27cf8, 16)
		MB_MD5_STEP(MB_MD5_H2, b, c, d, a, MB_MD5_GET(2), 0xc4ac5665, 23)
		/* Round 4 */
		MB_MD5_STEP(MB_MD5_I, a, b, c, d, MB_MD5_GET(0), 0xf4292244, 6)
		MB_MD5_STEP(MB_MD5_I, d, a, b, c, MB_MD5_GET(7), 0x432aff97, 10)
		MB_MD5_STEP(MB_MD5_I, c, d, a, b, MB_MD5_GET(14), 0xab9423a7, 15)
		MB_MD5_STEP(MB_MD5_I, b, c, d, a, MB_MD5_GET(5), 0xfc93a039, 21)
		MB_MD5_STEP(MB_MD5_I, a, b, c, d, MB_MD5_GET(12), 0x655b59c3, 6)
		MB_MD5_STEP(MB_MD5_I, d, a, b, c, MB_MD5_GET(3), 0x8f0ccc92, 10)
		MB_MD5_STEP(MB_MD5_I, c, d, a, b, MB_MD5_GET(10), 0xffeff47d, 15)
		MB_MD5_STEP(MB_MD5_I, b, c, d, a, MB_MD5_GET(1), 0x85845dd1, 21)
		MB_MD5_STEP(MB_MD5_I, a, b, c, d, MB_MD5_GET(8), 0x6fa87e4f, 6)
		MB_MD5_STEP(MB_MD5_I, d, a, b, c, MB_MD5_GET(15), 0xfe2ce6e0, 10)
		MB_MD5_STEP(MB_MD5_I, c, d, a, b, MB_MD5_GET(6), 0xa3014314, 15)
		MB_MD5_STEP(MB_MD5_I, b, c, d, a, MB_MD5_GET(13), 0x4e0811a1, 21)
		MB_MD5_STEP(MB_MD5_I, a, b, c, d, MB_MD5_GET(4), 0xf7537e82, 6)
		MB_MD5_STEP(MB_MD5_I, d, a, b, c, MB_MD5_GET(11), 0xbd3af235, 10)
		MB_MD5_STEP(MB_MD5_I, c, d, a, b, MB_MD5_GET(2), 0x2ad7d2bb, 15)
		MB_MD5_STEP(MB_MD5_I, b, c, d, a, MB_MD5_GET(9), 0xeb86d391, 21)
		a += sa, b += sb, c += sc, d += sd;
		ptr += 64;
	} while (size -= 64);
	ctx->a = a, ctx->b = b, ctx->c = c, ctx->d = d;
	return ptr;
}

static void mb_md5_init(mb_md5_t *ctx)
{
	ctx->a = 0x67452301;
	ctx->b = 0xefcdab89;
	ctx->c = 0x98badcfe;
	ctx->d = 0x10325476;
	ctx->lo = ctx->hi = 0;
}

static void mb_md5_update(mb_md5_t *ctx, const void *data, size_t size)
{
	const uint8_t *p = (const uint8_t*)data;
	uint32_t saved_lo = ctx->lo;
	size_t used, avail;
	if ((ctx->lo = (saved_lo + (uint32_t)size) & 0x1fffffff) < saved_lo)
		ctx->hi++;
	ctx->hi += (uint32_t)((uint64_t)size >> 29);
	used = saved_lo & 0x3f;
	if (used) {
		avail = 64 - used;
		if (size < avail) {
			memcpy(&ctx->buffer[used], p, size);
			return;
		}
		memcpy(&ctx->buffer[used], p, avail);
		p += avail, size -= avail;
		mb_md5_body(ctx, ctx->buffer, 64);
	}
	if (size >= 64) {
		p = mb_md5_body(ctx, p, size & ~(size_t)0x3f);
		size &= 0x3f;
	}
	memcpy(ctx->buffer, p, size);
}

static void mb_md5_final(mb_md5_t *ctx, uint8_t digest[16])
{
	size_t used = ctx->lo & 0x3f, avail;
	int i;
	ctx->buffer[used++] = 0x80;
	avail = 64 - used;
	if (avail < 8) {
		memset(&ctx->buffer[used], 0, avail);
		mb_md5_body(ctx, ctx->buffer, 64);
		used = 0, avail = 64;
	}
	memset(&ctx->buffer[used], 0, avail - 8);
	ctx->lo <<= 3;
	for (i = 0; i < 4; ++i) {
		ctx->buffer[56 + i] = (uint8_t)(ctx->lo >> (8 * i));
		ctx->buffer[60 + i] = (uint8_t)(ctx->hi >> (8 * i));
	}
	mb_md5_body(ctx, ctx->buffer, 64);
	for (i = 0; i < 4; ++i) {
		digest[i]      = (uint8_t)(ctx->a >> (8 * i));
		digest[4 + i]  = (uint8_t)(ctx->b >> (8 * i));
		digest[8 + i]  = (uint8_t)(ctx->c >> (8 * i));
		digest[12 + i] = (uint8_t)(ctx->d >> (8 * i));
	}
	memset(ctx, 0, sizeof(*ctx));
}

/* Write the 32 lowercase hex digits of a digest, and a NUL, to hex[33]. */
static void mb_md5_hex(const uint8_t digest[16], char hex[33])
{
	int i;
	for (i = 0; i < 16; ++i) {
		hex[i * 2]     = "0123456789abcdef"[digest[i] >> 4];
		hex[i * 2 + 1] = "0123456789abcdef"[digest[i] & 0xf];
	}
	hex[32] = '\0';
}

#undef MB_MD5_F
#undef MB_MD5_G
#undef MB_MD5_H
#undef MB_MD5_H2
#undef MB_MD5_I
#undef MB_MD5_STEP
#undef MB_MD5_SET
#undef MB_MD5_GET

#endif
