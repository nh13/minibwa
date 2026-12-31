// Format hits past 2^31 directly, as a real index that long is too big for a test.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mbpriv.h"
#include "l2bit.h"
#include "bseq.h"
#include "kommon.h"

#define RLEN 10
#define BIG  3000000000LL // 0-based; %d would print -1294967295

static int n_fail = 0;

static mb_hit_t gen_hit(int id, int parent, int64_t ts, int rev, int sam_pri)
{
	mb_hit_t h;
	memset(&h, 0, sizeof(h));
	h.id = id, h.parent = parent;
	h.ts = ts, h.te = ts + RLEN, h.qs = 0, h.qe = RLEN;
	h.mlen = h.blen = RLEN, h.mapq = 60;
	h.rev = rev, h.sam_pri = sam_pri;
	h.p = (mb_extra_t*)calloc(1, sizeof(mb_extra_t) + sizeof(uint32_t));
	h.p->n_cigar = 1, h.p->cigar[0] = RLEN << 4;
	h.p->dp_score = h.p->dp_max = h.p->dp_max0 = 20;
	return h;
}

static void get_field(const char *s, int k, char *buf, size_t max) // k-th (1-based) TAB-delimited field
{
	size_t l;
	while (--k > 0 && (s = strchr(s, '\t')) != 0) ++s;
	l = s? strcspn(s, "\t\n") : 0;
	if (l >= max) l = max - 1;
	if (l) memcpy(buf, s, l);
	buf[l] = 0;
}

static void expect(const char *name, const char *sam, int k, const char *exp)
{
	char buf[64];
	get_field(sam, k, buf, sizeof(buf));
	if (strcmp(buf, exp) != 0)
		printf("FAIL %s: field %d is '%s', expected '%s'\n", name, k, buf, exp), ++n_fail;
}

static void expect_tag(const char *name, const char *sam, const char *exp)
{
	if (strstr(sam, exp) == 0)
		printf("FAIL %s: no '%s' in: %s", name, exp, sam), ++n_fail;
}

int main(void)
{
	l2b_ctg_t ctg[2] = { { (char*)"big", 0, 6000000000ULL, 0 }, { (char*)"other", 0, 6000000000ULL, 6000000000ULL } };
	l2b_t l2b;
	mb_opt_t opt;
	mb_bseq1_t t;
	kstring_t s = {0,0,0};
	mb_hit_t a[3], b[1], *hit[2];
	int32_t i, n_hit[2];

	memset(&l2b, 0, sizeof(l2b));
	l2b.n_ctg = l2b.m_ctg = 2, l2b.ctg = ctg, l2b.tot_len = ctg[0].len + ctg[1].len;
	memset(&t, 0, sizeof(t));
	t.name = (char*)"r", t.seq = (char*)"ACGTACGTAC", t.l_seq = RLEN;
	mb_opt_init(&opt);
	a[0] = gen_hit(0, 0, BIG, 0, 1);
	a[1] = gen_hit(1, 1, BIG + 1000, 1, 0); // a supplementary hit, for SA
	a[2] = gen_hit(2, 0, BIG + 2000, 1, 0); // a secondary hit, for XA
	b[0] = gen_hit(0, 0, BIG + 300, 1, 1);
	hit[0] = a, hit[1] = b;

#define FMT(_n0, _n1, _n_seg, _idx, _seg) do { \
		n_hit[0] = (_n0), n_hit[1] = (_n1), s.l = 0; \
		mb_format(0, &s, &l2b, &t, (_n_seg), n_hit, hit, (_idx), &opt, (_seg), (_n_seg) > 1? RLEN : 0); \
	} while (0)

	FMT(3, 0, 1, 0, 0);
	expect("single-end", s.s, 4, "3000000001");
	expect_tag("single-end", s.s, "\tSA:Z:big,3000001001,-,");
	expect_tag("single-end", s.s, "\tXA:Z:big,-3000002001,");

	FMT(1, 1, 2, 0, 0);
	expect("both mapped", s.s, 4, "3000000001");
	expect("both mapped", s.s, 7, "=");
	expect("both mapped", s.s, 8, "3000000301");
	expect("both mapped", s.s, 9, "310");
	FMT(1, 1, 2, 0, 1);
	expect("both mapped, read 2", s.s, 9, "-310");

	FMT(0, 1, 2, -1, 0); // placed at the mate
	expect("read unmapped", s.s, 4, "3000000301");
	expect("read unmapped", s.s, 8, "3000000301");
	FMT(1, 0, 2, 0, 0);
	expect("mate unmapped", s.s, 4, "3000000001");
	expect("mate unmapped", s.s, 8, "3000000001");
	a[1].tid = 1; // the mate is still placed at the primary, now on another contig
	FMT(2, 0, 2, 1, 0);
	expect("mate unmapped, supplementary", s.s, 3, "other");
	expect("mate unmapped, supplementary", s.s, 7, "big");
	expect("mate unmapped, supplementary", s.s, 8, "3000000001");
	a[1].tid = 0;

	b[0].ts = 100, b[0].te = 100 + RLEN; // TLEN doesn't fit in int32
	FMT(1, 1, 2, 0, 0);
	expect("far apart", s.s, 8, "101");
	expect("far apart", s.s, 9, "0");
	FMT(1, 1, 2, 0, 1);
	expect("far apart, read 2", s.s, 8, "3000000001");
	expect("far apart, read 2", s.s, 9, "0");

	a[0].ts = 100, a[0].te = 100 + RLEN; // the largest TLEN that fits in int32
	b[0].te = 100LL + INT32_MAX, b[0].ts = b[0].te - RLEN;
	FMT(1, 1, 2, 0, 0);
	expect("largest TLEN", s.s, 9, "2147483647");
	FMT(1, 1, 2, 0, 1);
	expect("largest TLEN, read 2", s.s, 9, "-2147483647");
	++b[0].ts, ++b[0].te;
	FMT(1, 1, 2, 0, 0);
	expect("one past the largest TLEN", s.s, 9, "0");
	FMT(1, 1, 2, 0, 1);
	expect("one past the largest TLEN, read 2", s.s, 9, "0");

	for (i = 0; i < 3; ++i) free(a[i].p);
	free(b[0].p);
	free(s.s);
	if (n_fail == 0) printf("ok   sam-pos\n");
	return n_fail != 0;
}
