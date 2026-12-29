#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include "l2bit.h"
#include "kommon.h"
#ifdef MB_HAVE_B2
#include "bntseq.h"
#endif

#define BUCKET (1LL << 20)
static const int64_t lengths[] = { BUCKET + 13, 37, BUCKET + 41 };
static const int64_t holes[][2] = {
    {20, 25}, {30, 35}, {BUCKET - 2, BUCKET + 3},
    {BUCKET + 17, BUCKET + 20}, {2 * BUCKET + 2, 2 * BUCKET + 10}
};
enum { N_HOLES = sizeof(holes) / sizeof(holes[0]) };
static const char *label;

static void require(int ok, const char *message)
{
    if (!ok) {
        fprintf(stderr, "FAIL %s: %s\n", label, message);
        exit(1);
    }
}

static uint8_t base_at(int64_t pos)
{
    int i;
    for (i = 0; i < N_HOLES; ++i)
        if (holes[i][0] <= pos && pos < holes[i][1]) return 4;
    {
        uint64_t state = pos;
        return kom_splitmix64(&state) & 3;
    }
}

static void write_reference(const char *path)
{
    int tid;
    int64_t off = 0, i;
    FILE *fp = fopen(path, "w");
    require(fp != 0, "open generated FASTA");
    for (tid = 0; tid < 3; ++tid) {
        require(fprintf(fp, ">ctg%d comment%d\n", tid, tid) > 0, "write FASTA header");
        for (i = 0; i < lengths[tid]; ++i) {
            require(fputc("ACGTN"[base_at(off + i)], fp) != EOF, "write FASTA base");
            if ((i + 1) % 80 == 0) require(fputc('\n', fp) != EOF, "write FASTA newline");
        }
        require(fputc('\n', fp) != EOF, "finish FASTA contig");
        off += lengths[tid];
    }
    require(fclose(fp) == 0, "close generated FASTA");
}

static void check_window(const l2b_t *l2b, int tid, int64_t st, int64_t en)
{
    uint8_t seq[257];
    int64_t off = l2b->ctg[tid].off, cst, cid, aid, i;
    int32_t n_ambi;
    int rev, copy, expected = 0;
    l2b_meth_t mt;
    require(en > st && en - st <= 256, "valid test window");
    memset(seq, 0xff, sizeof(seq));
    require(l2b_getseq(l2b, tid, st, en, seq) == en - st, "sequence length");
    for (i = st; i < en; ++i)
        require(seq[i - st] == base_at(off + i), "decoded bases and ambiguity mask");
    require(seq[en - st] == 0xff, "sequence write boundary");
    cid = l2b_intv2cid(l2b, off + st, off + en, &cst, &rev);
    require(cid == tid && cst == st && rev == 0, "forward contig lookup");
    cid = l2b_intv2cid(l2b, 2 * l2b->tot_len - off - en,
                     2 * l2b->tot_len - off - st, &cst, &rev);
    require(cid == tid && cst == st && rev == 1, "reverse contig lookup");
    for (copy = 0; copy < 4; ++copy) {
        uint64_t pos = (uint64_t)copy * l2b->tot_len;
        pos += copy < 2? off + st : l2b->tot_len - off - en;
        cid = l2b_intv2cid_meth(l2b, pos, pos + en - st, &mt, &cst, &rev);
        require(cid == tid && cst == st && rev == (copy >= 2), "methylation contig lookup");
        require(mt == ((copy == 0 || copy == 3)? L2B_METH_C2T : L2B_METH_G2A), "methylation copy");
    }
    for (i = 0; i < N_HOLES; ++i)
        if (holes[i][0] < off + en && holes[i][1] > off + st) ++expected;
    aid = l2b_getambi(l2b, tid, st, en, &n_ambi);
    require(n_ambi == expected, "overlapping ambiguity count");
    require(expected? aid >= 0 : aid == -1, "ambiguity interval presence");
    for (i = 0; i < n_ambi; ++i)
        require(l2b->ambi[aid + i].st < (uint64_t)(off + en) &&
                l2b->ambi[aid + i].en > (uint64_t)(off + st), "ambiguity overlap");
}

static void check_reference(l2b_t *l2b, const char *constructor)
{
    int tid, k, phase, len;
    int64_t off = 0, cst;
    int rev;
    uint64_t rng = 71;
    label = constructor;
    require(l2b != 0, "constructor returned a reference");
#ifndef L2B_TEST_DECODE_ONLY
    require(l2b->bkt_ctg != 0 && l2b->bkt_ambi != 0, "lookup buckets initialized");
#endif
    require(l2b->n_ctg == 3 && l2b->n_ambi == N_HOLES, "contig and ambiguity counts");
    for (tid = 0; tid < 3; ++tid) {
        char name[32];
        snprintf(name, sizeof(name), "ctg%d", tid);
        require(strcmp(l2b->ctg[tid].name, name) == 0, "contig name");
        require(l2b->ctg[tid].off == (uint64_t)off && l2b->ctg[tid].len == (uint64_t)lengths[tid], "contig coordinates");
        for (k = 0; k < 600; ++k) {
            int64_t st, en;
            rng = rng * 6364136223846793005ULL + 1;
            st = rng % lengths[tid];
            en = st + 1 + (rng >> 32) % 256;
            if (en > lengths[tid]) en = lengths[tid];
            check_window(l2b, tid, st, en);
        }
        for (phase = 0; phase < 4; ++phase)
            for (len = 1; len <= 8; ++len)
                check_window(l2b, tid, 16 + phase, 16 + phase + len);
        check_window(l2b, tid, 0, lengths[tid] < 32? lengths[tid] : 32);
        check_window(l2b, tid, lengths[tid] - 32, lengths[tid]);
        off += lengths[tid];
    }
    check_window(l2b, 0, BUCKET - 16, BUCKET + 13);
    check_window(l2b, 0, BUCKET, BUCKET + 1);
    check_window(l2b, 0, BUCKET + 1, BUCKET + 2);
    check_window(l2b, 0, 16, 40);
    check_window(l2b, 2, BUCKET - 61, BUCKET - 21);
    require(l2b_intv2cid(l2b, lengths[0] - 1, lengths[0] + 1, &cst, &rev) == -1, "reject cross-contig interval");
    printf("PASS %s: 1907 reference windows, contig/ambiguity lookups and boundaries\n", constructor);
}

#ifdef MB_HAVE_B2
static l2b_t *reconstruct(const l2b_t *source)
{
    bntseq_t bns;
    bntann1_t anns[3];
    bntamb1_t ambs[N_HOLES];
    uint8_t *pac;
    int64_t i;
    l2b_t *result;
    memset(&bns, 0, sizeof(bns));
    memset(anns, 0, sizeof(anns));
    memset(ambs, 0, sizeof(ambs));
    bns.l_pac = source->tot_len;
    bns.n_seqs = 3;
    bns.anns = anns;
    bns.n_holes = N_HOLES;
    bns.ambs = ambs;
    for (i = 0; i < 3; ++i) {
        anns[i].name = source->ctg[i].name;
        anns[i].anno = source->ctg[i].comm;
        anns[i].offset = source->ctg[i].off;
        anns[i].len = source->ctg[i].len;
    }
    for (i = 0; i < N_HOLES; ++i) {
        ambs[i].offset = holes[i][0];
        ambs[i].len = holes[i][1] - holes[i][0];
        ambs[i].amb = 'N';
    }
    pac = calloc((source->tot_len + 3) / 4, 1);
    require(pac != 0, "allocate bwa packed reference");
    for (i = 0; i < (int64_t)source->tot_len; ++i)
        pac[i >> 2] |= (base_at(i) & 3) << ((~i & 3) * 2);
    result = l2b_from_bns(&bns, pac, source->tot_len);
    free(pac);
    return result;
}
#endif

static void check_wire_format(const char *path)
{
    /* Stock L2B v1 writes native-endian uint64 fields, then packed bases and strings.
     * This independent one-contig fixture deliberately does not use L2B_MAGIC. */
    const uint64_t fields[] = {1, 4, 0, 0, 2, 1, 1, 4, 0xe4};
    uint8_t expected[83] = {'L', '2', 'B', 1}, actual[83], seq[4];
    const uint8_t bases[] = {0, 1, 2, 3};
    uint64_t pac = 0xe4;
    char name[] = "x", comment[] = "";
    l2b_ctg_t ctg = {0};
    l2b_t tiny = {0}, *loaded;
    FILE *fp;
    int mode;
    label = "stock-format compatibility";
    memcpy(expected + 8, fields, sizeof(fields));
    expected[80] = 'x';
    fp = fopen(path, "wb");
    require(fp != 0, "open independent fixture");
    require(fwrite(expected, 1, sizeof(expected), fp) == sizeof(expected), "write independent fixture");
    require(fclose(fp) == 0, "close independent fixture");
    for (mode = 0; mode < 3; ++mode) {
        loaded = mode == 0? l2b_load(path) : l2b_load_mmap(path, mode == 2);
        require(loaded != 0, "load independent stock-format fixture");
        require(loaded->n_ctg == 1 && loaded->tot_len == 4 && loaded->n_ambi == 0 && loaded->n_mask == 0, "stock-format metadata");
        require(strcmp(loaded->ctg[0].name, "x") == 0 && loaded->ctg[0].comm == 0, "stock-format strings");
        require(l2b_getseq(loaded, 0, 0, 4, seq) == 4 && memcmp(seq, bases, 4) == 0, "stock-format sequence");
        l2b_destroy(loaded);
    }
    ctg.name = name;
    ctg.len = tiny.tot_len = 4;
    tiny.n_ctg = tiny.m_ctg = tiny.n_pac = tiny.m_pac = 1;
    tiny.ctg = &ctg;
    tiny.pac = &pac;
    tiny.cat_name = name;
    tiny.cat_comm = comment;
    require(l2b_save(path, &tiny) == 0, "save independent public reference");
    fp = fopen(path, "rb");
    require(fp != 0, "open serialized reference");
    require(fread(actual, 1, sizeof(actual), fp) == sizeof(actual), "serialized reference size");
    require(memcmp(actual, expected, sizeof(expected)) == 0, "exact stock-format bytes");
    require(fgetc(fp) == EOF && !ferror(fp), "serialized reference EOF");
    require(fclose(fp) == 0, "close serialized reference");
    puts("PASS independent stock-format fixture: heap/mmap/preload/save (83 bytes)");
}

int main(int argc, char **argv)
{
    l2b_t *imported, *loaded;
    label = "setup";
    require(argc == 3, "expected FASTA and l2b output paths");
    check_wire_format(argv[2]);
    write_reference(argv[1]);
    imported = l2b_import(argv[1], 11);
    check_reference(imported, "import");
    require(l2b_save(argv[2], imported) == 0, "save reference");
    loaded = l2b_load(argv[2]);
    check_reference(loaded, "load");
    l2b_destroy(loaded);
    loaded = l2b_load_mmap(argv[2], 0);
    check_reference(loaded, "mmap");
    l2b_destroy(loaded);
    loaded = l2b_load_mmap(argv[2], 1);
    check_reference(loaded, "mmap preload");
    l2b_destroy(loaded);
#ifdef MB_HAVE_B2
    loaded = reconstruct(imported);
    check_reference(loaded, "bns reconstruction");
    l2b_destroy(loaded);
#endif
    l2b_destroy(imported);
    return 0;
}
