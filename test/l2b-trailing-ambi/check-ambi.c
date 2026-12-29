#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include "l2bit.h"

typedef struct {
    const char *name;
    int n_ctg;
    const char *seq[4];
} fixture_t;

static const fixture_t fixtures[] = {
    {"ordinary-control", 3, {"ACGT", "TGCA", "G"}},
    {"internal-control", 3, {"ACNNGT", "ARyGT", "TTnAAC"}},
    {"trailing", 1, {"ACGTACGTACGTACGTACGTACGTACGTNNNN"}},
    {"all-N", 1, {"NNNN"}},
    {"nonfinal", 2, {"ACNN", "GTAC"}},
    {"adjacent", 4, {"ACNN", "NNGT", "NN", "NNAC"}},
    {"mixed-IUPAC", 3, {"ACRYSWKMBDHVN", "TGnrysW", "NNACGT"}},
    {"terminal-masks", 4, {"ACgt", "nn", "NNnn", "Gg"}}
};
static const char *case_name, *constructor;

static void require(int ok, const char *message)
{
    if (!ok) {
        fprintf(stderr, "FAIL %s/%s: %s\n", case_name, constructor, message);
        exit(1);
    }
}

static uint8_t base_at(char c)
{
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

static int in_run(char c, int mask)
{
    return mask? c >= 'a' && c <= 'z' : base_at(c) == 4;
}

static void check_runs(const fixture_t *fixture, const l2b_intv_t *runs, uint64_t count, int mask)
{
    uint64_t off = 0, n = 0;
    int tid;
    require(count == 0 || runs != 0, "interval storage");
    for (tid = 0; tid < fixture->n_ctg; ++tid) {
        const char *seq = fixture->seq[tid];
        size_t i = 0, len = strlen(seq);
        while (i < len) {
            size_t st;
            if (!in_run(seq[i], mask)) { ++i; continue; }
            st = i;
            while (i < len && in_run(seq[i], mask)) ++i;
            require(n < count, mask? "missing soft-mask interval" : "missing ambiguity interval");
            require(runs[n].st == off + st && runs[n].en == off + i,
                    mask? "soft-mask interval coordinates" : "ambiguity interval coordinates");
            ++n;
        }
        off += len;
    }
    require(n == count, mask? "soft-mask interval count" : "ambiguity interval count");
}

static void check_reference(const fixture_t *fixture, l2b_t *l2b, const char *method)
{
    uint64_t off = 0;
    int tid;
    constructor = method;
    require(l2b != 0, "construct reference");
    require(l2b->n_ctg == (uint64_t)fixture->n_ctg, "contig count");
    check_runs(fixture, l2b->ambi, l2b->n_ambi, 0);
    check_runs(fixture, l2b->mask, l2b->n_mask, 1);
    for (tid = 0; tid < fixture->n_ctg; ++tid) {
        const char *expected = fixture->seq[tid];
        size_t len = strlen(expected), st, en, i;
        char name[32];
        snprintf(name, sizeof(name), "ctg%d", tid);
        require(strcmp(l2b->ctg[tid].name, name) == 0, "contig name");
        require(l2b->ctg[tid].off == off && l2b->ctg[tid].len == len, "contig coordinates");
        for (st = 0; st < len; ++st) {
            for (en = st + 1; en <= len; ++en) {
                uint8_t seq[65];
                int32_t n_ambi;
                int64_t aid, first = -1;
                uint64_t j;
                int count = 0;
                require(en - st < sizeof(seq), "bounded fixture window");
                memset(seq, 0xa5, sizeof(seq));
                require(l2b_getseq(l2b, tid, st, en, seq) == (int64_t)(en - st), "decoded length");
                for (i = st; i < en; ++i)
                    require(seq[i - st] == base_at(expected[i]), "decoded bases and ambiguity masking");
                require(seq[en - st] == 0xa5, "sequence write boundary");
                /* Stored intervals were independently checked against each contig above. */
                for (j = 0; j < l2b->n_ambi; ++j) {
                    if (l2b->ambi[j].st < off + en && l2b->ambi[j].en > off + st) {
                        if (first < 0) first = j;
                        ++count;
                    }
                }
                aid = l2b_getambi(l2b, tid, st, en, &n_ambi);
                require(n_ambi == count && aid == first, "overlapping ambiguity lookup");
            }
        }
        off += len;
    }
    require(l2b->tot_len == off && l2b->n_pac == (off + 31) / 32, "reference length");
    printf("PASS %s/%s: exact intervals, decoded windows and sentinel\n", fixture->name, method);
}

static void write_reference(const fixture_t *fixture, const char *path)
{
    FILE *fp = fopen(path, "w");
    int tid;
    require(fp != 0, "open generated FASTA");
    for (tid = 0; tid < fixture->n_ctg; ++tid)
        require(fprintf(fp, ">ctg%d\n%s\n", tid, fixture->seq[tid]) > 0, "write generated FASTA");
    require(fclose(fp) == 0, "close generated FASTA");
}

int main(int argc, char **argv)
{
    size_t i;
    case_name = "setup";
    constructor = "setup";
    require(argc == 3, "expected FASTA and l2b output paths");
    for (i = 0; i < sizeof(fixtures) / sizeof(fixtures[0]); ++i) {
        const fixture_t *fixture = &fixtures[i];
        l2b_t *l2b;
        case_name = fixture->name;
        constructor = "setup";
        write_reference(fixture, argv[1]);
        l2b = l2b_import(argv[1], 11);
        check_reference(fixture, l2b, "import");
        require(l2b_save(argv[2], l2b) == 0, "save reference");
        l2b_destroy(l2b);
        l2b = l2b_load(argv[2]);
        check_reference(fixture, l2b, "load");
        l2b_destroy(l2b);
        l2b = l2b_load_mmap(argv[2], 0);
        check_reference(fixture, l2b, "mmap");
        l2b_destroy(l2b);
        l2b = l2b_load_mmap(argv[2], 1);
        check_reference(fixture, l2b, "mmap-preload");
        l2b_destroy(l2b);
    }
    return 0;
}
