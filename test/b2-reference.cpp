// Generated direct-API checks for complete reference comparison and l2b loaders.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
#include "b2idx.h"

static FILE *open_file(const std::string &path)
{
    FILE *fp = std::fopen(path.c_str(), "wb");
    if (!fp) { std::perror(path.c_str()); std::exit(2); }
    return fp;
}
static void close_file(FILE *fp)
{
    if (std::ferror(fp) || std::fclose(fp) != 0) { std::fputs("fixture write failed\n", stderr); std::exit(2); }
}
static void write_bytes(FILE *fp, const void *data, size_t size)
{
    if (std::fwrite(data, 1, size, fp) != size) { std::fputs("fixture write failed\n", stderr); std::exit(2); }
}

static int chunks_one(const char *prefix_arg, int64_t len)
{
    const std::string prefix = prefix_arg;
    const int64_t boundary = 1LL << 22;
    const int64_t ref_len = 2 * len + 1;
    FILE *fp = open_file(prefix + ".bwt.2bit.64");
    write_bytes(fp, &ref_len, sizeof ref_len); close_file(fp);
    fp = open_file(prefix + ".ann");
    if (std::fprintf(fp, "%lld 1 11\n0 ref\n0 %lld 0\n", (long long)len, (long long)len) < 0) return 2;
    close_file(fp);
    fp = open_file(prefix + ".amb");
    if (std::fprintf(fp, "%lld 1 0\n", (long long)len) < 0) return 2;
    close_file(fp);
    std::vector<uint8_t> pac((size_t)len / 4 + 2, 0);
    // Cycle all packed bytes; derive l2b one base at a time independently of
    // the candidate's byte-reversal table, including partial final words.
    for (size_t j = 0; j < ((size_t)len + 3) / 4; ++j) pac[j] = (uint8_t)j;
    pac.back() = (uint8_t)(len % 4);
    fp = open_file(prefix + ".pac");
    write_bytes(fp, pac.data(), pac.size()); close_file(fp);
    std::vector<uint64_t> packed((size_t)len / 32 + (len % 32 != 0), 0);
    for (int64_t pos = 0; pos < len; ++pos) {
        const uint64_t base = pac[(size_t)pos / 4] >> ((3 - pos % 4) * 2) & 3;
        packed[(size_t)pos / 32] |= base << ((pos % 32) * 2);
    }
    char name[] = "ref";
    l2b_ctg_t ctg = {}; ctg.name = name; ctg.len = len;
    l2b_t ref = {}; ref.tot_len = len; ref.n_ctg = 1; ref.ctg = &ctg;
    ref.n_pac = packed.size(); ref.pac = packed.data();
    const int64_t positions[] = {-1, 0, 1, 31, 32, boundary - 1, boundary, boundary + 1, len - 1, -1};
    int failed = 0;
    for (int64_t at : positions) {
        if (at >= len) continue;
        if (at >= 0) packed[(size_t)at / 32] ^= 1ULL << ((at % 32) * 2);
        const int expected = at < 0? 0 : -1;
        const int ret = mb_b2_check_ref(prefix.c_str(), &ref, 1);
        std::printf("chunk-check len=%lld mismatch=%lld result=%d expected=%d\n", (long long)len, (long long)at, ret, expected);
        if (ret != expected) failed = 1;
        if (at >= 0) packed[(size_t)at / 32] ^= 1ULL << ((at % 32) * 2);
    }
    return failed;
}

static int chunks(const char *prefix)
{
    const int64_t boundary = 1LL << 22;
    const int64_t lengths[] = {1, 31, 32, 33, boundary - 1, boundary, boundary + 1, boundary + 33};
    int failed = 0;
    for (int64_t len : lengths) failed |= chunks_one(prefix, len);
    return failed;
}

static int loaders(const char *path)
{
    uint64_t packed[9] = {};
    char name[] = "ref", comm[] = "";
    l2b_ctg_t ctg = {}; ctg.name = name; ctg.len = 256;
    l2b_t ref = {}; ref.tot_len = 256; ref.n_ctg = 1; ref.ctg = &ctg;
    ref.pac = packed; ref.cat_name = name; ref.cat_comm = comm;
    const uint64_t lengths[] = {1, 31, 32, 33, 256};
    int failed = 0;
    for (uint64_t len : lengths) {
        ctg.len = ref.tot_len = len;
        const uint64_t words = len / 32 + (len % 32 != 0);
        const uint64_t counts[] = {words, 0, words - 1, words + 1, words};
        for (uint64_t n : counts) {
            ref.n_pac = n;
            if (l2b_save(path, &ref) != 0) return 2;
            for (int mm = 0; mm < 2; ++mm) {
                l2b_t *loaded = mm? l2b_load_mmap(path, 0) : l2b_load(path);
                const bool expected = n == words;
                std::printf("loader-check len=%llu n_pac=%llu mmap=%d accepted=%d expected=%d\n", (unsigned long long)len, (unsigned long long)n, mm, loaded != nullptr, expected);
                if ((loaded != nullptr) != expected) failed = 1;
                if (loaded) l2b_destroy(loaded);
            }
        }
    }
    return failed;
}

// Emit a complete, bounded noncanonical file with relocated string payloads.
// Flip a real base as well: mapping must reconstruct rather than load it.
static int change_count(const char *source, const char *dest, const char *kind)
{
    l2b_t *ref = l2b_load(source);
    if (!ref || ref->n_pac < 2 || ref->n_pac > 1024) return 2;
    const uint64_t old_count = ref->n_pac;
    uint64_t *old_pac = ref->pac;
    std::vector<uint64_t> packed(old_count + 1, 0);
    std::memcpy(packed.data(), old_pac, old_count * sizeof(uint64_t));
    packed[0] ^= 1;
    ref->pac = packed.data();
    if (std::strcmp(kind, "zero") == 0) ref->n_pac = 0;
    else if (std::strcmp(kind, "under") == 0) ref->n_pac = old_count - 1;
    else if (std::strcmp(kind, "over") == 0) ref->n_pac = old_count + 1;
    else { ref->pac = old_pac; l2b_destroy(ref); return 2; }
    const int ret = l2b_save(dest, ref);
    ref->pac = old_pac; ref->n_pac = old_count;
    l2b_destroy(ref);
    return ret == 0? 0 : 2;
}

int main(int argc, char **argv)
{
    if (argc == 3 && std::strcmp(argv[1], "chunks") == 0) return chunks(argv[2]);
    if (argc == 3 && std::strcmp(argv[1], "loaders") == 0) return loaders(argv[2]);
    if (argc == 5 && std::strcmp(argv[1], "count") == 0) return change_count(argv[2], argv[3], argv[4]);
    std::fputs("usage: b2-reference chunks <prefix> | loaders <file> | count <input> <output> <zero|under|over>\n", stderr);
    return 2;
}
