// Deterministic C++ allocation failures at the C-callable cp_occ boundaries.
#include <cstdio>
#include <cstdlib>
#include <new>
#include "b2idx.h"
#include "bntseq.h"

static size_t calls, fail_at, live_bns, restored, destroyed;
static size_t small_live_allocs, chunk_allocs;
static bool armed, other_exception;

void *operator new(size_t n)
{
    if (armed) {
        ++calls;
        if (live_bns && n < (1U << 20)) ++small_live_allocs;
        if (live_bns && n == (1U << 20)) ++chunk_allocs;
        if (fail_at && calls >= fail_at) {
            if (other_exception) throw 1;
            throw std::bad_alloc();
        }
    }
    void *p = std::malloc(n? n : 1);
    if (!p) throw std::bad_alloc();
    return p;
}
void *operator new[](size_t n) { return ::operator new(n); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }

// Only the test build of b2idx.cpp renames these calls, allowing us to verify
// the real bns destructor runs even when vector construction throws.
extern "C" bntseq_t *mb_test_bns_restore(const char *prefix)
{
    bntseq_t *bns = bns_restore(prefix);
    if (bns) { ++live_bns; ++restored; }
    return bns;
}
extern "C" void mb_test_bns_destroy(bntseq_t *bns)
{
    if (bns) { --live_bns; ++destroyed; }
    bns_destroy(bns);
}

static int invoke(const char *prefix, const l2b_t *l2b, bool check_ref)
{
    return check_ref? mb_b2_check_ref(prefix, l2b, 1) : mb_b2_peek_sa_intv(prefix);
}

static int exercise(const char *prefix, const l2b_t *l2b, bool check_ref, int expected)
{
    calls = small_live_allocs = chunk_allocs = fail_at = 0;
    armed = true;
    int ret;
    try { ret = invoke(prefix, l2b, check_ref); }
    catch (...) { armed = false; std::fputs("FAIL: exception escaped ordinary control\n", stderr); return 1; }
    armed = false;
    const size_t total = calls;
    if (ret != expected || live_bns || restored != destroyed || !total) {
        std::fputs("FAIL: ordinary control or BNS lifetime\n", stderr);
        return 1;
    }
    if (check_ref && (small_live_allocs < 2 || chunk_allocs != 1)) {
        std::fputs("FAIL: fixture did not exercise ambiguity vectors and chunk allocation\n", stderr);
        return 1;
    }
    int failed = 0;
    // Fail each ordinary allocation in turn; failure remains armed afterward,
    // so diagnostics and cleanup cannot rely on allocating replacement memory.
    for (size_t nth = 1; nth <= total; ++nth) {
        calls = 0; fail_at = nth; armed = true;
        bool escaped = false;
        try { ret = invoke(prefix, l2b, check_ref); }
        catch (...) { escaped = true; }
        armed = false;
        if (escaped || ret != -1 || live_bns || restored != destroyed || calls < nth) {
            std::fprintf(stderr, "FAIL: %s allocation %zu/%zu escaped=%d live_bns=%zu restored=%zu destroyed=%zu\n",
                         check_ref? "check_ref" : "peek", nth, total, escaped, live_bns, restored, destroyed);
            failed = 1;
        }
    }
    // The boundary must also contain exceptions other than std::exception.
    calls = 0; fail_at = 1; other_exception = armed = true;
    bool escaped = false;
    try { ret = invoke(prefix, l2b, check_ref); }
    catch (...) { escaped = true; }
    armed = other_exception = false;
    fail_at = 0;
    if (escaped || ret != -1 || live_bns || restored != destroyed) {
        std::fputs("FAIL: non-standard exception escaped or leaked BNS\n", stderr);
        failed = 1;
    }
    if (!failed) std::printf("PASS: %s control + %zu allocation failures + non-standard exception\n", check_ref? "check_ref" : "peek", total);
    return failed;
}

int main(int argc, char **argv)
{
    if (argc != 4) return 2;
    l2b_t *l2b = l2b_load(argv[2]);
    if (!l2b || l2b->n_ambi < 2) {
        std::fputs("FAIL: fixture must have separated ambiguous intervals\n", stderr);
        if (l2b) l2b_destroy(l2b);
        return 2;
    }
    int failed = exercise(argv[3], l2b, false, -1);
    failed |= exercise(argv[1], l2b, false, 8);
    failed |= exercise(argv[1], l2b, true, 0);
    l2b_destroy(l2b);
    return failed;
}
