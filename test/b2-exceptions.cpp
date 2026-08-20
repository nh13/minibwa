// Deterministic allocation failures: C++ ones at the C-callable cp_occ
// boundaries, and C ones in l2bit.c's reference builders.
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>
#include <set>
#include <string>
#include <pthread.h>
#include <sys/wait.h>
#include <unistd.h>
#define MB_HAVE_B2 1 // l2bit.h declares l2b_from_bns only under it
#include "b2idx.h"
#include "l2bit.h"
#include "bntseq.h"
#include "regime.h"

static size_t calls, fail_at, live_bns, restored, destroyed;
static size_t small_live_allocs, chunk_allocs;
static bool armed, other_exception, like_mimalloc;

void *operator new(size_t n)
{
    if (armed) {
        ++calls;
        if (live_bns && n < (1U << 20)) ++small_live_allocs;
        if (live_bns && n == (1U << 20)) ++chunk_allocs;
        if (fail_at && calls >= fail_at) {
            if (other_exception) throw 1;
            if (like_mimalloc) { // mimalloc compiled as C: report to the hook, then abort
                mb_b2_alloc_error(ENOMEM, nullptr);
                std::abort();
            }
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

// The C allocator, overridden for the statically linked code (b2idx.o,
// libminibwa.a, libbwa.a) by defining it in the executable. While `c_armed`,
// request number `c_fail_nth` or of exactly `c_fail_size` bytes returns NULL.
#if defined(__APPLE__)
#include <malloc/malloc.h>
#define REAL_MALLOC(n)     malloc_zone_malloc(malloc_default_zone(), n)
#define REAL_CALLOC(n, s)  malloc_zone_calloc(malloc_default_zone(), n, s)
#define REAL_REALLOC(p, n) malloc_zone_realloc(malloc_default_zone(), p, n)
#define ALLOC_NOEXCEPT
#define HAVE_C_ALLOC_FAULTS 1
#elif defined(__GLIBC__)
extern "C" { void *__libc_malloc(size_t); void *__libc_calloc(size_t, size_t); void *__libc_realloc(void*, size_t); }
#define REAL_MALLOC(n)     __libc_malloc(n)
#define REAL_CALLOC(n, s)  __libc_calloc(n, s)
#define REAL_REALLOC(p, n) __libc_realloc(p, n)
#define ALLOC_NOEXCEPT noexcept
#define HAVE_C_ALLOC_FAULTS 1
#else
#define HAVE_C_ALLOC_FAULTS 0
#endif
static bool c_armed;
static size_t c_requests, c_fail_nth, c_fail_size;
#if HAVE_C_ALLOC_FAULTS
static bool c_fails(size_t n)
{
    if (!c_armed) return false;
    ++c_requests;
    return c_requests == c_fail_nth || (c_fail_size && n == c_fail_size);
}
extern "C" void *malloc(size_t n) ALLOC_NOEXCEPT { return c_fails(n)? nullptr : REAL_MALLOC(n); }
extern "C" void *calloc(size_t n, size_t s) ALLOC_NOEXCEPT { return c_fails(n * s)? nullptr : REAL_CALLOC(n, s); }
extern "C" void *realloc(void *p, size_t n) ALLOC_NOEXCEPT { return c_fails(n)? nullptr : REAL_REALLOC(p, n); }
#endif
#if defined(__GLIBC__)
// glibc callocs a record for each thread_local destructor it registers, and
// aborts by itself if that fails. Neither count nor fail those requests.
extern "C" int __cxa_thread_atexit_impl(void (*)(void*), void*, void*);
extern "C" int __cxa_thread_atexit(void (*dtor)(void*), void *obj, void *dso) noexcept
{
    const bool was = c_armed;
    c_armed = false;
    const int ret = __cxa_thread_atexit_impl(dtor, obj, dso);
    c_armed = was;
    return ret;
}
#endif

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

// The test build of l2bit.c renames its malloc/calloc/realloc/free to these.
// Every block it still owns is in c_live (updated with `armed` off, so the
// set's own nodes are never counted or failed).
static std::set<void*> c_live;
static size_t c_callocs, c_fail_at, c_strings, c_fail_string;

static void *c_track(void *p) { if (p) c_live.insert(p); return p; }
extern "C" void *mb_test_malloc(size_t n) { return c_track(std::malloc(n)); }
extern "C" void *mb_test_calloc(size_t n, size_t size)
{
    // Only l2b_collate_str callocs single bytes: the name and comment tables.
    if (++c_callocs == c_fail_at) return nullptr;
    if (size == 1 && ++c_strings == c_fail_string) return nullptr;
    return c_track(std::calloc(n, size));
}
extern "C" void *mb_test_realloc(void *p, size_t n)
{
    void *q = std::realloc(p, n);
    if (q) { c_live.erase(p); c_live.insert(q); }
    return q;
}
extern "C" void mb_test_free(void *p) { c_live.erase(p); std::free(p); }

// Build a reference with one calloc failing (neither counter set: none does).
static l2b_t *build(const char *fasta, const void *bns, const uint8_t *pac, int64_t l_pac, size_t nth, size_t nth_string)
{
    c_callocs = c_strings = 0; c_fail_at = nth; c_fail_string = nth_string;
    l2b_t *l2b = fasta? l2b_import(fasta, 11) : l2b_from_bns(bns, pac, l_pac);
    c_fail_at = c_fail_string = 0;
    return l2b;
}

// l2b_from_bns must return NULL, owning nothing, whichever calloc fails.
// l2b_import is held to that for the two string tables only: its other
// allocations, and those of kseq.h, are not checked.
static int reference_builder(const char *fasta, const char *prefix)
{
    const char *what = fasta? "l2b_import" : "l2b_from_bns";
    void *bns = nullptr; uint8_t *pac = nullptr; int64_t l_pac = 0;
    if (!fasta && mb_b2_load_bns(prefix, &bns, &pac, &l_pac) != 0) return 1;
    const size_t before = c_live.size();
    int failed = 0;
    l2b_t *l2b = build(fasta, bns, pac, l_pac, 0, 0);
    const size_t total = fasta? c_strings : c_callocs;
    if (!l2b || c_strings != 2 || !l2b->cat_name || std::strcmp(l2b->ctg[0].name, "ref") != 0
        || !l2b->ctg[0].comm || std::strcmp(l2b->ctg[0].comm, "a comment") != 0) {
        std::fprintf(stderr, "FAIL: %s control\n", what);
        failed = 1;
    }
    if (l2b) l2b_destroy(l2b);
    if (c_live.size() != before) { std::fprintf(stderr, "FAIL: %s control leaked\n", what); failed = 1; }
    for (size_t nth = 1; nth <= total; ++nth) {
        l2b = build(fasta, bns, pac, l_pac, fasta? 0 : nth, fasta? nth : 0);
        if (l2b || c_live.size() != before) {
            std::fprintf(stderr, "FAIL: %s calloc %zu/%zu returned=%p live=%zu expected=%zu\n", what, nth, total, (void*)l2b, c_live.size(), before);
            failed = 1;
            break;
        }
    }
    if (!fasta) mb_b2_free_bns(bns, pac);
    if (!failed) std::printf("PASS: %s control + %zu calloc failures\n", what, total);
    return failed;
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
    // Throw something other than bad_alloc at each allocation in turn; the
    // failure stays armed afterward, so diagnostics and cleanup cannot rely on
    // allocating. The call must return -1. (Out of memory ends the process: see
    // process_ending below.)
    other_exception = true;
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
    other_exception = false;
    fail_at = 0;
    if (!failed) std::printf("PASS: %s control + non-standard exception at each of %zu allocations\n", check_ref? "check_ref" : "peek", total);
    return failed;
}

// ---- Out of memory: every call must end the process with its message. ----

enum call_t { SMEM_FEED, SA_BATCH, LOAD, CHECK_REF, PROBE_REF, PEEK, LOAD_BNS, DISCOVER, N_CALLS };
static const char *const call_names[] = { "smem_feed", "sa_batch", "load", "check_ref", "probe_ref", "peek", "load_bns", "discover" };
struct job_t { call_t call; void *b2; const l2b_t *l2b; const char *prefix; int ret; };

static void arm(bool on) { armed = c_armed = on; }

// Hand out the one job, then none. The loop itself makes no C++ allocation, so
// make one here for the failures injected into operator new to pass through it.
static int feed_one(void *data, mb_smem_entry_t *s, int)
{
    mb_smem_entry_t **next = (mb_smem_entry_t**)data;
    ::operator delete(::operator new(1));
    if (*next == nullptr) return 0;
    *s = **next; *next = nullptr;
    return 1;
}

// Runs on a second thread, as the mapping workers do. The inputs are built
// before arming, so only allocations made inside the call are counted or failed.
static void *job_worker(void *arg)
{
    job_t *job = (job_t*)arg;
    if (job->call == SMEM_FEED) {
        uint8_t q[40];
        for (int i = 0; i < 40; ++i) q[i] = (uint8_t)(i & 3);
        // n == 64 with no room yet: both the initial allocation to 64 entries
        // and the growth on the first append run.
        mb_sai_v v; std::memset(&v, 0, sizeof v);
        v.n = 64;
        mb_smem_entry_t e; std::memset(&e, 0, sizeof e);
        e.min_len = 19; e.min_occ = 1; e.st = 0; e.en = 40; e.q = q; e.v = &v;
        mb_smem_entry_t slot[2], *next = &e; std::memset(slot, 0, sizeof slot); // as seed.c does
        arm(true);
        mb_b2_smem_feed(nullptr, job->b2, 2, slot, feed_one, &next);
        arm(false);
        job->ret = v.n > 64? 0 : 1;
        std::free(v.a);
    } else if (job->call == SA_BATCH) {
        uint64_t a[8];
        for (int i = 0; i < 8; ++i) a[i] = (uint64_t)i + 1;
        arm(true);
        mb_b2_sa_batch(nullptr, job->b2, 8, a);
        arm(false);
        job->ret = a[0] < 2 * job->l2b->tot_len? 0 : 1;
    } else if (job->call == LOAD) {
        arm(true);
        void *b2 = mb_b2_load(job->prefix);
        arm(false);
        job->ret = b2? 0 : -1;
    } else if (job->call == CHECK_REF) {
        arm(true);
        job->ret = mb_b2_check_ref(job->prefix, job->l2b, 1);
        arm(false);
    } else if (job->call == PROBE_REF) {
        arm(true);
        job->ret = mb_b2_probe_ref(job->b2, job->l2b, job->prefix);
        arm(false);
    } else if (job->call == PEEK) {
        arm(true);
        const int intv = mb_b2_peek_sa_intv(job->prefix);
        arm(false);
        job->ret = intv > 0? 0 : -1;
    } else if (job->call == LOAD_BNS) {
        void *bns; uint8_t *pac; int64_t l_pac;
        arm(true);
        job->ret = mb_b2_load_bns(job->prefix, &bns, &pac, &l_pac);
        arm(false);
    } else {
        mb_regime_t rgs[8];
        arm(true);
        const int n = mb_regime_discover(job->prefix, 0, 1, rgs, 8);
        arm(false);
        job->ret = n == 2 && rgs[1].backend == MB_BACKEND_CP_OCC? 0 : -1;
    }
    return nullptr;
}

static void on_exit_handler() { (void)!write(STDERR_FILENO, "atexit ran\n", 11); }

// Run the call in a child. C++ allocation `nth_new` and later fail, as does
// C request number `nth_c` and any C request of `c_size` bytes (0: none).
// Returns the wait status; `err` gets the child's stderr, and `counts` the
// C++ and C allocations made by a call that returned.
static int in_child(job_t job, size_t nth_new, size_t nth_c, size_t c_size, std::string *err, size_t counts[2])
{
    int fd[2], cnt[2];
    if (pipe(fd) != 0 || pipe(cnt) != 0) { std::perror("pipe"); std::exit(2); }
    std::fflush(nullptr);
    const pid_t pid = fork();
    if (pid < 0) { std::perror("fork"); std::exit(2); }
    if (pid == 0) {
        dup2(fd[1], STDERR_FILENO);
        close(fd[0]); close(cnt[0]);
        std::atexit(on_exit_handler); // must not run: other workers would still be active
        pthread_t t;
        calls = 0; fail_at = nth_new;
        c_requests = 0; c_fail_nth = nth_c; c_fail_size = c_size;
        if (pthread_create(&t, nullptr, job_worker, &job) != 0) _exit(3);
        pthread_join(t, nullptr);
        const size_t made[2] = { calls, c_requests };
        if (write(cnt[1], made, sizeof made) != (ssize_t)sizeof made) _exit(3);
        _exit(job.ret == 0? 0 : 10);
    }
    close(fd[1]); close(cnt[1]);
    char buf[512]; ssize_t n;
    err->clear();
    while ((n = read(fd[0], buf, sizeof buf)) > 0) err->append(buf, (size_t)n);
    if (counts && read(cnt[0], counts, 2 * sizeof *counts) != (ssize_t)(2 * sizeof *counts)) counts[0] = counts[1] = 0;
    close(fd[0]); close(cnt[0]);
    int st = -1;
    waitpid(pid, &st, 0);
    return st;
}

// 0 if the child ended with exit status 1 and printed `want` last. The loader
// logs its progress to stderr first, so its message is only required at the end.
static int expect_end(const char *what, const char *how, size_t nth, int st, const std::string &err, const std::string &want, bool logs)
{
    const bool said = logs? err.size() >= want.size() && err.compare(err.size() - want.size(), want.size(), want) == 0 : err == want;
    if (WIFEXITED(st) && WEXITSTATUS(st) == EXIT_FAILURE && said) return 0;
    std::fprintf(stderr, "FAIL: %s %s %zu: %s %d, stderr='%s'\n", what, how, nth,
                 WIFSIGNALED(st)? "killed by signal" : "exit status", WIFSIGNALED(st)? WTERMSIG(st) : WEXITSTATUS(st), err.c_str());
    return 1;
}

static int process_ending(const char *prefix, const l2b_t *l2b)
{
    const std::string map_oom = "[ERROR] out of memory while mapping with the bwa-mem3 index; the output is incomplete\n";
    const std::string map_other = "[ERROR] unexpected C++ exception while mapping with the bwa-mem3 index; the output is incomplete\n";
    const std::string load_oom = "[ERROR] out of memory while loading the bwa-mem3 index\n";
    void *b2 = mb_b2_load(prefix);
    if (!b2) return 1;
    int failed = 0;
    for (int c = 0; c < N_CALLS; ++c) {
        const bool smem = c == SMEM_FEED, mapping = smem || c == SA_BATCH, logs = c == LOAD;
        const std::string &oom = mapping? map_oom : load_oom;
        job_t job = { (call_t)c, b2, l2b, prefix, 1 };
        std::string err;
        size_t made[2] = { 0, 0 };
        int st = in_child(job, 0, 0, 0, &err, made), bad = 0;
        // sa_batch has two buffers of its own; more means bwa-mem3's are failed too.
        if (!WIFEXITED(st) || WEXITSTATUS(st) != 0 || (!logs && !err.empty()) || made[0] < (c == SA_BATCH? 3 : c == LOAD_BNS? 0 : 1)) {
            std::fprintf(stderr, "FAIL: %s control status=%d allocations=%zu stderr='%s'\n", call_names[c], st, made[0], err.c_str());
            failed = 1;
            continue;
        }
        for (size_t nth = 1; nth <= made[0]; ++nth) {
            st = in_child(job, nth, 0, 0, &err, nullptr);
            bad |= expect_end(call_names[c], "bad_alloc at C++ allocation", nth, st, err, oom, logs);
            like_mimalloc = true;
            st = in_child(job, nth, 0, 0, &err, nullptr);
            like_mimalloc = false;
            bad |= expect_end(call_names[c], "mimalloc failure at C++ allocation", nth, st, err, oom, logs);
            if (!mapping) continue; // the others return an error: see exercise
            other_exception = true;
            st = in_child(job, nth, 0, 0, &err, nullptr);
            other_exception = false;
            bad |= expect_end(call_names[c], "non-standard exception at C++ allocation", nth, st, err, map_other, logs);
        }
        size_t n_c = 0;
#if HAVE_C_ALLOC_FAULTS
        // The C requests this code checks itself; bwa-mem3 checks its own.
        if (smem) {
            // The queue, the idle list, and the two for the intervals. The test's operator new also calls malloc, so step over every
            // request: both kinds of failure must end the same way.
            const size_t want_c = 4;
            if (made[1] - made[0] != want_c) { std::fprintf(stderr, "FAIL: %s made %zu C requests, expected %zu\n", call_names[c], made[1] - made[0], want_c); bad = 1; }
            for (size_t nth = 1; nth <= made[1]; ++nth, ++n_c) {
                st = in_child(job, 0, nth, 0, &err, nullptr);
                bad |= expect_end(call_names[c], "NULL from C request", nth, st, err, oom, logs);
            }
        } else if (c == LOAD_BNS || c == DISCOVER) {
            const size_t size = c == LOAD_BNS? (size_t)(l2b->tot_len / 4 + 1) : std::strlen(prefix) + 16;
            st = in_child(job, 0, 0, size, &err, nullptr);
            bad |= expect_end(call_names[c], "NULL from the C request of size", size, st, err, oom, logs);
            ++n_c;
        }
#endif
        if (!bad) std::printf("PASS: %s ends the process at each of %zu C++ and %zu C allocation failures\n", call_names[c], made[0], n_c);
        failed |= bad;
    }
    // A failed inspection other than out of memory leaves the native regime.
    mb_regime_t rgs[8];
    calls = 0; fail_at = 1; other_exception = armed = true;
    const int n = mb_regime_discover(prefix, 0, 1, rgs, 8);
    armed = other_exception = false; fail_at = 0;
    if (n != 1 || rgs[0].backend != MB_BACKEND_BWT) { std::fprintf(stderr, "FAIL: discovery offered %d regimes, expected the native one\n", n); failed = 1; }
    // Outside these calls the hook must return and leave the failure alone.
    mb_b2_alloc_error(ENOMEM, nullptr);
    mb_b2_destroy(b2);
    return failed;
}

int main(int argc, char **argv)
{
    if (argc != 5) return 2;
    l2b_t *l2b = l2b_load(argv[2]);
    if (!l2b || l2b->n_ambi < 2) {
        std::fputs("FAIL: fixture must have separated ambiguous intervals\n", stderr);
        if (l2b) l2b_destroy(l2b);
        return 2;
    }
    int failed = exercise(argv[3], l2b, false, -1);
    failed |= exercise(argv[1], l2b, false, 8);
    failed |= exercise(argv[1], l2b, true, 0);
    failed |= process_ending(argv[1], l2b);
    l2b_destroy(l2b);
    failed |= reference_builder(nullptr, argv[1]);
    failed |= reference_builder(argv[4], nullptr);
    return failed;
}
