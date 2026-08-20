/* b2idx — minibwa seeding on the bwa-mem2/bwa-mem3 FM-index. See b2idx.h.
 *
 * This is a faithful port of minibwa's FM-index seeding leaves (mb_bwt_extend,
 * mb_bwt_set_intv, mb_bwt_count_kmer, mb_bwt_smem_feed, mb_bwt_sa_batch) with
 * the single occ primitive swapped from minibwa's classic-BWT rank to
 * bwa-mem2's checkpointed cp_occ. The SMEM state machine and the cross-read block
 * prefetch are structurally identical to minibwa's; only the leaf occ/SA reads hit
 * the bwa-mem2 index. Two native speedups are not ported: the extension along the
 * text (the pac argument of mb_bwt_smem_feed) and the 12-mer table, so the cache
 * here always holds 10-mers. Lifted from the
 * validated seed-bench spike (mb_on_b3b: 100% batch-neutral vs the scalar path,
 * 99.25% seed-identical to stock minibwa, the 0.75% being benign N-substitution
 * index-content differences). */

#include "b2idx.h"          /* mb_sai_t, mb_sai_v, mb_smem_entry_t + the C API */
#include "kalloc.h"         /* Kgrow / kmalloc / kfree (minibwa's pool) */
#include <vector>
#include <cstring>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cerrno>
#include <exception>
#include <new>
#include <atomic>
#include <memory>
#include <string>
#include <utility>
#include <algorithm>
#include <unistd.h>         /* write, _exit, pause */

#include "fmi_seed_api.h"   /* FmiSeed, SMEM, CP_OCC, one_hot_mask_array,
                               CP_SHIFT/CP_MASK, _mm_countbits_64,
                               fmi_seed_open/close/cp_occ/count/sentinel/sa_prefetch */

/* This adapter is validated against facade version 2 (bwa-mem3 36131819a). A
 * later facade may change the SMEM layout or fmi_seed_sa_prefetch's contract
 * and still compile, which would yield wrong seeds rather than a build error,
 * so stop here until the adapter is revalidated for it. */
#if !defined(FMI_SEED_API_VERSION) || FMI_SEED_API_VERSION != 2
#error "b2idx.cpp is validated against bwa-mem3's fmi_seed_api.h FMI_SEED_API_VERSION 2; set BWAMEM3_DIR to a matching checkout"
#endif

/* Phase-2 reference-layer reconstruction (drops the .l2b file dependency for
 * the cp_occ backend) needs bwa-mem3's reference-sequence API directly:
 * bns_restore/bns_destroy/_get_pac/bntseq_t/bntann1_t/bntamb1_t. This is
 * orthogonal to the cp_occ *seeding* surface that fmi_seed_api.h exists to
 * hide (B1's facade), so it is included directly here rather than added to
 * that facade. bntseq.h is found via the -I$(BWAMEM3_DIR)/src path already
 * set for this translation unit's compile rule (Makefile). */
#include "bntseq.h"

/* fmi_seed_api.h is a lean facade and does not pull in NEON intrinsics (unlike
 * FMI_search.h, which drags simd_compat.h in transitively). b2_occ_sp_sz below
 * uses raw NEON types/intrinsics on arm64, so include them directly here. */
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
#include <arm_neon.h>
#endif

/* ------------------------------- handle ----------------------------------- */

struct mb_b2_t {
    FmiSeed       *fmi;
    const CP_OCC  *cp_occ;
    const int64_t *count;     /* C() array, sentinel already folded in */
    int64_t        sentinel;  /* S^{-1}(0) */
    std::vector<mb_sai_t> pre; /* 10-mer cache: pre[kmer] -> interval */
    int            pre_len;
};

/* ------------------------- cp_occ FMD primitives -------------------------- */

/* occ_sp[b] (occ at sp) and sz[b] (occ at ep minus occ at sp) for all four bases,
 * from the two checkpoint blocks. Bit-identical to bwa-mem2's backwardExt: on
 * arm64 it uses the same NEON in-lane path (all four bases' popcount in-vector,
 * no GPR<->SIMD round-trips — the round-trips are why the arm64 scalar popcount
 * loses); elsewhere the scalar hardware-popcount loop, which is already optimal
 * on x86. This is the occ hot leaf, called ~10^9x per WGS run. */
static inline void b2_occ_sp_sz(const CP_OCC *cp_occ, int64_t sp, int64_t ep,
                                int64_t occ_sp[4], int64_t sz[4])
{
    const CP_OCC &blk_sp = cp_occ[sp >> CP_SHIFT];
    const CP_OCC &blk_ep = cp_occ[ep >> CP_SHIFT];
    const uint64_t mask_sp = one_hot_mask_array[sp & CP_MASK];
    const uint64_t mask_ep = one_hot_mask_array[ep & CP_MASK];
#if defined(__ARM_NEON) || defined(__aarch64__) || defined(APPLE_SILICON)
    const uint64x2_t msp = vdupq_n_u64(mask_sp);
    const uint64x2_t mep = vdupq_n_u64(mask_ep);
    #define B2_PC64(v) vpaddlq_u32(vpaddlq_u16(vpaddlq_u8(vcntq_u8(vreinterpretq_u8_u64(v)))))
    const uint64x2_t psp01 = B2_PC64(vandq_u64(vld1q_u64(&blk_sp.one_hot_bwt_str[0]), msp));
    const uint64x2_t psp23 = B2_PC64(vandq_u64(vld1q_u64(&blk_sp.one_hot_bwt_str[2]), msp));
    const uint64x2_t pep01 = B2_PC64(vandq_u64(vld1q_u64(&blk_ep.one_hot_bwt_str[0]), mep));
    const uint64x2_t pep23 = B2_PC64(vandq_u64(vld1q_u64(&blk_ep.one_hot_bwt_str[2]), mep));
    #undef B2_PC64
    const uint64x2_t occ_sp01 = vaddq_u64(vld1q_u64((const uint64_t*)&blk_sp.cp_count[0]), psp01);
    const uint64x2_t occ_sp23 = vaddq_u64(vld1q_u64((const uint64_t*)&blk_sp.cp_count[2]), psp23);
    const uint64x2_t occ_ep01 = vaddq_u64(vld1q_u64((const uint64_t*)&blk_ep.cp_count[0]), pep01);
    const uint64x2_t occ_ep23 = vaddq_u64(vld1q_u64((const uint64_t*)&blk_ep.cp_count[2]), pep23);
    vst1q_u64((uint64_t*)&occ_sp[0], occ_sp01);
    vst1q_u64((uint64_t*)&occ_sp[2], occ_sp23);
    vst1q_u64((uint64_t*)&sz[0], vsubq_u64(occ_ep01, occ_sp01));
    vst1q_u64((uint64_t*)&sz[2], vsubq_u64(occ_ep23, occ_sp23));
#else
    for (int b = 0; b < 4; b++) {
        int64_t o_s = blk_sp.cp_count[b] + _mm_countbits_64(blk_sp.one_hot_bwt_str[b] & mask_sp);
        int64_t o_e = blk_ep.cp_count[b] + _mm_countbits_64(blk_ep.one_hot_bwt_str[b] & mask_ep);
        occ_sp[b] = o_s; sz[b] = o_e - o_s;
    }
#endif
}

/* mb_bwt_set_intv over bwa-mem2 count[] (== minibwa L2[c]+1). */
static inline void b2_set_intv(const mb_b2_t *b2, int c, mb_sai_t *ik)
{
    ik->x[0] = (uint64_t)b2->count[c];
    ik->x[1] = (uint64_t)b2->count[3 - c];
    ik->size = (uint64_t)(b2->count[c + 1] - b2->count[c]);
    ik->info = 0;
}

/* mb_bwt_extend re-expressed over cp_occ; fills all four next intervals.
 * Ranked coord = ik->x[!is_back] -> count[b]+occ; cumulated coord = ik->x[is_back]
 * accumulates from base 3 down with the sentinel fix folded into base 3. */
static inline void b2_extend(const mb_b2_t *b2, const mb_sai_t *ik, mb_sai_t ok[4], int is_back)
{
    const int fwd = !is_back, rev = is_back;
    const int64_t base = (int64_t)ik->x[fwd];
    const int64_t s0   = (int64_t)ik->size;
    int64_t occ_sp[4], sz[4];
    b2_occ_sp_sz(b2->cp_occ, base, base + s0, occ_sp, sz);
    for (int b = 0; b < 4; b++) ok[b].x[fwd] = (uint64_t)(b2->count[b] + occ_sp[b]);
    const int64_t soff = (base <= b2->sentinel && base + s0 > b2->sentinel) ? 1 : 0;
    ok[3].x[rev] = ik->x[rev] + (uint64_t)soff;
    ok[2].x[rev] = ok[3].x[rev] + (uint64_t)sz[3];
    ok[1].x[rev] = ok[2].x[rev] + (uint64_t)sz[2];
    ok[0].x[rev] = ok[1].x[rev] + (uint64_t)sz[1];
    for (int b = 0; b < 4; b++) ok[b].size = (uint64_t)sz[b];
}

/* Prefetch the checkpoint block covering SA position k (one CP_OCC per line). */
static inline void b2_prefetch(const mb_b2_t *b2, uint64_t k)
{
    __builtin_prefetch(&b2->cp_occ[k >> CP_SHIFT]);
}

/* ---------------------------- 10-mer cache -------------------------------- */
/* Port of mb_bwt_count_kmer (bwt.c). The kmer bit convention here is paired
 * with the batch lookup below, exactly as in minibwa. */
struct b2_kstack_t { mb_sai_t p; int32_t d; uint8_t c; };

static void b2_build_cache(mb_b2_t *b2, int depth)
{
    b2->pre_len = depth;
    mb_sai_t zero; std::memset(&zero, 0, sizeof(zero));
    b2->pre.assign((size_t)1 << (depth * 2), zero);
    mb_sai_t *s = b2->pre.data();
    b2_kstack_t stack[64];
    uint8_t str[16];
    int s_top = 0;
    for (int a = 0; a < 4; ++a) {
        b2_kstack_t *p = &stack[s_top++];
        b2_set_intv(b2, a, &p->p);
        p->d = 1; p->c = (uint8_t)a;
    }
    while (s_top > 0) {
        b2_kstack_t top = stack[--s_top];
        mb_sai_t ok[4];
        if (top.d > 0) str[depth - top.d] = top.c;
        b2_extend(b2, &top.p, ok, 1);
        for (int a = 0; a < 4; ++a) {
            str[depth - top.d - 1] = (uint8_t)a;
            if (top.d != depth - 1) {
                b2_kstack_t *p = &stack[s_top++];
                p->p = ok[a]; p->d = top.d + 1; p->c = (uint8_t)a;
            } else {
                uint64_t x = 0;
                for (int i = 0; i < depth; ++i) x |= (uint64_t)str[i] << (i * 2);
                s[x] = ok[a];
            }
        }
    }
}

/* ------------------------------ out of memory ----------------------------- */
/* Running out of memory ends the process with a message. The seeding calls
 * return nothing, so they cannot report a failure to the C caller; the load and
 * discovery calls could, but then one cause would surface as several unrelated
 * errors ("unknown regime", "stale index").
 *
 * The seeding calls run on worker threads, so the process ends with _exit:
 * exit() would run atexit handlers and static destructors, and flush stdio,
 * while the other workers still map and write. _exit runs none of that and
 * stops every thread, at the cost of dropping buffered output, which is
 * incomplete anyway (while loading there is none yet). write() of a constant
 * string needs no memory and takes no stdio lock. If several threads fail
 * together, the first one reports and the rest wait for its _exit, so the
 * message appears once and is not cut short. */
[[noreturn]] static void b2_die(const char *msg, size_t len)
{
    static std::atomic_flag reported = ATOMIC_FLAG_INIT;
    if (reported.test_and_set()) for (;;) pause();
    ssize_t r = write(STDERR_FILENO, msg, len);
    (void)r; /* nothing more can be done if stderr is gone */
    _exit(EXIT_FAILURE);
}

[[noreturn]] static void b2_map_oom(void)
{
    static const char msg[] = "[ERROR] out of memory while mapping with the bwa-mem3 index; the output is incomplete\n";
    b2_die(msg, sizeof(msg) - 1);
}

[[noreturn]] static void b2_map_exception(void)
{
    static const char msg[] = "[ERROR] unexpected C++ exception while mapping with the bwa-mem3 index; the output is incomplete\n";
    b2_die(msg, sizeof(msg) - 1);
}

extern "C" void mb_b2_load_oom(void)
{
    static const char msg[] = "[ERROR] out of memory while loading the bwa-mem3 index\n";
    b2_die(msg, sizeof(msg) - 1);
}

/* What this thread is doing in this file; read by mb_b2_alloc_error. */
enum b2_phase_t { B2_OUTSIDE, B2_LOADING, B2_MAPPING };
static thread_local b2_phase_t b2_phase = B2_OUTSIDE;
struct b2_scope {
    explicit b2_scope(b2_phase_t phase) { b2_phase = phase; }
    ~b2_scope() { b2_phase = B2_OUTSIDE; }
};

extern "C" void mb_b2_alloc_error(int err, void *arg)
{
    (void)arg;
    if (err != ENOMEM) return;
    if (b2_phase == B2_MAPPING) b2_map_oom();
    if (b2_phase == B2_LOADING) mb_b2_load_oom();
}

/* --------------------------- SMEM state machine --------------------------- */
/* Exact structural port of mb_bwt_smem_feed (bwt.c) without the text extension,
 * operating on the caller's mb_smem_entry_t array (honoring per-entry
 * min_len/min_occ/st/en) and appending to each entry's v via the caller's
 * kalloc pool. */

static inline void b2_one_step_back(const mb_b2_t *b2, mb_smem_entry_t *s)
{
    mb_sai_t ok[4];
    int32_t c = s->q[s->i];
    b2_extend(b2, &s->p, ok, 1);
    if (ok[c].size < (uint64_t)s->min_occ) { s->x = s->i + 1; s->stage = 1; }
    else {
        s->p = ok[c]; s->i--;
        b2_prefetch(b2, s->p.x[0]);
        b2_prefetch(b2, s->p.x[0] + s->p.size);
    }
}

static inline void b2_se_start(void *km, int32_t *ring, int32_t mask, int32_t front, int32_t *count, mb_smem_entry_t *a, int32_t i)
{
    mb_smem_entry_t *s = &a[i];
    ring[(front + (*count)++) & mask] = i;
    s->stage = 1;
    s->x = s->st;
    if (s->v->m < 64) { s->v->m = 64; s->v->a = (mb_sai_t*)krealloc(km, s->v->a, s->v->m * sizeof(mb_sai_t)); }
    if (s->v->a == 0) b2_map_oom(); /* only without a pool (km == 0): a pool abort()s itself */
}

/* n slots in a ring, each slot queued at most once; slots start empty and feed()
 * refills a slot as soon as its entry finishes (see mb_smem_feed_f). */
extern "C" void mb_b2_smem_feed(void *km, void *b2_, int32_t n, mb_smem_entry_t *a, mb_smem_feed_f feed, void *data) try
{
    b2_scope scope(B2_MAPPING);
    const mb_b2_t *b2 = (const mb_b2_t *)b2_;
    const mb_sai_t *pre = b2->pre.data();
    const int pre_len = b2->pre_len;
    int32_t cap = 1, mask, front = 0, count = 0, n_idle = 0, *ring, *idle;

    while (cap < n) cap <<= 1;
    mask = cap - 1;
    ring = Kmalloc(km, int32_t, cap);
    idle = Kmalloc(km, int32_t, n);
    if (ring == 0 || idle == 0) b2_map_oom();
    for (int32_t i = 0; i < n; ++i) {
        if (feed(data, &a[i], 0)) b2_se_start(km, ring, mask, front, &count, a, i);
        else idle[n_idle++] = i;
    }

    while (count > 0) {
        int32_t idx = ring[front];
        front = (front + 1) & mask, --count;
        mb_smem_entry_t *s = &a[idx];
        if (s->stage == 1) {
            int32_t i, xn;
            if (s->en - s->x < s->min_len) goto end_entry;   /* skips the re-queue */
            for (i = s->x, xn = -1; i < s->x + s->min_len; ++i)
                if (s->q[i] > 3) xn = i;
            if (xn >= 0) { s->x = xn + 1; }
            else {
                s->i = s->x + s->min_len - 1;
                if (pre_len && s->min_len >= pre_len) {
                    for (i = 0, s->kmer = 0; i < pre_len; ++i, s->i--)
                        s->kmer = s->kmer << 2 | s->q[s->i];
                    __builtin_prefetch(&pre[s->kmer]);
                    s->stage = 2;
                } else {
                    b2_set_intv(b2, s->q[s->i--], &s->p);
                    s->stage = 3;
                }
            }
        } else if (s->stage == 2 || s->stage == 5) {
            s->p = pre[s->kmer];
            if (s->p.size < (uint64_t)s->min_occ) {
                s->i += pre_len;
                b2_set_intv(b2, s->q[s->i--], &s->p);
            }
            b2_prefetch(b2, s->p.x[0]);
            b2_prefetch(b2, s->p.x[0] + s->p.size);
            s->stage++;
        } else if (s->stage == 3) {
            if (s->i < s->x) {
                b2_prefetch(b2, s->p.x[1]);
                b2_prefetch(b2, s->p.x[1] + s->p.size);
                s->i = s->x + s->min_len;
                s->stage = 4;
            } else b2_one_step_back(b2, s);
        } else if (s->stage == 4) {
            if (s->i == s->en) {
                s->p.info = (uint64_t)s->x << 32 | (uint32_t)s->i;
                Kgrow(km, mb_sai_t, s->v->a, s->v->n, s->v->m);
                if (s->v->a == 0) b2_map_oom();
                s->v->a[s->v->n++] = s->p;
                goto end_entry;
            } else {
                int32_t i, c = 3 - (int32_t)s->q[s->i];
                mb_sai_t ok[4];
                if (c >= 0) b2_extend(b2, &s->p, ok, 0);
                if (c >= 0 && ok[c].size >= (uint64_t)s->min_occ) {
                    s->p = ok[c]; s->i++;
                    b2_prefetch(b2, s->p.x[1]);
                    b2_prefetch(b2, s->p.x[1] + s->p.size);
                } else {
                    s->p.info = (uint64_t)s->x << 32 | (uint32_t)s->i;
                    Kgrow(km, mb_sai_t, s->v->a, s->v->n, s->v->m);
                    if (s->v->a == 0) b2_map_oom();
                    s->v->a[s->v->n++] = s->p;
                    if (c < 0) { s->x = s->i + 1; s->stage = 1; }
                    else if (pre_len && s->i - s->x - 1 >= pre_len) {
                        for (i = 0, s->kmer = 0; i < pre_len; ++i, s->i--)
                            s->kmer = s->kmer << 2 | s->q[s->i];
                        __builtin_prefetch(&pre[s->kmer]);
                        s->stage = 5;
                    } else {
                        b2_set_intv(b2, s->q[s->i--], &s->p);
                        s->stage = 6;
                    }
                }
            }
        } else if (s->stage == 6) {
            if (s->i < s->x + 1) { s->x = s->i + 1; s->stage = 1; }
            else b2_one_step_back(b2, s);
        }
        ring[(front + count++) & mask] = idx;
        continue;
end_entry: /* refill the finished slot, then idle slots, while there are jobs */
        idle[n_idle++] = idx;
        for (int fin = 1; n_idle > 0 && feed(data, &a[idle[n_idle - 1]], fin); fin = 0)
            b2_se_start(km, ring, mask, front, &count, a, idle[--n_idle]);
    }
    kfree(km, idle);
    kfree(km, ring);
} catch (const std::bad_alloc &) {
    b2_map_oom();
} catch (...) {
    b2_map_exception();
}

/* ------------------------------ SA lookup --------------------------------- */
/* Resolve SA indices to 2N positions via bwa-mem2's prefetch-pooled path. Each
 * a[i] becomes a unit SMEM (k=a[i], s=1); step==1 so no decimation, and the
 * coordArray comes back in input order. Throws std::bad_alloc if a buffer
 * here or in bwa-mem3 cannot grow. */
static void b2_sa_resolve(const mb_b2_t *b2, int64_t n, uint64_t *a)
{
    if (n <= 0) return;
    /* Thread-local reusable staging buffers: without --dbg-seed they grow
     * to the 4096 rows of a full seed_sa() call and then allocate nothing. */
    static thread_local std::vector<SMEM>    sm;
    static thread_local std::vector<int64_t> coord;
    if ((int64_t)sm.size()    < n) sm.resize(n);
    if ((int64_t)coord.size() < n) coord.resize(n);
    for (int64_t i = 0; i < n; i++) {
        std::memset(&sm[i], 0, sizeof(SMEM));
        sm[i].k = (int64_t)a[i];
        sm[i].s = 1;
    }
    int64_t dummy = 0, id = 0;
    fmi_seed_sa_prefetch(b2->fmi, sm.data(), coord.data(), &dummy, n,
                         /*max_occ=*/1, /*tid=*/0, &id);
    for (int64_t i = 0; i < n; i++) a[i] = (uint64_t)coord[i];
}

extern "C" void mb_b2_sa_batch(void *km, void *b2, int64_t n, uint64_t *a) try
{
    (void)km;
    b2_scope scope(B2_MAPPING);
    b2_sa_resolve((const mb_b2_t *)b2, n, a);
} catch (const std::bad_alloc &) {
    b2_map_oom();
} catch (...) {
    b2_map_exception();
}

/* ------------------------------ load / free ------------------------------- */

extern "C" void *mb_b2_load(const char *prefix)
{
    /* Nothing may unwind out of this extern "C" boundary into the C caller:
     * fmi_seed_open rethrows whatever the loader throws (std::bad_alloc in
     * practice), and the cache build allocates too. Out of memory ends the
     * process; anything else returns NULL. bwa-mem3's loader exit()s on
     * a missing or malformed file; that cannot be caught (see b2idx.h). */
    b2_scope scope(B2_LOADING);
    mb_b2_t *b2 = nullptr;
    try {
        b2 = new mb_b2_t();
        b2->fmi = fmi_seed_open(prefix);
        b2->cp_occ   = fmi_seed_cp_occ(b2->fmi);
        b2->count    = fmi_seed_count(b2->fmi);
        b2->sentinel = fmi_seed_sentinel(b2->fmi);
        b2_build_cache(b2, 10);   /* always 10-mers: the 12-mer table of mb_bwt_pre_len() is for the native index only */
        return b2;
    } catch (const std::bad_alloc &) {
        mb_b2_load_oom();
    } catch (const std::exception &e) {
        fprintf(stderr, "[ERROR] failed to load the bwa-mem3 index '%s': %s\n", prefix, e.what());
    } catch (...) {
        fprintf(stderr, "[ERROR] failed to load the bwa-mem3 index '%s'\n", prefix);
    }
    if (b2) { fmi_seed_close(b2->fmi); delete b2; } /* fmi_seed_close is NULL-safe */
    return nullptr;
}

extern "C" void mb_b2_destroy(void *b2_)
{
    mb_b2_t *b2 = (mb_b2_t *)b2_;
    if (!b2) return;
    fmi_seed_close(b2->fmi);   /* frees cp_occ / sa_ms_byte / sa_ls_word */
    delete b2;
}

/* The int64 at byte `off` of `fn`, or -1 if it cannot be read (every value
 * this is compared against is >= 0). */
static int64_t b2_read_i64_at(const char *fn, off_t off)
{
    FILE *fp = fopen(fn, "rb");
    if (!fp) return -1;
    int64_t v = -1;
    if (fseeko(fp, off, SEEK_SET) != 0 || fread(&v, 8, 1, fp) != 1) v = -1;
    fclose(fp);
    return v;
}

/* <prefix><suffix> at the prefix's full length: a fixed buffer would
 * truncate a long prefix that bwa-mem3 (which builds PATH_MAX paths) still
 * loads, hiding a valid regime. */
static std::string b2_path(const char *prefix, const char *suffix)
{
    return std::string(prefix) + suffix;
}

/* Cheap peek at <prefix>.bwt.2bit.64's SA sampling rate, without a full
 * mb_b2_load. The file stores ref_seq_len as the leading int64 (offset 0);
 * PR B2 appends sa_compx as a trailing int64 tag (see bwa_shm.cpp's
 * off_sent_for / FMI_search::load_index's disk-path tail detection, which
 * this mirrors). Solve for the sampling rate from the file size: for each
 * candidate u in [0, CP_SHIFT], compute the layout size the on-disk file
 * would have if it were sampled at 1<<u and tagged, and match it against the
 * actual size. No tail match -> a legacy pre-B2 index, which bwa-mem3 always
 * built at 1/8; accept it only when the size matches that exact untagged
 * layout, so a truncated or malformed file is not offered as an sa8-b2 regime
 * (which outranks native sa8). */
extern "C" int mb_b2_peek_sa_intv(const char *prefix) try
{
    b2_scope scope(B2_LOADING);
    const std::string fn_s = b2_path(prefix, ".bwt.2bit.64");
    const char *fn = fn_s.c_str();
    FILE *fp = fopen(fn, "rb");
    if (!fp) return -1;
    int64_t ref_len = 0;
    if (fread(&ref_len, 8, 1, fp) != 1) { fclose(fp); return -1; }
    fseeko(fp, 0, SEEK_END);
    off_t sz = ftello(fp);
    fclose(fp);
    /* Every layout spends at least one byte per base on cp_occ, so a ref_len
     * above the file size is a corrupt header; rejecting it also keeps the
     * size arithmetic below far from signed overflow. */
    if (ref_len <= 0 || sz < 0 || ref_len > (int64_t)sz) return -1;

    const int64_t HDR = 6 * 8; /* ref_seq_len + count[5] */
    int64_t cp = (ref_len >> CP_SHIFT) + 1;
    for (int u = 0; u <= CP_SHIFT; ++u) { /* find the u whose layout matches sz */
        int64_t ns = (ref_len >> u) + 1;
        off_t base = HDR + cp * (off_t)sizeof(CP_OCC) + ns * (1 + 4) + 8 /*sentinel*/;
        /* A size match alone is not enough: a corrupt tail, or another layout
         * whose size coincides (possible for very small references), must not
         * be offered. The trailing int64 must hold this u. */
        if (sz == base + 8 /*sa_compx tail*/ && b2_read_i64_at(fn, sz - 8) == (int64_t)u)
            return 1 << u;
    }
    const int legacy_u = 3; /* bwa-mem3's compile-time SA_COMPX */
    off_t legacy = HDR + cp * (off_t)sizeof(CP_OCC) + ((ref_len >> legacy_u) + 1) * (1 + 4) + 8 /*sentinel*/;
    return sz == legacy? 1 << legacy_u : -1; /* untagged legacy layout, or malformed */
} catch (const std::bad_alloc &) {
    mb_b2_load_oom();
    return -1; /* not reached */
} catch (...) {
    fprintf(stderr, "[ERROR] failed to inspect the bwa-mem3 index '%s'\n", prefix);
    return -1;
}

/* ---------------------- reference consistency check ----------------------- */

/* Sorted, disjoint, non-adjacent half-open runs: adjacent or overlapping input
 * runs are merged, so two descriptions of the same ambiguous positions compare
 * equal however each tool split them (bwa starts a new hole per character). */
typedef std::vector<std::pair<int64_t, int64_t> > b2_runs_t;
static void b2_runs_add(b2_runs_t &r, int64_t st, int64_t en)
{
    if (en <= st) return;
    if (!r.empty() && st <= r.back().second) { if (en > r.back().second) r.back().second = en; }
    else r.push_back(std::make_pair(st, en));
}

/* bwa's .pac byte holds 4 bases high-bits-first; an l2b word holds 32 bases
 * low-bits-first. Reversing the four 2-bit fields of each byte maps 8 .pac
 * bytes onto one l2b word. */
static uint8_t b2_rev2[256];
static void b2_rev2_init(void)
{
    for (int b = 0; b < 256; ++b)
        b2_rev2[b] = (uint8_t)((b >> 6 & 3) | (b >> 4 & 3) << 2 | (b >> 2 & 3) << 4 | (b & 3) << 6);
}

extern "C" int mb_b2_check_ref(const char *prefix, const l2b_t *l2b, int check_bases) try
{
    b2_scope scope(B2_LOADING);
    const std::string fn_s = b2_path(prefix, ".bwt.2bit.64");
    const char *fn = fn_s.c_str();
    const int64_t ref_len = b2_read_i64_at(fn, 0);
    const int64_t want = 2 * (int64_t)l2b->tot_len + 1;
    if (ref_len < 0) {
        fprintf(stderr, "[ERROR] could not read the reference length from bwa-mem3 index '%s'\n", fn);
        return -1;
    }
    if (ref_len != want) {
        fprintf(stderr, "[ERROR] bwa-mem3 index '%s' is for a %lld bp reference but the minibwa reference is %lld bp; "
                "the two indexes at '%s' are from different references -- rebuild the stale one\n",
                fn, (long long)((ref_len - 1) / 2), (long long)l2b->tot_len, prefix);
        return -1;
    }
    /* The vectors below can throw after bns_restore opened the .pac file. */
    std::unique_ptr<bntseq_t, void(*)(bntseq_t*)> bns(bns_restore(prefix), bns_destroy);
    if (!bns) return -1; /* bns_restore exits on malformed .ann/.amb, like the loader */
    int ret = 0;
    char why[512] = "";
    if (bns->l_pac != (int64_t)l2b->tot_len || (uint64_t)bns->n_seqs != l2b->n_ctg) {
        snprintf(why, sizeof why, "%d contig(s) / %lld bp in '%s.ann' vs %llu contig(s) / %llu bp in the minibwa reference",
                 bns->n_seqs, (long long)bns->l_pac, prefix, (unsigned long long)l2b->n_ctg, (unsigned long long)l2b->tot_len);
        ret = -1;
    }
    for (int t = 0; ret == 0 && t < bns->n_seqs; ++t) {
        const bntann1_t *a = &bns->anns[t];
        const l2b_ctg_t *c = &l2b->ctg[t];
        if (strcmp(a->name, c->name) != 0 || (uint64_t)a->len != c->len || (uint64_t)a->offset != c->off) {
            snprintf(why, sizeof why, "contig %d is '%s' (%lld bp) in '%s.ann' but '%s' (%llu bp) in the minibwa reference",
                     t + 1, a->name, (long long)a->len, prefix, c->name, (unsigned long long)c->len);
            ret = -1;
        }
    }
    /* Same layout is not the same sequence (e.g. a rotated or edited contig of
     * equal length), so compare every base. Both tools fill ambiguous runs with
     * their own random bases, so first require the same ambiguous positions,
     * then allow a base difference only inside them. Skipped when l2b was
     * itself rebuilt from this .pac/.amb: the two cannot differ. */
    b2_runs_t amb_bns, amb_l2b;
    if (ret == 0 && check_bases) {
        for (int i = 0; i < bns->n_holes; ++i)
            b2_runs_add(amb_bns, bns->ambs[i].offset, bns->ambs[i].offset + bns->ambs[i].len);
        for (uint64_t i = 0; i < l2b->n_ambi; ++i)
            b2_runs_add(amb_l2b, (int64_t)l2b->ambi[i].st, (int64_t)l2b->ambi[i].en);
        if (amb_bns != amb_l2b) {
            size_t k = 0;
            while (k < amb_bns.size() && k < amb_l2b.size() && amb_bns[k] == amb_l2b[k]) ++k;
            const int64_t at = k < amb_bns.size() && k < amb_l2b.size()? std::min(amb_bns[k].first, amb_l2b[k].first)
                             : k < amb_bns.size()? amb_bns[k].first : amb_l2b[k].first;
            snprintf(why, sizeof why, "the ambiguous (non-ACGT) bases differ near reference offset %lld", (long long)at);
            ret = -1;
        }
    }
    if (ret == 0 && check_bases && l2b->n_pac < ((uint64_t)bns->l_pac + 31) >> 5) { /* the word loop below reads that many */
        snprintf(why, sizeof why, "the minibwa reference holds %llu packed words, too few for %lld bp",
                 (unsigned long long)l2b->n_pac, (long long)bns->l_pac);
        ret = -1;
    }
    if (ret == 0 && check_bases && bns->l_pac > 0) {
        static const size_t CHUNK = 1 << 20; /* .pac bytes per read; a multiple of 8 */
        const int64_t l_pac = bns->l_pac, n_bytes = (l_pac + 3) / 4;
        std::vector<uint8_t> buf(CHUNK);
        size_t cur = 0; /* first ambiguous run not wholly before the current base */
        b2_rev2_init();
        if (fseeko(bns->fp_pac, 0, SEEK_SET) != 0) {
            snprintf(why, sizeof why, "'%s.pac' could not be read", prefix);
            ret = -1;
        }
        for (int64_t off = 0; ret == 0 && off < n_bytes; off += CHUNK) {
            const size_t want_b = (size_t)std::min<int64_t>(CHUNK, n_bytes - off);
            if (fread(buf.data(), 1, want_b, bns->fp_pac) != want_b) {
                snprintf(why, sizeof why, "'%s.pac' could not be read", prefix);
                ret = -1;
                break;
            }
            if (want_b & 7) memset(buf.data() + want_b, 0, 8 - (want_b & 7));
            for (size_t j = 0; ret == 0 && j < want_b; j += 8) {
                const int64_t w = (off + (int64_t)j) >> 3, base0 = w << 5;
                uint64_t v = 0;
                for (int k = 0; k < 8; ++k) v |= (uint64_t)b2_rev2[buf[j + k]] << (k << 3);
                uint64_t diff = v ^ l2b->pac[w];
                if (l_pac - base0 < 32) diff &= (1ULL << ((l_pac - base0) << 1)) - 1; /* bases past the end */
                while (diff) {
                    const int k = __builtin_ctzll(diff) >> 1;
                    const int64_t pos = base0 + k;
                    diff &= ~(3ULL << (k << 1));
                    while (cur < amb_l2b.size() && amb_l2b[cur].second <= pos) ++cur;
                    if (cur < amb_l2b.size() && amb_l2b[cur].first <= pos) continue; /* random fill on both sides */
                    snprintf(why, sizeof why, "the sequence differs at reference offset %lld", (long long)pos);
                    ret = -1;
                    break;
                }
            }
        }
    }
    if (ret != 0)
        fprintf(stderr, "[ERROR] the bwa-mem3 index at '%s' does not match the minibwa reference: %s; "
                "rebuild the stale index\n", prefix, why);
    return ret;
} catch (const std::bad_alloc &) {
    mb_b2_load_oom();
    return -1; /* not reached */
} catch (...) {
    fprintf(stderr, "[ERROR] failed to check the bwa-mem3 reference '%s'\n", prefix);
    return -1;
}

/* ------------------ FM-index content vs reference probe ------------------- */
/* mb_b2_check_ref binds .pac/.ann/.amb to l2b, but bwa-mem3 stores no
 * reference checksum that ties .bwt.2bit.64 to them, and a same-length FM
 * index of another reference passes its length check. Probe the loaded index
 * instead: backward-search B2_PROBE_N k-mers taken from l2b at evenly spaced
 * offsets and require each to occur, and to occur at its own offset when the
 * index holds exactly one copy. Windows touching an ambiguous run are skipped
 * (each tool fills those bases with its own random draw). This costs about
 * B2_PROBE_N * B2_PROBE_K cp_occ steps plus one SA lookup per unique k-mer.
 * It is a sample: an edit that no probed window covers goes unseen. */
static const int64_t B2_PROBE_N = 4096;
static const int64_t B2_PROBE_K = 32;

static inline int b2_l2b_base(const l2b_t *l2b, int64_t p)
{
    return (int)(l2b->pac[p >> 5] >> ((p & 31) << 1) & 3);
}

extern "C" int mb_b2_probe_ref(void *b2_, const l2b_t *l2b, const char *prefix) try
{
    b2_scope scope(B2_LOADING);
    const mb_b2_t *b2 = (const mb_b2_t *)b2_;
    const int64_t len = (int64_t)l2b->tot_len, k = B2_PROBE_K;
    if (len < k) return 0;
    std::vector<std::pair<int64_t, int64_t> > raw;
    raw.reserve(l2b->n_ambi);
    for (uint64_t i = 0; i < l2b->n_ambi; ++i)
        raw.push_back(std::make_pair((int64_t)l2b->ambi[i].st, (int64_t)l2b->ambi[i].en));
    std::sort(raw.begin(), raw.end());
    b2_runs_t amb;
    for (size_t i = 0; i < raw.size(); ++i) b2_runs_add(amb, raw[i].first, raw[i].second);

    const int64_t n_win = len - k + 1, n = std::min(B2_PROBE_N, n_win);
    std::vector<int64_t> uniq_pos;
    std::vector<uint64_t> uniq_sa;
    size_t cur = 0; /* first ambiguous run not wholly before st */
    int64_t st = 0;  /* never moves back, so neither does cur */
    for (int64_t i = 0; i < n; ++i) {
        st = std::max(st, n_win * i / n);
        const int64_t slot_en = n_win * (i + 1) / n;
        for (;;) { /* the first window from st clear of ambiguous bases */
            while (cur < amb.size() && amb[cur].second <= st) ++cur;
            if (cur < amb.size() && amb[cur].first < st + k) st = amb[cur].second;
            else break;
        }
        if (st >= slot_en) continue; /* this slot lies inside an ambiguous run */
        mb_sai_t ik, ok[4];
        b2_set_intv(b2, b2_l2b_base(l2b, st + k - 1), &ik);
        for (int64_t p = st + k - 2; p >= st && ik.size > 0; --p) {
            b2_extend(b2, &ik, ok, 1);
            ik = ok[b2_l2b_base(l2b, p)];
        }
        if (ik.size == 0) {
            fprintf(stderr, "[ERROR] the bwa-mem3 FM index '%s.bwt.2bit.64' does not encode the reference in '%s.pac': "
                    "the %lld-mer at reference offset %lld is absent; rebuild the bwa-mem3 index\n",
                    prefix, prefix, (long long)k, (long long)st);
            return -1;
        }
        if (ik.size == 1) { uniq_pos.push_back(st); uniq_sa.push_back(ik.x[0]); }
    }
    if (!uniq_sa.empty()) b2_sa_resolve(b2, (int64_t)uniq_sa.size(), uniq_sa.data()); /* not mb_b2_sa_batch: this is loading, not mapping */
    for (size_t j = 0; j < uniq_sa.size(); ++j)
        if ((int64_t)uniq_sa[j] != uniq_pos[j]) {
            fprintf(stderr, "[ERROR] the bwa-mem3 FM index '%s.bwt.2bit.64' does not encode the reference in '%s.pac': "
                    "the %lld-mer at reference offset %lld occurs at offset %lld instead; rebuild the bwa-mem3 index\n",
                    prefix, prefix, (long long)k, (long long)uniq_pos[j], (long long)uniq_sa[j]);
            return -1;
        }
    return 0;
} catch (const std::bad_alloc &) {
    mb_b2_load_oom();
    return -1; /* not reached */
} catch (...) {
    fprintf(stderr, "[ERROR] failed to check the bwa-mem3 FM index '%s'\n", prefix);
    return -1;
}

/* --------------------- Phase-2: bns + pac reconstruction ------------------ */
/* Loads bwa-mem3's bns (<prefix>.ann/.amb, opening <prefix>.pac) and slurps
 * the packed 2-bit reference into a heap buffer, so l2b_from_bns (l2bit.c)
 * can rebuild an in-memory l2b_t equivalent to <prefix>.l2b without minibwa
 * ever reading that file. The pac read size (l_pac/4+1 bytes) intentionally
 * undershoots the on-disk .pac file's true size (bwa-mem3's bns_dump always
 * writes l_pac/4+2 bytes: ceil(l_pac/4) data bytes plus a 1- or 2-byte tail
 * recording l_pac%4) -- l_pac/4+1 is always <= that, so the read never runs
 * past EOF, and it covers every byte _get_pac needs for i in [0, l_pac). */
extern "C" int mb_b2_load_bns(const char *prefix, void **bns_out, uint8_t **pac_out, int64_t *l_pac_out)
{
    b2_scope scope(B2_LOADING); /* C code only: nothing here throws */
    bntseq_t *bns = bns_restore(prefix);
    if (!bns) return -1;
    /* bwa-mem3 parses .ann/.amb coordinates without checking that they tile the
     * packed reference. With no .l2b to compare against, a contig that starts
     * past the previous one's end (or a hole outside the reference) would be
     * copied into l2b as is, so require contigs to partition [0, l_pac) in
     * order and every hole to lie inside it. */
    int64_t off = 0;
    for (int t = 0; t < bns->n_seqs; ++t) {
        const bntann1_t *a = &bns->anns[t];
        if (a->offset != off || a->len < 0 || a->len > bns->l_pac - off) {
            fprintf(stderr, "[ERROR] contig %d ('%s') in '%s.ann' is at offset %lld, length %lld; expected offset %lld within %lld bp\n",
                    t + 1, a->name, prefix, (long long)a->offset, (long long)a->len, (long long)off, (long long)bns->l_pac);
            bns_destroy(bns);
            return -1;
        }
        off += a->len;
    }
    if (bns->n_seqs <= 0 || off != bns->l_pac) {
        fprintf(stderr, "[ERROR] the contigs in '%s.ann' cover %lld bp, not the %lld bp reference\n",
                prefix, (long long)off, (long long)bns->l_pac);
        bns_destroy(bns);
        return -1;
    }
    for (int i = 0; i < bns->n_holes; ++i) {
        const bntamb1_t *h = &bns->ambs[i];
        if (h->offset < 0 || h->len < 0 || h->offset > bns->l_pac - h->len) {
            fprintf(stderr, "[ERROR] ambiguous run %d in '%s.amb' (offset %lld, length %lld) lies outside the %lld bp reference\n",
                    i + 1, prefix, (long long)h->offset, (long long)h->len, (long long)bns->l_pac);
            bns_destroy(bns);
            return -1;
        }
    }
    int64_t nbytes = bns->l_pac / 4 + 1;
    uint8_t *pac = (uint8_t*)calloc((size_t)nbytes, 1);
    if (!pac) mb_b2_load_oom();
    if (fread(pac, 1, (size_t)nbytes, bns->fp_pac) != (size_t)nbytes) {
        free(pac); bns_destroy(bns); return -1;
    }
    fclose(bns->fp_pac); bns->fp_pac = 0; /* bns_destroy would otherwise close it again */
    *bns_out = bns; *pac_out = pac; *l_pac_out = bns->l_pac;
    return 0;
}

extern "C" void mb_b2_free_bns(void *bns_, uint8_t *pac)
{
    bntseq_t *bns = (bntseq_t*)bns_;
    if (bns) bns_destroy(bns);
    free(pac);
}
