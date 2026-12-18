/* b2idx — minibwa seeding backed by the bwa-mem2/bwa-mem3 FM-index.
 *
 * THE PROTOTYPE. Swaps minibwa's native .mbw FM-index for bwa-mem2's
 * .bwt.2bit.64 checkpoint-occ index for the SEEDING step only (SMEM search +
 * suffix-array lookup). Everything downstream — chaining, extension, pairing,
 * SAM — is unchanged and keeps using minibwa's .l2b reference layer, because
 * the two indexes share the same 2N (forward + reverse-complement) SA
 * coordinate space (validated: resolved positions matched 99.25% incl. rbeg).
 *
 * The entry points mirror the minibwa FM-index seeding API (bwt.h) that
 * seed.c calls, so the swap is a branch on idx->b2:
 *   mb_bwt_cache      <-> (built inside mb_b2_load)
 *   mb_bwt_smem_batch <-> mb_b2_smem_batch   (per-entry min_len/min_occ/st/en)
 *   mb_bwt_smem_feed  <-> mb_b2_smem_feed    (the same, refilling slots via feed)
 *   mb_bwt_sa_batch   <-> mb_b2_sa_batch     (SA index -> 2N position, in place)
 *
 * Implementation is C++ (bwa-mem3's FMI_search is C++); this header is the
 * C-callable seam included by seed.c / map-algo.c. */
#ifndef MB_B2IDX_H
#define MB_B2IDX_H

#include "bwt.h"   /* mb_sai_t, mb_sai_v, mb_smem_entry_t (minibwa types) */
#include "l2bit.h" /* l2b_t, for mb_b2_check_ref */

#ifdef __cplusplus
extern "C" {
#endif

/* Load the bwa-mem2 FM-index at `prefix` (.bwt.2bit.64 + .amb/.ann/.pac) and
 * build the 10-mer SMEM cache over its cp_occ. Returns an opaque handle, or
 * NULL (with a message on stderr) if loading throws, e.g. on allocation
 * failure. A missing or malformed index file is not reported as NULL:
 * bwa-mem3's loader prints a diagnostic and exits the process. */
void *mb_b2_load(const char *prefix);

/* Check that the bwa-mem3 index at `prefix` describes the same reference as
 * `l2b` (minibwa's reference layer, which the cp_occ positions are resolved
 * against): the .bwt.2bit.64 length must be 2*l2b->tot_len+1, the .ann contigs
 * must match l2b's names, lengths and offsets, and, when `check_bases` is set,
 * the .amb ambiguous positions and every .pac base outside them must match l2b
 * (pass 0 when l2b was rebuilt from this .pac/.amb, which cannot differ). A
 * stale bwa-mem3 index left at the prefix otherwise leaves reads unmapped or
 * misplaced without an error. Returns 0 on a match; otherwise prints a diagnostic
 * to stderr and returns -1, including on C++ allocation failure. */
int mb_b2_check_ref(const char *prefix, const l2b_t *l2b, int check_bases);

/* Free the handle (deletes the FMI_search, which frees cp_occ / sa_*). */
void  mb_b2_destroy(void *b2);

/* Batched SMEM collection: exact structural port of mb_bwt_smem_batch, honoring
 * each entry's min_len / min_occ / st / en, appending mb_sai_t intervals to
 * a[i].v via the caller's kalloc pool `km`. Intervals are in the bwa-mem2 SA
 * space (x[0]/x[1] are bwa-mem2 SA-interval bounds). */
void  mb_b2_smem_batch(void *km, void *b2, int32_t n, mb_smem_entry_t *a);

/* mb_bwt_smem_feed without the text extension (pac): n slots; with feed, slots
 * start empty and feed() refills a slot as soon as its entry finishes (see
 * mb_smem_feed_f in bwt.h). mb_b2_smem_batch(km,b2,n,a) is
 * mb_b2_smem_feed(km,b2,n,a,0,0). */
void  mb_b2_smem_feed(void *km, void *b2, int32_t n, mb_smem_entry_t *a, mb_smem_feed_f feed, void *data);

/* Resolve n suffix-array indices in place: a[i] (bwa-mem2 SA index) -> a[i]
 * (position in the 2N concatenated reference), matching mb_bwt_sa_batch. Uses
 * bwa-mem2's prefetch-pooled get_sa_entries_prefetch. */
void  mb_b2_sa_batch(void *km, void *b2, int64_t n, uint64_t *a);

/* Cheaply read the SA sampling rate of the cp_occ index at `prefix`
 * (<prefix>.bwt.2bit.64) WITHOUT doing a full mb_b2_load. Returns the SA
 * interval (1<<sa_compx, e.g. 8 or 16), or -1 if the file is absent, unreadable,
 * matches neither the tagged nor the legacy 1/8 layout, or allocation fails. Used by
 * regime discovery to label/rank a cp_occ regime without paying the cost of
 * loading it. */
int mb_b2_peek_sa_intv(const char *prefix);

/* Phase-2 reference-layer reconstruction: load bwa-mem3's bns (<prefix>.ann +
 * <prefix>.amb) and slurp the packed 2-bit reference (<prefix>.pac) into a
 * heap buffer, so the cp_occ backend no longer needs minibwa's own <prefix>.l2b
 * file. `*bns_out` is an opaque bntseq_t* (declared void* here so this header
 * stays C-callable without pulling in bwa-mem3's bntseq.h); pass it to
 * l2b_from_bns (l2bit.h) or mb_b2_free_bns. Returns 0 on success, -1 on any
 * failure (nothing left allocated on failure). */
int mb_b2_load_bns(const char *prefix, void **bns_out, uint8_t **pac_out, int64_t *l_pac_out);

/* Free the bns handle and pac buffer produced by mb_b2_load_bns. Safe to call
 * after l2b_from_bns, which deep-copies everything it needs. */
void mb_b2_free_bns(void *bns, uint8_t *pac);

#ifdef __cplusplus
}
#endif
#endif
