# SA density and seeding backends

minibwa can trade memory for mapping speed along **two independent axes**. This
guide explains both, how to build the indexes for them, and which combination to
pick.

| Axis | Knob | What it changes |
|------|------|-----------------|
| **SA density** | `minibwa index -u INT` | How finely the suffix array is sampled (1/16, 1/8, …). Denser = faster SA lookups, more RAM. |
| **Seeding backend** | `--index-regime …-b2` (needs a `make B2=1` build and `-x sr`) | Whether seeding uses minibwa's native BWT or a bwa-mem2/bwa-mem3 **cp_occ** FM-index (an extra SMEM-layer speedup). |

The two are orthogonal: you can run either backend at either density. SA
*density* never changes the alignments — all native densities are byte-identical.
The two *backends* are not guaranteed identical: cp_occ differs from native for
~0.05% of reads (MAPQ-0 multimappers; see §4). Both axes primarily trade lookup
speed for memory.

---

## 1. SA density (`-u`)

The suffix array is sampled at a rate of `1/(1<<u)`. Sparser sampling stores
fewer SA entries (less RAM) but needs more BWT steps per lookup; denser sampling
is the reverse.

- `-u 4` → 1/16 (upstream's default; smallest RAM)
- `-u 3` → 1/8 (**the default** when `minibwa index` gets no `-u`) — ~12% faster
  mapping than 1/16 for ~+3 GB RAM
- `-u 2` → 1/4 (denser still; rarely worth it)

The rate is stored in the `.mbw` header, so **existing indexes keep working** —
only newly built indexes change. `-u 4` at map time is not a thing; density is
chosen at **index build time**. (`-u` on `minibwa map` is unrelated — there it
means "suppress unmapped".)

---

## 2. Regimes and the picker

A **regime** is one concrete (density, backend) choice for a given index prefix.
minibwa discovers the regimes available for an index and picks one automatically,
or you can force one.

```
minibwa map --list-regimes  ref reads_1.fq reads_2.fq     # show what's available
minibwa map --index-regime sa8   ref reads_1.fq reads_2.fq # force native 1/8
minibwa map -x sr --index-regime sa8-b2 ref reads_1.fq reads_2.fq # force cp_occ 1/8 (needs -x sr)
minibwa map --index-mem 32G ref reads_1.fq reads_2.fq     # auto-pick under a RAM cap
```

Regime names encode the density fraction and backend:

| Name | Backend | Sampling | Notes |
|------|---------|----------|-------|
| `sa16` | native BWT | 1/16 | smallest RAM; built with `-u 4` |
| `sa8`  | native BWT | 1/8  | the default density |
| `sa16-b2` | cp_occ | 1/16 | needs a co-located bwa-mem3 index; opt-in; `-x sr` only |
| `sa8-b2`  | cp_occ | 1/8  | needs a co-located bwa-mem3 index; opt-in; `-x sr` only |

**Auto-selection** (`--index-regime auto`, the default when you don't pass one)
picks the fastest native regime that fits the memory budget. The budget is
`min(host RAM, cgroup limit, --index-mem)`. If no preferred regime fits, it takes
the smallest-footprint regime that does fit; if nothing fits at all, `map` exits
with an error suggesting `--index-mem`, `--mmap` or a sparser `-u`. With `--mmap`,
the native regime whose SA is bundled in `ref.mbw` counts as fitting whatever its
size, because it is paged in on demand (each process still builds its own k-mer
table: 512 MB for a genome such as hg38, 32 MB below about 537 Mbp); a regime that reads an `.sa.uN` sidecar is
loaded into memory and must still fit. An explicit `--index-regime NAME` always
wins over auto.

**cp_occ is opt-in.** Auto-selection never picks a `-b2` regime, even when a
bwa-mem3 index sits at the prefix and even under `--mmap`; you get one only by
naming it, e.g. `-x sr --index-regime sa8-b2`. `--list-regimes` still shows them. A
prefix with *only* a bwa-mem3 index therefore needs `--index-regime`; without it
`map` exits with an error saying so. A cp_occ regime is always heap-loaded: with
`--mmap` minibwa warns, and processes do not share its index.

**Mode restriction:** the cp_occ (`-b2`) regimes are **short-read / paired-end
only** and **require a non-adaptive short-read mode**: usually `-x sr`, though
`--adap=no` with the default preset also qualifies. Naming one in adaptive mode
(the default `-x adap` preset, or `--adap=yes`) is an error before any mapping starts: adaptive
mode maps reads longer than the short-read cutoff (`-l`) in long-read mode, and
cp_occ has been validated on short reads only. With `--meth`, `--hic` or
`--long`/`-x lr`, naming one is rejected as well. The checks key on those flags,
not on read length.

---

## 3. Building indexes

### Native minibwa index

```
minibwa index ref.fa ref                 # default 1/8 (same as -u 3)
minibwa index -u 4 ref.fa ref            # 1/16 (~3 GB smaller, slower)
minibwa index -u 3,4 ref.fa ref          # BOTH densities in one pass
```

On a fresh index, `-u 3,4` builds the BWT **once** and writes the densest sampling
into `ref.mbw` plus a `ref.sa.u4` sidecar for the other density — so a single build
gives you both `sa8` and `sa16` regimes to choose between at map time, with no
duplicated BWT work. If a `ref.mbw` built from the same reference already exists,
it is reused with the density it has, and any other density goes to a sidecar:
after `-u 4`, `-u 3,4` adds `sa8` as `ref.sa.u3`. The regimes are the same, but
under `--mmap` only the bundled one is memory-mapped.

### cp_occ backend index (optional)

The `-b2` regimes reuse a **bwa-mem2/bwa-mem3 index built at the same prefix**:

```
bwa-mem3 index -p ref ref.fa             # cp_occ FM-index, co-located at prefix "ref"
```

The cp_occ SA sampling rate is fixed by the bwa-mem3 build (there is no `-u` on
`bwa-mem3 index`); it is surfaced in the regime name (`sa8-b2`, `sa16-b2`, …) and
shown by `minibwa map --list-regimes`.

minibwa's `-b2` seeding then loads `ref.bwt.2bit.64`/`.pac`/`.amb`/`.ann`. It
prefers a co-located `ref.l2b` for the reference layer (fast); if there is none,
or it is not a valid regular file (a FIFO or a truncated copy, say), it
reconstructs the reference from the bwa-mem3 index itself, so a bwa-mem3-only
index still maps. At load it checks that the bwa-mem3 index describes the same
reference as `ref.l2b` (total length, contig names and lengths, the ambiguous
positions, and every base outside them) and refuses a stale one with an error,
so rebuild both indexes after a reference change. Without a `ref.l2b` it instead
requires the `.ann` contigs to tile the reference from offset 0 and the `.amb`
runs to lie inside it. The contig names and lengths in the SAM header then come
from `.ann` alone, with nothing to compare them with: a stale `.ann` that tiles
the same sequence differently, or names its contigs differently, is not detected.
Rebuild all the bwa-mem3 files together.

bwa-mem3 stores no reference checksum, so nothing on disk ties
`ref.bwt.2bit.64` to `ref.pac`; a same-length FM index of another reference
(for example, left behind by an interrupted rebuild) passes every check above.
The loader therefore also probes the loaded FM index: it takes 4096 32-mers from
the reference at evenly spaced offsets, skipping any that touch an ambiguous
base, and requires each to occur in the FM index, at its own offset when it
occurs once. An unrelated reference fails at once, and so does a rotated or
reverse-complemented copy unless every probed 32-mer occurs more than once in the
FM index, since a repeated 32-mer is checked for presence only. A reference with
no 32-mer clear of ambiguous bases, such as one shorter than 32 bp, is not probed
at all. The probe is a sample: on a reference much longer than 4096 × 32 bp, an
edit of a few bases that no probed window covers goes undetected, so still
rebuild both indexes together. On hg38 the probe takes
about 20 ms (Apple M3 Ultra; 7-9 ms when repeated warm), against about 1 s to
load the FM index from a warm page cache.

The ambiguity comparison is strict. An importer without the terminal-run fix
(part of the distribution build as the `l2b-trailing-ambi` feature) drops an
ambiguous (non-ACGT) run at the very end of a contig, which bwa-mem3's `.amb`
records. A `ref.l2b` that such an importer wrote for a reference like hg38,
where chr1 ends in N, is therefore refused. Rebuild it with `minibwa index`
from a build that has the fix. Otherwise move `ref.l2b` aside for cp_occ
mapping; the loader then rebuilds the reference from the bwa-mem3 files, at the
cost of a slower load.

If memory runs out in cp_occ seeding while reads are being mapped, `map` prints
`[ERROR] out of memory while mapping with the bwa-mem3 index; the output is
incomplete` and exits with status 1. The output written so far is incomplete and
may stop in the middle of a record: discard it, and rerun with fewer threads or
a sparser regime. In a `mimalloc=0` build a full memory pool instead reports
`[morecore] insufficient memory` and aborts.

If memory runs out earlier, while the bwa-mem3 index is being discovered or
loaded, `map` prints `[ERROR] out of memory while loading the bwa-mem3 index` and
exits with status 1; it never falls back to another regime. (Rebuilding the
reference when there is no usable `ref.l2b` reports `out of memory loading the
cp_occ index` and aborts instead.) A `make B2=1` build
inspects a bwa-mem3 index at the prefix even when no `-b2` regime is named, so
such a run ends the same way if memory runs out during that brief check. (Reading
a usable `ref.l2b` is the exception: that loader is shared with the native regimes
and never prints this message. With its allocation checks, which the distribution
build has through the `l2b-bucket` feature, it treats the file as unusable, and the
reference is rebuilt from the bwa-mem3 files. Without them `map` may crash there.)

An index file that is missing, is not a regular file, or fails the checks made
during discovery (the header, size and trailer of `.bwt.2bit.64`), by contrast, only
makes the `-b2` regime unavailable, and native regimes are selected as before. Discovery
does not read the contents of `.pac`, `.amb` and `.ann`. If one of those is
truncated or damaged, the `-b2` regime is still listed, and naming it makes `map`
fail while loading instead of falling back to a native regime.

The cp_occ backend is **compile-optional** — it is present only in a
`make B2=1` build (linked against a bwa-mem3 `libbwa.a`). A stock `make` build
has no `-b2` regimes at all. The adapter is validated against bwa-mem3's seeding
facade version 2 (`FMI_SEED_API_VERSION 2` in `src/fmi_seed_api.h`, bwa-mem3
commit `36131819a`); `b2idx.cpp` refuses to compile against any other version.

A `make B2=1` build also changes `libminibwa.a`: its objects then call the
cp_occ backend, which is linked only into the `minibwa` executable. C programs
that link `libminibwa.a` (such as `api-test/`) need a native build; the
`api-test` Makefile refuses a B2 archive.

---

## 4. Which should I use?

Measured on hg38, 15M read pairs, 16 threads, warm cache (Apple M-series,
28 cores). Throughput is mapping-phase pairs/s; speedup is versus stock minibwa
(`sa16`, native 1/16) at the same thread count. Ordered fastest first.

These speeds predate two speedups that only the native index has: extending SMEMs
along the reference text and the 12-mer table. They have not been measured again,
so cp_occ's lead over native may now be smaller or gone. The native est. RAM
includes the 12-mer table.

| regime | index | sampling | est. RAM | pairs/s | speedup |
|--------|-------|----------|----------|---------|---------|
| `sa1-b2`  | cp_occ | 1/1  | 39 GB | 204,900 | 1.31× |
| `sa2-b2`  | cp_occ | 1/2  | 24 GB | 202,600 | 1.30× |
| `sa4-b2`  | cp_occ | 1/4  | 17 GB | 197,500 | 1.27× |
| `sa1`     | native | 1/1  | 55 GB | 191,400 | 1.23× |
| `sa2`     | native | 1/2  | 31 GB | 189,600 | 1.22× |
| `sa4`     | native | 1/4  | 19 GB | 185,900 | 1.19× |
| `sa8-b2`  | cp_occ | 1/8  | 13 GB | 182,600 | 1.17× |
| `sa16-b2` | cp_occ | 1/16 | 11 GB | 174,900 | 1.12× |
| `sa8`     | native | 1/8  | 13 GB | 174,400 | 1.12× |
| `sa16`    | native | 1/16 | 10 GB | 155,900 | 1.00× |

SA *density* never changes the alignments — it only trades RAM for lookup speed
(all native rows are byte-identical; cp_occ differs from native only in ~0.05%
of reads, MAPQ-0 multimappers, at every density). The speed curve **flattens
sharply past 1/4**: native 1/16 → 1/8 → 1/4 → 1/2 → 1/1 buys
1.00 → 1.12 → 1.19 → 1.22 → 1.23×, so 1/2 and 1/1 cost 2–6× the RAM of 1/8 for
almost nothing (they are included here for completeness, not as recommendations).

Rules of thumb:

- **Most users: the default, native 1/8 (`sa8`).** ~1.12× over 1/16 for ~+3 GB. Stock
  minibwa can build it too, with `minibwa index -u 3`.
- **Save memory:** 1/16 (`-u 4`, `sa16`; or `--index-mem` to cap
  auto-selection) — ~10 GB for hg38, ~10% slower than 1/8.
- **A bit more speed at similar RAM:** `sa4` (native 1/4, ~19 GB) is ~1.19×; past
  that the curve is flat, so denser native sampling is not worth the memory.
- **Possibly faster, if you can spare the bwa-mem3 index + a `make B2=1` build** (and
  name the regime with `-x sr`: cp_occ is never auto-selected): the cp_occ backend added ~5–12% over native at the same density before the native-only speedups above (≈5% at 1/8, ≈6% at
  1/4, ≈12% at 1/16). `sa8-b2` is the
  practical pick (~1.17×, 13 GB); `sa4-b2` (~1.27×, 17 GB) is the value sweet
  spot — it beats *native 1/1* (1.23×, 55 GB) at a third of the RAM. Note
  `sa16-b2` (cp_occ 1/16, 11 GB) ≈ `sa8` (native 1/8, 13 GB) in speed — cp_occ
  lets you drop a density notch at lower RAM.

Auto-selection deliberately **does not prefer** a native regime denser than 1/8
(they carry `speed_rank -1`, so the preferred pass skips them); its budget
fallback may still select one when no sparser regime fits. Force a specific
regime with `--index-regime` if you want one of them.

> **Note on cp_occ startup:** if `ref.l2b` is *absent*, the `-b2` backend
> reconstructs the reference from the bwa-mem3 index at load time — an O(genome)
> step that adds several seconds on a full genome. Keep the `.l2b` alongside the
> cp_occ index (the normal case) and startup is ~1s. Startup also grows with
> density (the SA is read at load): ~0.8s at 1/16 up to ~4–5s for a full 1/1 SA —
> negligible for large jobs, but it favours sparser sampling for tiny ones.

---

## Quick recipes

```
# Default, simplest — native 1/8:
minibwa index ref.fa ref
minibwa map -t 16 ref reads_1.fq reads_2.fq > out.sam

# Saves ~3 GB but maps ~10% slower — native 1/16:
minibwa index -u 4 ref.fa ref
minibwa map -t 16 --index-regime sa16 ref reads_1.fq reads_2.fq > out.sam

# Both densities from one build, then let RAM decide at map time:
minibwa index -u 3,4 ref.fa ref
minibwa map -t 16 --index-mem 11G ref reads_1.fq reads_2.fq > out.sam   # picks sa16

# cp_occ backend for short-read PE (needs a `make B2=1` binary; cp_occ must be named, with `-x sr`):
minibwa index ref.fa ref            # ref.l2b speeds the cp_occ load (see section 3 if a contig ends in N)
bwa-mem3 index -p ref ref.fa
minibwa map --list-regimes ref      # note the -b2 name it lists, and pass that name below
# sa8-b2 is a 1/8 bwa-mem3 build; replace it if yours is listed under another name:
minibwa map -t 16 -x sr --index-regime sa8-b2 ref reads_1.fq reads_2.fq > out.sam
```
