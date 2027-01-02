
<!-- DISTRO:BEGIN -->
> ⚡ **Benchmark numbers are hidden pending re-measurement** — the distribution's feature set has changed since they were last measured (2026-09-06).

> **This is a downstream build of [lh3/minibwa](https://github.com/lh3/minibwa).**
> It carries changes upstream declined, plus a few not yet offered. Upstream remains the source
> of truth for everything else.
>
> **Install from a release tag, not from a branch.** Tags such as `v0.6-nh13.1` are immutable;
> the `dist` branch is rebuilt and force-pushed whenever upstream or a feature changes, and will
> rewind under you. `minibwa version` reports the downstream version, and it appears in the
> `@PG VN:` tag of every SAM file this build writes, so output is always traceable to the build
> that produced it.
>
> Bug reports for anything in the table below belong here, not upstream.
> Changes investigated and deliberately not shipped are in [`GRAVEYARD.md`](GRAVEYARD.md).

| feature | upstream | status | output | summary |
|---|---|---|---|---|
| `ops-distro` | — | unsubmitted | identical | the settings, tooling and workflows that build this distribution |
| `ll-affine-reassoc` | [lh3/minibwa#37](https://github.com/lh3/minibwa/pull/37) | rejected | identical | reassociate the affine-gap recurrence in ksw2_ll for arm64 |
| `ll-avx2` | — | unsubmitted | identical | 32-lane AVX2 ksw_ll_u8 for mate rescue, selected at run time on x86 CPUs with AVX2 (1.17-1.19x rescue kernel at 150-250 bp); x86-only, so arm64 is unchanged |
| `ksw2-extension-kernels` | [lh3/minibwa#64](https://github.com/lh3/minibwa/pull/64) | open | identical | shuffle-LUT prepass, one-vext rail shift, 16-wide exact-max and NEON BIT direction bytes in ksw2_extd2/extz2; +11% HiFi and +10% ONT on arm64, +7% on x86 |
| `single-copy-parser` | — | unsubmitted | identical | read FASTQ records with a single copy instead of two; 0.67-1.24 pp whole-stack ladder increment |
| `index-threads-v2` | — | unsubmitted | identical | parallelize the SA-to-BWT pipeline (OpenMP, gated on the existing LIBSAIS_OPENMP probe) |
| `extd2-avx512` | [lh3/minibwa#20](https://github.com/lh3/minibwa/pull/20) | open | identical | AVX2/AVX-512 ksw_extd2 with runtime dispatch; pays on HiFi/ONT |
| `radix-key-width` | — | unsubmitted | identical | right-size klib radix key widths -- 5-byte genome-coordinate and 4-byte int32 chain-score sorts; byte-identical, 1.5-4.9x per-sort but <~1% of map CPU |
| `radix-skip-digit` | — | unsubmitted | identical | klib radix sort skips levels where every key shares the digit |
| `inline-appenders` | [lh3/minibwa#32](https://github.com/lh3/minibwa/pull/32) | rejected | identical | format SAM/PAF records with inline appenders; with parallel-encode worth +3.7 pp at the default -K on wgs-1M but ~0 above ~10M pairs (input-size dependent, see notes) |
| `parallel-encode` | [lh3/minibwa#33](https://github.com/lh3/minibwa/pull/33) | open | identical | format SAM/PAF in the mapping step instead of the output thread; relocates work rather than removing it, so it pays only on inputs small enough to be starvation-bound |
| `meth-cleanups` | [lh3/minibwa#19](https://github.com/lh3/minibwa/pull/19) | rejected | identical | a --meth CI test; documents the mb_align1_inv strand flip and b_ts (comments only) |
| `meth-sam-tags` | [lh3/minibwa#15](https://github.com/lh3/minibwa/pull/15) | open | conditional | emit Bismark-compatible XR/XG/XM tags |
| `soft-clip-penalty` | [lh3/minibwa#13](https://github.com/lh3/minibwa/pull/13) | rejected | conditional | 5'/3' soft-clip penalty (-L) |
| `submem-ablation` | [lh3/minibwa#12](https://github.com/lh3/minibwa/pull/12) | rejected | conditional | expose --max-sub-occ and --min-sub-occ ablation flags |
| `sa-default-u3` | — | unsubmitted | identical | default the SA sample rate to 1/8 (-u 3); the mapping phase is ~12% faster on hg38 for ~+3 GB RAM, all native densities byte-identical |
| `sa-regime-picker` | — | unsubmitted | identical | --index-regime picker with auto speed/memory selection over byte-identical native SA densities (--index-mem, --list-regimes) |
| `cp-occ-backend` | — | unsubmitted | conditional | compile-optional cp_occ (bwa-mem2/mem3 FM-index) seeding backend (make B2=1); ~5-12% faster at matched density, differs from native for ~0.05% of reads (MAPQ-0 multimappers) |
| `sa-batch-128` | — | unsubmitted | identical | raise the SA-lookup batch depth in mb_anchor 20 -> 128 so more SA walks overlap; +1.9% WGS / +3.9% HiFi on arm64, +0.5% on x86 AVX2 |
| `popcount-rank` | — | unsubmitted | identical | count BWT occurrences with popcount instead of the byte-count table |
| `exact-run-score` | — | unsubmitted | identical | score runs of exact matches in one step in mb_update_extra() when there is no log_gap and the diagonal is uniform and non-negative, finding the end of a run 8 bases at a time |
| `hit-prefetch` | — | unsubmitted | identical | prefetch the reference window of short-read hits before mb_align1() extracts it |
| `rescue-kmer-once` | — | unsubmitted | identical | build the mate-rescue 7-mer tables once per mate and strand instead of once per rescue window |
| `rescue-kmer-bound` | — | unsubmitted | identical | skip mate-rescue windows whose 7-mer hits rule out a rescue score, before ksw_ll runs; the hits are counted in the same pass over the window as those of the ungapped check (that pass: 1.4% less CPU time on short-read pairs) |
| `log-gap-polarity` | — | unsubmitted | conditional | score the inverted segment of a long read with log gaps, as mb_align1() does, and drop an INV hit covered by a regular hit on the same strand |
| `mate-rescue-log-gap` | — | unsubmitted | conditional | use the rescued read's mode for maximum-segment gap rescoring, matching regular alignment |
| `l2b-bucket` | — | unsubmitted | identical | narrow contig and ambiguity lookups with an in-memory 1Mb bucket index; the saved reference format is unchanged |
| `l2b-decode` | — | unsubmitted | identical | decode four packed reference bases per lookup through a 256-entry table, preserving scalar handling of unaligned ends and ambiguity masking |
| `l2b-trailing-ambi` | [lh3/minibwa#85](https://github.com/lh3/minibwa/pull/85) | open | conditional | record ambiguous and soft-mask runs through contig ends; rebuild existing .l2b indexes to correct their intervals |
| `alt-liftgroup` | — | unsubmitted | conditional | ALT-aware mapping via post-extension liftover groups |
| `sam-pos-64bit` | — | unsubmitted | conditional | print SAM positions past 2^31 in full instead of truncated to 32 bits; TLEN is 0 if it does not fit |
| `map-exit-code` | — | unsubmitted | identical | map and mem exit 1 instead of 0 when a read or write fails, and a bad read path no longer overwrites the -o file |
| `soft-clip-penalty-rescue` | — | unsubmitted | conditional | apply the 5'/3' soft-clip penalty (-L) to mates placed by mate rescue |
| `map-scoring` | — | unsubmitted | conditional | reject map scores that crash ksw2 or overflow its 8-bit lanes, and order the -O/-E pairs so that alignments are optimal |
| `extd2-thread-scratch` | — | unsubmitted | identical | reuse the 128-bit ksw_extd2 kernel's working memory across calls on each thread instead of allocating it every call (on x86, the AVX2/AVX-512 gap-fill kernels still allocate); about 1-2% faster on short reads and 0.5-1% on long reads |
| `extd2-max-on-demand` | — | unsubmitted | identical | in ksw_extd2's exact-maximum mode, find the position of an anti-diagonal's maximum only when the maximum rises or the Z-drop test could pass |
| `max-occ-range` | — | unsubmitted | conditional | reject a -c (max seed occurrences) that is out of range or not a number; a negative one could corrupt memory while mapping |
| `chaining-cleanups` | — | unsubmitted | identical | backtrack chains once instead of twice, copy anchors once instead of three times, and stop computing chain peak scores that nothing reads; 0.3-0.5% less wall time on HG002 WGS, HiFi and ONT reads |
| `never-purge` | — | unsubmitted | identical | map and mem keep freed memory for the next batch instead of returning it to the OS; 0.6% less wall time on WGS and 1.1% on HiFi reads (M3 Ultra); set MIMALLOC_PURGE_DELAY=1000 for the old behaviour |
| `early-first-batch` | — | unsubmitted | conditional | read the first batch while the index loads, and start -x lr and other single-end modes with small batches (about 5% less time for 1M short-read pairs or 11x 10k HiFi reads); in a single input file, a malformed record at the start of a batch no longer ends the input |
| `ll-neon` | — | unsubmitted | identical | faster ksw_ll for mate rescue on arm64 (1.53-1.77x rescue kernel when most windows don't match, 1.28-1.47x when all do; about 3% less wall time on 150 bp WGS; M3 Ultra, Apple clang); the 16-bit loop also serves the inversion checks in align.c; arm64-only, so the code for x86 is unchanged |
| `extd2-early-stop` | — | unsubmitted | identical | stop a dual-gap extension once no later cell can raise the maximum or reach the read end with a better score |
| `zlib-ng` | — | unsubmitted | identical | optional `make ZLIBNG=<prefix>` to link zlib-ng instead of the system's zlib, for faster gzip input; lh3/minibwa#28 measured 7% less wall time at -t 96 and none at -t 32 or below, on upstream without single-copy-parser |
<!-- DISTRO:END -->

[![GitHub Downloads](https://img.shields.io/github/downloads/lh3/minibwa/total.svg?style=social&logo=github&label=Download)](https://github.com/lh3/minibwa/releases)
[![Bioconda](https://img.shields.io/conda/dn/bioconda/minibwa.svg?style=flag&label=bioconda)](https://bioconda.github.io/recipes/minibwa/README.html)
[![Homebrew](https://img.shields.io/homebrew/v/minibwa)](https://formulae.brew.sh/formula/minibwa)
[![Build Status](https://github.com/lh3/minibwa/actions/workflows/build.yml/badge.svg)](https://github.com/lh3/minibwa/actions)
[![preprint](https://img.shields.io/badge/arXiv-2606.15357-blue)](https://arxiv.org/abs/2606.15357)

## Getting Started
```sh
git clone https://github.com/lh3/minibwa
cd minibwa && make

# with test data
./minibwa index test/chrM-human.fa.gz chrM-human              # index the genome
./minibwa map chrM-human test/chrM-read_?.fa.gz > aln.sam     # align and output in SAM

# other examples without test data
minibwa map -ft16 ref.index long-read.fq > aln.paf            # align long reads
minibwa map --hic ref.index reads.interleaved.fq > aln.sam    # align Hi-C short reads

# align *directional* bisulfite sequencing (BS-seq) reads
minibwa index --meth -t8 ref.fa                               # generate BS-seq index
minibwa map --meth ref.fa read1.fq read2.fq > aln.sam         # map BS-seq reads
```

## Introduction

Minibwa aligns short reads against a reference genome. It is the successor of
[bwa-mem][bwa] with a different algorithm. Minibwa is over three times as fast as the
original bwa-mem and twice as fast as [bwa-mem2][bwa-mem2] at comparable accuracy. While
minibwa works with accurate long reads, [minimap2][mm2] is more robust under high
error rate.

Minibwa is a hybrid of bwa-mem and minimap2: it indexes the genome with
Burrow-Wheeler Transform (BWT), finds variable-length seeds like bwa-mem, and
performs chaining and SIMD-based nucleotide alignment with the minimap2
algorithm. Minibwa speeds up bwa-mem2 further with additional prefetch for
seeding, new heuristics to skip unnecessary mate rescue and reduced effort in
highly repetitive regions where reads would often be wrongly mapped due to
structural changes anyway.

## Users' Guide

### Intended use cases

Minibwa is designed for mapping short reads and accurate long reads. It does
not support spliced alignment and has not been tuned for aligning long contigs.
Alternate contigs are supported: pass the bwa-style ALT file with `--alt
<idx>.alt` and ALT hits are reconciled with their primary counterparts, so an
ALT copy of a locus no longer collapses the primary's mapping quality. ALT-aware
mapping is off unless `--alt` is given; a `<idx>.alt` beside the index is not
loaded on its own. Use a file made against the index in use. Minibwa refuses one
whose contig names or lengths do not match, or whose `@SQ` `M5` tag differs from
the MD5 of that contig in the index; on a contig with ambiguous bases recorded in
the index, a differing `M5` is only a warning. A file without `M5` tags is not
checked for sequence, so one made against a different reference with the same names
and lengths loads.

### Installation

Minibwa requires either SSE4.2 on x86 CPUs or NEON on ARM. It depends on
[zlib][zlib] installed on your system and also includes slightly modified
source code of [mimalloc][mimalloc] and [libsais][libsais] which optionally
uses OpenMP for multi-threading. You can build minibwa with
```sh
make             # automatically detect OpenMP and arm64 vs. x86_64
make omp=0       # disable multi-threading in libsais (no effect on mapping)
make gpl=0       # disable GPL'd code for low-memory BWT building (no effect on mapping)
make mimalloc=0  # disable mimalloc and use the system malloc+kalloc instead
make ZLIBNG=dir  # link the zlib-ng installed in dir instead of the system zlib; see below
```
This produces a single binary `minibwa` which you can copy to your `PATH`.

#### Optional: zlib-ng for gzip'd input at high thread counts

Minibwa can read gzip'd files with [zlib-ng][zlib-ng], which decompresses
faster than zlib on Linux. Alignments are the same. It only helps when
decompression can't keep up with the mapping threads: on a 96-core Graviton4
with one interleaved `.gz`, upstream minibwa took 7% less time at `-t 96`, 1%
less at `-t 64` and the same at `-t 32` or fewer. This fork reads FASTQ faster
than upstream, so expect less. On macOS, keep the system zlib, which was faster
than zlib-ng on Apple silicon.

Minibwa does not include zlib-ng. Build it as a static library with zlib's API
(`--zlib-compat`) and give `make` the directory you installed it in:
```sh
curl -L https://github.com/zlib-ng/zlib-ng/archive/refs/tags/2.3.3.tar.gz | tar xz
(cd zlib-ng-2.3.3 && ./configure --static --zlib-compat --prefix="$HOME/zlib-ng" && make -j8 && make install)
make ZLIBNG="$HOME/zlib-ng"
```
The directory needs `include/zlib.h` and `lib/libz.a` (or `lib64/libz.a`), and
its path can't contain spaces. zlib-ng is then part of the `minibwa` binary, so
it isn't needed at run time. To check, `strings minibwa | grep zlib-ng` prints a
version. Running `make` without `ZLIBNG` goes back to the system zlib. `ZLIBNG`
can't be combined with `B2=1`.

### Usage

Like bwa-mem, minibwa requires to index the genome before read alignment.

#### Indexing

You can index the reference genome with
```sh
minibwa index -t8 ref.fa     # index with 8 threads, using 18N RAM (N is the genome size)
minibwa index ref.fa prefix  # use a different index prefix instead of ref.fa
minibwa index -l ref.fa      # use less memory at the cost of performance
minibwa index --meth ref.fa  # generate BS-seq index
```

> **minibwa samples the suffix array at 1/8 by default (`-u 3`).** Mapping is
> ~12% faster in the mapping phase on hg38 (measured: 1/8 is 1.12× the 1/16
> map-phase throughput); the index and peak RAM grow by ~3 GB (≈9 → ≈12 GB).
> Build with `minibwa index -u 4` for the previous 1/16 index (smaller, ~12%
> slower). Denser than 1/8 (`-u 2`/`-u 1`) is **not** recommended for routine
> use: the speed gain flattens sharply (≈1.19–1.23×) while RAM grows 2–6×, so
> the extra memory buys little.

Minibwa generates two files: `ref.fa.l2b` for 2-bit encoded reference genome
sequences and `ref.fa.mbw` for BWT and sampled suffix array. In the `--meth`
mode, minibwa additionally generates `ref.fa.meth.mbw` for the BWT of the
3-base genome.

#### Mapping

By default, minibwa dynamically changes multiple internal parameters based on
individual read lengths. It works for both short and accurate long reads.
```sh
minibwa map -t8 ref.fa read1.fq read2.fq    # map paired-end reads and output SAM
minibwa map -ft8 ref.fa read.fa.gz          # map single-end or long reads; output PAF
minibwa map --hic ref.fa hic1.fq hic2.fq    # map Hi-C short reads
minibwa map --meth ref.fa read1.fq read2.fq # map BS-seq reads; requiring "index --meth"
```
Note in the default adaptive mode, `-g`/`-w`/`-W`/`-N`/`-m`/`-s` only changes
the short-read setting; the long-read setting is fixed. This mode is disabled
with `--adap=no` or when `-x sr` or `-x lr` is specified.

#### Mapping with legacy bwa-mem CLI

Minibwa also provides legacy bwa-mem command-line interface (CLI) via the `mem` subcommand.
However, due to algorithm and parameter differences, many bwa-mem options are ignored.
The output minibwa alignment is also not identical to bwa-mem.

## Developers' Guide

Minibwa provides basic APIs for loading index and aligning reads.
[api-test/ex-one.c](api-test/ex-one.c) shows an example to align each read
independently; [api-test/ex-batch.c](api-test/ex-batch.c) aligns multiple reads
in batch, which is faster and also supports paired-end mapping.

`mb_opt_t` is allocated by the caller and filled in by `mb_opt_init()`, so its
layout is part of the library's ABI. New fields are to be appended at the end of
the struct, but any change to it still changes its size: rebuild programs that
use the library against the matching `minibwa.h` whenever `libminibwa.a` changes.

[dev.md](dev.md) explains how minibwa differs from BWA-MEM and minimap2.

## License

Minibwa is distributed under the MIT license. It also incorporates source code
from the following projects:

 * libsais: Apache 2 License. Copyright (c) 2021-2025 Ilya Grebnov
 * mimalloc: MIT License. Copyright (c) 2018-2026 Microsoft Corporation, Daan Leijen

The master branch is optionally built on the following projects:

 * QSufSort: HPND License. Copyright (c) 1999 N. Jesper Larsson
 * bwtgen: GPL 2 License. Copyright (c) 2004 Wong Chi Kwong

Notably, the master branch includes GPL'd [bwtgen.c](bwtgen.c) for low-memory
BWT construction. If you compile this file, which is the default, the resulting
binary will be GPL'd. You can disable the low-memory algorithm with `make
gpl=0` to generate non-GPL binary. The [Apache2 branch][apache2] does not
include GPL'd source code.

## Limitations

* Minibwa does not work with noisy long reads or spliced RNA-seq reads.
* Minibwa does not support undirectional bisulfite sequencing data.

[apache2]: https://github.com/lh3/minibwa/tree/Apache2
[zlib]: https://zlib.net/
[zlib-ng]: https://github.com/zlib-ng/zlib-ng
[mimalloc]: https://github.com/microsoft/mimalloc
[libsais]: https://github.com/IlyaGrebnov/libsais
[bwa]: https://github.com/lh3/bwa
[mm2]: https://github.com/lh3/minimap2
[bwa-mem2]: https://github.com/bwa-mem2/bwa-mem2
