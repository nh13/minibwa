CC=			gcc
CFLAGS=		-std=c99 -g -Wall -O3
CPPFLAGS=
LDFLAGS=
INCLUDES=
LOBJS=		kommon.o kalloc.o bwt.o l2bit.o options.o seed.o map-algo.o lchain.o align.o pe.o cs.o format.o \
			ksw2_extz2_sse.o $(EXTD2_OBJS) ksw2_ll_sse.o regime.o
AOBJS=		kthread.o libsais.o libsais64.o index.o bseq.o fr_fastq.o map-main.o fastmap.o
MALLOC_O=	mimalloc.o
PROG=		minibwa
LIBS=		-lpthread -lz -lm
ARCH=		$(shell uname -m)
omp=		$(shell printf '\043include <omp.h>\nint main(){return 0;}' | $(CC) -x c -fopenmp -o /dev/null - 2>/dev/null && echo "1" || echo "0")

ifneq ($(asan),)
	override CFLAGS+=-fsanitize=address
	override LDFLAGS+=-fsanitize=address
	override LIBS+=-ldl
endif

ifeq ($(omp),1)
	override CPPFLAGS+=-DLIBSAIS_OPENMP
	override CFLAGS+=-fopenmp
	override LIBS+=-fopenmp
endif

ifneq ($(gpl),0)
	AOBJS+=QSufSort.o bwtgen.o
	override CPPFLAGS+=-DUSE_GPL
endif

ifeq ($(mimalloc),0)
	MALLOC_O=
	override CPPFLAGS+=-DHAVE_KALLOC
endif

ifeq ($(ARCH), x86_64)
	override CFLAGS+=-msse4.2 -mpopcnt
endif

# Dual-gap extension (ksw_extd2): a dispatcher chooses AVX-512BW / AVX2 / SSE4.2
# at RUNTIME via __builtin_cpu_supports (one portable binary). The wide kernels
# only accelerate the gap-fill path; everything else delegates to the original
# 128-bit kernel (built as ksw2_extd2_ref.o). Non-x86 uses the original directly.
ifeq ($(ARCH), x86_64)
	EXTD2_OBJS= ksw2_extd2_dispatch.o ksw2_extd2_ref.o ksw2_extd2_avx2.o ksw2_extd2_avx512.o
else
	EXTD2_OBJS= ksw2_extd2_dispatch.o ksw2_extd2_ref.o
endif

# ===================== B2: compile-optional cp_occ seeding backend =========
# `make B2=1` links b2idx.o (minibwa's seeding leaves re-expressed over
# bwa-mem2/bwa-mem3's cp_occ FM-index) against a pre-built bwa-mem3 libbwa.a.
# b2idx.cpp is C++ (FMI_search is C++) and MUST be compiled with the same ISA
# shim macros / include path bwa-mem3 used to build libbwa.a or the FMI_search
# struct ABI mismatches. Override BWAMEM3_DIR to point at that checkout.
#
# Without B2=1: no b2idx.o, no libbwa.a link, no MB_HAVE_B2 -- native build is
# byte-for-byte the same command line as before this guard existed.
LINK       = $(CC)
LINK_FLAGS = $(CFLAGS)
B2OBJS     =
B3_DEPS    =
B3_LDLIBS  =
ifeq ($(B2),1)
	override CPPFLAGS += -DMB_HAVE_B2
	# b2idx.o compiles and the B2 link runs with $(CXX), make's built-in C++
	# compiler unless overridden (`make B2=1 CXX=...`); use the one that built
	# libbwa.a.
	BWAMEM3_DIR ?= ../bwa-mem3/main
# Fail fast with a clear message rather than an obscure -I / missing-libbwa.a
# error deep in the build. Only evaluated under B2=1, so a stock `make` is
# unaffected. Flush-left: a leading tab would make `$(error)` a recipe line.
ifeq (,$(wildcard $(BWAMEM3_DIR)/libbwa.a))
$(error B2=1 needs a pre-built bwa-mem3: no libbwa.a under BWAMEM3_DIR ($(BWAMEM3_DIR)); set BWAMEM3_DIR to a checkout containing libbwa.a)
endif
	# Phase-2 reference reconstruction: l2bit.c's l2b_from_bns (built via the
	# generic .c.o rule, not the b2idx.o-specific one below) needs bwa-mem3's
	# bntseq.h directly under MB_HAVE_B2, so extend INCLUDES for every .c
	# compile in a B2 build. Harmless for TUs that don't include it.
	override INCLUDES += -I$(BWAMEM3_DIR)/src
	UNAME_S := $(shell uname -s)
	ifneq (,$(filter arm64 aarch64,$(ARCH)))
		B3_ARCH_FLAGS = -DAPPLE_SILICON=1 -DCACHE_LINE_BYTES=128 \
		                -D__SSE__=1 -D__SSE2__=1 -D__SSE3__=1 -D__SSSE3__=1 \
		                -D__SSE4_1__=1 -D__SSE4_2__=1 -I$(BWAMEM3_DIR)/ext/sse2neon
	else
		# b2idx.cpp's occ leaf uses __builtin_popcountl, which is a software
		# popcount unless the hardware instruction is enabled; minibwa already
		# requires these on x86_64 (see CFLAGS above).
		B3_ARCH_FLAGS = -msse4.2 -mpopcnt
	endif
	# libbwa.a's FMI_search.o references libsais_build_fm_index(), which in
	# turn needs libsais{,64}_gsa_omp -- present in bwa-mem3's own libsais.o /
	# libsais64.o but NOT baked into libbwa.a itself, so link them explicitly.
	B3_LIBSAIS = $(BWAMEM3_DIR)/ext/libsais/src/libsais.o $(BWAMEM3_DIR)/ext/libsais/src/libsais64.o
	ifeq ($(UNAME_S),Darwin)
		LIBDEFLATE_PREFIX := $(shell brew --prefix libdeflate 2>/dev/null)
		ifneq (,$(wildcard /opt/homebrew/opt/libomp/lib/libomp.dylib))
			B3_OMP = -L/opt/homebrew/opt/libomp/lib -lomp
		else
			B3_OMP = -lomp
		endif
		B3_FRAMEWORKS = -framework Accelerate
		B3_EXTRA = -L$(LIBDEFLATE_PREFIX)/lib -ldeflate
	else
		B3_OMP = -fopenmp
		B3_FRAMEWORKS =
		B3_EXTRA = -ldeflate
		ifneq (,$(wildcard /usr/local/lib64/libdeflate.*))
			B3_EXTRA += -L/usr/local/lib64
		endif
	endif
	# zlib-ng: src/fast_reader.c's plain-gzip decode path is a direct (zng_*)
	# dependency of libbwa.a as of the combined B1+B2 bwa-mem3 -- the older
	# bwa-mem3 checkout the b2idx prototype was validated against predates
	# this, so it isn't in the prototype's Makefile. Use the vendored static
	# archive bwa-mem3 itself builds (ext/zlib-ng/build/libz-ng.a).
	B3_ZLIBNG = $(BWAMEM3_DIR)/ext/zlib-ng/build/libz-ng.a
	# The file inputs are split out as B3_DEPS so they are also prerequisites
	# of minibwa: rebuilding any of them in bwa-mem3 forces a relink.
	B3_DEPS   = $(BWAMEM3_DIR)/libbwa.a $(BWAMEM3_DIR)/ext/htslib/libhts.a $(B3_LIBSAIS) $(B3_ZLIBNG)
	B3_LDLIBS = $(B3_DEPS) $(B3_OMP) $(B3_FRAMEWORKS) $(B3_EXTRA)
	B2OBJS = b2idx.o
	LINK       = $(CXX)
	# Intentionally empty (native builds use LINK_FLAGS = $(CFLAGS)): under B2=1
	# the CFLAGS bits that matter at link are carried elsewhere -- any -fsanitize
	# rides in via $(LDFLAGS), and OpenMP/arch libs via $(B3_LDLIBS)/$(B3_OMP) --
	# so folding $(CFLAGS) in here would only re-add compile-only flags (and could
	# duplicate -fopenmp against the C++ linker). See the link recipe below.
	LINK_FLAGS =
	# bwa-mem3's libbwa.a pulls in its own libsais (needs the gsa_omp variant
	# above); linking minibwa's libsais.o/libsais64.o too would duplicate
	# symbols, so drop them from AOBJS. (`map` never builds an index, so this
	# only affects the unused `index` subcommand under a B2 build.)
	AOBJS := $(filter-out libsais.o libsais64.o,$(AOBJS))
endif
# ===========================================================================

# ===================== build-mode guard =====================================
# LOBJS/AOBJS/main.o are compiled with $(CPPFLAGS), which gains -DMB_HAVE_B2
# only under B2=1. The object names do not encode that flag, so toggling
# `make` <-> `make B2=1` without `make clean` would reuse stale objects and
# silently drop the cp_occ backend (the binary still links and runs, just with
# no sa*-b2 regime). Record the current mode in a stamp file, rewritten only
# when the mode actually changes; every $(CPPFLAGS) object depends on it, so a
# mode flip refreshes the stamp's mtime and forces those objects to recompile.
# mimalloc=0 is recorded too: it sets -DHAVE_KALLOC, and main.o calls mimalloc without it.
# A B2 mode also records the canonical BWAMEM3_DIR: l2bit.o and b2idx.o compile
# against its headers, so pointing at another bwa-mem3 checkout must recompile
# them rather than link objects built against checkout A with libbwa.a from B.
# force_build_mode is the first target rule in the file; without an explicit
# default goal, GNU make would otherwise silently adopt it as the thing a
# bare `make`/`make B2=1` builds instead of `all`.
.DEFAULT_GOAL := all
BUILD_MODE := $(if $(filter 1,$(B2)),b2:$(abspath $(BWAMEM3_DIR)),native)$(if $(filter 0,$(mimalloc)),:kalloc)
.PHONY: force_build_mode
force_build_mode:
.build-mode: force_build_mode
	@[ "$$(cat $@ 2>/dev/null)" = "$(BUILD_MODE)" ] || echo "$(BUILD_MODE)" > $@
$(LOBJS) $(AOBJS) $(B2OBJS) main.o: .build-mode
ifeq ($(B2),1)
l2bit.o: $(BWAMEM3_DIR)/src/bntseq.h # l2b_from_bns, compiled only under MB_HAVE_B2
# bwa-mem3 builds these; the empty recipe stops make's .c.o rule from
# "updating" bwa-mem3's libsais{,64}.o in place with this Makefile's flags.
$(B3_DEPS): ;
endif
# ===========================================================================

.SUFFIXES:.c .o
.PHONY:all clean depend test-b2 test-b2-exceptions test-b2-reference test-b2-seeding test

.c.o:
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

all:$(PROG)

# --- ksw_extd2 runtime ISA dispatch (keep below the default `all` target) ---
# original 128-bit ksw_extd2 under a private symbol (full-featured fallback)
ksw2_extd2_ref.o:ksw2_extd2_sse.c ksw2.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) -Dksw_extd2_sse=extd2_ref_impl ksw2_extd2_sse.c -o $@
# runtime dispatcher (defines ksw_extd2_sse)
ksw2_extd2_dispatch.o:ksw2_extd2_dispatch.c ksw2.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) ksw2_extd2_dispatch.c -o $@
ifeq ($(ARCH), x86_64)
ksw2_extd2_avx2.o:ksw2_extd2_wide.c ksw2_wide_simd.h ksw2.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) -mavx2 -Dksw_extd2_sse=ksw_extd2_avx2 ksw2_extd2_wide.c -o $@
ksw2_extd2_avx512.o:ksw2_extd2_wide.c ksw2_wide_simd.h ksw2.h
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) -mavx512bw -Dksw_extd2_sse=ksw_extd2_avx512 ksw2_extd2_wide.c -o $@
endif

b2idx.o:b2idx.cpp b2idx.h bwt.h l2bit.h kalloc.h $(BWAMEM3_DIR)/src/fmi_seed_api.h $(BWAMEM3_DIR)/src/bntseq.h
		$(CXX) -c -std=c++14 -O3 -g -Wall $(B3_ARCH_FLAGS) -I$(BWAMEM3_DIR)/src -I. $< -o $@

mimalloc.o:
		$(CC) -c -std=gnu11 -O3 -Wall -Wextra -DNDEBUG -DMI_MALLOC_OVERRIDE -DMI_OSX_INTERPOSE=1 -DMI_OSX_ZONE=1 -Imimalloc mimalloc/static.c -o $@

libminibwa.a:$(LOBJS)
		$(AR) -csru $@ $(LOBJS)

# $(LIBS) (-lz ...) MUST follow $(B3_LDLIBS): static libhts.a in there needs zlib
# resolved after it, or the B2 link fails on undefined zlib symbols. Native builds
# have an empty $(B3_LDLIBS), so this is just $(LIBS) at the end as before.
minibwa:libminibwa.a $(MALLOC_O) $(AOBJS) $(B2OBJS) $(B3_DEPS) main.o
		$(LINK) $(LINK_FLAGS) $(LDFLAGS) $(MALLOC_O) $(AOBJS) $(B2OBJS) main.o -o $@ -L. -lminibwa $(B3_LDLIBS) $(LIBS)

# cp_occ backend tests (test/b2-regime.sh): need a B2 build and the bwa-mem3
# executable that matches its libbwa.a. Under B2=1 a BWAMEM3_DIR without
# libbwa.a is already refused when the Makefile is read. The minibwa prerequisite
# is declared only under B2=1, so a wrong-mode call fails before it can relink
# minibwa or flip .build-mode.
ifneq ($(B2),1)
test-b2 test-b2-exceptions test-b2-reference test-b2-seeding:
		@echo "test-b2 needs a cp_occ build: make test-b2 B2=1 BWAMEM3_DIR=<bwa-mem3 checkout>" >&2; exit 1
else
test-b2:minibwa test-b2-exceptions test-b2-reference test-b2-seeding
		@[ -x "$(BWAMEM3_DIR)/bwa-mem3" ] || { echo "test-b2: no bwa-mem3 executable in BWAMEM3_DIR ($(BWAMEM3_DIR)); build it there first" >&2; exit 1; }
		MINIBWA=./minibwa BWAMEM3="$(BWAMEM3_DIR)/bwa-mem3" sh test/b2-regime.sh

# Rename only the BNS lifetime calls in the test object, so the helper can
# verify cleanup after throwing without replacing bwa-mem3's real loader, and
# l2bit.c's allocator calls, so it can fail them and count what is left.
test-b2-exceptions:minibwa
		@set -eu; work=$$(mktemp -d "$${TMPDIR:-/tmp}/minibwa-b2-exceptions.XXXXXX"); \
		trap 'rm -rf "$$work"' EXIT; \
		$(CXX) -c -std=c++14 -O3 -g -Wall $(B3_ARCH_FLAGS) -I$(BWAMEM3_DIR)/src -I. \
			-Dbns_restore=mb_test_bns_restore -Dbns_destroy=mb_test_bns_destroy b2idx.cpp -o "$$work/b2idx.o"; \
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) -Dmalloc=mb_test_malloc -Dcalloc=mb_test_calloc \
			-Drealloc=mb_test_realloc -Dfree=mb_test_free l2bit.c -o "$$work/l2bit.o"; \
		$(CXX) -std=c++14 -O3 -g -Wall $(LDFLAGS) -I$(BWAMEM3_DIR)/src -I. test/b2-exceptions.cpp \
			"$$work/b2idx.o" "$$work/l2bit.o" -L. -lminibwa $(B3_LDLIBS) $(LIBS) -o "$$work/check-exceptions"; \
		MINIBWA=./minibwa BWAMEM3="$(BWAMEM3_DIR)/bwa-mem3" CHECK_EXCEPTIONS="$$work/check-exceptions" sh test/b2-exceptions.sh

# Generated chunk-boundary, loader, same-FASTA ambiguity, FM-index probe and
# .ann coordinate checks.
test-b2-reference:minibwa
		@set -eu; work=$$(mktemp -d "$${TMPDIR:-/tmp}/minibwa-b2-reference-build.XXXXXX"); \
		trap 'rm -rf "$$work"' EXIT; \
		$(CXX) -std=c++14 -O3 -g -Wall $(LDFLAGS) -I. test/b2-reference.cpp b2idx.o \
			-L. -lminibwa $(B3_LDLIBS) $(LIBS) -o "$$work/check-reference"; \
		MINIBWA=./minibwa BWAMEM3="$(BWAMEM3_DIR)/bwa-mem3" CHECK_REFERENCE="$$work/check-reference" sh test/b2-reference.sh

# Intervals and SA positions of the cp_occ and native backends on a generated repetitive genome.
test-b2-seeding:minibwa
		@set -eu; work=$$(mktemp -d "$${TMPDIR:-/tmp}/minibwa-b2-seeding-build.XXXXXX"); \
		trap 'rm -rf "$$work"' EXIT; \
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) -I. test/seeding/check-b2.c -o "$$work/check-seeding.o"; \
		$(CXX) $(LDFLAGS) "$$work/check-seeding.o" b2idx.o -L. -lminibwa $(B3_LDLIBS) $(LIBS) -o "$$work/check-seeding"; \
		MINIBWA=./minibwa BWAMEM3="$(BWAMEM3_DIR)/bwa-mem3" CHECK_SEEDING="$$work/check-seeding" sh test/b2-seeding.sh
endif

# Run the ALT liftover-group suite. Each script builds its own fixtures, but several
# drive the api-test helpers, which live in their own Makefile and are not part of `all`
# -- without them those scripts fail on a fresh checkout. Set MB_STOCK to a stock
# minibwa to enable the no-.alt byte-identity comparisons; they are skipped without it.
# The scripts also need awk (the SAM assertions) and python3 (the fixture generators).
# Each script is syntax-checked first: sh runs a script up to a syntax error and can
# still exit 0.
test:minibwa
		@for t in awk python3; do \
			command -v $$t >/dev/null 2>&1 || { echo "ERROR: 'make test' needs $$t on PATH" >&2; exit 1; }; \
		done
		$(MAKE) -C api-test asan=$(asan)
		@if [ -z "$$MB_STOCK" ]; then \
			echo "NOTE: MB_STOCK unset -> the no-.alt byte-identity-vs-stock comparisons are SKIPPED."; \
			echo "      Set MB_STOCK=<path to a stock minibwa> to exercise that invariant."; \
		fi
		@d=$$(mktemp -d) || exit 1; fail=0; \
		for t in test/altlg/test-*.sh; do \
			printf '%s: ' "$$t"; \
			if sh -n "$$t" > "$$d/log" 2>&1 && sh "$$t" > "$$d/log" 2>&1; then echo PASS; \
			else echo FAIL; cat "$$d/log"; fail=1; fi; \
			rm -f "$$d/log"; \
		done; rm -rf "$$d"; exit $$fail

clean:
		rm -fr *.o a.out $(PROG) *~ *.a *.dSYM .build-mode

depend:
		(LC_ALL=C; export LC_ALL; makedepend -Y -- $(CFLAGS) $(DFLAGS) -- *.c *.cpp)

# ===================== optional zlib-ng =====================================
# `make ZLIBNG=<prefix>` links the static zlib-ng installed there instead of the
# system's zlib (-lz). It must be built with --zlib-compat; README.md says how.
# Only minibwa itself uses it: the api-test programs keep the system's zlib.
ifneq ($(strip $(ZLIBNG)),)
ifeq ($(B2),1)
$(error ZLIBNG can't be combined with B2=1: bwa-mem3 brings its own zlib-ng, whose internal functions have the same names)
endif
ZLIBNG_H   := $(abspath $(firstword $(wildcard $(ZLIBNG)/include/zlib.h)))
ZLIBNG_LIB := $(abspath $(firstword $(wildcard $(ZLIBNG)/lib/libz.a $(ZLIBNG)/lib64/libz.a)))
ifeq ($(and $(ZLIBNG_H),$(ZLIBNG_LIB)),)
$(error ZLIBNG=$(ZLIBNG) needs include/zlib.h and lib/libz.a (or lib64/libz.a); build zlib-ng with --static --zlib-compat and install it there)
endif
# Appended to the mode in .build-mode, so that changing ZLIBNG rebuilds.
BUILD_MODE += zlib-ng:$(ZLIBNG_LIB)
override CPPFLAGS := -I$(patsubst %/,%,$(dir $(ZLIBNG_H))) $(CPPFLAGS)
override LIBS := $(patsubst -lz,$(ZLIBNG_LIB),$(LIBS))
minibwa: $(ZLIBNG_LIB)
endif
# ===========================================================================

# Headers the makedepend block below does not list (it predates them):
# b2idx.h is included under MB_HAVE_B2, regime.h unconditionally.
seed.o map-algo.o regime.o:b2idx.h l2bit.h
map-algo.o map-main.o regime.o:regime.h
# main.o passes mimalloc an option by its enum value, so the two must be built from the same version.
main.o:mimalloc/mimalloc.h
mimalloc.o:$(wildcard mimalloc/*.[ch] mimalloc/*/*.[ch] mimalloc/*/*/*.[ch]) # all that static.c may include

# DO NOT DELETE

QSufSort.o: QSufSort.h
align.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h ksw2.h
bseq.o: bseq.h fr_fastq.h kommon.h
fr_fastq.o: fr_fastq.h
bwt.o: kommon.h kalloc.h bwt.h l2bit.h
bwtgen.o: QSufSort.h
cs.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h
fastmap.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h ketopt.h kseq.h
fastmap.o: kalloc.h
format.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h
index.o: libsais.h libsais64.h kommon.h ketopt.h mbpriv.h minibwa.h l2bit.h
index.o: bwt.h bseq.h
kalloc.o: kalloc.h
kommon.o: kommon.h
ksw2_extz2_sse.o: ksw2.h
ksw2_ll_sse.o: ksw2.h
kthread.o: kthread.h
l2bit.o: kommon.h l2bit.h md5.h kseq.h
lchain.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h ksort.h
libsais.o: libsais.h
libsais64.o: libsais.h libsais64.h
main.o: kommon.h mbpriv.h minibwa.h l2bit.h bwt.h bseq.h ketopt.h
map-algo.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h ksort.h
map-main.o: kommon.h mbpriv.h minibwa.h l2bit.h bwt.h bseq.h kalloc.h
map-main.o: kthread.h ketopt.h kseq.h
options.o: minibwa.h
pe.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h ksw2.h
regime.o: regime.h kommon.h bwt.h
seed.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h ksort.h
