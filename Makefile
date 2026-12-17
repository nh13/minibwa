CC=			gcc
CFLAGS=		-std=c99 -g -Wall -O3
CPPFLAGS=
LDFLAGS=
INCLUDES=
LOBJS=		kommon.o kalloc.o bwt.o l2bit.o options.o seed.o map-algo.o lchain.o align.o pe.o cs.o format.o \
			ksw2_extz2_sse.o ksw2_extd2_sse.o ksw2_ll_sse.o
AOBJS=		kthread.o libsais.o libsais64.o index.o bseq.o map-main.o fastmap.o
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

.SUFFIXES:.c .o
.PHONY:all clean depend test

.c.o:
		$(CC) -c $(CFLAGS) $(CPPFLAGS) $(INCLUDES) $< -o $@

all:$(PROG)

mimalloc.o:
		$(CC) -c -std=gnu11 -O3 -Wall -Wextra -DNDEBUG -DMI_MALLOC_OVERRIDE -DMI_OSX_INTERPOSE=1 -DMI_OSX_ZONE=1 -Imimalloc mimalloc/static.c -o $@

libminibwa.a:$(LOBJS)
		$(AR) -csru $@ $(LOBJS)

minibwa:libminibwa.a $(MALLOC_O) $(AOBJS) main.o
		$(CC) $(CFLAGS) $(LDFLAGS) $(MALLOC_O) $(AOBJS) main.o -o $@ -L. -lminibwa $(LIBS)

# Run the ALT liftover-group suite. Each script builds its own fixtures, but several
# drive the api-test helpers, which live in their own Makefile and are not part of `all`
# -- without them those scripts fail on a fresh checkout. Set MB_STOCK to a stock
# minibwa to enable the no-.alt byte-identity comparisons; they are skipped without it.
# The scripts also need mawk (the SAM assertions call it by name; another awk will not
# do) and python3 (the fixture generators). Each script is syntax-checked first:
# sh runs a script up to a syntax error and can still exit 0.
test:minibwa
		@for t in mawk python3; do \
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
		rm -fr *.o a.out $(PROG) *~ *.a *.dSYM

depend:
		(LC_ALL=C; export LC_ALL; makedepend -Y -- $(CFLAGS) $(DFLAGS) -- *.c *.cpp)

# DO NOT DELETE

QSufSort.o: QSufSort.h
align.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h ksw2.h
bseq.o: bseq.h kommon.h kseq.h
bwt.o: kommon.h kalloc.h bwt.h
bwtgen.o: QSufSort.h
cs.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h
fastmap.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h ketopt.h kseq.h
fastmap.o: kalloc.h
format.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h
index.o: libsais.h libsais64.h kommon.h ketopt.h mbpriv.h minibwa.h l2bit.h
index.o: bwt.h bseq.h
kalloc.o: kalloc.h
kommon.o: kommon.h
ksw2_extd2_sse.o: ksw2.h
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
seed.o: mbpriv.h minibwa.h l2bit.h bwt.h kommon.h bseq.h kalloc.h ksort.h
