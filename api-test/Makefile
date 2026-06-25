CC=			gcc
CFLAGS=		-std=gnu99 -Wall -O3
EXE=		mbmap-one mbmap-batch ex-lift-check ex-place-check ex-group-check ex-selsub-check

# Match the sanitizer libminibwa.a was built with (the root Makefile passes
# asan=$(asan)); an instrumented archive will not link without its runtime.
ifneq ($(asan),)
	override CFLAGS+=-fsanitize=address
	override LDFLAGS+=-fsanitize=address
endif

# libminibwa.a may contain OpenMP code (parallel BWT construction), so the
# example programs must link the OpenMP runtime. Mirror the parent Makefile's
# detection so the setting matches the library that was built.
UNAME_S=	$(shell uname -s)
ifeq ($(UNAME_S),Darwin)
	LIBOMP_PREFIX?=	$(shell test -d /opt/homebrew/opt/libomp && echo /opt/homebrew/opt/libomp || echo /usr/local/opt/libomp)
	omp_cflags=	-Xpreprocessor -fopenmp -I$(LIBOMP_PREFIX)/include
	omp_libs=	-L$(LIBOMP_PREFIX)/lib -Wl,-rpath,$(LIBOMP_PREFIX)/lib -lomp
else
	omp_cflags=	-fopenmp
	omp_libs=	-fopenmp
endif
omp?=		$(shell printf '\043include <omp.h>\nint main(){return omp_get_max_threads();}' | $(CC) -x c $(omp_cflags) - $(omp_libs) -o /dev/null 2>/dev/null && echo "1" || echo "0")
ifeq ($(omp),1)
	LIBS+=$(omp_libs)
endif

.PHONY:all clean

all:$(EXE)

../libminibwa.a:
	(cd ..; make libminibwa.a)

mbmap-one:ex-one.c ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ -I.. $^ -lz -lm -lpthread $(LIBS)

mbmap-batch:ex-batch.c ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ -I.. $^ -lz -lm -lpthread $(LIBS)

ex-lift-check:ex-lift-check.c ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ -I.. $^ -lz -lm -lpthread $(LIBS)

ex-place-check:ex-place-check.c ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ -I.. $^ -lz -lm -lpthread $(LIBS)

ex-group-check:ex-group-check.c ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ -I.. $^ -lz -lm -lpthread $(LIBS)

ex-selsub-check:ex-selsub-check.c ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -o $@ -I.. $^ -lz -lm -lpthread $(LIBS)

clean:
	rm -f $(EXE)

# A `make B2=1` libminibwa.a holds cp_occ code that calls into bwa-mem3 (C++
# libbwa.a and its dependencies, linked only into ../minibwa), so these
# helpers cannot link against it. Refuse with a clear message rather than fail
# on undefined mb_b2_* symbols. Inspect the archive itself, not ../.build-mode:
# a native `make <object>` after a B2 build flips the stamp but leaves the B2
# archive in place, and only a B2 archive references mb_b2_*.
# Skip the check only when every requested goal is `clean`: a bare `make` (the
# default goal) and a mixed `make clean all` both still link the examples.
ifneq ($(filter-out clean,$(or $(MAKECMDGOALS),all)),)
ifneq ($(filter 1,$(B2))$(shell nm ../libminibwa.a 2>/dev/null | grep -c ' U _*mb_b2_' | grep -v '^0$$'),)
$(error the api-test helpers link a native ../libminibwa.a only, and this is a B2=1 (cp_occ) build; run 'make clean && make' in the parent directory first)
endif
endif
