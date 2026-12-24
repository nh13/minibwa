CC=			gcc
CFLAGS=		-std=gnu99 -Wall -O3
EXE=		mbmap-one mbmap-batch

.PHONY:all clean

all:$(EXE)

../libminibwa.a:
	(cd ..; make libminibwa.a)

mbmap-one:ex-one.c ../libminibwa.a
	$(CC) $(CFLAGS) -o $@ -I.. $^ -lz -lm

mbmap-batch:ex-batch.c ../libminibwa.a
	$(CC) $(CFLAGS) -o $@ -I.. $^ -lz -lm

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
