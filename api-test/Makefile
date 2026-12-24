CC=			gcc
CFLAGS=		-std=gnu99 -Wall -O3
EXE=		mbmap-one mbmap-batch ex-lift-check ex-place-check ex-group-check ex-selsub-check

# Match the sanitizer libminibwa.a was built with (the root Makefile passes
# asan=$(asan)); an instrumented archive will not link without its runtime.
ifneq ($(asan),)
	override CFLAGS+=-fsanitize=address
	override LDFLAGS+=-fsanitize=address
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
