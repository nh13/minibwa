# Run from api-test/ to reuse its compiler and optional OpenMP/sanitizer runtimes.
include Makefile

# Standalone upstream API helpers do not add the sanitizer runtime.
ifneq ($(asan),)
	override CFLAGS += -fsanitize=address
	override LDFLAGS += -fsanitize=address
endif

.PHONY: check-score
check-score: ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -I.. "$(SCORE_SOURCE)" ../libminibwa.a -lz -lm -lpthread $(LIBS) -o "$(SCORE_BINARY)"
