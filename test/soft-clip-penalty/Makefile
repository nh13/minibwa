# Run from api-test/ to reuse its compiler, OpenMP and sanitizer settings.
include Makefile

.PHONY: check-window
check-window: ../libminibwa.a
	$(CC) $(CFLAGS) $(LDFLAGS) -I.. "$(WINDOW_SOURCE)" ../libminibwa.a -lz -lm -lpthread $(LIBS) -o "$(WINDOW_BINARY)"
