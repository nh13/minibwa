CC ?= cc
CFLAGS ?= -std=gnu99 -Wall -O2

ifneq ($(asan),)
override CFLAGS += -fsanitize=address
override LDFLAGS += -fsanitize=address
endif

ifeq ($(B2),1)
override CPPFLAGS += -DMB_HAVE_B2 -I"$(BWAMEM3_DIR)/src"
endif

.PHONY: check-reference
check-reference:
	$(CC) $(CPPFLAGS) $(CFLAGS) -I"$(SOURCE_DIR)" "$(TEST_SOURCE)" "$(SOURCE_DIR)/l2bit.c" "$(SOURCE_DIR)/kommon.c" $(LDFLAGS) -lz -lm -o "$(TEST_BINARY)"
