# gps-relativity-simulator
#
# make          build the simulator  -> build/gps_sim
# make test     build and run every test in tests/
# make clean    remove build artifacts

CC      := gcc
CFLAGS  := -std=c11 -Wall -Wextra -Wpedantic -Wshadow -Wconversion -O2 -g
CPPFLAGS:= -Iinclude
LDLIBS  := -lm

BUILD   := build

# Library sources = everything in src/ except main.c, so tests can link them.
LIB_SRC := $(filter-out src/main.c,$(wildcard src/*.c))
LIB_OBJ := $(patsubst src/%.c,$(BUILD)/%.o,$(LIB_SRC))

TEST_SRC := $(wildcard tests/test_*.c)
TEST_BIN := $(patsubst tests/%.c,$(BUILD)/%,$(TEST_SRC))

.PHONY: all test clean run sanitize
all: $(BUILD)/gps_sim

# The simulator needs main.c; skip until it exists.
$(BUILD)/gps_sim: src/main.c $(LIB_OBJ) | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) $^ -o $@ $(LDLIBS)

$(BUILD)/%.o: src/%.c $(wildcard include/*.h) | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

$(BUILD)/test_%: tests/test_%.c $(LIB_OBJ) | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) $^ -o $@ $(LDLIBS)

test: $(TEST_BIN)
	@for t in $(TEST_BIN); do echo "== $$t"; ./$$t || exit 1; done
	@echo "All tests passed."

$(BUILD):
	mkdir -p $(BUILD)

clean:
	rm -rf $(BUILD)

run: all
	./$(BUILD)/gps_sim

# Re-run every test with AddressSanitizer + UndefinedBehaviorSanitizer.
sanitize:
	$(MAKE) clean
	$(MAKE) test CFLAGS="$(CFLAGS) -fsanitize=address,undefined -fno-omit-frame-pointer"
	$(MAKE) clean
