CC=gcc
CXX=g++
CFLAGS=-Wall -Wextra -Werror -std=c99 -pedantic -O3 -march=native -mtune=native -fno-plt -mpclmul
CPPFLAGS=-Wall -Wextra -Werror -std=c++11 -pedantic -O3 -march=native -mtune=native -fno-plt -mpclmul
IFLAGS=-I./include

# GDB symbols and memory leaks flags.
DEBUG=-g3 -fsanitize=address

AR=ar
ARFLAGS=rcs

# Build directories
BUILD_DIR=build
OBJ_DIR=$(BUILD_DIR)/obj
BIN_DIR=$(BUILD_DIR)/bin
LIB_DIR=$(BUILD_DIR)/lib

# Source files
SRC16=src/lumora16.c
SRC32=src/lumora32.c
SRC64=src/lumora64.c

# Object files
OBJ16=$(OBJ_DIR)/lumora16.o
OBJ32=$(OBJ_DIR)/lumora32.o
OBJ64=$(OBJ_DIR)/lumora64.o

# Test sources
TEST16=test/test_lumora16.c
TEST32=test/test_lumora32.c
TEST64=test/test_lumora64.c

# Bench sources
BENCH16=bench/bench16.cpp
BENCH32=bench/bench32.cpp
BENCH64=bench/bench64.cpp
BENCHGF=bench/bench_gf2p16.cpp

# Output binaries
BIN16=$(BIN_DIR)/lumora16
BIN32=$(BIN_DIR)/lumora32
BIN64=$(BIN_DIR)/lumora64

LIB16=$(LIB_DIR)/lib16.a
LIB32=$(LIB_DIR)/lib32.a
LIB64=$(LIB_DIR)/lib64.a

.PHONY: all test bench lib clean dirs

all: lib

# --------------------
# Directory creation
# --------------------
dirs:
	mkdir -p $(OBJ_DIR) $(BIN_DIR) $(LIB_DIR)

# --------------------
# Library target
# --------------------
lib: dirs $(LIB16) $(LIB32) $(LIB64)

$(LIB16): $(OBJ16)
	$(AR) $(ARFLAGS) $@ $^

$(LIB32): $(OBJ32)
	$(AR) $(ARFLAGS) $@ $^

$(LIB64): $(OBJ64)
	$(AR) $(ARFLAGS) $@ $^

$(OBJ_DIR)/%.o: src/%.c | dirs
	$(CC) $(CFLAGS) $(IFLAGS) -c $< -o $@

# --------------------
# Test target
# --------------------
test: CFLAGS+=$(DEBUG)
test: dirs $(BIN16) $(BIN32) $(BIN64)
	bash run_tests.sh

$(BIN16): $(TEST16) $(SRC16)
	$(CC) $(CFLAGS) $(IFLAGS) $^ -o $@

$(BIN32): $(TEST32) $(SRC32)
	$(CC) $(CFLAGS) $(IFLAGS) $^ -o $@

$(BIN64): $(TEST64) $(SRC64)
	$(CC) $(CFLAGS) $(IFLAGS) $^ -o $@

# --------------------
# Bench target
# --------------------
bench: dirs lib
	$(CXX) $(CPPFLAGS) $(IFLAGS) $(BENCH16) $(LIB16) -o $(BIN_DIR)/bench16
	$(CXX) $(CPPFLAGS) $(IFLAGS) $(BENCH32) $(LIB32) -o $(BIN_DIR)/bench32
	$(CXX) $(CPPFLAGS) $(IFLAGS) $(BENCH64) $(LIB64) -o $(BIN_DIR)/bench64
	$(CXX) $(CPPFLAGS) $(IFLAGS) $(BENCHGF) -o $(BIN_DIR)/bench_gf2p16

# --------------------
# Clean
# --------------------
clean:
	rm -rf $(BUILD_DIR)
