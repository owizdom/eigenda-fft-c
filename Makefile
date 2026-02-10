CC = gcc
CFLAGS = -O3 -march=native -Wall -Wextra -I./include
AR = ar
ARFLAGS = rcs

SRC_DIR = src
OBJ_DIR = obj
LIB_DIR = lib
BIN_DIR = bin

SRCS = $(SRC_DIR)/bn254_fr.c $(SRC_DIR)/fft.c
OBJS = $(OBJ_DIR)/bn254_fr.o $(OBJ_DIR)/fft.o

LIB = $(LIB_DIR)/libfft_bn254.a

.PHONY: all clean test bench

all: $(LIB)

$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

$(LIB_DIR):
	mkdir -p $(LIB_DIR)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.c | $(OBJ_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS) | $(LIB_DIR)
	$(AR) $(ARFLAGS) $@ $(OBJS)

test: $(LIB) | $(BIN_DIR)
	$(CC) $(CFLAGS) -o $(BIN_DIR)/test_fft tests/test_fft.c -L$(LIB_DIR) -lfft_bn254
	./$(BIN_DIR)/test_fft

bench: $(LIB) | $(BIN_DIR)
	$(CC) $(CFLAGS) -o $(BIN_DIR)/bench_fft tests/bench_fft.c -L$(LIB_DIR) -lfft_bn254
	./$(BIN_DIR)/bench_fft

clean:
	rm -rf $(OBJ_DIR) $(LIB_DIR) $(BIN_DIR)
