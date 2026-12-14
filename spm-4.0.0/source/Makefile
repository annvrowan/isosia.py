# Makefile for spm-3.5.3
#
#   make                 build ../spm with gcc (Linux)
#   make CC=gcc-15       build with Homebrew gcc on macOS (Apple's gcc is clang, without OpenMP)
#   make intel           build with the Intel oneAPI compiler (icx)
#   make debug           build ../spm-debug with debug symbols and gprof profiling
#   make clean           remove the binaries
#
# spm.c #includes all the other .c files, so only spm.c is compiled.

CC = gcc
BIN = ../spm
SRC = spm.c
DEPS = $(wildcard *.c *.h)

# libraries go after the source, otherwise the linker drops libm on Linux
LDLIBS = -lm

CFLAGS = -O3 -fopenmp -ffast-math -funroll-loops
CFLAGSDBG = -g -pg -fopenmp
CFLAGSINTEL = -O3 -qopenmp -funroll-loops

$(BIN): $(DEPS)
	$(CC) $(CFLAGS) $(SRC) -o $@ $(LDLIBS)

debug: $(BIN)-debug

$(BIN)-debug: $(DEPS)
	$(CC) $(CFLAGSDBG) $(SRC) -o $@ $(LDLIBS)

intel: $(DEPS)
	icx $(CFLAGSINTEL) $(SRC) -o $(BIN) $(LDLIBS)

clean:
	$(RM) $(BIN) $(BIN)-debug *.o

.PHONY: debug intel clean
