# SPDX-License-Identifier: MIT

CC = gcc
CFLAGS += -I. -O3 -Wall -Wextra -march=native -fomit-frame-pointer
NISTFLAGS = -Wno-sign-compare -Wno-unused-but-set-variable -Wno-unused-parameter -Wno-unused-result
AVX2FLAGS = -march=native -mavx2 -mpclmul

EXECUTABLE_TESTAIM2  = tests/test_aim2
EXECUTABLE_TESTSIGN  = tests/test_sign
EXECUTABLE_TESTSPEED = tests/test_speed
EXECUTABLE_KAT       = PQCgenKAT_sign

# so no aimer128f: microbenchmarks de aim2/field (bench/) e programa de desenvolvimento
EXECUTABLE_DEVEL      = tests/devel
EXECUTABLE_MICROBENCH = bench/microbench
MICROBENCH = bench/bench.o bench/bench_aim2.o bench/bench_field.o

RNG   = common/rng.o
SHA3  = common/aes.o common/keccak_avx2/fips202.o common/keccak_avx2/KeccakP-1600-AVX2.s common/keccak4x/KeccakP-1600-times4-SIMD256.o
AIMER = aim2.o field.o hash.o sign.o tree.o bench.o

.PHONY: all

all: $(EXECUTABLE_TESTSIGN) $(EXECUTABLE_TESTSPEED)

.c.o:
	$(CC) -c $(CFLAGS) $< -o $@

$(EXECUTABLE_TESTAIM2): $(EXECUTABLE_TESTAIM2).c aim2.c field.c hash.c common/keccak_avx2/fips202.c common/keccak_avx2/KeccakP-1600-AVX2.s common/keccak4x/KeccakP-1600-times4-SIMD256.c
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

$(EXECUTABLE_TESTSIGN): $(EXECUTABLE_TESTSIGN).o $(AIMER) $(SHA3) $(RNG)
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

$(EXECUTABLE_TESTSPEED): $(EXECUTABLE_TESTSPEED).o $(AIMER) $(SHA3) $(RNG)
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

$(EXECUTABLE_KAT): common/$(EXECUTABLE_KAT).c aim2.c field.c hash.c sign.c tree.c common/aes.c common/keccak_avx2/fips202.c common/keccak_avx2/KeccakP-1600-AVX2.s common/keccak4x/KeccakP-1600-times4-SIMD256.c common/rng.c
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

dev: $(EXECUTABLE_DEVEL)

microbench: $(EXECUTABLE_MICROBENCH)

$(EXECUTABLE_DEVEL): $(EXECUTABLE_DEVEL).c aim2.c field.c hash.c common/keccak_avx2/fips202.c common/keccak_avx2/KeccakP-1600-AVX2.s common/keccak4x/KeccakP-1600-times4-SIMD256.c
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

# bench/bench.o ja define as funcoes de bench.o, por isso o filter-out
$(EXECUTABLE_MICROBENCH): $(EXECUTABLE_MICROBENCH).o $(filter-out bench.o,$(AIMER)) $(SHA3) $(RNG) $(MICROBENCH)
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

clean:
	rm -f $(wildcard *.o) $(wildcard common/*.o) $(wildcard common/*/*.o) $(wildcard tests/*.o) $(MICROBENCH) $(EXECUTABLE_MICROBENCH).o $(EXECUTABLE_MICROBENCH) $(EXECUTABLE_DEVEL) $(EXECUTABLE_TESTAIM2) $(EXECUTABLE_TESTSIGN) $(EXECUTABLE_TESTSPEED) $(EXECUTABLE_KAT) PQCsignKAT_*.rsp PQCsignKAT_*.req
