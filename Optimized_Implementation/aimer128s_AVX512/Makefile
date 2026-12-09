# SPDX-License-Identifier: MIT

CC = gcc
CFLAGS += -I. -O3 -Wall -Wextra -march=native -fomit-frame-pointer
NISTFLAGS = -Wno-sign-compare -Wno-unused-but-set-variable -Wno-unused-parameter -Wno-unused-result
AVX2FLAGS = -mavx512f -mpclmul

EXECUTABLE_TESTAIM2  = tests/test_aim2
EXECUTABLE_TESTSIGN  = tests/test_sign
EXECUTABLE_TESTSPEED = tests/test_speed
EXECUTABLE_PHASE1    = tests/test_phase1
EXECUTABLE_KAT       = PQCgenKAT_sign
EXECUTABLE_TESTHASH  = tests/test_hash

RNG   = common/rng.o
SHA3  = common/aes.o common/keccak1x/KeccakP-1600-AVX512.o common/keccak4x/KeccakP-1600-times4-SIMD256.o common/keccak8x/KeccakP-1600-times8-AVX512.o
FIPS202 = common/keccak_avx2/fips202.o common/keccak_avx2/KeccakP-1600-AVX2.s
AIMER = aim2.o field.o hash.o sign.o tree.o bench.o matUtil.o

.PHONY: all

# all: $(EXECUTABLE_TESTAIM2) $(EXECUTABLE_TESTSIGN) $(EXECUTABLE_TESTSPEED) $(EXECUTABLE_KAT)
all: $(EXECUTABLE_TESTSIGN) $(EXECUTABLE_TESTSPEED) $(EXECUTABLE_TESTHASH)

.c.o:
	$(CC) -c $(CFLAGS) $< -o $@

$(EXECUTABLE_TESTAIM2): $(EXECUTABLE_TESTAIM2).c aim2.c field.c hash.c common/keccak_avx2/fips202.c common/keccak_avx2/KeccakP-1600-AVX2.s common/keccak4x/KeccakP-1600-times4-SIMD256.c
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

$(EXECUTABLE_TESTSIGN): $(EXECUTABLE_TESTSIGN).o $ $(AIMER) $(SHA3) $(RNG)
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

$(EXECUTABLE_TESTSPEED): $(EXECUTABLE_TESTSPEED).o $ $(AIMER) $(SHA3) $(RNG)
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

$(EXECUTABLE_KAT): common/$(EXECUTABLE_KAT).c aim2.c field.c hash.c sign.c tree.c common/aes.c common/keccak_avx2/fips202.c common/keccak_avx2/KeccakP-1600-AVX2.s common/keccak4x/KeccakP-1600-times4-SIMD256.c common/rng.c
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

$(EXECUTABLE_TESTHASH): $(EXECUTABLE_TESTHASH).o hash.o $(SHA3) $(FIPS202)
	$(CC) $(CFLAGS) $(AVX2FLAGS) $^ -o $@

# perfil da fase 1: recompila tudo com -DPHASE1_PROF (instrumentado)
phase1: $(EXECUTABLE_PHASE1)

$(EXECUTABLE_PHASE1): $(EXECUTABLE_PHASE1).c $(patsubst %.o,%.c,$(AIMER) $(SHA3) $(RNG)) prof.h
	$(CC) $(CFLAGS) $(AVX2FLAGS) -DPHASE1_PROF $(filter-out prof.h,$^) -o $@

clean:
	rm -f $(wildcard *.o) $(wildcard common/*.o) $(wildcard common/*/*.o) $(wildcard tests/*.o) $(EXECUTABLE_TESTHASH) $(EXECUTABLE_TESTAIM2) $(EXECUTABLE_TESTSIGN) $(EXECUTABLE_TESTSPEED) $(EXECUTABLE_KAT) PQCsignKAT_*.rsp PQCsignKAT_*.req $(EXECUTABLE_PHASE1)
