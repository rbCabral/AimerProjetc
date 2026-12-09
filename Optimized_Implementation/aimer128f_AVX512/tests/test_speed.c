// SPDX-License-Identifier: MIT
//
// Benchmark de aimer128f_AVX512: fase 1, fases 2-5, assinatura e verificacao.
// Cada medida e a media de BENCH x BENCH execucoes (bench.h).

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "../api.h"
#include "../params.h"
#include "../field.h"
#include "../sign.h"
#include "../common/rng.h"
#include "../bench.h"

#ifndef BENCH
#define BENCH 100
#endif

#define MLEN 59

// estado intermediario da assinatura (grande demais para a pilha no 128s)
static uint8_t nodes[AIMER_T][2 * AIMER_N - 1][AIMER_SEED_SIZE];
static uint8_t commits[AIMER_T][AIMER_N][AIMER_COMMIT_SIZE];
static mult_chk_N_t mult_chk[AIMER_T];
static GF alpha_v_shares[AIMER_T][2][AIMER_N];

int main(void)
{
  size_t mlen = MLEN;
  size_t smlen = 0;
  uint8_t message[MLEN];
  uint8_t m[MLEN];
  uint8_t pk[CRYPTO_PUBLICKEYBYTES];
  uint8_t sk[CRYPTO_SECRETKEYBYTES];
  uint8_t sm[MLEN + CRYPTO_BYTES];
  signature_t *sign = (signature_t *)(sm + MLEN);
  unsigned long long t_phase1, t_phase25, t_sign, t_verify;

  randombytes(message, MLEN);
  crypto_sign_keypair(pk, sk);

  // fase 1: compromissos das sementes e das visoes das partes
  BENCH_FUNCTION(run_phase_1_AVX512, sign, commits, nodes, mult_chk, alpha_v_shares,
                 sk, message, mlen);
  t_phase1 = bench_get_total();

  // fases 2-5: a partir da saida da fase 1 acima
  BENCH_FUNCTION(run_phase_2_to_5, sign, commits, nodes, mult_chk,
                 alpha_v_shares);
  t_phase25 = bench_get_total();

  // assinatura completa (fase 1 + fases 2-5 + copia da mensagem)
  BENCH_FUNCTION(crypto_sign_AVX512, sm, &smlen, message, mlen, sk);
  t_sign = bench_get_total();

  // verificacao
  BENCH_FUNCTION(crypto_sign_open_AVX512, m, &mlen, sm, smlen, pk);
  t_verify = bench_get_total();

  if (crypto_sign_open_AVX512(m, &mlen, sm, smlen, pk) != 0)
  {
    printf("ERRO: a assinatura medida nao verifica\n");
    return 1;
  }

  printf("==== aimer128f_AVX512 (ciclos, media de %d execucoes) ====\n", BENCH * BENCH);
  printf("fase 1      : %12llu\n", t_phase1);
  printf("fases 2-5   : %12llu\n", t_phase25);
  printf("assinatura  : %12llu\n", t_sign);
  printf("verificacao : %12llu\n", t_verify);
  return 0;
}
