// SPDX-License-Identifier: MIT
//
// Perfil da fase 1 de aimer128s_AVX512: quanto da fase 1 e SHAKE, quanto e AIM2_MPC
// e quanto e o resto.  Compilar com "make phase1" (usa -DPHASE1_PROF).
//
// Cada trecho medido e cercado por rdtsc (prof.h).  O custo dos proprios
// rdtsc e calibrado e descontado:
//   e = valor que um trecho vazio registra (sai de cada categoria)
//   f = custo total de um par BEGIN/END (sai do total da fase 1 e, para
//       trechos aninhados, da categoria de fora)

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "../api.h"
#include "../params.h"
#include "../field.h"
#include "../sign.h"
#include "../prof.h"
#include "../common/rng.h"

#ifndef PHASE1_PROF
#error "compile com -DPHASE1_PROF (make phase1)"
#endif

#ifndef RUNS
#define RUNS 200
#endif
#define WARMUP 10
#define MLEN 59

uint64_t prof_cycles[PROF_NCAT];
uint64_t prof_calls[PROF_NCAT];

static uint8_t nodes[AIMER_T][2 * AIMER_N - 1][AIMER_SEED_SIZE];
static uint8_t commits[AIMER_T][AIMER_N][AIMER_COMMIT_SIZE];
static mult_chk_N_t mult_chk[AIMER_T];
static GF alpha_v_shares[AIMER_T][2][AIMER_N];

// e: o que um trecho vazio registra;  f: quanto ele custa de fato.
static void calibrate(double *e, double *f)
{
  enum { K = 100000 };
  PROF_DECL;
  double best_e = 1e30, best_f = 1e30;

  for (int r = 0; r < 20; r++)
  {
    prof_cycles[PROF_CALIB] = 0;
    uint64_t t0 = prof_now();
    for (int k = 0; k < K; k++)
    {
      PROF_BEGIN();
      PROF_END(PROF_CALIB);
    }
    uint64_t t1 = prof_now();
    double ee = (double)prof_cycles[PROF_CALIB] / K;
    double ff = (double)(t1 - t0) / K;
    if (ee < best_e) best_e = ee;
    if (ff < best_f) best_f = ff;
  }
  *e = best_e;
  *f = best_f;
}

int main(void)
{
  size_t mlen = MLEN;
  uint8_t message[MLEN];
  uint8_t pk[CRYPTO_PUBLICKEYBYTES];
  uint8_t sk[CRYPTO_SECRETKEYBYTES];
  uint8_t sm[MLEN + CRYPTO_BYTES];
  signature_t *sign = (signature_t *)(sm + MLEN);

  randombytes(message, MLEN);
  crypto_sign_keypair(pk, sk);

  double e, f;
  calibrate(&e, &f);

  for (int i = 0; i < WARMUP; i++)
  {
    run_phase_1_AVX512(sign, commits, nodes, mult_chk, alpha_v_shares, sk, message, mlen);
  }

  memset(prof_cycles, 0, sizeof(prof_cycles));
  memset(prof_calls, 0, sizeof(prof_calls));
  uint64_t total = 0;
  for (int i = 0; i < RUNS; i++)
  {
    uint64_t t0 = prof_now();
    run_phase_1_AVX512(sign, commits, nodes, mult_chk, alpha_v_shares, sk, message, mlen);
    total += prof_now() - t0;
  }

  // ---- correcao do custo dos rdtsc (valores por execucao) ----
  double c[PROF_NCAT], calls_all = 0;
  for (int k = 0; k < PROF_CALIB; k++)
  {
    c[k] = ((double)prof_cycles[k] - prof_calls[k] * e) / RUNS;
    calls_all += prof_calls[k];
  }
  // SHAKE da matriz esta aninhado dentro de generate_matrix_LU
  c[PROF_MATRIX_LU] -= (double)prof_calls[PROF_SHAKE_MATRIX] * f / RUNS;
  double fase1 = ((double)total - calls_all * f) / RUNS - e;

  double shake = c[PROF_SHAKE_PREHASH] + c[PROF_SHAKE_MATRIX] + c[PROF_SHAKE_TREES]
               + c[PROF_SHAKE_COMMIT] + c[PROF_SHAKE_H1];
  double mpc = c[PROF_AIM2_MPC];
  double matrix_rest = c[PROF_MATRIX_LU] - c[PROF_SHAKE_MATRIX];
  double sbox = c[PROF_SBOX];
  double resto = fase1 - shake - mpc - matrix_rest - sbox;
  double outros = matrix_rest + sbox + resto;

#define LINE(label, v) printf("  %-42s %12.0f  %5.1f%%\n", label, (v), 100.0 * (v) / fase1)
  printf("==== aimer128s_AVX512: perfil da fase 1 (ciclos por execucao, media de %d) ====\n", RUNS);
  printf("  (rdtsc: %.1f ciclos registrados / %.1f ciclos reais por trecho, %.0f trechos por execucao, ja descontados)\n",
         e, f, calls_all / RUNS);
  LINE("SHAKE", shake);
  LINE("  pre-hash (mu), salt e sementes raiz", c[PROF_SHAKE_PREHASH]);
  LINE("  matriz do AIM2 (generate_matrices)", c[PROF_SHAKE_MATRIX]);
  LINE("  arvores de sementes (expand_trees)", c[PROF_SHAKE_TREES]);
  LINE("  commits + fitas", c[PROF_SHAKE_COMMIT]);
  LINE("  h_1", c[PROF_SHAKE_H1]);
  LINE("AIM2_MPC", mpc);
  LINE("outros", outros);
  LINE("  matriz A sem SHAKE (generate_matrix_LU)", matrix_rest);
  LINE("  saidas das S-boxes (aim2_sbox_outputs)", sbox);
  LINE("  resto (GF, copias, aleatoriedade...)", resto);
  LINE("fase 1 (total)", fase1);

  printf("\ncsv,impl,shake_prehash,shake_matriz,shake_arvores,shake_commits,shake_h1,"
         "shake,aim2_mpc,matriz_sem_shake,sbox,resto,outros,fase1\n");
  printf("csv,aimer128s_AVX512,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f,%.0f\n",
         c[PROF_SHAKE_PREHASH], c[PROF_SHAKE_MATRIX], c[PROF_SHAKE_TREES],
         c[PROF_SHAKE_COMMIT], c[PROF_SHAKE_H1], shake, mpc, matrix_rest, sbox,
         resto, outros, fase1);
  return 0;
}
