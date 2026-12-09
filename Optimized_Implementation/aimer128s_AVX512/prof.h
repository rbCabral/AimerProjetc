// SPDX-License-Identifier: MIT
//
// Perfil da fase 1 da assinatura (tests/test_phase1).
//
// Compilado com -DPHASE1_PROF, cada trecho marcado com
//   PROF_BEGIN(); ... PROF_END(categoria);
// acumula seus ciclos (rdtsc) e o numero de vezes que foi executado.
// Sem -DPHASE1_PROF as macros nao geram codigo nenhum.
//
// PROF_DECL declara o marcador de tempo; use uma vez no inicio de cada
// funcao instrumentada.  Trechos de uma mesma funcao nao podem se aninhar;
// trechos em funcoes diferentes podem (ex.: SHAKE da matriz dentro de
// generate_matrix_LU).

#ifndef PROF_H
#define PROF_H

#include <stdint.h>

enum
{
  PROF_SHAKE_PREHASH,  // mu, salt e sementes raiz
  PROF_SHAKE_MATRIX,   // SHAKE dentro de generate_matrices_L_and_U
  PROF_SHAKE_TREES,    // expand_trees
  PROF_SHAKE_COMMIT,   // commit_and_expand_tape_x4/x8 (+ contexto pre-computado)
  PROF_SHAKE_H1,       // absorcao/finalizacao de h_1
  PROF_AIM2_MPC,       // aim2_mpc_N
  PROF_MATRIX_LU,      // generate_matrix_LU inteira (contem PROF_SHAKE_MATRIX)
  PROF_SBOX,           // aim2_sbox_outputs
  PROF_CALIB,          // usado so na calibracao
  PROF_NCAT
};

#ifdef PHASE1_PROF

#include <x86intrin.h>

extern uint64_t prof_cycles[PROF_NCAT];
extern uint64_t prof_calls[PROF_NCAT];

static inline uint64_t prof_now(void)
{
  _mm_lfence();
  uint64_t t = __rdtsc();
  _mm_lfence();
  return t;
}

#define PROF_DECL       uint64_t prof_t0_ = 0; (void)prof_t0_
#define PROF_BEGIN()    (prof_t0_ = prof_now())
#define PROF_END(cat)   (prof_cycles[(cat)] += prof_now() - prof_t0_, prof_calls[(cat)]++)

#else

#define PROF_DECL       ((void)0)
#define PROF_BEGIN()    ((void)0)
#define PROF_END(cat)   ((void)0)

#endif // PHASE1_PROF

#endif // PROF_H
