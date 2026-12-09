// SPDX-License-Identifier: MIT
//
// Keccak-p[1600] sequencial (1 instancia) com AVX-512.
//
// O estado fica em 5 registradores, um por linha da matriz 5x5:
//   x[r] = ( A[5r+0] A[5r+1] A[5r+2] A[5r+3] A[5r+4] | lixo lixo lixo )
// ou seja, os bytes [40r, 40r+40) do estado em memoria estao nas 5 palavras
// baixas de x[r].  As 3 palavras altas nao fazem parte do estado (a
// permutacao escreve valores arbitrarios nelas); AddBytes/ExtractBytes so
// tocam as 5 palavras baixas.

#ifndef KECCAKP_1600_AVX512_H
#define KECCAKP_1600_AVX512_H

#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>

typedef struct
{
  __m512i x[5];
} KeccakP1600_AVX512_state;

// Zera o estado.
void KeccakP1600_AVX512_Initialize(KeccakP1600_AVX512_state *state);

// Keccak-f[1600], 24 rodadas.
void KeccakP1600_AVX512_Permute_24rounds(KeccakP1600_AVX512_state *state);

// XOR de um byte na posicao offset (0 <= offset < 200).
static inline void KeccakP1600_AVX512_AddByte(KeccakP1600_AVX512_state *state,
                                              uint8_t byte, unsigned int offset)
{
  const unsigned int row = offset / 40;
  const unsigned int word = (offset % 40) >> 3;
  state->x[row] = _mm512_xor_si512(
      state->x[row],
      _mm512_maskz_set1_epi64((__mmask8)(1u << word),
                              (long long)((uint64_t)byte << (8 * (offset & 7)))));
}

// XOR de data[0 .. length-1] nos bytes [offset, offset+length) do estado.
void KeccakP1600_AVX512_AddBytes(KeccakP1600_AVX512_state *state,
                                 const uint8_t *data,
                                 unsigned int offset, unsigned int length);

// Copia os bytes [offset, offset+length) do estado para data.
void KeccakP1600_AVX512_ExtractBytes(const KeccakP1600_AVX512_state *state,
                                     uint8_t *data,
                                     unsigned int offset, unsigned int length);

#endif // KECCAKP_1600_AVX512_H
