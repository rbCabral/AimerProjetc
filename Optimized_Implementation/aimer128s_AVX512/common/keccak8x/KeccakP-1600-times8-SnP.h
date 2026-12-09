// SPDX-License-Identifier: MIT
//
// Keccak-p[1600] x8 com AVX-512.
//
// TAD para 8 instancias independentes do Keccak-p[1600], no mesmo estilo do
// keccak4x (XKCP).  O estado e "lane-interleaved": s[l] guarda a lane l das 8
// instancias, a instancia i na palavra de 64 bits i do registrador.
//
// Diferente do times4, as funcoes AddBytes/ExtractBytes recebem as 8
// instancias de uma so vez (data[8]).  Com o estado intercalado, tratar uma
// instancia por vez exigiria acessos escalares a memoria; tratando as 8 juntas
// a transposicao e feita com unpack/permutex2var em blocos de 4 lanes.

#ifndef KECCAKP_1600_TIMES8_SNP_H
#define KECCAKP_1600_TIMES8_SNP_H

#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>

#define KeccakP1600times8_implementation    "512-bit SIMD implementation (AVX-512F)"
#define KeccakP1600times8_statesSizeInBytes 1600
#define KeccakP1600times8_statesAlignment   64

typedef struct
{
  __m512i s[25];
} KeccakP1600times8_states;

// Zera os 8 estados.
void KeccakP1600times8_InitializeAll(KeccakP1600times8_states *states);

// Keccak-f[1600] (24 rodadas) nas 8 instancias.
void KeccakP1600times8_PermuteAll_24rounds(KeccakP1600times8_states *states);

// XOR do mesmo byte, na mesma posicao, em todas as instancias (padding).
static inline void KeccakP1600times8_AddByteAll(KeccakP1600times8_states *states,
                                                uint8_t byte, unsigned int offset)
{
  states->s[offset >> 3] = _mm512_xor_si512(
      states->s[offset >> 3],
      _mm512_set1_epi64((long long)((uint64_t)byte << (8 * (offset & 7)))));
}

// XOR de data[i][0 .. length-1] nos bytes [offset, offset+length) da
// instancia i, para i = 0..7.  offset + length <= 200.
void KeccakP1600times8_AddBytesAll(KeccakP1600times8_states *states,
                                   const uint8_t *const data[8],
                                   unsigned int offset, unsigned int length);

// Igual a AddBytesAll, mas com a mesma entrada para as 8 instancias.
void KeccakP1600times8_AddBytesAll_1(KeccakP1600times8_states *states,
                                     const uint8_t *data,
                                     unsigned int offset, unsigned int length);

// Copia os bytes [offset, offset+length) da instancia i para data[i].
void KeccakP1600times8_ExtractBytesAll(const KeccakP1600times8_states *states,
                                       uint8_t *const data[8],
                                       unsigned int offset, unsigned int length);

#endif // KECCAKP_1600_TIMES8_SNP_H
