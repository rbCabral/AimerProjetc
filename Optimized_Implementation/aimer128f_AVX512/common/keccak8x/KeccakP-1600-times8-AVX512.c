// SPDX-License-Identifier: MIT
//
// Keccak-p[1600] x8 com AVX-512 -- ver KeccakP-1600-times8-SnP.h.

#include "KeccakP-1600-times8-SnP.h"
#include <string.h>

#define KECCAK8X_INLINE static inline __attribute__((always_inline))

// Constantes de rodada, replicadas nas 8 palavras de 64 bits.
static const uint64_t RC[192] __attribute__((aligned(64))) = {
    0x0000000000000001,0x0000000000000001,0x0000000000000001,0x0000000000000001, 0x0000000000000001,0x0000000000000001,0x0000000000000001,0x0000000000000001,
    0x0000000000008082,0x0000000000008082,0x0000000000008082,0x0000000000008082, 0x0000000000008082,0x0000000000008082,0x0000000000008082,0x0000000000008082,
    0x800000000000808A,0x800000000000808A,0x800000000000808A,0x800000000000808A, 0x800000000000808A,0x800000000000808A,0x800000000000808A,0x800000000000808A,
    0x8000000080008000,0x8000000080008000,0x8000000080008000,0x8000000080008000, 0x8000000080008000,0x8000000080008000,0x8000000080008000,0x8000000080008000,
    0x000000000000808B,0x000000000000808B,0x000000000000808B,0x000000000000808B, 0x000000000000808B,0x000000000000808B,0x000000000000808B,0x000000000000808B,
    0x0000000080000001,0x0000000080000001,0x0000000080000001,0x0000000080000001, 0x0000000080000001,0x0000000080000001,0x0000000080000001,0x0000000080000001,
    0x8000000080008081,0x8000000080008081,0x8000000080008081,0x8000000080008081, 0x8000000080008081,0x8000000080008081,0x8000000080008081,0x8000000080008081,
    0x8000000000008009,0x8000000000008009,0x8000000000008009,0x8000000000008009, 0x8000000000008009,0x8000000000008009,0x8000000000008009,0x8000000000008009,
    0x000000000000008A,0x000000000000008A,0x000000000000008A,0x000000000000008A, 0x000000000000008A,0x000000000000008A,0x000000000000008A,0x000000000000008A,
    0x0000000000000088,0x0000000000000088,0x0000000000000088,0x0000000000000088, 0x0000000000000088,0x0000000000000088,0x0000000000000088,0x0000000000000088,
    0x0000000080008009,0x0000000080008009,0x0000000080008009,0x0000000080008009, 0x0000000080008009,0x0000000080008009,0x0000000080008009,0x0000000080008009,
    0x000000008000000A,0x000000008000000A,0x000000008000000A,0x000000008000000A, 0x000000008000000A,0x000000008000000A,0x000000008000000A,0x000000008000000A,
    0x000000008000808B,0x000000008000808B,0x000000008000808B,0x000000008000808B, 0x000000008000808B,0x000000008000808B,0x000000008000808B,0x000000008000808B,
    0x800000000000008B,0x800000000000008B,0x800000000000008B,0x800000000000008B, 0x800000000000008B,0x800000000000008B,0x800000000000008B,0x800000000000008B,
    0x8000000000008089,0x8000000000008089,0x8000000000008089,0x8000000000008089, 0x8000000000008089,0x8000000000008089,0x8000000000008089,0x8000000000008089,
    0x8000000000008003,0x8000000000008003,0x8000000000008003,0x8000000000008003, 0x8000000000008003,0x8000000000008003,0x8000000000008003,0x8000000000008003,
    0x8000000000008002,0x8000000000008002,0x8000000000008002,0x8000000000008002, 0x8000000000008002,0x8000000000008002,0x8000000000008002,0x8000000000008002,
    0x8000000000000080,0x8000000000000080,0x8000000000000080,0x8000000000000080, 0x8000000000000080,0x8000000000000080,0x8000000000000080,0x8000000000000080,
    0x000000000000800A,0x000000000000800A,0x000000000000800A,0x000000000000800A, 0x000000000000800A,0x000000000000800A,0x000000000000800A,0x000000000000800A,
    0x800000008000000A,0x800000008000000A,0x800000008000000A,0x800000008000000A, 0x800000008000000A,0x800000008000000A,0x800000008000000A,0x800000008000000A,
    0x8000000080008081,0x8000000080008081,0x8000000080008081,0x8000000080008081, 0x8000000080008081,0x8000000080008081,0x8000000080008081,0x8000000080008081,
    0x8000000000008080,0x8000000000008080,0x8000000000008080,0x8000000000008080, 0x8000000000008080,0x8000000000008080,0x8000000000008080,0x8000000000008080,
    0x0000000080000001,0x0000000080000001,0x0000000080000001,0x0000000080000001, 0x0000000080000001,0x0000000080000001,0x0000000080000001,0x0000000080000001,
    0x8000000080008008,0x8000000080008008,0x8000000080008008,0x8000000080008008, 0x8000000080008008,0x8000000080008008,0x8000000080008008,0x8000000080008008
  };

/* ------------------------------------------------------------------------ */
/* Transposicao 8 instancias x 4 lanes                                        */
/* ------------------------------------------------------------------------ */
//
// Um "bloco" sao 4 lanes consecutivas do estado, lane0 .. lane0+3, isto e,
// os bytes [8*lane0, 8*lane0 + 32).  Em memoria (lado do usuario) o bloco de
// uma instancia sao 4 palavras de 64 bits; no estado sao 4 registradores com 8 instancias cada.
//
//   Z[j] = ( inst j: w0 w1 w2 w3 | inst j+4: w0 w1 w2 w3 ),  j = 0..3
//   L[k] = ( inst 0..7: wk ),                                 k = 0..3
//
// A mesma sequencia de unpack/permutex2var leva Z -> L e L -> Z (involucao).
KECCAK8X_INLINE void transpose_4x8(__m512i out[4], const __m512i in[4])
{
  const __m512i i0 = _mm512_set_epi64(13, 12, 5, 4, 9, 8, 1, 0);
  const __m512i i1 = _mm512_set_epi64(15, 14, 7, 6, 11, 10, 3, 2);

  __m512i lo01 = _mm512_unpacklo_epi64(in[0], in[1]);
  __m512i lo23 = _mm512_unpacklo_epi64(in[2], in[3]);
  __m512i hi01 = _mm512_unpackhi_epi64(in[0], in[1]);
  __m512i hi23 = _mm512_unpackhi_epi64(in[2], in[3]);

  out[0] = _mm512_permutex2var_epi64(lo01, i0, lo23);
  out[1] = _mm512_permutex2var_epi64(hi01, i0, hi23);
  out[2] = _mm512_permutex2var_epi64(lo01, i1, lo23);
  out[3] = _mm512_permutex2var_epi64(hi01, i1, hi23);
}

// Mascara de bytes [start, end) dentro de um bloco de 32 bytes (4 lanes).
KECCAK8X_INLINE __mmask32 block_mask(unsigned int start, unsigned int end)
{
  uint32_t hi = (end >= 32) ? 0xFFFFFFFFu : ((1u << end) - 1u);
  uint32_t lo = (1u << start) - 1u;
  return (__mmask32)(hi & ~lo);
}

// Ponteiro p + delta (delta pode ser negativo).  So e usado em loads/stores
// mascarados: os bytes fora da mascara nao sao acessados (fault suppression
// do AVX-512), entao o endereco efetivo sempre cai dentro do buffer do usuario.
#define PTR_OFFSET(p, delta) ((void *)((uintptr_t)(p) + (uintptr_t)(intptr_t)(delta)))

/* ------------------------------------------------------------------------ */

void KeccakP1600times8_InitializeAll(KeccakP1600times8_states *states)
{
  for (int i = 0; i < 25; i++)
  {
    states->s[i] = _mm512_setzero_si512();
  }
}

void KeccakP1600times8_AddBytesAll(KeccakP1600times8_states *states,
                                   const uint8_t *const data[8],
                                   unsigned int offset, unsigned int length)
{
  __m512i Z[4], L[4];

  const unsigned int end = offset + length;

  // Blocos de 4 lanes a partir da primeira lane tocada: uma entrada de ate
  // 25 bytes (ou 32, se alinhada a lane) usa uma unica transposicao.
  for (unsigned int lane0 = offset >> 3; (lane0 << 3) < end; lane0 += 4)
  {
    const unsigned int base = lane0 << 3;
    const __mmask32 mask = block_mask(base < offset ? offset - base : 0, end - base);
    const intptr_t delta = (intptr_t)base - (intptr_t)offset;
    for (int j = 0; j < 4; j++)
    {
      __m256i lo = _mm256_maskz_loadu_epi8(mask, PTR_OFFSET(data[j], delta));
      __m256i hi = _mm256_maskz_loadu_epi8(mask, PTR_OFFSET(data[j + 4], delta));
      Z[j] = _mm512_inserti64x4(_mm512_castsi256_si512(lo), hi, 1);
    }
    transpose_4x8(L, Z);
    for (unsigned int k = 0; k < 4 && lane0 + k < 25; k++)
    {
      states->s[lane0 + k] = _mm512_xor_si512(states->s[lane0 + k], L[k]);
    }
  }
}

void KeccakP1600times8_AddBytesAll_1(KeccakP1600times8_states *states,
                                     const uint8_t *data,
                                     unsigned int offset, unsigned int length)
{
  const unsigned int end = offset + length;

  // Blocos de 4 lanes a partir da primeira lane tocada: uma entrada de ate
  // 25 bytes (ou 32, se alinhada a lane) usa uma unica transposicao.
  for (unsigned int lane0 = offset >> 3; (lane0 << 3) < end; lane0 += 4)
  {
    const unsigned int base = lane0 << 3;
    const __mmask32 mask = block_mask(base < offset ? offset - base : 0, end - base);
    const intptr_t delta = (intptr_t)base - (intptr_t)offset;
    __m512i w = _mm512_castsi256_si512(
        _mm256_maskz_loadu_epi8(mask, PTR_OFFSET(data, delta)));
    for (unsigned int k = 0; k < 4 && lane0 + k < 25; k++)
    {
      __m512i lane = _mm512_permutexvar_epi64(_mm512_set1_epi64(k), w);
      states->s[lane0 + k] = _mm512_xor_si512(states->s[lane0 + k], lane);
    }
  }
}

void KeccakP1600times8_ExtractBytesAll(const KeccakP1600times8_states *states,
                                       uint8_t *const data[8],
                                       unsigned int offset, unsigned int length)
{
  __m512i Z[4], L[4];

  const unsigned int end = offset + length;

  // Blocos de 4 lanes a partir da primeira lane tocada: uma entrada de ate
  // 25 bytes (ou 32, se alinhada a lane) usa uma unica transposicao.
  for (unsigned int lane0 = offset >> 3; (lane0 << 3) < end; lane0 += 4)
  {
    const unsigned int base = lane0 << 3;
    const __mmask32 mask = block_mask(base < offset ? offset - base : 0, end - base);
    const intptr_t delta = (intptr_t)base - (intptr_t)offset;
    for (unsigned int k = 0; k < 4; k++)
    {
      L[k] = (lane0 + k < 25) ? states->s[lane0 + k] : _mm512_setzero_si512();
    }
    transpose_4x8(Z, L);
    for (int j = 0; j < 4; j++)
    {
      _mm256_mask_storeu_epi8(PTR_OFFSET(data[j], delta), mask,
                              _mm512_castsi512_si256(Z[j]));
      _mm256_mask_storeu_epi8(PTR_OFFSET(data[j + 4], delta), mask,
                              _mm512_extracti64x4_epi64(Z[j], 1));
    }
  }
}

/* ------------------------------------------------------------------------ */
/* Permutacao                                                                 */
/* ------------------------------------------------------------------------ */
// Duas rodadas por iteracao; a segunda ja usa a renomeacao de lanes da
// primeira (pi aplicado por indice), evitando copias entre registradores.

void KeccakP1600times8_PermuteAll_24rounds(KeccakP1600times8_states *states)
{
    __m512i *s = states->s;
    __m512i aux[12];
    int i;
	for(i=0;i<24;i=i+2){
        aux[0] = _mm512_ternarylogic_epi64(s[0],s[5],s[10],0x96);
        aux[0] = _mm512_ternarylogic_epi64(aux[0],s[15],s[20],0x96);
        aux[2] = _mm512_ternarylogic_epi64(s[2],s[7],s[12],0x96);
        aux[2] = _mm512_ternarylogic_epi64(aux[2],s[17],s[22],0x96);
        aux[1] = _mm512_ternarylogic_epi64(s[1],s[6],s[11],0x96);
        aux[1] = _mm512_ternarylogic_epi64(aux[1],s[16],s[21],0x96);
        aux[3] = _mm512_ternarylogic_epi64(s[3],s[8],s[13],0x96);
        aux[3] = _mm512_ternarylogic_epi64(aux[3],s[18],s[23],0x96);
        aux[4] = _mm512_ternarylogic_epi64(s[4],s[9],s[14],0x96);
        aux[4] = _mm512_ternarylogic_epi64(aux[4],s[19],s[24],0x96);
        
        aux[6] = _mm512_rol_epi64(aux[2],0x1);/*aux[6] = d1*/
        aux[7] = _mm512_rol_epi64(aux[3],0x1);/*aux[7] = d2*/
        aux[9] = _mm512_rol_epi64(aux[0],0x1);/*aux[9] = d4*/
        aux[5] = _mm512_rol_epi64(aux[1],0x1);/*aux[5] = d0*/
        aux[8] = _mm512_rol_epi64(aux[4],0x1);/*aux[8] = d3*/
        
        s[0] = _mm512_ternarylogic_epi64(s[0],aux[4],aux[5],0x96);
        s[5] = _mm512_ternarylogic_epi64(s[5],aux[4],aux[5],0x96);
        s[10] = _mm512_ternarylogic_epi64(s[10],aux[4],aux[5],0x96);
        s[15] = _mm512_ternarylogic_epi64(s[15],aux[4],aux[5],0x96);
        s[20] = _mm512_ternarylogic_epi64(s[20],aux[4],aux[5],0x96);
        
        s[1] = _mm512_ternarylogic_epi64(s[1],aux[6],aux[0],0x96);
        s[6] = _mm512_ternarylogic_epi64(s[6],aux[6],aux[0],0x96);
        s[11] = _mm512_ternarylogic_epi64(s[11],aux[6],aux[0],0x96);
        s[16] = _mm512_ternarylogic_epi64(s[16],aux[6],aux[0],0x96);
        s[21] = _mm512_ternarylogic_epi64(s[21],aux[6],aux[0],0x96);
        
        s[2] = _mm512_ternarylogic_epi64(s[2],aux[7],aux[1],0x96);
        s[7] = _mm512_ternarylogic_epi64(s[7],aux[7],aux[1],0x96);
        s[12] = _mm512_ternarylogic_epi64(s[12],aux[7],aux[1],0x96);
        s[17] = _mm512_ternarylogic_epi64(s[17],aux[7],aux[1],0x96);
        s[22] = _mm512_ternarylogic_epi64(s[22],aux[7],aux[1],0x96);
        
        s[3] = _mm512_ternarylogic_epi64(s[3],aux[8],aux[2],0x96);
        s[8] = _mm512_ternarylogic_epi64(s[8],aux[8],aux[2],0x96);
        s[13] = _mm512_ternarylogic_epi64(s[13],aux[8],aux[2],0x96);
        s[18] = _mm512_ternarylogic_epi64(s[18],aux[8],aux[2],0x96);
        s[23] = _mm512_ternarylogic_epi64(s[23],aux[8],aux[2],0x96);
        
        s[4] = _mm512_ternarylogic_epi64(s[4],aux[9],aux[3],0x96);
        s[9] = _mm512_ternarylogic_epi64(s[9],aux[9],aux[3],0x96);
        s[14] = _mm512_ternarylogic_epi64(s[14],aux[9],aux[3],0x96);
        s[19] = _mm512_ternarylogic_epi64(s[19],aux[9],aux[3],0x96);
        s[24] = _mm512_ternarylogic_epi64(s[24],aux[9],aux[3],0x96);
        
        aux[1] = _mm512_rol_epi64(s[6],0x2C);
        aux[2] = _mm512_rol_epi64(s[12],0x2B);
        aux[3] = _mm512_rol_epi64(s[18],0x15);
        aux[4] = _mm512_rol_epi64(s[24],0x0E);
        
        
        s[18] = _mm512_ternarylogic_epi64(aux[4],s[0],aux[1],0xD2);/*s[18] = s4*/
        s[6] = _mm512_ternarylogic_epi64(aux[3],aux[4],s[0],0xD2);/*s[6] = s3*/
        s[0] = _mm512_ternarylogic_epi64(s[0],aux[1],aux[2],0xD2);/*s[0] = s0*/
        s[12] = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[12] = s1*/
        aux[6] = _mm512_loadu_si512((const __m512i*)RC+i);
        s[24] = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[24] = s2*/
        
        s[0] = _mm512_xor_si512(s[0],aux[6]);
        
        
        aux[0] = _mm512_rol_epi64(s[3],0x1C);
        aux[1] = _mm512_rol_epi64(s[9],0x14);
        aux[2] = _mm512_rol_epi64(s[10],0x3);
        aux[3] = _mm512_rol_epi64(s[16],0x2D);
        aux[4] = _mm512_rol_epi64(s[22],0x3D);
        
        s[16] = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[16] = s5*/
        s[3]  = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[3] = s6*/
        s[10] = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[10] = s7*/
        s[22] = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[22] = s8*/
        s[9]  = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[9] = s9*/
        
        aux[0] = _mm512_rol_epi64(s[1],0x01);
        aux[1] = _mm512_rol_epi64(s[7],0x06);
        aux[2] = _mm512_rol_epi64(s[13],0x19);
        aux[3] = _mm512_rol_epi64(s[19],0x8);
        aux[4] = _mm512_rol_epi64(s[20],0x12);
        
        s[7]   = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[7] = s10*/
        s[19]  = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[19] = s11*/
        s[1]   = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[1] = s12*/
        s[13]  = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[13] = s13*/
        s[20]  = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[20] = s14*/
        
        aux[0] = _mm512_rol_epi64(s[4],0x1B);
        aux[1] = _mm512_rol_epi64(s[5],0x24);
        aux[2] = _mm512_rol_epi64(s[11],0xA);
        aux[3] = _mm512_rol_epi64(s[17],0xF);
        aux[4] = _mm512_rol_epi64(s[23],0x38);
        
        s[23] = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[23] = s15*/
        s[5]  = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[5] = s16*/
        s[17] = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[17] = s17*/
        s[4]  = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[4] = s18*/
        s[11] = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[11] = s19*/
        
        aux[0] = _mm512_rol_epi64(s[2],0x3E);
        aux[1] = _mm512_rol_epi64(s[8],0x37);
        aux[2] = _mm512_rol_epi64(s[14],0x27);
        aux[3] = _mm512_rol_epi64(s[15],0x29);
        aux[4] = _mm512_rol_epi64(s[21],0x2);
        
        s[14] = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[14] = s20*/
        s[21] = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[21] = s21*/
        s[8]  = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[8] = s22*/
        s[15] = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[15] = s23*/
        s[2]  = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[2] = s24*/
        
        /*new round*/
        
        aux[0] = _mm512_ternarylogic_epi64(s[0],s[16],s[7],0x96);
        aux[0] = _mm512_ternarylogic_epi64(aux[0],s[23],s[14],0x96);
        aux[2] = _mm512_ternarylogic_epi64(s[24],s[10],s[1],0x96);
        aux[2] = _mm512_ternarylogic_epi64(aux[2],s[17],s[8],0x96);
        aux[1] = _mm512_ternarylogic_epi64(s[12],s[3],s[19],0x96);
        aux[1] = _mm512_ternarylogic_epi64(aux[1],s[5],s[21],0x96);
        aux[3] = _mm512_ternarylogic_epi64(s[6],s[22],s[13],0x96);
        aux[3] = _mm512_ternarylogic_epi64(aux[3],s[4],s[15],0x96);
        aux[4] = _mm512_ternarylogic_epi64(s[18],s[9],s[20],0x96);
        aux[4] = _mm512_ternarylogic_epi64(aux[4],s[11],s[2],0x96);
        
        aux[6] = _mm512_rol_epi64(aux[2],0x01);/*aux[6] = d1*/
        aux[7] = _mm512_rol_epi64(aux[3],0x01);/*aux[7] = d2*/
        aux[9] = _mm512_rol_epi64(aux[0],0x01);/*aux[9] = d4*/
        aux[5] = _mm512_rol_epi64(aux[1],0x01);/*aux[5] = d0*/
        aux[8] = _mm512_rol_epi64(aux[4],0x01);/*aux[8] = d3*/
        
        
        s[0] = _mm512_ternarylogic_epi64(s[0],aux[5],aux[4],0x96);
        s[16] = _mm512_ternarylogic_epi64(s[16],aux[5],aux[4],0x96);
        s[7] = _mm512_ternarylogic_epi64(s[7],aux[5],aux[4],0x96);
        s[23] = _mm512_ternarylogic_epi64(s[23],aux[5],aux[4],0x96);
        s[14] = _mm512_ternarylogic_epi64(s[14],aux[5],aux[4],0x96);
        
        s[12] = _mm512_ternarylogic_epi64(s[12],aux[6],aux[0],0x96);
        s[3] = _mm512_ternarylogic_epi64(s[3],aux[6],aux[0],0x96);
        s[19] = _mm512_ternarylogic_epi64(s[19],aux[6],aux[0],0x96);
        s[5] = _mm512_ternarylogic_epi64(s[5],aux[6],aux[0],0x96);
        s[21] = _mm512_ternarylogic_epi64(s[21],aux[6],aux[0],0x96);
        
        s[24] = _mm512_ternarylogic_epi64(s[24],aux[7],aux[1],0x96);
        s[10] = _mm512_ternarylogic_epi64(s[10],aux[7],aux[1],0x96);
        s[1] = _mm512_ternarylogic_epi64(s[1],aux[7],aux[1],0x96);
        s[17] = _mm512_ternarylogic_epi64(s[17],aux[7],aux[1],0x96);
        s[8] = _mm512_ternarylogic_epi64(s[8],aux[7],aux[1],0x96);
        
        s[6] = _mm512_ternarylogic_epi64(s[6],aux[8],aux[2],0x96);
        s[22] = _mm512_ternarylogic_epi64(s[22],aux[8],aux[2],0x96);
        s[13] = _mm512_ternarylogic_epi64(s[13],aux[8],aux[2],0x96);
        s[4] = _mm512_ternarylogic_epi64(s[4],aux[8],aux[2],0x96);
        s[15] = _mm512_ternarylogic_epi64(s[15],aux[8],aux[2],0x96);
        
        s[18] = _mm512_ternarylogic_epi64(s[18],aux[9],aux[3],0x96);
        s[9] = _mm512_ternarylogic_epi64(s[9],aux[9],aux[3],0x96);
        s[20] = _mm512_ternarylogic_epi64(s[20],aux[9],aux[3],0x96);
        s[11] = _mm512_ternarylogic_epi64(s[11],aux[9],aux[3],0x96);
        s[2] = _mm512_ternarylogic_epi64(s[2],aux[9],aux[3],0x96);
        
        
        aux[1] = _mm512_rol_epi64(s[3],0x2C);
        aux[2] = _mm512_rol_epi64(s[1],0x2B);
        aux[3] = _mm512_rol_epi64(s[4],0x15);
        aux[4] = _mm512_rol_epi64(s[2],0x0E);
        
        s[3] = _mm512_ternarylogic_epi64(aux[3],aux[4],s[0],0xD2);/*s[3] = s3*/
        s[4] = _mm512_ternarylogic_epi64(aux[4],s[0],aux[1],0xD2);/*s[4] = s4*/
        s[0] = _mm512_ternarylogic_epi64(s[0],aux[1],aux[2],0xD2);/*s[0] = s0*/
        s[1] = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[1] = s1*/
        aux[6] = _mm512_loadu_si512((const __m512i*)RC+i+1);
        s[2] = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[2] = s2*/
        
        s[0] = _mm512_xor_si512(s[0],aux[6]);
        
        aux[0] = _mm512_rol_epi64(s[6],0x1C);
        aux[1] = _mm512_rol_epi64(s[9],0x14);
        aux[2] = _mm512_rol_epi64(s[7],0x3);
        aux[3] = _mm512_rol_epi64(s[5],0x2D);
        aux[4] = _mm512_rol_epi64(s[8],0x3D);
        
        s[5] = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[5] = s5*/
        s[6] = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[6] = s6*/
        s[7] = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[7] = s7*/
        s[8] = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[8] = s8*/
        s[9] = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[9] = s9*/
        
        aux[0] = _mm512_rol_epi64(s[12],0x1);
        aux[1] = _mm512_rol_epi64(s[10],0x6);
        aux[2] = _mm512_rol_epi64(s[13],0x19);
        aux[3] = _mm512_rol_epi64(s[11],0x8);
        aux[4] = _mm512_rol_epi64(s[14],0x12);
        
        s[10]  = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[10] = s10*/
        s[11]  = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[11] = s11*/
        s[12]  = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[12] = s12*/
        s[13]  = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[13] = s13*/
        s[14]  = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[14] = s14*/
        
        aux[0] = _mm512_rol_epi64(s[18],0x1B);
        aux[1] = _mm512_rol_epi64(s[16],0x24);
        aux[2] = _mm512_rol_epi64(s[19],0xA);
        aux[3] = _mm512_rol_epi64(s[17],0xF);
        aux[4] = _mm512_rol_epi64(s[15],0x38);
        
        s[15] = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[15] = s15*/
        s[16]  = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[16] = s16*/
        s[17] = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[17] = s17*/
        s[18]  = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[18] = s18*/
        s[19] = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[19] = s19*/
        
        aux[0] = _mm512_rol_epi64(s[24],0x3E);
        aux[1] = _mm512_rol_epi64(s[22],0x37);
        aux[2] = _mm512_rol_epi64(s[20],0x27);
        aux[3] = _mm512_rol_epi64(s[23],0x29);
        aux[4] = _mm512_rol_epi64(s[21],0x2);
        
        s[20] = _mm512_ternarylogic_epi64(aux[0],aux[1],aux[2],0xD2);/*s[20] = s20*/
        s[21] = _mm512_ternarylogic_epi64(aux[1],aux[2],aux[3],0xD2);/*s[21] = s21*/
        s[22] = _mm512_ternarylogic_epi64(aux[2],aux[3],aux[4],0xD2);/*s[22] = s22*/
        s[23] = _mm512_ternarylogic_epi64(aux[3],aux[4],aux[0],0xD2);/*s[23] = s23*/
        s[24] = _mm512_ternarylogic_epi64(aux[4],aux[0],aux[1],0xD2);/*s[24] = s24*/
	}
}
