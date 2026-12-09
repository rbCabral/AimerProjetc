// SPDX-License-Identifier: MIT
//
// Keccak-p[1600] sequencial com AVX-512 -- ver KeccakP-1600-AVX512.h.
// Permutacao: keccakF da implementacao AVX-512 do HQC (R. Cabral).

#include "KeccakP-1600-AVX512.h"

static const uint64_t RC[24] = {
    0x0000000000000001, 0x0000000000008082, 0x800000000000808a,
    0x8000000080008000, 0x000000000000808b, 0x0000000080000001,
    0x8000000080008081, 0x8000000000008009, 0x000000000000008a,
    0x0000000000000088, 0x0000000080008009, 0x000000008000000a,
    0x000000008000808b, 0x800000000000008b, 0x8000000000008089,
    0x8000000000008003, 0x8000000000008002, 0x8000000000000080,
    0x000000000000800a, 0x800000008000000a, 0x8000000080008081,
    0x8000000000008080, 0x0000000080000001, 0x8000000080008008
};

static void keccakF(__m512i *x)
{
	const __m512i r0 = _mm512_set_epi64(0, 0, 0, 27, 28, 62, 1, 0);
	const __m512i r1 = _mm512_set_epi64(0, 0, 0, 20, 55, 6, 44, 36);
	const __m512i r2 = _mm512_set_epi64(0, 0, 0, 39, 25, 43, 10, 3);
	const __m512i r3 = _mm512_set_epi64(0, 0, 0, 8, 21, 15, 45, 41);
	const __m512i r4 = _mm512_set_epi64(0, 0, 0, 14, 56, 61, 2, 18);

	const __m512i t0 = _mm512_set_epi64(0, 0, 0, 2, 4, 1, 3, 0);
	const __m512i t1 = _mm512_set_epi64(0, 0, 0, 3, 0, 2, 4, 1);
	const __m512i t2 = _mm512_set_epi64(0, 0, 0, 4, 1, 3, 0, 2);
	const __m512i t3 = _mm512_set_epi64(0, 0, 0, 0, 2, 4, 1, 3);
	const __m512i t4 = _mm512_set_epi64(0, 0, 0, 1, 3, 0, 2, 4);

	const __m512i p1 = _mm512_set_epi64(3, 4, 10, 2, 9, 1, 8, 0);
	const __m512i p2 = _mm512_set_epi64(10, 2, 4, 3, 8, 0, 9, 1);
	const __m512i p3 = _mm512_set_epi64(0, 0, 0, 0, 11, 3, 12, 4);
	const __m512i p4 = _mm512_set_epi64(12, 11, 0, 8, 3, 2, 1, 0);
	const __m512i p5 = _mm512_set_epi64(0, 0, 0, 9, 1, 0, 3, 2);
	const __m512i p6 = _mm512_set_epi64(0, 0, 0, 10, 7, 6, 5, 4);
	const __m512i p7 = _mm512_set_epi64(0, 0, 0, 11, 3, 4, 2, 7);
	const __m512i p8 = _mm512_set_epi64(0, 0, 0, 4, 9, 5, 8, 6);

	const __m512i p11 = _mm512_set_epi64(0, 0, 0, 3, 2, 1, 0, 4);
	const __m512i p12 = _mm512_set_epi64(0, 0, 0, 0, 4, 3, 2, 1);

	const uint64_t *rc = RC;
	int i;
	__m512i c1, c2, c3, c4, c5;

	for (i = 0; i < 24; i++) {

	/*theta step*/
	c1 = _mm512_ternarylogic_epi64(x[0],x[1],x[2],0x96);
	c1 = _mm512_ternarylogic_epi64(c1,x[3],x[4],0x96);

	c2 = _mm512_permutexvar_epi64(p11, c1);
	c1 = _mm512_permutexvar_epi64(p12, c1);
	c1 = _mm512_rol_epi64(c1,0x01);

	x[0] = _mm512_ternarylogic_epi64(c1,c2,x[0],0x96);
	x[1] = _mm512_ternarylogic_epi64(c1,c2,x[1],0x96);
	x[2] = _mm512_ternarylogic_epi64(c1,c2,x[2],0x96);
	x[3] = _mm512_ternarylogic_epi64(c1,c2,x[3],0x96);
	x[4] = _mm512_ternarylogic_epi64(c1,c2,x[4],0x96);
	/*theta step*/

	/*rho and pi step*/
	x[0] = _mm512_rolv_epi64(x[0],r0);/*15-5-20-10-0*/
	x[1] = _mm512_rolv_epi64(x[1],r1);/*6-21-11-1-16*/
	x[2] = _mm512_rolv_epi64(x[2],r2);/*22-12-2-17-7*/
	x[3] = _mm512_rolv_epi64(x[3],r3);/*13-3-18-8-23*/
	x[4] = _mm512_rolv_epi64(x[4],r4);/*4-19-9-24-14*/

	x[0] = _mm512_permutexvar_epi64(t0, x[0]);
	x[1] = _mm512_permutexvar_epi64(t1, x[1]);
	x[2] = _mm512_permutexvar_epi64(t2, x[2]);
	x[3] = _mm512_permutexvar_epi64(t3, x[3]);
	x[4] = _mm512_permutexvar_epi64(t4, x[4]);
	/*rho and pi step*/

	/*chi step*/
	c1 = x[0];
	c2 = x[1];
	x[0] = _mm512_ternarylogic_epi64(x[0],x[1],x[2],0xD2);
	x[1] = _mm512_ternarylogic_epi64(x[1],x[2],x[3],0xD2);
	x[2] = _mm512_ternarylogic_epi64(x[2],x[3],x[4],0xD2);
	x[3] = _mm512_ternarylogic_epi64(x[3],x[4],c1,0xD2);
	x[4] = _mm512_ternarylogic_epi64(x[4],c1,c2,0xD2);

	c1  = _mm512_permutex2var_epi64(x[0],p1,x[1]);/*15-20-11-10-6-5-1-0*/
	c2  = _mm512_permutex2var_epi64(x[2],p2,x[3]);/*13-12-22-17-3-2-8-7*/

	c3  = _mm512_mask_blend_epi64(0xCC,c1,c2);/*13-12-11-10-3-2-1-0*/
	c4  = _mm512_mask_blend_epi64(0x33,c1,c2);/*15-20-22-17-6-5-8-7*/

	c5  = _mm512_permutex2var_epi64(x[1],p3,x[3]);/*x-x-x-x-18-16-23-21*/
	x[0]= _mm512_permutex2var_epi64(c3,p4,x[4]);/*x-x-x-4-3-2-1-0*/

	x[1]= _mm512_permutex2var_epi64(c4,p5,x[4]);/*x-x-x-9-8-7-6-5*/
	x[2]= _mm512_permutex2var_epi64(c3,p6,x[4]);/*x-x-x-14-13-12-11-10*/

	c2  = _mm512_mask_blend_epi64(0x10,c4,x[4]);/*x-20-22-24-x-x-x-x*/
	c3  = _mm512_mask_blend_epi64(0x0F,c4,c5);/*15-x-x-17-18-16-x-x*/

	x[3]= _mm512_permutex2var_epi64(c3,p7,x[4]);/*x-x-x-19-18-17-16-15*/
	x[4]= _mm512_permutex2var_epi64(c2,p8,c5);/*x-x-x-24-23-22-21-20*/
	/*chi step*/

	/*iota step*/
	c1 = _mm512_maskz_loadu_epi64(0x01,(const __m512i*)rc);
	rc+=1;
	x[0] = _mm512_xor_si512(x[0],c1);
	/*iota step*/
	}
}

/* ------------------------------------------------------------------------ */

// Mascara dos bytes [start, end) de uma linha (0 <= start < end <= 40).
static inline __mmask64 row_mask(unsigned int start, unsigned int end)
{
  return (__mmask64)(((1ULL << end) - 1) & ~((1ULL << start) - 1));
}

// Ponteiro p + delta (delta pode ser negativo).  So e usado em loads/stores
// mascarados: os bytes fora da mascara nao sao acessados (fault suppression
// do AVX-512), entao o endereco efetivo sempre cai dentro do buffer do usuario.
#define PTR_OFFSET(p, delta) ((void *)((uintptr_t)(p) + (uintptr_t)(intptr_t)(delta)))

void KeccakP1600_AVX512_Initialize(KeccakP1600_AVX512_state *state)
{
  for (int r = 0; r < 5; r++)
  {
    state->x[r] = _mm512_setzero_si512();
  }
}

void KeccakP1600_AVX512_Permute_24rounds(KeccakP1600_AVX512_state *state)
{
  keccakF(state->x);
}

void KeccakP1600_AVX512_AddBytes(KeccakP1600_AVX512_state *state,
                                 const uint8_t *data,
                                 unsigned int offset, unsigned int length)
{
  const unsigned int end = offset + length;

  for (unsigned int row = offset / 40; 40 * row < end; row++)
  {
    const unsigned int base = 40 * row;
    const unsigned int start = (base < offset) ? offset - base : 0;
    const unsigned int stop = (end - base < 40) ? end - base : 40;
    const __m512i v = _mm512_maskz_loadu_epi8(
        row_mask(start, stop), PTR_OFFSET(data, (intptr_t)base - (intptr_t)offset));
    state->x[row] = _mm512_xor_si512(state->x[row], v);
  }
}

void KeccakP1600_AVX512_ExtractBytes(const KeccakP1600_AVX512_state *state,
                                     uint8_t *data,
                                     unsigned int offset, unsigned int length)
{
  const unsigned int end = offset + length;

  for (unsigned int row = offset / 40; 40 * row < end; row++)
  {
    const unsigned int base = 40 * row;
    const unsigned int start = (base < offset) ? offset - base : 0;
    const unsigned int stop = (end - base < 40) ? end - base : 40;
    _mm512_mask_storeu_epi8(PTR_OFFSET(data, (intptr_t)base - (intptr_t)offset),
                            row_mask(start, stop), state->x[row]);
  }
}
