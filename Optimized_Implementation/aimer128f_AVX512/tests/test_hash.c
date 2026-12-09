// SPDX-License-Identifier: MIT
//
// Compara hash_* (keccak1x, AVX-512) e hash_*_x8 (keccak8x, AVX-512) com o
// SHAKE128 do fips202 (XKCP, AVX2), usando entradas/saidas de tamanhos
// variados e quebradas em varias chamadas para exercitar offsets nao
// alinhados e fronteiras de bloco (rate = 168).

#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "../hash.h"
#include "../common/keccak_avx2/fips202.h"

#define NTESTS   2000
#define MAX_IN   700
#define MAX_OUT  700

static uint32_t rng_state = 0x12345678u;
static uint32_t rnd(void)
{
  rng_state ^= rng_state << 13;
  rng_state ^= rng_state >> 17;
  rng_state ^= rng_state << 5;
  return rng_state;
}

int main(void)
{
  static uint8_t in[8][MAX_IN];
  static uint8_t common[MAX_IN];
  static uint8_t out_x8[8][MAX_OUT + 64];
  static uint8_t out_ref[MAX_OUT];

  for (int t = 0; t < NTESTS; t++)
  {
    size_t common_len = rnd() % 200;
    size_t in_len = rnd() % MAX_IN;
    size_t out_len = 1 + rnd() % MAX_OUT;
    int use_prefix = rnd() & 1;
    uint8_t prefix = (uint8_t)rnd();

    for (size_t j = 0; j < common_len; j++) common[j] = (uint8_t)rnd();
    for (int i = 0; i < 8; i++)
      for (size_t j = 0; j < in_len; j++) in[i][j] = (uint8_t)rnd();
    memset(out_x8, 0xAA, sizeof(out_x8));

    // ---- x8: absorve em pedacos aleatorios ----
    hash_instance_x8 ctx8;
    if (use_prefix) hash_init_prefix_x8(&ctx8, prefix);
    else            hash_init_x8(&ctx8);

    for (size_t pos = 0; pos < common_len;)
    {
      size_t c = 1 + rnd() % (common_len - pos);
      hash_update_x8_1(&ctx8, common + pos, c);
      pos += c;
    }
    for (size_t pos = 0; pos < in_len;)
    {
      size_t c = 1 + rnd() % (in_len - pos);
      const uint8_t *p[8];
      for (int i = 0; i < 8; i++) p[i] = in[i] + pos;
      hash_update_x8(&ctx8, p, c);
      pos += c;
    }
    hash_final_x8(&ctx8);
    for (size_t pos = 0; pos < out_len;)
    {
      size_t c = 1 + rnd() % (out_len - pos);
      uint8_t *p[8];
      for (int i = 0; i < 8; i++) p[i] = out_x8[i] + pos;
      hash_squeeze_x8(&ctx8, p, c);
      pos += c;
    }

    // ---- referencia: fips202 + hash_* sequencial, instancia por instancia ----
    for (int i = 0; i < 8; i++)
    {
      keccak_state ref;
      shake128_init(&ref);
      if (use_prefix) shake128_absorb(&ref, &prefix, 1);
      shake128_absorb(&ref, common, common_len);
      shake128_absorb(&ref, in[i], in_len);
      shake128_finalize(&ref);
      shake128_squeeze(out_ref, out_len, &ref);

      // sequencial AVX-512, tambem quebrado em pedacos
      hash_instance ctx;
      static uint8_t out_seq[MAX_OUT + 64];
      memset(out_seq, 0xAA, sizeof(out_seq));
      if (use_prefix) hash_init_prefix(&ctx, prefix);
      else            hash_init(&ctx);
      for (size_t pos = 0; pos < common_len;)
      {
        size_t c = 1 + rnd() % (common_len - pos);
        hash_update(&ctx, common + pos, c);
        pos += c;
      }
      for (size_t pos = 0; pos < in_len;)
      {
        size_t c = 1 + rnd() % (in_len - pos);
        hash_update(&ctx, in[i] + pos, c);
        pos += c;
      }
      hash_final(&ctx);
      for (size_t pos = 0; pos < out_len;)
      {
        size_t c = 1 + rnd() % (out_len - pos);
        hash_squeeze(&ctx, out_seq + pos, c);
        pos += c;
      }
      if (memcmp(out_ref, out_seq, out_len) != 0)
      {
        printf("FAIL seq t=%d common=%zu in=%zu out=%zu\n",
               t, common_len, in_len, out_len);
        return 1;
      }
      for (size_t j = out_len; j < out_len + 64; j++)
      {
        if (out_seq[j] != 0xAA)
        {
          printf("OVERWRITE seq t=%d at %zu\n", t, j);
          return 1;
        }
      }

      if (memcmp(out_ref, out_x8[i], out_len) != 0)
      {
        printf("FAIL x8 t=%d inst=%d common=%zu in=%zu out=%zu\n",
               t, i, common_len, in_len, out_len);
        return 1;
      }
      // nada pode ser escrito alem de out_len (stores mascarados)
      for (size_t j = out_len; j < out_len + 64; j++)
      {
        if (out_x8[i][j] != 0xAA)
        {
          printf("OVERWRITE t=%d inst=%d at %zu\n", t, i, j);
          return 1;
        }
      }
    }
  }
  printf("hash (x1 e x8) vs fips202: %d testes OK\n", NTESTS);
  return 0;
}
