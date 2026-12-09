// SPDX-License-Identifier: MIT

#include "tree.h"
#include "hash.h"
#include <stddef.h>
#include <stdint.h>
#include <string.h>

//  Example of tree for [N = 8]
//  x
//  d = 0: 1
//  d = 1: 2         3
//  d = 2: 4   5     6     7
//  d = 3: 8 9 10 11 12 13 14 15


// static void printBytes(const uint8_t* in, int len){
//     int i;
//     for(i=0;i<len;i++){
//         printf("%.2X", in[i]);
//     }
//     printf("\n");
// }

// primeira chamada: 1020
// segunda chamada: 3
// terceira chamada: 63

// Contextos SHAKE128 pre-computados com HASH_PREFIX_4 || salt, nas tres
// larguras usadas para expandir as arvores.
typedef struct
{
  hash_instance x1;
  hash_instance_x4 x4;
  hash_instance_x8 x8;
} tree_hash_ctx;

static void tree_hash_ctx_init(tree_hash_ctx *pre,
                               const uint8_t salt[AIMER_SALT_SIZE])
{
  hash_init_prefix(&pre->x1, HASH_PREFIX_4);
  hash_update(&pre->x1, salt, AIMER_SALT_SIZE);
  hash_init_prefix_x4(&pre->x4, HASH_PREFIX_4);
  hash_update_x4_1(&pre->x4, salt, AIMER_SALT_SIZE);
  hash_init_prefix_x8(&pre->x8, HASH_PREFIX_4);
  hash_update_x8_1(&pre->x8, salt, AIMER_SALT_SIZE);
}

// Expande os nos first .. first+count-1 de uma arvore (uma repeticao):
//   tree[2*index - off] || tree[2*index - off + 1] =
//       H(prefix4 || salt || rep || index || tree[index - off])
// off = 1 para expand_trees (nodes[rep][0] e o no 1) e off = 2 para
// reconstruct_tree (nodes[0] e o no 2).  Usa x8 enquanto houver pelo menos
// 8 nos, depois x4, e a versao sequencial para nos isolados.
static void expand_level(const tree_hash_ctx *pre,
                         uint8_t (*tree)[AIMER_SEED_SIZE], size_t off,
                         size_t rep, size_t first, size_t count)
{
  uint8_t bufs[8][AIMER_SEED_SIZE + 2];
  const uint8_t *in_ptrs[8];
  uint8_t *out_ptrs[8];

  for (size_t i = 0; i < 8; i++)
  {
    in_ptrs[i] = bufs[i];
  }

  for (size_t index = first; index < first + count;)
  {
    const size_t left = first + count - index;
    const size_t lanes = (left >= 8) ? 8 : (left >= 4) ? 4 : 1;

    for (size_t i = 0; i < lanes; i++)
    {
      bufs[i][0] = (uint8_t)(rep);
      bufs[i][1] = (uint8_t)(index + i);
      memcpy(bufs[i] + 2, tree[index + i - off], AIMER_SEED_SIZE);
      out_ptrs[i] = tree[2 * (index + i) - off];
    }

    if (lanes == 8)
    {
      hash_instance_x8 ctx;
      memcpy(&ctx, &pre->x8, sizeof(hash_instance_x8));
      hash_update_x8(&ctx, in_ptrs, AIMER_SEED_SIZE + 2);
      hash_final_x8(&ctx);
      hash_squeeze_x8(&ctx, out_ptrs, AIMER_SEED_SIZE << 1);
    }
    else if (lanes == 4)
    {
      hash_instance_x4 ctx;
      memcpy(&ctx, &pre->x4, sizeof(hash_instance_x4));
      hash_update_x4(&ctx, in_ptrs, AIMER_SEED_SIZE + 2);
      hash_final_x4(&ctx);
      hash_squeeze_x4(&ctx, out_ptrs, AIMER_SEED_SIZE << 1);
    }
    else
    {
      hash_instance ctx;
      memcpy(&ctx, &pre->x1, sizeof(hash_instance));
      hash_update(&ctx, bufs[0], AIMER_SEED_SIZE + 2);
      hash_final(&ctx);
      hash_squeeze(&ctx, out_ptrs[0], AIMER_SEED_SIZE << 1);
    }
    index += lanes;
  }
}

void expand_trees_AVX512(uint8_t nodes[AIMER_T][2 * AIMER_N - 1][AIMER_SEED_SIZE],
                         const uint8_t salt[AIMER_SALT_SIZE])
{
  tree_hash_ctx pre;
  tree_hash_ctx_init(&pre, salt);

  uint8_t bufs[8][AIMER_SEED_SIZE + 2];
  const uint8_t *in_ptrs[8];
  uint8_t *out_ptrs[8];
  for (size_t i = 0; i < 8; i++)
  {
    in_ptrs[i] = bufs[i];
  }

  // 8 repeticoes em paralelo: o mesmo no (index) de 8 arvores por chamada.
  size_t rep;
  for (rep = 0; rep + 8 <= AIMER_T; rep += 8)
  {
    for (size_t index = 1; index < AIMER_N; index++)
    {
      hash_instance_x8 ctx;
      memcpy(&ctx, &pre.x8, sizeof(hash_instance_x8));
      for (size_t i = 0; i < 8; i++)
      {
        bufs[i][0] = (uint8_t)(rep + i);
        bufs[i][1] = (uint8_t)(index);
        memcpy(bufs[i] + 2, nodes[rep + i][index - 1], AIMER_SEED_SIZE);
        out_ptrs[i] = nodes[rep + i][2 * index - 1];
      }
      hash_update_x8(&ctx, in_ptrs, AIMER_SEED_SIZE + 2);
      hash_final_x8(&ctx);
      hash_squeeze_x8(&ctx, out_ptrs, AIMER_SEED_SIZE << 1);
    }
  }

  // Repeticoes restantes (AIMER_T nao multiplo de 8): paralelismo dentro da
  // arvore, nivel a nivel.
  for (; rep < AIMER_T; rep++)
  {
    for (size_t depth = 0; depth < AIMER_LOGN; depth++)
    {
      expand_level(&pre, nodes[rep], 1, rep, 1U << depth, 1U << depth);
    }
  }
}

void expand_trees(uint8_t nodes[AIMER_T][2 * AIMER_N - 1][AIMER_SEED_SIZE],const uint8_t salt[AIMER_SALT_SIZE])
{
  uint8_t bufs[4][AIMER_SEED_SIZE + 2];
  const uint8_t *in_ptrs[4] = {bufs[0], bufs[1], bufs[2], bufs[3]};
  uint8_t *out_ptrs[4];

  hash_instance_x4 ctx, ctx_;
  hash_init_prefix_x4(&ctx_, HASH_PREFIX_4);
  hash_update_x4_1(&ctx_, salt, AIMER_SALT_SIZE);

  size_t rep, index, depth;
  
  for (rep = 0; rep + 4 <= AIMER_T; rep += 4)
  {
    for (index = 1; index < AIMER_N; index++)
    {
      memcpy(&ctx, &ctx_, sizeof(hash_instance_x4));

      bufs[0][0] = (uint8_t)(rep + 0);
      bufs[1][0] = (uint8_t)(rep + 1);
      bufs[2][0] = (uint8_t)(rep + 2);
      bufs[3][0] = (uint8_t)(rep + 3);

      bufs[0][1] = (uint8_t)(index);
      bufs[1][1] = (uint8_t)(index);
      bufs[2][1] = (uint8_t)(index);
      bufs[3][1] = (uint8_t)(index);

      memcpy(bufs[0] + 2, nodes[rep + 0][index - 1], AIMER_SEED_SIZE);
      memcpy(bufs[1] + 2, nodes[rep + 1][index - 1], AIMER_SEED_SIZE);
      memcpy(bufs[2] + 2, nodes[rep + 2][index - 1], AIMER_SEED_SIZE);
      memcpy(bufs[3] + 2, nodes[rep + 3][index - 1], AIMER_SEED_SIZE);

      hash_update_x4(&ctx, in_ptrs, AIMER_SEED_SIZE + 2);
      hash_final_x4(&ctx);
      

      out_ptrs[0] = nodes[rep + 0][2 * index - 1];
      out_ptrs[1] = nodes[rep + 1][2 * index - 1];
      out_ptrs[2] = nodes[rep + 2][2 * index - 1];
      out_ptrs[3] = nodes[rep + 3][2 * index - 1];

      hash_squeeze_x4(&ctx, out_ptrs, AIMER_SEED_SIZE << 1);
  // printf("após\n");
  // printf("nodes[%d][%d]: ",rep + 0,2 * index - 1);
  // printBytes((uint8_t *)nodes[rep + 0][2 * index - 1],32);
  // printf("nodes[%d][%d]: ",rep + 0,1 * index - 1);
  // printBytes((uint8_t *)nodes[rep + 1][2 * index - 1],32);
  // printf("nodes[%d][%d]: ",rep + 2,2 * index - 1);
  // printBytes((uint8_t *)nodes[rep + 2][2 * index - 1],32);
  // printf("nodes[%d][%d]: ",rep + 3,2 * index - 1);
  // printBytes((uint8_t *)nodes[rep + 3][2 * index - 1],32);
    }
    // exit(1);
  }
  
  hash_instance ctx1, ctx1_;
  hash_init_prefix(&ctx1_, HASH_PREFIX_4);
  hash_update(&ctx1_, salt, AIMER_SALT_SIZE);

  for (; rep < AIMER_T; rep++)
  {
    for (depth = 0; depth < 2; depth++)
    {
      for (index = (1U << depth); index < (2U << depth); index++) 
      {
        memcpy(&ctx1, &ctx1_, sizeof(hash_instance));
        bufs[0][0] = (uint8_t)(rep);
        bufs[0][1] = (uint8_t)(index);
        memcpy(bufs[0] + 2, nodes[rep][index - 1], AIMER_SEED_SIZE);

        hash_update(&ctx1, bufs[0], AIMER_SEED_SIZE + 2);
        hash_final(&ctx1);
        hash_squeeze(&ctx1, nodes[rep][2 * index - 1], AIMER_SEED_SIZE << 1);
        
      }
    }
    // depth = 2;
    for (; depth < AIMER_LOGN; depth++)
    {
      for (index = (1U << depth); index < (2U << depth); index += 4)
      {
        memcpy(&ctx, &ctx_, sizeof(hash_instance_x4));

        bufs[0][0] = (uint8_t)(rep);
        bufs[1][0] = (uint8_t)(rep);
        bufs[2][0] = (uint8_t)(rep);
        bufs[3][0] = (uint8_t)(rep);

        bufs[0][1] = (uint8_t)(index + 0);
        bufs[1][1] = (uint8_t)(index + 1);
        bufs[2][1] = (uint8_t)(index + 2);
        bufs[3][1] = (uint8_t)(index + 3);

        memcpy(bufs[0] + 2, nodes[rep][index - 1], AIMER_SEED_SIZE);
        memcpy(bufs[1] + 2, nodes[rep][index + 0], AIMER_SEED_SIZE);
        memcpy(bufs[2] + 2, nodes[rep][index + 1], AIMER_SEED_SIZE);
        memcpy(bufs[3] + 2, nodes[rep][index + 2], AIMER_SEED_SIZE);

        hash_update_x4(&ctx, in_ptrs, AIMER_SEED_SIZE + 2);
        hash_final_x4(&ctx);

        out_ptrs[0] = nodes[rep][2 * index - 1];
        out_ptrs[1] = nodes[rep][2 * index + 1];
        out_ptrs[2] = nodes[rep][2 * index + 3];
        out_ptrs[3] = nodes[rep][2 * index + 5];

        hash_squeeze_x4(&ctx, out_ptrs, AIMER_SEED_SIZE << 1);
        
      }
    }
  }
  
}

void reveal_all_but(uint8_t reveal_path[AIMER_LOGN][AIMER_SEED_SIZE],
                    const uint8_t nodes[2 * AIMER_N - 1][AIMER_SEED_SIZE],
                    size_t cover_index)
{
  size_t index = cover_index + AIMER_N;
  for (size_t depth = 0; depth < AIMER_LOGN; depth++)
  {
    // index ^ 1 is sibling index
    memcpy(reveal_path[depth], nodes[(index ^ 1) - 1], AIMER_SEED_SIZE);

    // go to parent node
    index >>= 1;
  }
}

void reconstruct_tree(uint8_t nodes[2 * AIMER_N - 2][AIMER_SEED_SIZE],
                      const uint8_t salt[AIMER_SALT_SIZE],
                      const uint8_t reveal_path[AIMER_LOGN][AIMER_SEED_SIZE],
                      size_t rep_index,
                      size_t cover_index)
{
  size_t index, depth, path;
  uint8_t bufs[4][AIMER_SEED_SIZE + 2];
  const uint8_t *in_ptrs[4] = {bufs[0], bufs[1], bufs[2], bufs[3]};
  uint8_t *out_ptrs[4];

  hash_instance_x4 ctx, ctx_;
  hash_init_prefix_x4(&ctx_, HASH_PREFIX_4);
  hash_update_x4_1(&ctx_, salt, AIMER_SALT_SIZE);

  // depth = 1
  hash_instance ctx1;
  uint8_t buffer[AIMER_SALT_SIZE + AIMER_SEED_SIZE + 3];

  hash_init(&ctx1);
  path = ((cover_index + AIMER_N) >> (AIMER_LOGN - 1)) ^ 1;

  buffer[0] = HASH_PREFIX_4;
  memcpy(buffer + 1, salt, AIMER_SALT_SIZE);
  buffer[AIMER_SALT_SIZE + 1] = rep_index;
  buffer[AIMER_SALT_SIZE + 2] = path;
  memcpy(buffer + AIMER_SALT_SIZE + 3, reveal_path[AIMER_LOGN - 1],
         AIMER_SEED_SIZE);

  hash_update(&ctx1, buffer, AIMER_SALT_SIZE+ AIMER_SEED_SIZE + 3);
  hash_final(&ctx1);
  hash_squeeze(&ctx1, nodes[(path << 1) - 2], 2 * AIMER_SEED_SIZE);

  for (depth = 2; depth < AIMER_LOGN; depth++)
  {
    path = ((cover_index + AIMER_N) >> (AIMER_LOGN - depth)) ^ 1;
    memcpy(nodes[path - 2], reveal_path[AIMER_LOGN - depth], AIMER_SEED_SIZE);

    for (index = (1U << depth); index < (2U << depth); index += 4)
    {
      memcpy(&ctx, &ctx_, sizeof(hash_instance_x4));

      bufs[0][0] = (uint8_t)(rep_index);
      bufs[1][0] = (uint8_t)(rep_index);
      bufs[2][0] = (uint8_t)(rep_index);
      bufs[3][0] = (uint8_t)(rep_index);

      bufs[0][1] = (uint8_t)(index + 0);
      bufs[1][1] = (uint8_t)(index + 1);
      bufs[2][1] = (uint8_t)(index + 2);
      bufs[3][1] = (uint8_t)(index + 3);

      memcpy(bufs[0] + 2, nodes[index - 2], AIMER_SEED_SIZE);
      memcpy(bufs[1] + 2, nodes[index - 1], AIMER_SEED_SIZE);
      memcpy(bufs[2] + 2, nodes[index + 0], AIMER_SEED_SIZE);
      memcpy(bufs[3] + 2, nodes[index + 1], AIMER_SEED_SIZE);

      hash_update_x4(&ctx, in_ptrs, AIMER_SEED_SIZE + 2);
      hash_final_x4(&ctx);

      out_ptrs[0] = nodes[2 * index - 2];
      out_ptrs[1] = nodes[2 * index + 0];
      out_ptrs[2] = nodes[2 * index + 2];
      out_ptrs[3] = nodes[2 * index + 4];

      hash_squeeze_x4(&ctx, out_ptrs, AIMER_SEED_SIZE << 1);
    }
  }

  path = ((cover_index + AIMER_N) >> (AIMER_LOGN - depth)) ^ 1;
  memcpy(nodes[path - 2], reveal_path[AIMER_LOGN - depth], AIMER_SEED_SIZE);
}

void reconstruct_tree_AVX512(uint8_t nodes[2 * AIMER_N - 2][AIMER_SEED_SIZE],
                             const uint8_t salt[AIMER_SALT_SIZE],
                             const uint8_t reveal_path[AIMER_LOGN][AIMER_SEED_SIZE],
                             size_t rep_index,
                             size_t cover_index)
{
  size_t depth, path;

  tree_hash_ctx pre;
  tree_hash_ctx_init(&pre, salt);

  // depth = 1: so o no revelado tem semente conhecida
  path = ((cover_index + AIMER_N) >> (AIMER_LOGN - 1)) ^ 1;
  memcpy(nodes[path - 2], reveal_path[AIMER_LOGN - 1], AIMER_SEED_SIZE);
  expand_level(&pre, nodes, 2, rep_index, path, 1);

  for (depth = 2; depth < AIMER_LOGN; depth++)
  {
    path = ((cover_index + AIMER_N) >> (AIMER_LOGN - depth)) ^ 1;
    memcpy(nodes[path - 2], reveal_path[AIMER_LOGN - depth], AIMER_SEED_SIZE);
    expand_level(&pre, nodes, 2, rep_index, 1U << depth, 1U << depth);
  }

  path = ((cover_index + AIMER_N) >> (AIMER_LOGN - depth)) ^ 1;
  memcpy(nodes[path - 2], reveal_path[AIMER_LOGN - depth], AIMER_SEED_SIZE);
}
