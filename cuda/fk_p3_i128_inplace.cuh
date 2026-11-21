#pragma once

#include <cuda_runtime.h>
#include <cstdint>

namespace fk_p3_i128 {

template <uint32_t Delta>
__host__ __device__ constexpr uint32_t fold(uint64_t x) {
  constexpr uint32_t base = 1U << 30;
  constexpr uint32_t p = base - Delta;
  // Horner input is below 2^39. Two folds leave a number below 2p.
  x = (x & (base - 1)) + (x >> 30) * Delta;
  x = (x & (base - 1)) + (x >> 30) * Delta;
  return static_cast<uint32_t>(x >= p ? x - p : x);
}

template <uint32_t Delta>
__device__ uint32_t reduce(const uint32_t *limbs) {
  constexpr uint32_t p = (1U << 30) - Delta;
  constexpr uint32_t b2 = fold<Delta>(uint64_t(4 * Delta) * (4 * Delta));
  constexpr uint32_t b4 = fold<Delta>(uint64_t(b2) * (4 * Delta) * (4 * Delta));
  uint32_t r = 0;
#pragma unroll
  for (int i = 3; i >= 0; --i)
    r = fold<Delta>(uint64_t(r) * (4 * Delta) + limbs[i]);
  if (limbs[3] >> 31) {
    r += p - b4;
    if (r >= p) r -= p;
  }
  return r;
}

// One thread owns the complete key. Consume its 4*Width input limbs
// before writing 3*Width residues back, retaining a stride of 4*Width.
// Call with Blocks threads; the final partial block must join every ballot.
template <int Width, int Blocks = 256>
__global__ void pack(uint32_t *data, uint32_t keys, uint32_t *counts) {
  static_assert(Width >= 1 && Width <= 3);
  static_assert(Blocks % 32 == 0);
  constexpr int lanes = 3 * Width;
  constexpr int warps = Blocks / 32;
  __shared__ uint32_t partial[lanes][warps];
  const uint64_t key = uint64_t(blockIdx.x) * Blocks + threadIdx.x;
  uint32_t r[lanes] = {};
  if (key < keys) {
    auto *row = data + key * (4 * Width);
#pragma unroll
    for (int j = 0; j < Width; ++j) {
      r[j] = reduce<41>(row + 4 * j);
      r[Width + j] = reduce<101>(row + 4 * j);
      r[2 * Width + j] = reduce<105>(row + 4 * j);
    }
#pragma unroll
    for (int j = 0; j < lanes; ++j) row[j] = r[j];
  }
#pragma unroll
  for (int j = 0; j < lanes; ++j) {
    const uint32_t mask = __ballot_sync(0xffffffffU, r[j] != 0);
    if ((threadIdx.x & 31) == 0) partial[j][threadIdx.x >> 5] = __popc(mask);
  }
  __syncthreads();
  if (threadIdx.x < lanes) {
    uint32_t total = 0;
#pragma unroll
    for (int w = 0; w < warps; ++w) total += partial[threadIdx.x][w];
    if (total) atomicAdd(counts + threadIdx.x, total);
  }
}

}  // namespace fk_p3_i128
