#pragma once

#include <cuda_runtime.h>
#include <cstdint>
#include <type_traits>

// Complete Weyl one-contraction hook response. Entries are a shared exact
// integer lift, not per-prime plans. Pair 1024 leaves the exterior mask
// unchanged and already carries the negative coefficient of B(f,g) I.
namespace fk_cubic_hook {
constexpr uint32_t kPrime0 = 1073741783, kPrime1 = 1073741723, kPrime2 = 1073741719;
constexpr uint32_t kInverse0 = 338460347, kInverse1 = 863347465, kInverse2 = 202964348;
constexpr uint32_t kPrimes[3] = {kPrime0, kPrime1, kPrime2};
constexpr uint32_t kInverseDenominator[3] = {kInverse0, kInverse1, kInverse2};
constexpr uint32_t kDenominator = 26880;
constexpr uint32_t kCubics = 286;
constexpr uint32_t kRows = 6 * kCubics * 2 * 32;
constexpr uint32_t kPlanPairs = 1025;
constexpr uint32_t kOffsets = 6 * 32 * kPlanPairs + 1;
constexpr uint32_t kThreads = 128;
constexpr uint32_t kIdentity = 1024;
constexpr uint32_t kReplaceChoices = 12 * 21;
constexpr uint32_t kPairChoices = kReplaceChoices + 1;
constexpr uint32_t kLocalRows = 11 * 2 * 32;
constexpr uint64_t kSalt = 0x5e200f1013aa0000ULL;

struct Entry {
  int16_t re, im;
  uint16_t coordinate;
  uint8_t axis, sector;
};
struct Gaussian {
  uint32_t re, im;
};
struct Gaussian64 { unsigned long long re, im; };
struct ResidentSourceEntry { uint64_t key; int64_t value; };
struct ResidentMomentum { uint32_t pair, weights[3]; };
constexpr uint32_t kSparseStripes = 32;
static_assert(sizeof(Entry) == 8 && sizeof(Gaussian) == 8);
static_assert(sizeof(ResidentSourceEntry) == 16 && sizeof(ResidentMomentum) == 16);

__device__ __forceinline__ uint32_t prime_at(uint32_t index) {
  return index == 0 ? kPrime0 : index == 1 ? kPrime1 : kPrime2;
}

__device__ __forceinline__ uint32_t inverse_at(uint32_t index) {
  return index == 0 ? kInverse0 : index == 1 ? kInverse1 : kInverse2;
}

__device__ __forceinline__ uint32_t nth(uint32_t mask, uint32_t n) {
  while (n-- != 0) mask &= mask - 1;
  return static_cast<uint32_t>(__ffs(mask)) - 1;
}

__device__ __forceinline__ uint32_t greater(uint32_t mask, uint32_t bit) {
  return __popc((mask >> bit) & ~1U);
}

__host__ __device__ __forceinline__ uint32_t cubic(uint32_t a, uint32_t b, uint32_t c) {
  // a <= b, but c can occur anywhere including a repeated endpoint.
  const uint32_t lo = a < c ? a : c;
  const uint32_t hi = b > c ? b : c;
  const uint32_t mid = a + b + c - lo - hi;
  const uint32_t n = 13 - lo;
  return kCubics - n * (n - 1) * (n - 2) / 6
      + (mid - lo) * (23 - lo - mid) / 2 + hi - mid;
}

__device__ __forceinline__ uint64_t mix(uint64_t value) {
  value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
  value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
  return value ^ (value >> 31);
}

__device__ __forceinline__ uint32_t signed_mod(unsigned long long x, uint32_t p) {
  if ((x >> 63) == 0) return x % p;
  const uint32_t y = (~x + 1) % p;
  return y ? p - y : 0;
}

// The three pinned primes are 2^30-d with d <= 105. For any u64 x, the
// first fold is at most (2^30-1)+(2^34-1)*105 and the second is at most
// (2^30-1)+1680*105 < 2p. One subtraction then gives the canonical residue.
__host__ __device__ __forceinline__ uint32_t near30_mod(uint64_t x,uint32_t p) {
  constexpr uint32_t base = 1U<<30, mask = base-1;
  const uint32_t d = base-p;
  const uint64_t y = (x & mask) + (x>>30)*d;
  const uint32_t z = (uint32_t(y) & mask) + uint32_t(y>>30)*d;
  return z>=p ? z-p : z;
}

__host__ __device__ __forceinline__ uint32_t signed_near30_mod(uint64_t x,uint32_t p) {
  if (!(x>>63)) return near30_mod(x,p);
  const uint32_t z=near30_mod(~x+1,p);
  return z?p-z:0;
}

template<bool Fast>
__device__ __forceinline__ uint32_t hook_mod(uint64_t x,uint32_t p) {
  if constexpr (Fast) return near30_mod(x,p);
  else return x % p;
}
template<bool Fast>
__device__ __forceinline__ uint32_t hook_signed_mod(uint64_t x,uint32_t p) {
  if constexpr (Fast) return signed_near30_mod(x,p);
  else return signed_mod(x,p);
}

__device__ __forceinline__ void atomic_add_mod(uint32_t *address, uint32_t x, uint32_t p) {
  if (x == 0) return;
  uint32_t old = atomicAdd(address, 0U);
  while (true) {
    uint32_t sum = old + x;
    if (sum >= p) sum -= p;
    const uint32_t observed = atomicCAS(address, old, sum);
    if (observed == old) return;
    old = observed;
  }
}

// Grid x is canonical source keys. Grid y is the gauge channel, so short
// batches have six times as many independent blocks. Each block shares an
// exact accumulation across every active column and all three primes.
template<bool Resident = false, bool Projected = false, bool FastPrime = false>
__global__ void accumulate(const uint64_t *__restrict__ keys,
                           const uint32_t *__restrict__ coefficients,
                           uint32_t width, const uint32_t *__restrict__ offsets,
                           const Entry *__restrict__ entries,
                           Gaussian *__restrict__ output,
                           uint32_t *__restrict__ invalid,
                           const ResidentSourceEntry *__restrict__ states,
                           uint32_t resident_lane,
                           const ResidentMomentum *__restrict__ momentum,
                           Gaussian64 *__restrict__ striped) {
  const uint32_t source = blockIdx.x, degree = blockIdx.y;
  static_assert(!Projected || Resident);
  static_assert(!FastPrime || Resident);
  uint32_t mask, p0, p1, spinor;
  uint32_t axes = (1U << 11) - 1;
  int64_t value = 0;
  if constexpr (Resident) {
    const auto state = states[source];
    const uint64_t free = state.key >> 32;
    const uint32_t pair = momentum[blockIdx.z].pair;
    mask = static_cast<uint32_t>(state.key);
    spinor = uint32_t(free);
    p0 = pair & 15;
    p1 = (pair >> 4) & 15;
    if constexpr (Projected) axes = pair >> 8;
    value = state.value;
    if (free >= 32 || !value || (source && states[source - 1].key >= state.key)) {
      if (!threadIdx.x) atomicExch(invalid, 3U);
      return;
    }
  } else {
    const uint64_t key = keys[source];
    const uint32_t meta = key >> 32;
    mask = static_cast<uint32_t>(key);
    p0 = meta & 15;
    p1 = (meta >> 4) & 15;
    spinor = (meta >> 8) & 31;
    if (meta >> 13) {
      if (!threadIdx.x) atomicExch(invalid, 1U);
      return;
    }
  }
  if (p0 > p1 || p1 >= 11 || __popc(mask) != 12 ||
      (Projected && (!axes || axes >> 11))) {
    if (threadIdx.x == 0) atomicExch(invalid, 1U);
    return;
  }
  __shared__ uint16_t pairs[kPairChoices];
  __shared__ uint32_t masks[kPairChoices];
  __shared__ uint8_t negatives[kPairChoices];
  __shared__ uint32_t sector_rows[11];
  __shared__ uint32_t weights[Resident ? 3 : 3 * 32];
  // Resident open verifies the absolute sum of each signed schedule fits i32.
  using Bin = std::conditional_t<Resident, int, unsigned long long>;
  __shared__ Bin real[kLocalRows], imaginary[kLocalRows];
  const uint32_t packed_rows = Projected ? 64 * __popc(axes) : kLocalRows;

  for (uint32_t i = threadIdx.x; i < kPairChoices; i += kThreads) {
    if (i == kReplaceChoices) {
      pairs[i] = kIdentity;
      masks[i] = mask;
      negatives[i] = 0;
    } else {
      const uint32_t r = nth(mask, i / 21);
      const uint32_t hole = mask ^ (1U << r);
      const uint32_t w = nth(~hole, i % 21);
      pairs[i] = r * 32 + w;
      masks[i] = hole | (1U << w);
      negatives[i] = (greater(mask, r) + greater(hole, w)) & 1;
    }
  }
  if (threadIdx.x < 11) {
    sector_rows[threadIdx.x] = (degree * kCubics + cubic(p0, p1, threadIdx.x)) * 2;
  }
  if constexpr (Resident) {
    if (threadIdx.x < 3) {
      const uint32_t prime = threadIdx.x, p = prime_at(prime);
      weights[prime] = hook_mod<FastPrime>(
          uint64_t(hook_signed_mod<FastPrime>(static_cast<unsigned long long>(value), p))
          * momentum[blockIdx.z].weights[prime],p);
    }
  } else if (threadIdx.x < 3 * width) {
    const uint32_t prime = threadIdx.x / width;
    const uint32_t value = coefficients[static_cast<uint64_t>(source) * 3 * width + threadIdx.x];
    const uint32_t p = prime_at(prime);
    if (value >= p) atomicExch(invalid, 2U);
    weights[threadIdx.x] = (uint64_t(value) * inverse_at(prime)) % p;
  }
  for (uint32_t i = threadIdx.x; i < packed_rows; i += kThreads) {
    real[i] = imaginary[i] = 0;
  }
  __syncthreads();

  const uint32_t schedule = (degree * 32 + spinor) * kPlanPairs;
  const uint32_t lane = threadIdx.x & 31;
  const uint32_t warp = threadIdx.x >> 5;
  for (uint32_t s = warp; s < kPairChoices; s += kThreads / 32) {
    const uint32_t begin = offsets[schedule + pairs[s]];
    const uint32_t end = offsets[schedule + pairs[s] + 1];
    const uint64_t base = uint64_t(masks[s]) ^ kSalt;
    for (uint32_t j = begin + lane; j < end; j += 32) {
      const Entry e = entries[j];
      uint32_t local_axis = e.axis;
      if constexpr (Projected) {
        const uint32_t bit = 1U << e.axis;
        if (!(axes & bit)) continue;
        local_axis = __popc(axes & (bit - 1));
      }
      const uint32_t sector_row = sector_rows[e.axis] + e.sector;
      const uint64_t hash = mix(base ^ (uint64_t(e.coordinate) << 32)
                                   ^ (uint64_t(sector_row) << 45));
      const uint32_t row = (local_axis * 2 + e.sector) * 32 + (hash & 31);
      const int sign = ((hash >> 63) != negatives[s]) ? -1 : 1;
      if (e.re != 0) atomicAdd(real + row, static_cast<Bin>(sign * e.re));
      if (e.im != 0) atomicAdd(imaginary + row, static_cast<Bin>(sign * e.im));
    }
  }
  __syncthreads();
  for (uint32_t i = threadIdx.x; i < 3 * (Resident ? 1 : width) * packed_rows; i += kThreads) {
    const uint32_t pc = i / packed_rows, r = i % packed_rows;
    const uint32_t p = prime_at(Resident ? pc : pc / width);
    const uint32_t weight = weights[pc];
    const unsigned long long re = real[r], im = imaginary[r];
    if (weight == 0 || (re == 0 && im == 0)) continue;
    const uint32_t axis = Projected ? nth(axes, r / 64) : r / 64;
    const uint32_t row = (sector_rows[axis] + ((r / 32) & 1)) * 32 + (r & 31);
    const uint32_t rmod = hook_mod<FastPrime>(uint64_t(hook_signed_mod<FastPrime>(re,p))*weight,p);
    const uint32_t imod = hook_mod<FastPrime>(uint64_t(hook_signed_mod<FastPrime>(im,p))*weight,p);
    if constexpr (Resident) {
      const uint64_t stripe = (source >> 5) % kSparseStripes;
      auto *result = striped + (stripe * 3 * width + pc * width + resident_lane) * kRows + row;
      if (rmod) atomicAdd(&result->re, static_cast<unsigned long long>(rmod));
      if (imod) atomicAdd(&result->im, static_cast<unsigned long long>(imod));
    } else {
      Gaussian *result = output + uint64_t(pc) * kRows + row;
      atomic_add_mod(&result->re, rmod, p);
      atomic_add_mod(&result->im, imod, p);
    }
  }
}
}  // namespace fk_cubic_hook
