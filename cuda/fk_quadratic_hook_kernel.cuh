#pragma once

#include "fk_cubic_hook_kernel.cuh"

namespace fk_quadratic_hook {
using namespace fk_cubic_hook;
constexpr uint32_t kLeadingRows = 6 * 66 * 2 * 32;
constexpr uint32_t kPairs = 190;
constexpr uint64_t kGolden = 0x9e3779b97f4a7c15ULL;
constexpr uint64_t kSeed = 0x5d120f0213aa0001ULL;

__host__ __device__ constexpr uint64_t rot(uint64_t x, uint32_t r) {
  return (x << r) | (x >> ((64 - r) & 63));
}
constexpr uint64_t empty_momentum_salt() {
  uint64_t result = 0;
  for (uint32_t j = 0; j < 11; ++j) result ^= rot(kGolden, j);
  return result;
}
constexpr uint64_t kBaseMomentumSalt = empty_momentum_salt();

__host__ __device__ constexpr uint32_t choose_small(uint32_t n, uint32_t k) {
  if (n < k) return 0;
  uint32_t r = 1;
  for (uint32_t i = 1; i <= k; ++i) r = r * (n + 1 - i) / i;
  return r;
}

// Lex order of the physical symmetric monomials. Insert the additional
// central momentum before hashing, so the two Koszul branches coalesce.
template <uint32_t N>
__host__ __device__ inline uint32_t dressed_ordinal(uint32_t (&axis)[N]) {
  for (uint32_t i = 1; i < N; ++i) {
    const uint32_t x = axis[i];
    uint32_t j = i;
    for (; j && axis[j-1] > x; --j) axis[j] = axis[j-1];
    axis[j] = x;
  }
  constexpr uint32_t n = 10 + N;
  uint32_t lo = 0, rank = 0;
  for (uint32_t i = 0; i < N; ++i) {
    const uint32_t x = axis[i] + i;
    rank += choose_small(n-lo,N-i) - choose_small(n-x,N-i);
    lo = x+1;
  }
  return rank;
}
static_assert(286*64 <= kLeadingRows && 1001*64 <= kRows);

__device__ __forceinline__ uint64_t momentum_salt(uint32_t a, uint32_t b) {
  const uint64_t ra = rot(kGolden, a), rb = rot(kGolden, b);
  if (a == b) return kBaseMomentumSalt ^ ra ^ (3 * ra);
  return kBaseMomentumSalt ^ ra ^ (2 * ra) ^ rb ^ (2 * rb);
}

struct SparseEntry {
  Entry entry;
  uint8_t g, f, degree;
};

template <bool Stripe>
__device__ __forceinline__ void store_sparse(Gaussian *direct, Gaussian64 *striped,
                                             uint32_t index, uint32_t extent,
                                             uint32_t source, uint32_t re,
                                             uint32_t im, uint32_t p) {
  if constexpr (Stripe) {
    auto *dst = striped + uint64_t((source >> 5) % kSparseStripes) * extent + index;
    if (re) atomicAdd(&dst->re, static_cast<unsigned long long>(re));
    if (im) atomicAdd(&dst->im, static_cast<unsigned long long>(im));
  } else {
    atomic_add_mod(&direct[index].re, re, p);
    atomic_add_mod(&direct[index].im, im, p);
  }
}

template<uint32_t Stripes = kSparseStripes>
__global__ void flush_sparse(uint32_t rows_per_prime, Gaussian64 *__restrict__ striped,
                             Gaussian *__restrict__ output) {
  const uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  const uint32_t n = 3 * rows_per_prime;
  if (i >= n) return;
  unsigned long long re = output[i].re, im = output[i].im;
  for (uint32_t k = 0; k < Stripes; ++k) {
    auto &cell = striped[uint64_t(k) * n + i];
    re += cell.re;
    im += cell.im;
    cell = {};
  }
  const uint32_t p = prime_at(i / rows_per_prime);
  output[i] = {uint32_t(re % p), uint32_t(im % p)};
}

template <uint32_t Prime>
__device__ __forceinline__ uint32_t signed_source_mod(int64_t value) {
  const uint64_t u = uint64_t(value);
  const uint32_t r = (value < 0 ? uint64_t(0) - u : u) % Prime;
  return value < 0 && r ? Prime - r : r;
}

// Apply the reciprocal word weights to a terminal PBW state in place.
// Reducing the two integer factors before multiplication computes the same
// field element as the host i128 product, including signed i64 minima.
template <bool Leading, unsigned Transverse = 0>
__global__ void accumulate_resident(const ResidentSourceEntry *__restrict__ source,
                                    uint32_t count, uint32_t lane, uint32_t width,
                                    const ResidentMomentum *__restrict__ momentum,
                                    uint32_t momentum_count,
                                    const uint32_t *__restrict__ offsets,
                                    const SparseEntry *__restrict__ entries,
                                    Gaussian64 *__restrict__ striped,
                                    uint32_t *__restrict__ invalid) {
  const uint32_t id = blockIdx.x * blockDim.x + threadIdx.x;
  if (id >= count) return;
  const auto t = source[id];
  const uint32_t mask = uint32_t(t.key), spinor = t.key >> 32;
  if (spinor >= 32 || __popc(mask) != 12 || !t.value ||
      (id && source[id-1].key >= t.key)) {
    atomicExch(invalid, 3U);
    return;
  }
  const uint32_t residues[3] = {signed_source_mod<kPrime0>(t.value),
      signed_source_mod<kPrime1>(t.value), signed_source_mod<kPrime2>(t.value)};
  for (uint32_t j = offsets[spinor]; j < offsets[spinor + 1]; ++j) {
    const auto s = entries[j];
    const auto e = s.entry;
    uint64_t base;
    bool parity;
    if constexpr (Leading) {
      const uint32_t added = (1U << s.g) | (1U << s.f);
      if (mask & added) continue;
      const uint32_t full = mask | added;
      const uint32_t cut = full ^ (1U << (31 - __clz(full)));
      const uint64_t salt = e.sector ? 0x1000200000000005ULL : 0x1100000000000002ULL;
      base = rot(cut, 43) ^ rot(Transverse ? 1 : s.degree, 9) ^ 0x02d1300000000001ULL
          ^ rot(e.coordinate, 31) ^ salt;
      parity = (greater(mask, s.g) + greater(mask, s.f)) & 1;
    } else {
      uint32_t out_mask = mask;
      parity = false;
      if (s.g != 32) {
        const uint32_t removed = 1U << s.g, inserted = 1U << s.f;
        if (!(mask & removed)) continue;
        const uint32_t hole = mask ^ removed;
        if (hole & inserted) continue;
        out_mask = hole | inserted;
        parity = (greater(mask, s.g) + greater(hole, s.f)) & 1;
      }
      base = uint64_t(out_mask) ^ kSalt ^ (uint64_t(e.coordinate) << 32);
    }
    for (uint32_t m = 0; m < momentum_count; ++m) {
      const auto q = momentum[m];
      const uint32_t a = q.pair & 15, b = q.pair >> 4;
      uint64_t h;
      uint32_t row;
      constexpr uint32_t rows = Leading ? kLeadingRows : kRows;
      if constexpr (Transverse) {
        // Slots 0 and 1 contain +G1(u_e), -G1(u_{e+2}).
        // e=0 is the historical sampled highest parameter; e=1
        // is the lowest (stabilizer-cyclic) parameter.
        const uint32_t extra = (s.degree == 0 ? 2 : 0) + (Transverse-1);
        uint32_t exponent[Leading ? 3 : 4] = {a,b,extra};
        if constexpr (!Leading) exponent[3] = e.axis;
        const uint32_t monomial = dressed_ordinal(exponent);
        const uint32_t sector_row = 2*monomial + e.sector;
        h = mix(base ^ (uint64_t(sector_row) << 45) ^ 0xe48f3bc0693145c5ULL);
        row = sector_row * 32 + (h & 31);
      } else if constexpr (Leading) {
        const uint32_t pair = a * (23 - a) / 2 + b - a;
        h = mix((mix((base ^ momentum_salt(a,b)) + kGolden) ^ kSeed) + kGolden);
        row = (s.degree * 66 + pair) * 64 + e.sector * 32 + (h & 31);
      } else {
        const uint32_t sector_row = (s.degree * kCubics + cubic(a,b,e.axis)) * 2 + e.sector;
        h = mix(base ^ (uint64_t(sector_row) << 45));
        row = sector_row * 32 + (h & 31);
      }
      const bool negative = (h >> 63) != parity;
      const int re = negative ? -int(e.re) : int(e.re), im = negative ? -int(e.im) : int(e.im);
      #pragma unroll
      for (uint32_t k = 0; k < 3; ++k) {
        const uint32_t p = prime_at(k);
        const uint32_t w = uint64_t(residues[k]) * q.weights[k] % p;
        const uint32_t r = re ? (uint64_t(re < 0 ? -re : re) * w) % p : 0;
        const uint32_t i = im ? (uint64_t(im < 0 ? -im : im) * w) % p : 0;
        store_sparse<true>(nullptr, striped, (k * width + lane) * rows + row,
                           3 * width * rows, id,
                           re < 0 && r ? p - r : r, im < 0 && i ? p - i : i, p);
      }
    }
  }
}

// For a sparse plan, visit only actual entries for this free spinor. The
// dense schedule enumerates 6 * 190 pairs per key even if nearly all are empty.
// Folding individual contributions modulo each prime is equivalent to the
// original per-key signed integer reduction followed by a prime-field fold.
template <uint32_t Width, bool Stripe>
__global__ void accumulate_sparse(const uint64_t *__restrict__ keys,
                                  const uint32_t *__restrict__ coefficients,
                                  uint32_t count,
                                  const uint32_t *__restrict__ offsets,
                                  const SparseEntry *__restrict__ entries,
                                  Gaussian *__restrict__ output,
                                  Gaussian64 *__restrict__ striped,
                                  uint32_t *__restrict__ invalid) {
  const uint32_t source = blockIdx.x * blockDim.x + threadIdx.x;
  if (source >= count) return;
  const uint64_t key = keys[source];
  const uint32_t mask = uint32_t(key), meta = key >> 32;
  const uint32_t a = meta & 15, b = (meta >> 4) & 15, spinor = (meta >> 8) & 31;
  if (a > b || b >= 11 || meta >> 13 || __popc(mask) != 12) {
    atomicExch(invalid, 1U);
    return;
  }
  uint32_t weights[3 * Width];
  #pragma unroll
  for (uint32_t prime = 0; prime < 3; ++prime) {
    const uint32_t p = prime_at(prime);
    #pragma unroll
    for (uint32_t lane = 0; lane < Width; ++lane) {
      const uint32_t pc = prime * Width + lane;
      const uint32_t v = coefficients[uint64_t(source) * 3 * Width + pc];
      if (v >= p) atomicExch(invalid, 2U);
      weights[pc] = (uint64_t(v) * inverse_at(prime)) % p;
    }
  }
  const uint32_t pair = a * (23 - a) / 2 + b - a;
  const uint64_t common = momentum_salt(a, b) ^ 0x02d1300000000001ULL;
  for (uint32_t j = offsets[spinor]; j < offsets[spinor + 1]; ++j) {
    const auto s = entries[j];
    const uint32_t added = (1U << s.g) | (1U << s.f);
    if (mask & added) continue;
    const uint32_t full = mask | added;
    const uint32_t cut = full ^ (1U << (31 - __clz(full)));
    const uint64_t base = common ^ rot(s.degree, 9) ^ rot(cut, 43);
    const auto e = s.entry;
    const uint64_t salt = e.sector ? 0x1000200000000005ULL : 0x1100000000000002ULL;
    const uint64_t h = mix((mix((base ^ rot(e.coordinate, 31) ^ salt) + kGolden) ^ kSeed) + kGolden);
    const uint32_t row = (s.degree * 66 + pair) * 64 + e.sector * 32 + (h & 31);
    const bool negative = (h >> 63) != ((greater(mask, s.g) + greater(mask, s.f)) & 1);
    const int re = negative ? -int(e.re) : int(e.re);
    const int im = negative ? -int(e.im) : int(e.im);
    #pragma unroll
    for (uint32_t prime = 0; prime < 3; ++prime) {
      const uint32_t p = prime_at(prime);
      #pragma unroll
      for (uint32_t lane = 0; lane < Width; ++lane) {
        const uint32_t pc = prime * Width + lane;
        const uint32_t weight = weights[pc];
        if (!weight) continue;
        const uint32_t r = re ? (uint64_t(re < 0 ? -re : re) * weight) % p : 0;
        const uint32_t t = im ? (uint64_t(im < 0 ? -im : im) * weight) % p : 0;
        store_sparse<Stripe>(output, striped, pc * kLeadingRows + row,
                             3 * Width * kLeadingRows, source,
                             re < 0 && r ? p - r : r, im < 0 && t ? p - t : t, p);
      }
    }
  }
}

// One block per (source key, gauge degree). The compact plan only lists
// nonzero entries for this free spinor and degree. Collapse its signed
// integer row once, then evaluate all primes and columns from that row.
template <uint32_t Width>
__global__ void accumulate_compact_shared(
    const uint64_t *__restrict__ keys,
    const uint32_t *__restrict__ coefficients,
    const uint32_t *__restrict__ offsets,
    const SparseEntry *__restrict__ entries,
    Gaussian64 *__restrict__ striped,
    uint32_t *__restrict__ invalid) {
  const uint32_t source = blockIdx.x, degree = blockIdx.y;
  const uint64_t key = keys[source];
  const uint32_t mask = uint32_t(key), meta = key >> 32;
  const uint32_t a = meta & 15, b = (meta >> 4) & 15, spinor = (meta >> 8) & 31;
  if (a > b || b >= 11 || meta >> 13 || __popc(mask) != 12) {
    if (!threadIdx.x) atomicExch(invalid, 1U);
    return;
  }
  const uint32_t schedule = degree * 32 + spinor;
  const uint32_t first = offsets[schedule], last = offsets[schedule + 1];
  __shared__ int real[64], imaginary[64];
  __shared__ uint32_t weights[3 * Width];
  if (threadIdx.x < 64) real[threadIdx.x] = imaginary[threadIdx.x] = 0;
  if (threadIdx.x < 3 * Width) {
    const uint32_t prime = threadIdx.x / Width, p = prime_at(prime);
    const uint32_t v = coefficients[uint64_t(source) * 3 * Width + threadIdx.x];
    if (v >= p) atomicExch(invalid, 2U);
    weights[threadIdx.x] = (uint64_t(v) * inverse_at(prime)) % p;
  }
  if (first == last) return;
  __syncthreads();
  const uint64_t common = momentum_salt(a, b) ^ rot(degree, 9) ^ 0x02d1300000000001ULL;
  for (uint32_t j = first + threadIdx.x; j < last; j += blockDim.x) {
    const auto s = entries[j];
    const uint32_t added = (1U << s.g) | (1U << s.f);
    if (mask & added) continue;
    const uint32_t full = mask | added;
    const uint32_t cut = full ^ (1U << (31 - __clz(full)));
    const auto e = s.entry;
    const uint64_t salt = e.sector ? 0x1000200000000005ULL : 0x1100000000000002ULL;
    const uint64_t base = common ^ rot(cut, 43) ^ rot(e.coordinate, 31) ^ salt;
    const uint64_t h = mix((mix(base + kGolden) ^ kSeed) + kGolden);
    const uint32_t row = e.sector * 32 + (h & 31);
    const int sign = ((h >> 63) != ((greater(mask, s.g) + greater(mask, s.f)) & 1)) ? -1 : 1;
    if (e.re) atomicAdd(real + row, sign * int(e.re));
    if (e.im) atomicAdd(imaginary + row, sign * int(e.im));
  }
  __syncthreads();
  const uint32_t pair = a * (23 - a) / 2 + b - a;
  for (uint32_t i = threadIdx.x; i < 3 * Width * 64; i += blockDim.x) {
    const uint32_t pc = i / 64, local_row = i % 64;
    const uint32_t p = prime_at(pc / Width), w = weights[pc];
    const int re = real[local_row], im = imaginary[local_row];
    if (!w || (!re && !im)) continue;
    const uint32_t r = uint64_t(signed_mod(static_cast<unsigned long long>(re), p)) * w % p;
    const uint32_t t = uint64_t(signed_mod(static_cast<unsigned long long>(im), p)) * w % p;
    const uint32_t row = (degree * 66 + pair) * 64 + local_row;
    store_sparse<true>(nullptr, striped, pc * kLeadingRows + row,
                       3 * Width * kLeadingRows, source, r, t, p);
  }
}

// Resident variant of the compact integer-row reduction. Momentum slots
// occupy a separate grid axis and produce disjoint literal rows.
__global__ void accumulate_compact_resident(
    const ResidentSourceEntry *__restrict__ states, uint32_t lane, uint32_t width,
    const ResidentMomentum *__restrict__ momentum, const uint32_t *__restrict__ offsets,
    const SparseEntry *__restrict__ entries, Gaussian64 *__restrict__ striped,
    uint32_t *__restrict__ invalid) {
  const uint32_t source = blockIdx.x, degree = blockIdx.y;
  const auto t = states[source];
  const uint32_t mask = uint32_t(t.key), spinor = t.key >> 32;
  if (spinor >= 32 || __popc(mask) != 12 || !t.value ||
      (source && states[source-1].key >= t.key)) {
    if (!threadIdx.x) atomicExch(invalid, 3U);
    return;
  }
  const uint32_t schedule = degree * 32 + spinor;
  const uint32_t first = offsets[schedule], last = offsets[schedule + 1];
  if (first == last) return;
  const auto q = momentum[blockIdx.z];
  const uint32_t a = q.pair & 15, b = q.pair >> 4;
  __shared__ int real[64], imaginary[64];
  __shared__ uint32_t weights[3];
  if (threadIdx.x < 64) real[threadIdx.x] = imaginary[threadIdx.x] = 0;
  if (threadIdx.x == 0)
    weights[0] = uint64_t(signed_source_mod<kPrime0>(t.value)) * q.weights[0] % kPrime0;
  if (threadIdx.x == 1)
    weights[1] = uint64_t(signed_source_mod<kPrime1>(t.value)) * q.weights[1] % kPrime1;
  if (threadIdx.x == 2)
    weights[2] = uint64_t(signed_source_mod<kPrime2>(t.value)) * q.weights[2] % kPrime2;
  __syncthreads();
  const uint64_t common = momentum_salt(a,b) ^ rot(degree,9) ^ 0x02d1300000000001ULL;
  for (uint32_t j = first + threadIdx.x; j < last; j += blockDim.x) {
    const auto s = entries[j];
    const uint32_t added = (1U << s.g) | (1U << s.f);
    if (mask & added) continue;
    const uint32_t full = mask | added;
    const uint32_t cut = full ^ (1U << (31 - __clz(full)));
    const auto e = s.entry;
    const uint64_t salt = e.sector ? 0x1000200000000005ULL : 0x1100000000000002ULL;
    const uint64_t base = common ^ rot(cut,43) ^ rot(e.coordinate,31) ^ salt;
    const uint64_t h = mix((mix(base + kGolden) ^ kSeed) + kGolden);
    const uint32_t row = e.sector * 32 + (h & 31);
    const int sign = ((h >> 63) != ((greater(mask,s.g) + greater(mask,s.f)) & 1)) ? -1 : 1;
    if (e.re) atomicAdd(real + row, sign * int(e.re));
    if (e.im) atomicAdd(imaginary + row, sign * int(e.im));
  }
  __syncthreads();
  const uint32_t local = threadIdx.x;
  if (local < 64) {
    const int re = real[local], im = imaginary[local];
    if (!re && !im) return;
    const uint32_t pair = a * (23 - a) / 2 + b - a;
    const uint32_t row = (degree * 66 + pair) * 64 + local;
    #pragma unroll
    for (uint32_t k = 0; k < 3; ++k) {
      const uint32_t p = prime_at(k), w = weights[k];
      if (!w) continue;
      const uint32_t r = uint64_t(signed_mod(static_cast<unsigned long long>(re),p)) * w % p;
      const uint32_t i = uint64_t(signed_mod(static_cast<unsigned long long>(im),p)) * w % p;
      store_sparse<true>(nullptr,striped,(k*width+lane)*kLeadingRows+row,
                         3*width*kLeadingRows,source,r,i,p);
    }
  }
}

// Same row hash, cut exterior mask, and common sign as the legacy leading
// hook. Only the execution is changed: one pair schedule and one reduction
// is shared by all three primes with no host fold between batches.
__global__ void accumulate(const uint64_t *__restrict__ keys,
                           const uint32_t *__restrict__ coefficients,
                           uint32_t width, const uint32_t *__restrict__ offsets,
                           const Entry *__restrict__ entries,
                           Gaussian *__restrict__ output,
                           uint32_t *__restrict__ invalid) {
  const uint32_t source = blockIdx.x, degree = blockIdx.y;
  const uint64_t key = keys[source];
  const uint32_t mask = static_cast<uint32_t>(key), meta = key >> 32;
  const uint32_t a = meta & 15, b = (meta >> 4) & 15, spinor = (meta >> 8) & 31;
  if (a > b || b >= 11 || meta >> 13 || __popc(mask) != 12) {
    if (threadIdx.x == 0) atomicExch(invalid, 1U);
    return;
  }
  __shared__ uint16_t pairs[kPairs];
  __shared__ uint32_t masks[kPairs];
  __shared__ uint8_t negatives[kPairs];
  __shared__ uint32_t weights[3 * 32];
  __shared__ unsigned long long real[64], imaginary[64];
  for (uint32_t i = threadIdx.x; i < kPairs; i += kThreads) {
    uint32_t lo = 0, left = i;
    while (left >= 19 - lo) { left -= 19 - lo; ++lo; }
    const uint32_t g = nth(~mask, lo), f = nth(~mask, lo + 1 + left);
    const uint32_t full = mask | (1U << g) | (1U << f);
    pairs[i] = g * 32 + f;
    masks[i] = full ^ (1U << (31 - __clz(full)));
    negatives[i] = (greater(mask, g) + greater(mask, f)) & 1;
  }
  if (threadIdx.x < 3 * width) {
    const uint32_t prime = threadIdx.x / width;
    const uint32_t p = prime_at(prime);
    const uint32_t v = coefficients[uint64_t(source) * 3 * width + threadIdx.x];
    if (v >= p) atomicExch(invalid, 2U);
    weights[threadIdx.x] = (uint64_t(v) * inverse_at(prime)) % p;
  }
  if (threadIdx.x < 64) real[threadIdx.x] = imaginary[threadIdx.x] = 0;
  __syncthreads();

  const uint32_t schedule = (degree * 32 + spinor) * kPlanPairs;
  const uint32_t lane = threadIdx.x & 31, warp = threadIdx.x >> 5;
  const uint64_t common = momentum_salt(a, b) ^ rot(degree, 9) ^ 0x02d1300000000001ULL;
  for (uint32_t s = warp; s < kPairs; s += kThreads / 32) {
    const uint32_t begin = offsets[schedule + pairs[s]], end = offsets[schedule + pairs[s] + 1];
    const uint64_t base = common ^ rot(masks[s], 43);
    for (uint32_t j = begin + lane; j < end; j += 32) {
      const Entry e = entries[j];
      const uint64_t salt = e.sector ? 0x1000200000000005ULL : 0x1100000000000002ULL;
      const uint64_t h = mix((mix((base ^ rot(e.coordinate, 31) ^ salt) + kGolden) ^ kSeed) + kGolden);
      const uint32_t row = e.sector * 32 + (h & 31);
      const int sign = ((h >> 63) != negatives[s]) ? -1 : 1;
      if (e.re) atomicAdd(real + row, static_cast<unsigned long long>(sign * e.re));
      if (e.im) atomicAdd(imaginary + row, static_cast<unsigned long long>(sign * e.im));
    }
  }
  __syncthreads();
  const uint32_t pair = a * (23 - a) / 2 + b - a;
  for (uint32_t i = threadIdx.x; i < 3 * width * 64; i += kThreads) {
    const uint32_t pc = i / 64, row = i % 64, p = prime_at(pc / width);
    const uint32_t weight = weights[pc];
    const unsigned long long re = real[row], im = imaginary[row];
    if (weight == 0 || (re == 0 && im == 0)) continue;
    auto *result = output + uint64_t(pc) * kLeadingRows + (degree * 66 + pair) * 64 + row;
    atomic_add_mod(&result->re, uint64_t(signed_mod(re, p)) * weight % p, p);
    atomic_add_mod(&result->im, uint64_t(signed_mod(im, p)) * weight % p, p);
  }
}
}  // namespace fk_quadratic_hook
