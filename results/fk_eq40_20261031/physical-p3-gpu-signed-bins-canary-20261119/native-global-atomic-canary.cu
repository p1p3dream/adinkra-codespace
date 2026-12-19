// Drive the actual native-output CUDA kernels with a small, independently
// checkable collision. The full production replay is a separate receipt.
#include "second_momentum_fx_cuda.cu"
#include <array>
#include <cassert>
#include <iostream>

template <class T> T *managed(size_t n) {
  T *p = nullptr;
  const auto error = cudaMallocManaged(&p, n * sizeof(T));
  if (error != cudaSuccess) {
    std::cerr << cudaGetErrorString(error) << '\n';
    std::abort();
  }
  std::fill_n(p, n, T{});
  return p;
}

static void sync_device() {
  auto error = cudaGetLastError();
  if (error == cudaSuccess) error = cudaDeviceSynchronize();
  if (error != cudaSuccess) {
    std::cerr << cudaGetErrorString(error) << '\n';
    std::abort();
  }
}

static uint64_t mix_host(uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

static uint64_t power_host(uint64_t x, uint32_t k, uint32_t p) {
  uint64_t y = 1;
  for (; k != 0; k >>= 1, x = x * x % p)
    if (k & 1) y = y * x % p;
  return y;
}

int main() {
  constexpr std::array<uint32_t, 3> p = {1073741783, 1073741723, 1073741719};
  std::array<uint32_t, 3> inverse = {};
  for (size_t j = 0; j < p.size(); ++j) {
    inverse[j] = power_host(13440, p[j] - 2, p[j]);
    assert(inverse[j] * uint64_t{13440} % p[j] == 1);
  }
  constexpr uint32_t active = 2, n = 13, per_prime = active * kP3Rows;
  constexpr size_t total = 3ULL * per_prime;
  constexpr uint64_t func_salt = 0x7e18a26df13a4501ULL;
  constexpr uint64_t pair_salt = 0x1352b2fa78dcbbdfULL;
  constexpr uint32_t mask = (1U << 12) - 1;
  constexpr uint32_t functional_mask = (1U << 11) - 1;
  const uint64_t base = mix_host(func_salt ^ (uint64_t{functional_mask} << 43) ^ pair_salt);
  const uint64_t hash = mix_host(base ^ 0x5d120f0213aa0001ULL);
  const uint32_t hot_row = (hash & 31U) + (11 + 2) * 32;  // sector 1, axis 2
  const int sign = (hash >> 63) ? -1 : 1;
  auto *keys = managed<uint64_t>(n);
  auto *values = managed<uint32_t>(n * 3 * active);
  auto *plan_offsets = managed<uint32_t>(kP3PairOffsetCount);
  auto *plan = managed<P3ThreePrimeDeviceEntry>(1);
  auto *pair_salts = managed<uint64_t>(kMomentumPairs);
  auto *real = managed<uint32_t>(total);
  auto *imag = managed<uint32_t>(total);
  auto *wide_real = managed<unsigned long long>(total);
  auto *wide_imag = managed<unsigned long long>(total);
  auto *expanded = managed<unsigned long long>(3 * active);
  auto *invalid = managed<uint32_t>(1);

  // For this deliberately colliding batch, every CTA uses the same legal
  // source mask. Only the first scheduled spinor pair, (0, 0), contributes.
  std::fill_n(plan_offsets + 1, kP3PairOffsetCount - 1, 1U);
  *plan = {func_salt, 271, -13, 2, 1, 0};
  pair_salts[0] = pair_salt;
  std::fill_n(keys, n, mask);
  for (uint32_t i = 0; i < n; ++i) {
    for (uint32_t f = 0; f < 3; ++f)
      for (uint32_t j = 0; j < active; ++j)
        values[(i * 3 + f) * active + j] =
            (j != 0 && i == 0) ? 0 : p[f] - 1 - i - j - f;
  }
  for (uint32_t f = 0; f < 3; ++f)
    for (uint32_t j = 0; j < active; ++j) {
      const size_t k = size_t{f * active + j} * kP3Rows + hot_row;
      real[k] = p[f] - 2;
      imag[k] = p[f] - 3;
    }

  constexpr uint32_t tile = 256;
  constexpr uint32_t grid = (total + tile - 1) / tile;
  convert_p3_three_prime_output<false><<<grid, tile>>>(
      real, imag, wide_real, wide_imag, per_prime, p[0], p[1], p[2]);
  sync_device();
  // Independent high-bit folding canary outside the hot row.
  wide_real[total - 1] = UINT64_MAX;
  wide_imag[total - 1] = UINT64_MAX - 1;
  for (uint32_t repeat = 0; repeat < 2; ++repeat) {
    accumulate_p3_three_prime_multicol_kernel<<<n, 128>>>(
        keys, values, n, active, plan_offsets, plan, pair_salts,
        p[0], p[1], p[2], inverse[0], inverse[1], inverse[2],
        wide_real, wide_imag, expanded, invalid);
    sync_device();
    convert_p3_three_prime_output<true><<<grid, tile>>>(
        real, imag, wide_real, wide_imag, per_prime, p[0], p[1], p[2]);
    sync_device();
    assert(*invalid == 0);
    for (uint32_t f = 0; f < 3; ++f)
      for (uint32_t j = 0; j < active; ++j) {
        const uint32_t field = p[f];
        const size_t slot = f * active + j;
        uint64_t sum = 0, count = 0;
        for (uint32_t i = 0; i < n; ++i) {
          const uint32_t x = values[(i * 3 + f) * active + j];
          sum = (sum + x) % field;
          count += x != 0;
        }
        const auto residue = [field](int x) {
          return static_cast<uint64_t>(x < 0 ? field - (-x) : x);
        };
        const auto expected = [&](int coef, uint32_t old) {
          const uint64_t one = sum * inverse[f] % field * residue(sign * coef) % field;
          return (old + one * (repeat + 1)) % field;
        };
        for (uint32_t i = 0; i < kP3Rows; ++i) {
          const size_t k = slot * kP3Rows + i;
          uint64_t er = 0, ei = 0;
          if (i == hot_row) {
            er = expected(271, field - 2);
            ei = expected(-13, field - 3);
          } else if (k + 1 == total) {
            er = UINT64_MAX % field;
            ei = (UINT64_MAX - 1) % field;
          }
          assert(real[k] == er && imag[k] == ei);
          assert(wide_real[k] == er && wide_imag[k] == ei);
        }
        assert(expanded[slot] == count * (repeat + 1));
      }
  }
  std::cout << "native_output_fixture exact_cells=" << 2 * total * 2
            << " source_blocks=" << n * 2
            << " prime_column_lanes=" << 3 * active << " high_boundary=passed\n";
  for (void *ptr : std::array<void*, 11>{keys, values, plan_offsets, plan,
       pair_salts, real, imag, wide_real, wide_imag, expanded, invalid})
    assert(cudaFree(ptr) == cudaSuccess);
}
