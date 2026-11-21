#include "fk_cubic_hook_stream.cu"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

using fk_cubic_hook::Entry;
using fk_cubic_hook::Gaussian;

int main() {
  using namespace fk_cubic_hook;
  constexpr uint32_t schedules = 6 * 32;
  constexpr uint32_t capacity = 67;
  const int pair = 12 * 32 + 13;
  std::vector<uint32_t> offsets(schedules * kPlanPairs + 1);
  std::vector<Entry> entries;
  for (uint32_t slot = 0; slot < schedules * kPlanPairs; ++slot) {
    offsets[slot] = entries.size();
    if (slot % kPlanPairs == pair) {
      entries.push_back(Entry{840, -700, 1, 0, 0});
      entries.push_back(Entry{-839, 702, 1, 0, 0});
      entries.push_back(Entry{-42, 0, 29, 0, 1});
    }
  }
  offsets.back() = entries.size();
  std::array<uint64_t, capacity> keys{};
  for (size_t i = 0; i < keys.size(); ++i) {
    const uint32_t mask = (1U << 12) - 1;
    const uint32_t metadata = (uint32_t(i % 32) << 8) | (uint32_t(i / 32) << 4);
    keys[i] = (uint64_t(metadata) << 32) | mask;
  }
  std::sort(keys.begin(), keys.end());
  const auto fail = [](const char *what, const char *error) {
    std::fprintf(stderr, "%s: %s\n", what, error);
    return 1;
  };
  constexpr size_t error_cap = 512;
  char error[error_cap] = {};
  size_t tested = 0;
  for (uint32_t width : {1U, 2U, 3U}) {
    const size_t n = 3 * width * fk_quadratic_hook::kLeadingRows;
    std::vector<Gaussian> expected(n), observed(n), seed(n);
    for (size_t i = 0; i < n; ++i) {
      const uint32_t p = kPrimes[i / (width * fk_quadratic_hook::kLeadingRows)];
      seed[i] = {p - 1 - uint32_t(i % 103), p - 1 - uint32_t(i % 71)};
    }
    std::vector<uint32_t> coefs(keys.size() * 3 * width);
    for (uint32_t k = 0; k < keys.size(); ++k)
      for (uint32_t p = 0; p < 3; ++p)
        for (uint32_t lane = 0; lane < width; ++lane) {
          const auto value = (13U * k + 7U * lane + p) % kPrimes[p];
          coefs[(k * 3 + p) * width + lane] = (k % 5 == 0) ? 0 :
            (k % 2 == 0) ? value : kPrimes[p] - 1 - value;
        }
    for (const char *mode : {"0", "3"}) {
      setenv("ADYNKRA_GPU_SPARSE_LEADING_HOOK", mode, 1);
      void *ctx = nullptr;
      if (fk_cubic_stream_open(0, mode[0] == '3' ? 3 : 1, width, capacity, 512ULL << 20,
             offsets.data(), entries.data(), entries.size(), &ctx, error, error_cap))
        return fail("open", error);
      if (mode[0] == '3') {
        if (!fk_cubic_stream_allocated_bytes(ctx) ||
            !fk_cubic_stream_restore_leading(ctx, seed.data(), seed.size() - 1, error, error_cap))
          return fail("accepted truncated restore", error);
        const Gaussian old = seed[0];
        seed[0].re = kPrimes[0];
        if (!fk_cubic_stream_restore_leading(ctx, seed.data(), seed.size(), error, error_cap))
          return fail("accepted noncanonical restore", "");
        seed[0] = old;
        if (fk_cubic_stream_restore_leading(ctx, seed.data(), seed.size(), error, error_cap))
          return fail("valid restore", error);
        if (!fk_cubic_stream_restore_leading(ctx, seed.data(), seed.size(), error, error_cap))
          return fail("accepted duplicate restore", "");
      }
      float ms = 0;
      if (fk_cubic_stream_push(ctx, keys.data(), coefs.data(), 37, &ms, error, error_cap))
        return fail("first push", error);
      if (mode[0] == '3' && fk_cubic_stream_read(ctx, observed.data(), error, error_cap))
        return fail("intermediate fold", error);
      if (fk_cubic_stream_push(ctx, keys.data() + 37, coefs.data() + 37 * 3 * width,
                              capacity - 37, &ms, error, error_cap))
        return fail("second push", error);
      auto &rows = mode[0] == '0' ? expected : observed;
      if (fk_cubic_stream_read(ctx, rows.data(), error, error_cap))
        return fail("read", error);
      if (mode[0] == '3') {
        for (size_t i = 0; i < n; ++i) {
          const uint32_t p = kPrimes[i / (width * fk_quadratic_hook::kLeadingRows)];
          expected[i].re = (expected[i].re + seed[i].re) % p;
          expected[i].im = (expected[i].im + seed[i].im) % p;
        }
        if (std::memcmp(expected.data(), observed.data(), n * sizeof(Gaussian)))
          return fail("dense / compact mismatch", "");
        if (fk_cubic_stream_read(ctx, observed.data(), error, error_cap) ||
            std::memcmp(expected.data(), observed.data(), n * sizeof(Gaussian)))
          return fail("second read changed rows", error);
        const uint64_t invalid_key = 0;
        if (!fk_cubic_stream_push(ctx, &invalid_key, coefs.data(), 1, &ms, error, error_cap))
          return fail("accepted invalid key", "");
        tested += n;
      }
      fk_cubic_stream_close(ctx);
    }
  }
  constexpr uint32_t overflow_count = 65537;
  std::vector<Entry> bad(overflow_count, Entry{-32768, 0, 1, 0, 0});
  for (size_t j = 0; j < offsets.size(); ++j) offsets[j] = j <= pair ? 0 : overflow_count;
  void *ctx = nullptr;
  if (!fk_cubic_stream_open(0, 1, 1, capacity, 512ULL << 20, offsets.data(),
          bad.data(), bad.size(), &ctx, error, error_cap))
    return fail("accepted unsafe signed bound", "");
  if (!std::strstr(error, "exceed i32")) return fail("wrong capacity rejection", error);
  std::printf("{\"gaussian_rows_matched\":%zu,\"widths\":3,\"forced_fold\":true,"
              "\"checkpoint_restore_and_accumulate\":true,"
              "\"invalid_key_rejected\":true,\"signed_overflow_rejected\":true}\n", tested);
}
