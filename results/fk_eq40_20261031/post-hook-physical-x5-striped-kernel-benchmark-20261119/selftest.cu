#include "fk_cubic_hook_stream.cu"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <utility>
#include <vector>

using namespace fk_cubic_hook;
extern "C" int fk_cubic_stream_open(int, int, uint32_t, uint32_t, uint64_t, const uint32_t *, const Entry *, uint32_t, void **, char *, size_t);
extern "C" int fk_cubic_stream_push(void *, const uint64_t *, const uint32_t *, uint32_t, float *, char *, size_t);
extern "C" int fk_cubic_stream_read(void *, Gaussian *, char *, size_t);
extern "C" void fk_cubic_stream_close(void *);

uint32_t x = 27842209;
uint32_t next() { x ^= x << 13; x ^= x >> 17; x ^= x << 5; return x; }

int main() {
  std::vector<unsigned> selected;
  for (unsigned j = 0; j < 400; ++j) {
    unsigned g = next() % 32, f = next() % 32;
    if (g == f) f = (f + 1) % 32;
    if (f < g) std::swap(f, g);
    selected.push_back((next() % 192) * kPlanPairs + g * 32 + f);
  }
  selected.insert(selected.end(), {31, 31, 31, 63, 94});
  std::sort(selected.begin(), selected.end());
  std::vector<uint32_t> offsets(kOffsets);
  std::vector<Entry> entries;
  unsigned cursor = 0;
  for (unsigned i = 0; i + 1 < kOffsets; ++i) {
    offsets[i] = entries.size();
    while (cursor < selected.size() && selected[cursor] == i) {
      entries.push_back({int16_t(next() & 65535), int16_t(next() & 65535),
                         uint16_t(next() % 604), 0, uint8_t(next() % 2)});
      ++cursor;
    }
  }
  offsets.back() = entries.size();
  entries[0] = {-32768, 32767, 11, 0, 0};
  entries[1] = {32767, -32768, 11, 0, 0};
  entries[2] = {-16384, 8192, 11, 0, 0};
  constexpr unsigned n = 263;
  std::vector<uint64_t> keys(n);
  for (unsigned i = 0; i < n; ++i) {
    unsigned mask = 0, a = next() % 11, b = next() % 11, spin = next() % 32;
    if (a > b) std::swap(a, b);
    while (__builtin_popcount(mask) != 12) mask |= 1U << (next() % 32);
    if (i % 11 == 0) { mask = 8190; a = b = spin = 0; }
    keys[i] = (uint64_t(a | (b << 4) | (spin << 8)) << 32) | mask;
  }
  for (uint32_t w = 1; w <= 3; ++w) {
    std::vector<uint32_t> field(3 * w * n);
    for (unsigned j = 0; j < field.size(); ++j) {
      const uint32_t p = kPrimes[(j / w) % 3];
      field[j] = j % 7 == 0 ? 0 : j % 9 == 0 ? p - 1 : next() % p;
    }
    std::array<std::vector<Gaussian>, 3> rows;
    for (unsigned sparse = 0; sparse < 3; ++sparse) {
      if (sparse) setenv("ADYNKRA_GPU_SPARSE_LEADING_HOOK", sparse == 1 ? "1" : "2", 1);
      else unsetenv("ADYNKRA_GPU_SPARSE_LEADING_HOOK");
      void *ctx = nullptr;
      char err[512] = {};
      if (fk_cubic_stream_open(0, 1, w, n, 1ULL << 30, offsets.data(), entries.data(),
                               entries.size(), &ctx, err, sizeof(err))) {
        std::fprintf(stderr, "%s\n", err); return 1;
      }
      float ms = 0;
      rows[sparse].resize(3 * w * fk_quadratic_hook::kLeadingRows);
      if (fk_cubic_stream_push(ctx, keys.data(), field.data(), 131, &ms, err, sizeof(err))) return 2;
      if (sparse == 2) static_cast<Stream *>(ctx)->sparse_pending = UINT64_MAX / (kPrime0 - 1) - 1;
      if (
          fk_cubic_stream_push(ctx, keys.data() + 131, field.data() + 131*3*w,
                               n - 131, &ms, err, sizeof(err)) ||
          fk_cubic_stream_read(ctx, rows[sparse].data(), err, sizeof(err))) {
        std::fprintf(stderr, "%s\n", err); return 2;
      }
      std::vector<Gaussian> reread(rows[sparse].size());
      if (fk_cubic_stream_read(ctx, reread.data(), err, sizeof(err)) ||
          std::memcmp(reread.data(), rows[sparse].data(), reread.size() * sizeof(Gaussian))) return 6;
      uint64_t bad_key = 0;
      if (!fk_cubic_stream_push(ctx, &bad_key, field.data(), 1, &ms, err, sizeof(err))) return 3;
      fk_cubic_stream_close(ctx);
    }
    if (std::memcmp(rows[0].data(), rows[1].data(), rows[0].size() * sizeof(Gaussian))) return 4;
    if (std::memcmp(rows[0].data(), rows[2].data(), rows[0].size() * sizeof(Gaussian))) return 7;
    unsigned nnz = 0;
    for (const auto &row : rows[1]) nnz += row.re || row.im;
    if (!nnz) return 5;
    std::printf("width=%u entries=%zu keys=%u gaussian_rows=%zu nonzero=%u exact=1 invalid_key_rejected=1 striped_forced_flush_exact=1\n",
                w, entries.size(), n, rows[1].size(), nnz);
  }
}
