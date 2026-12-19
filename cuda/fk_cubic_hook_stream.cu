#include "fk_cubic_hook_kernel.cuh"
#include "fk_quadratic_hook_kernel.cuh"
#include "fk_quartic_hook_kernel.cuh"

#include <algorithm>
#include <array>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <new>

namespace {
using namespace fk_cubic_hook;

struct Stream {
  int device;
  int leading;
  uint32_t width, capacity;
  unsigned transverse = 0;
  uint32_t *offsets = nullptr, *coeff = nullptr, *invalid = nullptr;
  uint32_t *sparse_offsets = nullptr;
  fk_quadratic_hook::SparseEntry *sparse_entries = nullptr;
  fk_quadratic_hook::Gaussian64 *striped = nullptr;
  fk_quadratic_hook::ResidentMomentum *resident_momentum = nullptr;
  uint32_t sparse_max_entries = 0;
  uint64_t selected_pairs_low = UINT64_MAX;
  uint32_t selected_pairs_high = 3;
  bool select_canonical_pairs = false;
  bool compact_leading = false;
  bool compact_resident_leading = false;
  bool block_resident_cubic = false;
  bool fast_cubic_prime = false;
  bool select_canonical_cubics = false;
  std::array<uint16_t, 66> cubic_axes{};
  bool used = false;
  uint64_t allocated_bytes = 0;
  uint64_t sparse_pending = 0;
  uint64_t *keys = nullptr;
  Entry *entries = nullptr;
  Gaussian *out = nullptr;
  cudaStream_t cuda = nullptr;
  cudaEvent_t start = nullptr, end = nullptr;
  ~Stream() {
    cudaSetDevice(device);
    if (cuda) cudaStreamSynchronize(cuda);
    cudaFree(offsets); cudaFree(coeff); cudaFree(invalid);
    cudaFree(keys); cudaFree(entries); cudaFree(out);
    cudaFree(sparse_offsets); cudaFree(sparse_entries);
    cudaFree(striped);
    cudaFree(resident_momentum);
    if (start) cudaEventDestroy(start);
    if (end) cudaEventDestroy(end);
    if (cuda) cudaStreamDestroy(cuda);
  }
  size_t coefficients(uint32_t n) const { return size_t(n) * 3 * width; }
  bool quartic() const { return leading == 2; }
  uint32_t rows() const {
    return quartic() ? fk_quartic_hook::kRows : leading ? fk_quadratic_hook::kLeadingRows : kRows;
  }
  size_t bytes() const {
    return size_t(3) * width * rows() * sizeof(Gaussian);
  }
  size_t striped_bytes() const {
    return size_t(3) * width * rows() *
        (quartic() ? fk_quartic_hook::kStripes : fk_quadratic_hook::kSparseStripes)
        * sizeof(fk_quadratic_hook::Gaussian64);
  }
  cudaError_t flush_sparse() {
    if (!sparse_pending) return cudaSuccess;
    const uint32_t rows_per_prime = width * rows(), n = 3 * rows_per_prime;
    if (quartic())
      fk_quadratic_hook::flush_sparse<fk_quartic_hook::kStripes>
          <<<(n + kThreads - 1) / kThreads, kThreads, 0, cuda>>>(rows_per_prime, striped, out);
    else
      fk_quadratic_hook::flush_sparse<>
          <<<(n + kThreads - 1) / kThreads, kThreads, 0, cuda>>>(rows_per_prime, striped, out);
    const auto result = cudaGetLastError();
    if (result == cudaSuccess) sparse_pending = 0;
    return result;
  }
};

int msg(char *err, size_t len, const char *operation, cudaError_t e = cudaSuccess) {
  if (err && len)
    std::snprintf(err, len, "%s%s%s", operation, e == cudaSuccess ? "" : ": ",
                  e == cudaSuccess ? "" : cudaGetErrorString(e));
  return 1;
}

#define CHECK(call) do { const auto e = (call); if (e != cudaSuccess) return msg(err, len, #call, e); } while (0)
#define STREAM_CHECK(call) do {                              \
  const auto e = (call);                                     \
  if (e != cudaSuccess) {                                     \
    cudaStreamSynchronize(s->cuda);                           \
    return msg(err, len, #call, e);                           \
  }                                                          \
} while (0)
}  // namespace

extern "C" int fk_cubic_stream_open(int device, int leading, uint32_t width, uint32_t capacity,
    uint64_t cap, const uint32_t *offsets, const Entry *entries, uint32_t count,
    void **handle, char *err, size_t len) {
  const bool force_compact = leading == 3;
  if (force_compact) leading = 1;
  const unsigned transverse = (leading >= 4 && leading <= 6) ? 1 :
                               (leading >= 8 && leading <= 10) ? 2 : 0;
  if (transverse) leading -= int(4*transverse);
  if (!handle || device < 0 || leading < 0 || leading > 2 || width == 0 || width > 3 || capacity == 0 ||
      !offsets || !entries || count == 0 || offsets[0] != 0 || offsets[kOffsets-1] != count ||
      !std::is_sorted(offsets, offsets + kOffsets)) return msg(err, len, "invalid cubic stream configuration");
  *handle = nullptr;
  const bool quartic = leading == 2;
  if (transverse && offsets[2*32*kPlanPairs] != count)
    return msg(err, len, "transverse plan accepts exactly two factor slots");
  for (uint32_t i = 0; i < count; ++i) {
    const Entry e = entries[i];
    const bool invalid = quartic ? (e.axis >= 121 || e.axis % 11 > e.axis / 11 ||
                                 e.sector != 1 || e.coordinate != 0)
        : (e.axis >= 11 || (leading && e.axis != 0) || e.sector >= 2 ||
           e.coordinate >= (e.sector ? 5082 : 605));
    if (invalid || (e.re == 0 && e.im == 0) || (transverse && (e.sector != 1 || e.coordinate != 0)))
      return msg(err, len, "invalid Weyl plan entry");
  }
  std::unique_ptr<Stream> s(new (std::nothrow) Stream{device, leading, width, capacity, transverse});
  if (!s) return msg(err, len, "cannot allocate cubic stream metadata");
  const char *request_sparse = std::getenv("ADYNKRA_GPU_SPARSE_LEADING_HOOK");
  const char *request_cubic = std::getenv("ADYNKRA_GPU_RESIDENT_CUBIC_HOOK");
  const char *request_block = std::getenv("ADYNKRA_GPU_CANONICAL_CUBIC_BLOCK");
  const char *request_compact_resident = std::getenv("ADYNKRA_GPU_COMPACT_RESIDENT_LEADING");
  const char *canonical_resident = std::getenv("ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING");
  const char *projected_pairs = std::getenv("ADYNKRA_GPU_CANONICAL_LEADING_PAIRS");
  const bool compact_resident = leading == 1 && !transverse && !force_compact
      && request_compact_resident && request_compact_resident[0] == '1' && !request_compact_resident[1]
      && canonical_resident && canonical_resident[0] == '1' && !canonical_resident[1]
      && projected_pairs && *projected_pairs;
  const bool resident_cubic = !leading && request_cubic &&
      request_cubic[0] == '1' && request_cubic[1] == '\0';
  const bool block_resident_cubic = resident_cubic && !transverse && request_block
      && request_block[0] == '1' && request_block[1] == '\0';
  const bool compact_leading = force_compact || compact_resident ||
      (leading == 1 && !transverse && request_sparse &&
       request_sparse[0] == '3' && request_sparse[1] == '\0');
  const bool sparse_leading = leading && request_sparse &&
      (request_sparse[0] == '1' || request_sparse[0] == '2') && request_sparse[1] == '\0';
  const bool sparse = quartic || sparse_leading || (resident_cubic && !block_resident_cubic)
      || compact_leading;
  const bool striped = quartic || resident_cubic || compact_leading ||
                       (sparse_leading && request_sparse[0] == '2');
  s->compact_leading = compact_leading;
  s->compact_resident_leading = compact_resident;
  s->block_resident_cubic = block_resident_cubic;
  if (const char* fast = std::getenv("ADYNKRA_GPU_CANONICAL_CUBIC_FAST_PRIME")) {
    if (std::strcmp(fast,"0") && (std::strcmp(fast,"1") || !block_resident_cubic))
      return msg(err,len,"fast prime folding requires resident canonical cubic blocks");
    s->fast_cubic_prime = !std::strcmp(fast,"1");
  }
  if (const char *triples = std::getenv("ADYNKRA_GPU_CANONICAL_CUBIC_TRIPLES")) {
    const char *canonical = std::getenv("ADYNKRA_GPU_RESIDENT_CANONICAL_CUBIC");
    if (!block_resident_cubic || !canonical || std::strcmp(canonical, "1") || !*triples)
      return msg(err, len, "triple projection requires canonical resident cubic blocks");
    std::array<bool, kCubics> chosen{};
    int previous = -1;
    while (*triples) {
      uint32_t n = 0;
      if (*triples < '0' || *triples > '9') return msg(err, len, "bad cubic projection list");
      while (*triples >= '0' && *triples <= '9') {
        n = 10 * n + uint32_t(*triples++ - '0');
        if (n >= kCubics) return msg(err, len, "canonical cubic ordinal out of range");
      }
      if (int(n) <= previous) return msg(err, len, "canonical cubic ordinals not increasing");
      previous = n;
      chosen[n] = true;
      if (*triples && (*triples++ != ',' || !*triples))
        return msg(err, len, "bad cubic projection separator");
    }
    for (uint32_t a = 0; a < 11; ++a)
      for (uint32_t b = a; b < 11; ++b) {
        const uint32_t pair = a * (23 - a) / 2 + b - a;
        for (uint32_t c = 0; c < 11; ++c)
          if (chosen[cubic(a,b,c)]) s->cubic_axes[pair] |= 1U << c;
      }
    s->select_canonical_cubics = true;
  }
  if (block_resident_cubic) {
    uint64_t re = 0, im = 0;
    for (uint32_t schedule = 0; schedule < 6 * 32; ++schedule) {
      re = im = 0;
      const uint32_t a = offsets[schedule * kPlanPairs],
                     b = offsets[(schedule + 1) * kPlanPairs];
      for (uint32_t j = a; j < b; ++j) {
        re += std::abs(int(entries[j].re));
        im += std::abs(int(entries[j].im));
      }
      if (re > INT_MAX || im > INT_MAX)
        return msg(err, len, "compact signed cubic rows exceed i32");
    }
  }
  if (transverse && !striped) return msg(err, len, "transverse plan requires the resident stripe path");
  if (const char *pairs = std::getenv("ADYNKRA_GPU_CANONICAL_LEADING_PAIRS")) {
    const char *resident = std::getenv("ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING");
    if (leading != 1 || transverse || !striped || (compact_leading && !compact_resident) || !resident ||
        resident[0] != '1' || resident[1] != '\0' || !*pairs)
      return msg(err, len, "pair projection requires canonical resident leading stripes");
    s->select_canonical_pairs = true;
    s->selected_pairs_low = s->selected_pairs_high = 0;
    int previous = -1;
    while (*pairs) {
      uint32_t n = 0;
      if (*pairs < '0' || *pairs > '9')
        return msg(err, len, "bad pair projection list");
      while (*pairs >= '0' && *pairs <= '9') {
        n = n * 10 + uint32_t(*pairs++ - '0');
        if (n >= 66) return msg(err, len, "canonical pair out of range");
      }
      if (int(n) <= previous)
        return msg(err, len, "canonical pairs are not strictly increasing");
      previous = n;
      if (n < 64) s->selected_pairs_low |= 1ULL << n;
      else s->selected_pairs_high |= 1U << (n - 64);
      if (*pairs && (*pairs++ != ',' || !*pairs))
        return msg(err, len, "bad pair projection separator");
    }
  }
  std::array<uint32_t, 6 * 32 + 1> sparse_offsets{};
  const size_t sparse_offsets_bytes = (compact_leading ? sparse_offsets.size() : 33) * sizeof(uint32_t);
  std::unique_ptr<fk_quadratic_hook::SparseEntry[]> sparse_entries;
  if (sparse) {
    sparse_entries.reset(new (std::nothrow) fk_quadratic_hook::SparseEntry[count]);
    if (!sparse_entries) return msg(err, len, "cannot allocate sparse hook plan");
    uint32_t at = 0;
    if (compact_leading) {
      for (uint32_t schedule = 0; schedule < 6 * 32; ++schedule) {
        sparse_offsets[schedule] = at;
        uint64_t re_bound = 0, im_bound = 0;
        const uint32_t base = schedule * kPlanPairs;
        for (uint32_t pair = 0; pair < kPlanPairs; ++pair) {
          const uint32_t g = pair / 32, f = pair % 32;
          for (uint32_t j = offsets[base + pair]; j < offsets[base + pair + 1]; ++j) {
            if (g >= f) return msg(err, len, "invalid compact leading pair");
            const auto e = entries[j];
            re_bound += std::abs(int(e.re));
            im_bound += std::abs(int(e.im));
            sparse_entries[at++] = {e, uint8_t(g), uint8_t(f), uint8_t(schedule / 32)};
          }
        }
        if (re_bound > INT_MAX || im_bound > INT_MAX)
          return msg(err, len, "compact signed leading rows exceed i32");
        s->sparse_max_entries = std::max(s->sparse_max_entries, at - sparse_offsets[schedule]);
      }
      sparse_offsets.back() = at;
    } else for (uint32_t spinor = 0; spinor < 32; ++spinor) {
      sparse_offsets[spinor] = at;
      for (uint32_t degree = 0; degree < 6; ++degree) {
        const uint32_t base = (degree * 32 + spinor) * kPlanPairs;
        for (uint32_t pair = 0; pair < kPlanPairs; ++pair) {
          const uint32_t g = pair / 32, f = pair % 32;
          for (uint32_t j = offsets[base + pair]; j < offsets[base + pair + 1]; ++j) {
            if (leading && g >= f) return msg(err, len, "invalid sparse leading pair");
            sparse_entries[at++] = {entries[j], uint8_t(g), uint8_t(f), uint8_t(degree)};
          }
        }
      }
      s->sparse_max_entries = std::max(s->sparse_max_entries, at - sparse_offsets[spinor]);
    }
    if (at != count) return msg(err, len, "incomplete sparse hook plan");
    if (!compact_leading) sparse_offsets[32] = at;
  }
  const uint64_t plan_bytes = sparse
      ? sparse_offsets_bytes + uint64_t(count) * sizeof(fk_quadratic_hook::SparseEntry)
      : uint64_t(kOffsets) * 4 + uint64_t(count) * sizeof(Entry);
  const uint64_t required = plan_bytes
      + uint64_t(capacity) * 8 + uint64_t(s->coefficients(capacity)) * 4 + s->bytes() + 4
      + (striped ? s->striped_bytes() + 66 * sizeof(fk_quadratic_hook::ResidentMomentum) : 0);
  if (required > cap) return msg(err, len, "cubic stream allocation exceeds its cap");
  s->allocated_bytes = required;
  CHECK(cudaSetDevice(device));
  CHECK(cudaStreamCreateWithFlags(&s->cuda, cudaStreamNonBlocking));
  CHECK(cudaEventCreate(&s->start));
  CHECK(cudaEventCreate(&s->end));
  if (sparse) {
    CHECK(cudaMalloc(&s->sparse_offsets, sparse_offsets_bytes));
    CHECK(cudaMalloc(&s->sparse_entries, size_t(count) * sizeof(fk_quadratic_hook::SparseEntry)));
    CHECK(cudaMemcpyAsync(s->sparse_offsets, sparse_offsets.data(), sparse_offsets_bytes, cudaMemcpyHostToDevice, s->cuda));
    CHECK(cudaMemcpyAsync(s->sparse_entries, sparse_entries.get(), size_t(count) * sizeof(fk_quadratic_hook::SparseEntry), cudaMemcpyHostToDevice, s->cuda));
  } else {
    CHECK(cudaMalloc(&s->offsets, size_t(kOffsets) * 4));
    CHECK(cudaMalloc(&s->entries, size_t(count) * sizeof(Entry)));
    CHECK(cudaMemcpyAsync(s->offsets, offsets, size_t(kOffsets) * 4, cudaMemcpyHostToDevice, s->cuda));
    CHECK(cudaMemcpyAsync(s->entries, entries, size_t(count) * sizeof(Entry), cudaMemcpyHostToDevice, s->cuda));
  }
  CHECK(cudaMalloc(&s->keys, size_t(capacity) * 8));
  CHECK(cudaMalloc(&s->coeff, s->coefficients(capacity) * 4));
  CHECK(cudaMalloc(&s->out, s->bytes()));
  CHECK(cudaMalloc(&s->invalid, 4));
  if (striped) {
    CHECK(cudaMalloc(&s->striped, s->striped_bytes()));
    CHECK(cudaMemsetAsync(s->striped, 0, s->striped_bytes(), s->cuda));
    CHECK(cudaMalloc(&s->resident_momentum, 66 * sizeof(fk_quadratic_hook::ResidentMomentum)));
  }
  CHECK(cudaMemsetAsync(s->out, 0, s->bytes(), s->cuda));
  CHECK(cudaMemsetAsync(s->invalid, 0, 4, s->cuda));
  CHECK(cudaStreamSynchronize(s->cuda));
  *handle = s.release();
  return 0;
}

extern "C" int fk_cubic_stream_push(void *handle, const uint64_t *keys, const uint32_t *coeff,
    uint32_t count, float *ms, char *err, size_t len) {
  auto *s = static_cast<Stream *>(handle);
  if (!s || !keys || !coeff || !ms || count == 0 || count > s->capacity)
    return msg(err, len, "invalid cubic stream batch");
  if (s->transverse || s->quartic() || s->block_resident_cubic ||
      (!s->leading && s->sparse_entries))
    return msg(err, len, "resident contraction does not accept expanded host keys");
  s->used = true;
  CHECK(cudaSetDevice(s->device));
  if (s->striped) {
    // Every product adds a nonnegative residue below the largest prime.
    // Reserve room for the prior folded residue as well. The worst case
    // assumes every product contributes to a single real or imaginary row.
    constexpr uint64_t max_products = UINT64_MAX / (kPrime0 - 1) - 1;
    // The compact block has already combined all signed contributions to
    // a row. It adds at most one residue for each source key and row.
    const uint64_t possible = uint64_t(count) *
        (s->compact_leading ? 1 : s->sparse_max_entries);
    if (possible > max_products) return msg(err, len, "sparse stripe batch exceeds integer bound");
    if (possible > max_products - s->sparse_pending) STREAM_CHECK(s->flush_sparse());
    s->sparse_pending += possible;
  }
  STREAM_CHECK(cudaMemcpyAsync(s->keys, keys, size_t(count) * 8, cudaMemcpyHostToDevice, s->cuda));
  STREAM_CHECK(cudaMemcpyAsync(s->coeff, coeff, s->coefficients(count) * 4, cudaMemcpyHostToDevice, s->cuda));
  STREAM_CHECK(cudaEventRecord(s->start, s->cuda));
  if (s->compact_leading) {
    const dim3 blocks(count, 6);
    #define COMPACT(W) fk_quadratic_hook::accumulate_compact_shared<W><<<blocks, kThreads, 0, s->cuda>>>( \
        s->keys, s->coeff, s->sparse_offsets, s->sparse_entries, s->striped, s->invalid)
    if (s->width == 1) COMPACT(1);
    else if (s->width == 2) COMPACT(2);
    else COMPACT(3);
    #undef COMPACT
  } else if (s->sparse_entries) {
    const uint32_t blocks = (count - 1) / kThreads + 1;
    #define SPARSE(W,S) fk_quadratic_hook::accumulate_sparse<W,S><<<blocks, kThreads, 0, s->cuda>>>( \
        s->keys, s->coeff, count, s->sparse_offsets, s->sparse_entries, s->out, s->striped, s->invalid)
    if (s->width == 1) { if (s->striped) SPARSE(1,true); else SPARSE(1,false); }
    else if (s->width == 2) { if (s->striped) SPARSE(2,true); else SPARSE(2,false); }
    else { if (s->striped) SPARSE(3,true); else SPARSE(3,false); }
    #undef SPARSE
  } else if (s->leading)
    fk_quadratic_hook::accumulate<<<dim3(count, 6), kThreads, 0, s->cuda>>>(
        s->keys, s->coeff, s->width, s->offsets, s->entries, s->out, s->invalid);
  else
    fk_cubic_hook::accumulate<false><<<dim3(count, 6), kThreads, 0, s->cuda>>>(
        s->keys, s->coeff, s->width, s->offsets, s->entries, s->out, s->invalid,
        nullptr, 0, nullptr, nullptr);
  STREAM_CHECK(cudaGetLastError());
  STREAM_CHECK(cudaEventRecord(s->end, s->cuda));
  uint32_t invalid = 0;
  STREAM_CHECK(cudaMemcpyAsync(&invalid, s->invalid, 4, cudaMemcpyDeviceToHost, s->cuda));
  CHECK(cudaStreamSynchronize(s->cuda));
  CHECK(cudaEventElapsedTime(ms, s->start, s->end));
  return invalid ? msg(err, len, "kernel rejected source key or coefficient") : 0;
}

extern "C" uint64_t fk_cubic_stream_allocated_bytes(const void *handle) {
  const auto *s = static_cast<const Stream *>(handle);
  return s ? s->allocated_bytes : 0;
}

extern "C" int fk_cubic_stream_restore_leading(void *handle, const Gaussian *rows, size_t count,
                                                char *err, size_t len) {
  auto *s = static_cast<Stream *>(handle);
  if (!s || !s->compact_leading || s->used || !rows || count != s->bytes() / sizeof(Gaussian))
    return msg(err, len, "invalid compact leading checkpoint restore");
  const size_t lane_rows = size_t(s->width) * s->rows();
  for (size_t i = 0; i < count; ++i) {
    const uint32_t prime = kPrimes[i / lane_rows];
    if (rows[i].re >= prime || rows[i].im >= prime)
      return msg(err, len, "noncanonical compact leading checkpoint residue");
  }
  CHECK(cudaSetDevice(s->device));
  STREAM_CHECK(cudaMemcpyAsync(s->out, rows, s->bytes(), cudaMemcpyHostToDevice, s->cuda));
  CHECK(cudaStreamSynchronize(s->cuda));
  s->used = true;
  return 0;
}

extern "C" int fk_cubic_stream_read(void *handle, Gaussian *out, char *err, size_t len) {
  auto *s = static_cast<Stream *>(handle);
  if (!s || !out) return msg(err, len, "invalid cubic stream result");
  CHECK(cudaSetDevice(s->device));
  if (s->striped) STREAM_CHECK(s->flush_sparse());
  STREAM_CHECK(cudaMemcpyAsync(out, s->out, s->bytes(), cudaMemcpyDeviceToHost, s->cuda));
  CHECK(cudaStreamSynchronize(s->cuda));
  return 0;
}

extern "C" int fk_hook_stream_push_resident(void *handle, const void *source,
    uint32_t count, int source_device, uint32_t lane,
    const fk_quadratic_hook::ResidentMomentum *momenta, uint32_t momentum_count,
    float *ms, char *err, size_t len) {
  auto *s = static_cast<Stream *>(handle);
  if (!s || (s->compact_leading && !s->compact_resident_leading) || !s->striped ||
      source_device != s->device || lane >= s->width ||
      (!source && count) || !momenta || !momentum_count || momentum_count > 66 || !ms)
    return msg(err, len, "invalid resident hook source");
  *ms = 0;
  std::array<bool, 66> seen{};
  for (uint32_t i = 0; i < momentum_count; ++i) {
    const auto &m = momenta[i];
    const uint32_t a = m.pair & 15, b = m.pair >> 4;
    if (b >= 11 || a > b)
      return msg(err, len, "invalid resident momentum pair");
    if (s->compact_resident_leading || s->block_resident_cubic) {
      const uint32_t pair = a * (23 - a) / 2 + b - a;
      if (seen[pair]) return msg(err, len, "duplicate compact resident momentum pair");
      seen[pair] = true;
    }
    for (uint32_t k = 0; k < 3; ++k)
      if (m.weights[k] >= kPrimes[k])
        return msg(err, len, "invalid resident momentum residue");
  }
  std::array<fk_quadratic_hook::ResidentMomentum,66> projected;
  if (s->select_canonical_pairs || s->select_canonical_cubics) {
    uint32_t kept = 0;
    for (uint32_t i = 0; i < momentum_count; ++i) {
      auto m = momenta[i];
      const uint32_t a = m.pair & 15, b = m.pair >> 4;
      const uint32_t j = a * (23 - a) / 2 + b - a;
      if (s->select_canonical_cubics) {
        const uint32_t axes = s->cubic_axes[j];
        if (!axes) continue;
        m.pair |= axes << 8;
      } else if (!((j < 64 ? (s->selected_pairs_low >> j)
                          : (s->selected_pairs_high >> (j - 64))) & 1)) {
        continue;
      }
      projected[kept++] = m;
    }
    momenta = projected.data();
    momentum_count = kept;
  }
  if (!count || !momentum_count) return 0;
  CHECK(cudaSetDevice(s->device));
  constexpr uint64_t max_products = UINT64_MAX / (kPrime0 - 1) - 1;
  // For the same output component, every accepted source/plan/momentum
  // triple contributes at most one field residue. Compact output combines
  // all scheduled contributions per source, and pair/degree select disjoint rows.
  // For a fixed cubic monomial, each of its at most three distinct
  // sub-pairs supplies at most one axis after the block reduction.
  const uint64_t per_source = s->compact_resident_leading ? 1
      : s->block_resident_cubic ? std::min<uint32_t>(3, momentum_count)
      : uint64_t(momentum_count) * s->sparse_max_entries;
  const uint64_t max_chunk = per_source ? max_products / per_source : count;
  if (!max_chunk)
    return msg(err, len, "one resident source exceeds the stripe integer bound");
  STREAM_CHECK(cudaMemcpyAsync(s->resident_momentum, momenta,
      momentum_count * sizeof(*momenta), cudaMemcpyHostToDevice, s->cuda));
  STREAM_CHECK(cudaEventRecord(s->start, s->cuda));
  const auto *entries = static_cast<const fk_quadratic_hook::ResidentSourceEntry *>(source);
  // Split only the immutable device view. Each segment keeps the same source
  // order and its bounded accumulation has exactly the same field sum.
  for (uint32_t offset = 0; offset < count;) {
    const uint32_t chunk = uint32_t(std::min<uint64_t>(count - offset, std::min<uint64_t>(max_chunk, INT_MAX)));
    const uint64_t possible = per_source * chunk;
    if (possible > max_products - s->sparse_pending) STREAM_CHECK(s->flush_sparse());
    s->sparse_pending += possible;
    const auto *subspan = entries + offset;
    const uint32_t blocks = (chunk - 1) / kThreads + 1;
    if (s->compact_resident_leading)
      fk_quadratic_hook::accumulate_compact_resident<<<dim3(chunk,6,momentum_count),kThreads,0,s->cuda>>>(
          subspan,lane,s->width,s->resident_momentum,s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->select_canonical_cubics && s->fast_cubic_prime)
      fk_cubic_hook::accumulate<true,true,true><<<dim3(chunk,6,momentum_count),kThreads,0,s->cuda>>>(
          nullptr,nullptr,s->width,s->offsets,s->entries,nullptr,s->invalid,
          subspan,lane,s->resident_momentum,s->striped);
    else if (s->select_canonical_cubics)
      fk_cubic_hook::accumulate<true,true><<<dim3(chunk,6,momentum_count),kThreads,0,s->cuda>>>(
          nullptr,nullptr,s->width,s->offsets,s->entries,nullptr,s->invalid,
          subspan,lane,s->resident_momentum,s->striped);
    else if (s->block_resident_cubic && s->fast_cubic_prime)
      fk_cubic_hook::accumulate<true,false,true><<<dim3(chunk,6,momentum_count),kThreads,0,s->cuda>>>(
          nullptr,nullptr,s->width,s->offsets,s->entries,nullptr,s->invalid,
          subspan,lane,s->resident_momentum,s->striped);
    else if (s->block_resident_cubic)
      fk_cubic_hook::accumulate<true><<<dim3(chunk,6,momentum_count),kThreads,0,s->cuda>>>(
          nullptr,nullptr,s->width,s->offsets,s->entries,nullptr,s->invalid,
          subspan,lane,s->resident_momentum,s->striped);
    else if (s->transverse == 2 && s->quartic())
      fk_quartic_hook::accumulate_resident<2><<<blocks,kThreads,0,s->cuda>>>(
          subspan,chunk,lane,s->width,s->resident_momentum,momentum_count,
          s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->transverse == 2 && s->leading)
      fk_quadratic_hook::accumulate_resident<true,2><<<blocks,kThreads,0,s->cuda>>>(
          subspan,chunk,lane,s->width,s->resident_momentum,momentum_count,
          s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->transverse == 2)
      fk_quadratic_hook::accumulate_resident<false,2><<<blocks,kThreads,0,s->cuda>>>(
          subspan,chunk,lane,s->width,s->resident_momentum,momentum_count,
          s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->transverse && s->quartic())
      fk_quartic_hook::accumulate_resident<true><<<blocks,kThreads,0,s->cuda>>>(
          subspan,chunk,lane,s->width,s->resident_momentum,momentum_count,
          s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->transverse && s->leading)
      fk_quadratic_hook::accumulate_resident<true,true><<<blocks,kThreads,0,s->cuda>>>(
          subspan,chunk,lane,s->width,s->resident_momentum,momentum_count,
          s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->transverse)
      fk_quadratic_hook::accumulate_resident<false,true><<<blocks,kThreads,0,s->cuda>>>(
          subspan,chunk,lane,s->width,s->resident_momentum,momentum_count,
          s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->quartic())
      fk_quartic_hook::accumulate_resident<false><<<blocks,kThreads,0,s->cuda>>>(
          subspan,chunk,lane,s->width,s->resident_momentum,momentum_count,
          s->sparse_offsets,s->sparse_entries,s->striped,s->invalid);
    else if (s->leading)
      fk_quadratic_hook::accumulate_resident<true><<<blocks, kThreads, 0, s->cuda>>>(
          subspan, chunk, lane, s->width, s->resident_momentum, momentum_count,
          s->sparse_offsets, s->sparse_entries, s->striped, s->invalid);
    else
      fk_quadratic_hook::accumulate_resident<false><<<blocks, kThreads, 0, s->cuda>>>(
          subspan, chunk, lane, s->width, s->resident_momentum, momentum_count,
          s->sparse_offsets, s->sparse_entries, s->striped, s->invalid);
    STREAM_CHECK(cudaGetLastError());
    offset += chunk;
  }
  STREAM_CHECK(cudaEventRecord(s->end, s->cuda));
  uint32_t invalid = 0;
  STREAM_CHECK(cudaMemcpyAsync(&invalid, s->invalid, 4, cudaMemcpyDeviceToHost, s->cuda));
  CHECK(cudaStreamSynchronize(s->cuda));
  CHECK(cudaEventElapsedTime(ms, s->start, s->end));
  return invalid ? msg(err, len, "kernel rejected resident terminal state") : 0;
}

extern "C" void fk_cubic_stream_close(void *handle) {
  delete static_cast<Stream *>(handle);
}

// Sparse accumulator for a certified pure-p0 highest source. Keep all
// terminal terms resident, and copy only collected keys and three residues.
namespace {
struct P0Row { unsigned long long key; uint32_t v[3]; uint32_t reserved; };
static_assert(sizeof(P0Row)==24);
struct P0Collect {
  uint32_t device, log2;
  P0Row* map=nullptr; P0Row* compact=nullptr;
  unsigned long long *counts=nullptr;
  ~P0Collect(){cudaSetDevice(device);cudaFree(map);cudaFree(compact);cudaFree(counts);}
};
__device__ __forceinline__ unsigned long long p0_hash(unsigned long long v){
  v=(v^(v>>30))*0xbf58476d1ce4e5b9ULL;
  v=(v^(v>>27))*0x94d049bb133111ebULL;return v^(v>>31);
}
template<uint32_t P> __device__ __forceinline__ uint32_t p0_mod(int64_t x){
  auto v=x%int64_t(P);
  return v<0 ? v+P : v;
}
template<uint32_t P> __device__ __forceinline__ void p0_add(uint32_t* dest,int64_t a,int64_t b){
  uint32_t v=uint64_t(p0_mod<P>(a))*p0_mod<P>(b)%P;
  if(!v)return;
  uint32_t old=atomicAdd(dest,0U),seen;
  do{seen=old;uint32_t z=seen+v;old=atomicCAS(dest,seen,z>=P?z-P:z);}while(old!=seen);
}
__global__ void p0_push(P0Row* map,unsigned long long nodes,
    const fk_quadratic_hook::ResidentSourceEntry* term,uint32_t n,
    int64_t coefficient,unsigned long long* bad){
  for(uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;i<n;i+=blockDim.x*gridDim.x){
    auto t=term[i];
    if(!t.key||t.key>>32>=32||__popc(uint32_t(t.key))!=12||!t.value){atomicAdd(bad,1ULL);continue;}
    auto j=p0_hash(t.key)&(nodes-1);
    bool done=false;
    for(uint32_t k=0;k<2048;++k,j=(j+1)&(nodes-1)){
      auto old=atomicCAS(&map[j].key,0ULL,t.key);
      if(old&&old!=t.key)continue;
      p0_add<1073741783>(&map[j].v[0],t.value,coefficient);
      p0_add<1073741723>(&map[j].v[1],t.value,coefficient);
      p0_add<1073741719>(&map[j].v[2],t.value,coefficient);
      done=true;break;
    }
    if(!done)atomicAdd(bad,1ULL);
  }
}
__global__ void p0_compact(const P0Row* rows,P0Row* compact,unsigned long long n,unsigned long long* count){
  for(auto i=static_cast<unsigned long long>(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=blockDim.x*gridDim.x)
    if(rows[i].v[0]|rows[i].v[1]|rows[i].v[2])compact[atomicAdd(count,1ULL)]=rows[i];
}
int p0_check(cudaError_t s,char* error,size_t cap){
  if(s==cudaSuccess)return 0;
  std::snprintf(error,cap,"%s",cudaGetErrorString(s));return -1;
}
}

extern "C" void* fk_p0_collect_open(int device,uint32_t bits,char* err,size_t cap){
  if(device<0||bits<18||bits>25){std::snprintf(err,cap,"invalid p0 reservoir");return nullptr;}
  if(p0_check(cudaSetDevice(device),err,cap))return nullptr;
  auto d=std::unique_ptr<P0Collect>(new(std::nothrow) P0Collect{uint32_t(device),bits});
  size_t bytes=(1ULL<<bits)*sizeof(P0Row);
  if(!d||p0_check(cudaMalloc(&d->map,bytes),err,cap)||p0_check(cudaMalloc(&d->compact,bytes),err,cap)||
     p0_check(cudaMalloc(&d->counts,16),err,cap)||p0_check(cudaMemset(d->map,0,bytes),err,cap)||
     p0_check(cudaMemset(d->counts,0,16),err,cap))return nullptr;
  return d.release();
}
extern "C" int fk_p0_collect_push(void* handle,const void* source,uint32_t n,int device,
    int64_t coefficient,char* err,size_t cap){
  auto d=static_cast<P0Collect*>(handle);
  if(!source||!n||!coefficient||device!=int(d->device)){std::snprintf(err,cap,"bad p0 borrowed handle");return -1;}
  p0_push<<<2048,256>>>(d->map,1ULL<<d->log2,
      static_cast<const fk_quadratic_hook::ResidentSourceEntry*>(source),n,coefficient,d->counts);
  if(p0_check(cudaGetLastError(),err,cap))return -1;
  return p0_check(cudaStreamSynchronize(nullptr),err,cap);
}
extern "C" int fk_p0_collect_finish(void* handle,const void** compact,uint64_t* count,char* err,size_t cap){
  auto d=static_cast<P0Collect*>(handle);
  p0_compact<<<2048,256>>>(d->map,d->compact,1ULL<<d->log2,d->counts+1);
  if(p0_check(cudaGetLastError(),err,cap))return -1;
  unsigned long long counts[2]={};
  if(p0_check(cudaMemcpy(counts,d->counts,sizeof(counts),cudaMemcpyDeviceToHost),err,cap))return -1;
  if(counts[0]||counts[1]>1ULL<<d->log2){std::snprintf(err,cap,"invalid or full p0 accumulator (%llu)",counts[0]);return -1;}
  *compact=d->compact;*count=counts[1];return 0;
}
extern "C" int fk_p0_collect_download(const void* device,void* out,uint64_t count,char* err,size_t cap){
  if(!count)return 0;
  return p0_check(cudaMemcpy(out,device,count*sizeof(P0Row),cudaMemcpyDeviceToHost),err,cap);
}
extern "C" void fk_p0_collect_close(void* p){delete static_cast<P0Collect*>(p);}
