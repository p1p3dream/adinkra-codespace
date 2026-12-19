#include "fk_cubic_hook_stream.cu"

#include <array>
#include <cstring>
#include <limits>
#include <vector>

using namespace fk_cubic_hook;
using namespace fk_quadratic_hook;

struct KeyValue { uint64_t key; int64_t value; };

uint32_t rng = 179479211;
uint32_t next() { rng ^= rng << 13; rng ^= rng >> 17; rng ^= rng << 5; return rng; }
uint32_t mod(__int128 x, uint32_t p) {
  x %= p;
  return x < 0 ? uint32_t(x + p) : uint32_t(x);
}

int verify(bool leading) {
  std::vector<uint32_t> slots;
  for (unsigned j = 0; j < 405; ++j) {
    unsigned g = next() % 32, f = next() % 32;
    if (leading && g == f) f = (f + 1) % 32;
    if (leading && f < g) std::swap(f,g);
    slots.push_back((next()%192)*kPlanPairs + g*32 + f);
  }
  if (!leading) for (uint32_t i=0;i<192;++i) { slots.push_back(i*kPlanPairs+kIdentity); slots.push_back(i*kPlanPairs+31*32+31); }
  std::sort(slots.begin(),slots.end());
  std::vector<uint32_t> offsets(kOffsets);
  std::vector<Entry> entries;
  unsigned at = 0;
  for (unsigned i = 0; i + 1 < kOffsets; ++i) {
    offsets[i] = entries.size();
    while (at < slots.size() && slots[at] == i) {
      entries.push_back({int16_t(next() & 65535), int16_t(next() & 65535), uint16_t(next()%604), uint8_t(leading ? 0 : next()%11), uint8_t(next()%2)});
      ++at;
    }
  }
  offsets.back() = entries.size();
  constexpr unsigned n = 259;
  std::vector<KeyValue> source(n);
  for (unsigned i = 0; i < n; ++i) {
    uint32_t mask = 0;
    while (__builtin_popcount(mask) < 12) mask |= 1U << (next() % 32);
    source[i] = {uint64_t(next() % 32) << 32 | mask,
        i % 3 == 0 ? INT64_MIN : i % 3 == 1 ? INT64_MAX : int64_t(next()) - 2157524057LL};
  }
  std::sort(source.begin(), source.end(), [](const auto &a, const auto &b){return a.key < b.key;});
  for (unsigned i = 1; i < n; ++i) if (source[i-1].key >= source[i].key) return 9;
  constexpr std::array<uint32_t, 4> pairs = {0, 1 | (3<<4), 0 | (10<<4), 10 | (10<<4)};
  constexpr std::array<int64_t, 4> momentum = {INT64_MIN, INT64_MAX, -11, 87};
  std::array<ResidentMomentum, 4> weights{};
  for (unsigned j = 0; j < pairs.size(); ++j) {
    weights[j].pair = pairs[j];
    for (unsigned k = 0; k < 3; ++k)
      weights[j].weights[k] = mod(__int128(momentum[j]) * 8 * kInverseDenominator[k], kPrimes[k]);
  }
  KeyValue *device = nullptr;
  if (cudaMalloc(&device, sizeof(KeyValue)*n) != cudaSuccess ||
      cudaMemcpy(device, source.data(), sizeof(KeyValue)*n, cudaMemcpyHostToDevice) != cudaSuccess) return 8;
  for (uint32_t w = 1; w <= 3; ++w) {
    std::vector<uint64_t> expanded;
    for (auto t: source) for (auto p: pairs)
      expanded.push_back((uint64_t((uint32_t(t.key >> 32) << 8) | p) << 32) | uint32_t(t.key));
    std::vector<Gaussian> rows[2];
    for (unsigned resident = 0; resident < 2; ++resident) {
      unsetenv("ADYNKRA_GPU_SPARSE_LEADING_HOOK");
      unsetenv("ADYNKRA_GPU_RESIDENT_CUBIC_HOOK");
      if (resident) setenv(leading ? "ADYNKRA_GPU_SPARSE_LEADING_HOOK" : "ADYNKRA_GPU_RESIDENT_CUBIC_HOOK", leading ? "2" : "1", 1);
      void *ctx = nullptr;
      char err[512] = {};
      if (fk_cubic_stream_open(0,leading,w,expanded.size(),1ULL << 30,offsets.data(),entries.data(),
                              entries.size(),&ctx,err,sizeof(err))) {
        std::fprintf(stderr,"%s\n",err); return 1;
      }
      float ms = 0;
      for (uint32_t lane=0; lane<w; ++lane) {
        if (resident) {
          if (fk_hook_stream_push_resident(ctx,device,n,0,lane,weights.data(),weights.size(),&ms,err,sizeof(err))) {
            std::fprintf(stderr,"%s\n",err); return 2;
          }
        } else {
          std::vector<uint32_t> cf(3*w*expanded.size(),0);
          for (unsigned i=0;i<n;++i) for (unsigned j=0;j<pairs.size();++j)
            for (unsigned k=0;k<3;++k) {
              const auto p = kPrimes[k];
              // The two full signed i64 factors fit i128, but multiplying
              // their unreduced product by 8 need not. Reduce before scaling.
              const auto plain = mod(__int128(source[i].value)*momentum[j],p);
              cf[(i*pairs.size()+j)*3*w+k*w+lane]=(uint64_t(plain)*8)%p;
            }
          if (fk_cubic_stream_push(ctx,expanded.data(),cf.data(),expanded.size(),&ms,err,sizeof(err))) {
            std::fprintf(stderr,"%s\n",err); return 3;
          }
        }
      }
      rows[resident].resize(3*w*(leading ? kLeadingRows : kRows));
      if (fk_cubic_stream_read(ctx,rows[resident].data(),err,sizeof(err))) return 4;
      if (resident && !fk_hook_stream_push_resident(ctx,device,n,1,0,weights.data(),weights.size(),&ms,err,sizeof(err))) return 5;
      fk_cubic_stream_close(ctx);
    }
    if (std::memcmp(rows[0].data(),rows[1].data(),rows[0].size()*sizeof(Gaussian))) return 6;
    unsigned nnz = 0;
    for (auto x: rows[1]) nnz += x.re || x.im;
    if (!nnz) return 7;
    std::printf("symbol=%s width=%u states=%u momentum=%zu gaussian_rows=%zu nonzero=%u signed_i64_edges=1 bad_device_rejected=1 exact=1\n",
                leading ? "leading" : "cubic",w,n,momentum.size(),rows[1].size(),nnz);
  }
  cudaFree(device);
  return 0;
}

int main() {
  if (const int error=verify(true)) return error;
  return verify(false);
}
