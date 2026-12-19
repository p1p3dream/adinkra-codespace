#include "fk_cubic_hook_stream.cu"

#include <cstring>
#include <vector>

using namespace fk_cubic_hook;
using fk_quadratic_hook::ResidentMomentum;
using fk_quadratic_hook::ResidentSourceEntry;

int main() {
  constexpr uint32_t key_count = 83;
  constexpr uint32_t edge = 12 * 32 + 13;
  std::vector<uint32_t> offsets(6 * 32 * kPlanPairs + 1);
  std::vector<Entry> entries;
  for (uint32_t j = 0; j + 1 < offsets.size(); ++j) {
    offsets[j] = entries.size();
    if (j % kPlanPairs == edge && (j / kPlanPairs) % 4) {
      entries.push_back({840,-701,1,0,0});
      entries.push_back({-839,702,1,0,0});
      entries.push_back({-42,42,29,0,1});
    }
  }
  offsets.back() = entries.size();
  std::vector<ResidentSourceEntry> host;
  const auto magnitude = std::array<int64_t,5>{INT64_MIN,INT64_MAX,-233,17,-1};
  for (uint32_t j = 0; j < key_count; ++j) {
    const uint64_t mask = j % 3 == 0 ? 0xffe001U : j % 3 == 1 ? 0xf0ffU : 0xfffU;
    host.push_back({(uint64_t(j / 3) << 32) | mask,magnitude[j % magnitude.size()]});
  }
  std::sort(host.begin(),host.end(),[](auto a,auto b){return a.key<b.key;});
  ResidentSourceEntry *device = nullptr;
  if (cudaMalloc(&device,host.size() * sizeof(host[0])) != cudaSuccess ||
      cudaMemcpy(device,host.data(),host.size()*sizeof(host[0]),cudaMemcpyHostToDevice) != cudaSuccess) return 2;
  setenv("ADYNKRA_GPU_RESIDENT_CANONICAL_LEADING","1",1);
  setenv("ADYNKRA_GPU_CANONICAL_LEADING_PAIRS","0,1,20",1);
  setenv("ADYNKRA_GPU_SPARSE_LEADING_HOOK","2",1);
  const auto mom = std::array<ResidentMomentum,4>{
    ResidentMomentum{0,{1,kPrime1-1,0}},
    ResidentMomentum{16,{kPrime0-1,2,3}},
    ResidentMomentum{161,{2,0,kPrime2-1}},
    ResidentMomentum{32,{9,8,7}},  // projected out
  };
  char err[512]{};
  auto fail = [&](const char *msg) {
    std::fprintf(stderr,"%s: %s\n",msg,err);
    return 3;
  };
  size_t matched = 0;
  for (uint32_t width : {1U,2U,3U}) {
    const size_t rows = 3 * width * fk_quadratic_hook::kLeadingRows;
    std::vector<Gaussian> baseline(rows), compact(rows), intermediate(rows);
    for (unsigned mode=0;mode<2;++mode) {
      setenv("ADYNKRA_GPU_COMPACT_RESIDENT_LEADING",mode?"1":"0",1);
      void *stream = nullptr;
      if (fk_cubic_stream_open(0,1,width,1,512ULL<<20,offsets.data(),entries.data(),
                              entries.size(),&stream,err,sizeof(err))) return fail("open");
      float ms=0;
      for (uint32_t lane=0;lane<width;++lane)
        if (fk_hook_stream_push_resident(stream,device,35,0,lane,mom.data(),mom.size(),&ms,err,sizeof(err)))
          return fail("first push");
      if (fk_cubic_stream_read(stream,intermediate.data(),err,sizeof(err))) return fail("intermediate fold");
      for (uint32_t lane=0;lane<width;++lane)
        if (fk_hook_stream_push_resident(stream,device+35,key_count-35,0,lane,mom.data(),mom.size(),&ms,err,sizeof(err)))
          return fail("second push");
      auto &out = mode ? compact : baseline;
      if (fk_cubic_stream_read(stream,out.data(),err,sizeof(err))) return fail("read");
      if (mode) {
        if (std::memcmp(baseline.data(),compact.data(),compact.size()*sizeof(Gaussian))) return fail("row mismatch");
        auto changed=mom;
        changed[3]=changed[0];
        if (!fk_hook_stream_push_resident(stream,device,key_count,0,0,changed.data(),changed.size(),&ms,err,sizeof(err)))
          return fail("accepted duplicate momentum");
        auto bad=host[0];
        bad.key=0;
        if (cudaMemcpy(device,&bad,sizeof(bad),cudaMemcpyHostToDevice)!=cudaSuccess) return 4;
        if (!fk_hook_stream_push_resident(stream,device,1,0,0,mom.data(),mom.size(),&ms,err,sizeof(err)))
          return fail("accepted invalid terminal");
        if (cudaMemcpy(device,host.data(),sizeof(bad),cudaMemcpyHostToDevice)!=cudaSuccess) return 4;
        matched += rows;
      }
      fk_cubic_stream_close(stream);
    }
  }
  cudaFree(device);
  std::printf("{\"gaussian_rows_matched\":%zu,\"signed_i64_extrema\":true,\"projected_pairs\":[0,1,20],"
              "\"invalid_terminal_rejected\":true,\"duplicate_momentum_rejected\":true}\n",matched);
}
