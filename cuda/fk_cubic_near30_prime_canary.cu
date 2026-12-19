#include "fk_cubic_hook_kernel.cuh"

#include <cstdio>
#include <cstdlib>
#include <vector>

using namespace fk_cubic_hook;

struct Case {
  uint64_t x, y;
  uint32_t p, u, s, m;
};

__global__ void compare(const Case* values,size_t n,unsigned* mismatches) {
  const auto i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
  if (i>=n) return;
  Case c=values[i];
  uint32_t u=near30_mod(c.x,c.p), s=signed_near30_mod(c.x,c.p);
  uint32_t z=near30_mod(uint64_t(s)*near30_mod(c.y,c.p),c.p);
  if (u!=c.u || s!=c.s || z!=c.m) atomicAdd(mismatches,1U);
}

static void ck(cudaError_t code) {
  if (code==cudaSuccess) return;
  std::fprintf(stderr,"CUDA comparison: %s\n",cudaGetErrorString(code));
  std::exit(1);
}

int main() {
  std::vector<Case> x;
  uint64_t state = 0x9327fed3fa8db011ULL;
  auto rng = [&]() {
    state ^= state<<13;
    state ^= state>>7;
    return state ^= state<<17;
  };
  for (const auto p:kPrimes) {
    auto add = [&](uint64_t v,uint64_t y) {
      const uint32_t s0=(v>>63 ? (~v+1) : v)%p;
      const uint32_t s=(v>>63 && s0)?p-s0:s0;
      x.push_back({v,y,p,uint32_t(v%p),s,uint32_t(uint64_t(s)*(y%p)%p)});
    };
    for (const uint64_t boundary : {uint64_t(0),uint64_t(p),uint64_t(p)*p,
        uint64_t(1)<<30,uint64_t(1)<<32,uint64_t(1)<<60,uint64_t(1)<<63,UINT64_MAX})
      for (int j=-512;j<=512;++j) add(boundary+uint64_t(j),rng());
    for (int i=0;i<(1<<18);++i) {
      const uint64_t a=rng(), b=rng();
      add(a,b);
    }
  }
  Case* src;
  unsigned* bad;
  unsigned mismatch;
  ck(cudaMalloc(&src,x.size()*sizeof(Case)));
  ck(cudaMalloc(&bad,sizeof(unsigned)));
  ck(cudaMemset(bad,0,sizeof(unsigned)));
  ck(cudaMemcpy(src,x.data(),x.size()*sizeof(Case),cudaMemcpyHostToDevice));
  compare<<<(x.size()+255)/256,256>>>(src,x.size(),bad);
  ck(cudaGetLastError());
  ck(cudaMemcpy(&mismatch,bad,sizeof(unsigned),cudaMemcpyDeviceToHost));
  ck(cudaFree(src));
  ck(cudaFree(bad));
  std::printf("{\"pinned_primes\":[%u,%u,%u],\"cases\":%zu,\"mismatches\":%u}\n",
              kPrime0,kPrime1,kPrime2,x.size(),mismatch);
  return mismatch?2:0;
}
