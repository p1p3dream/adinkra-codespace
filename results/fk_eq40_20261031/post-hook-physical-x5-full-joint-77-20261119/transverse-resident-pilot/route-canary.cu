#include "fk_cubic_hook_stream.cu"

#include <array>
#include <cassert>
#include <climits>
#include <cstring>
#include <vector>

using fk_cubic_hook::Entry;
using fk_cubic_hook::Gaussian;
using fk_quadratic_hook::ResidentMomentum;
using fk_quadratic_hook::ResidentSourceEntry;

static constexpr uint32_t primes[3] = {1073741783,1073741723,1073741719};

static uint64_t mix_host(uint64_t x) {
  x = (x ^ (x >> 30))*0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27))*0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}
static uint32_t residue(__int128 x, uint32_t p) {
  x %= p;
  return uint32_t(x < 0 ? x+p : x);
}
static void list_monomials(unsigned n, unsigned low, std::vector<unsigned>& path,
                          std::vector<std::vector<unsigned>>& rows) {
  if (!n) { rows.push_back(path); return; }
  for (unsigned j=low;j<11;++j) {
    path.push_back(j);
    list_monomials(n-1,j,path,rows);
    path.pop_back();
  }
}

template <unsigned D>
static void verify_monomial_ordinals() {
  std::vector<unsigned> path;
  std::vector<std::vector<unsigned>> tuples;
  list_monomials(D,0,path,tuples);
  unsigned routes=0;
  for (unsigned ordinal=0;ordinal<tuples.size();++ordinal) {
    auto t=tuples[ordinal];
    do {
      uint32_t axes[D];
      std::copy(t.begin(),t.end(),axes);
      assert(fk_quadratic_hook::dressed_ordinal(axes)==ordinal);
      ++routes;
    } while (std::next_permutation(t.begin(),t.end()));
  }
  constexpr unsigned directed=D==3?1331:D==4?14641:161051;
  assert(routes==directed);
  std::printf("degree=%u monomials=%zu ordered_routes=%u canonical=1\n",D,tuples.size(),routes);
}

static void verify(int band, unsigned width) {
  // Independent original monomial order and manual Weyl events: leading
  // insertion, cubic unchanged mask, quartic deletion.
  const unsigned occupied=band==1?0x0000fff0:0x00000fff;
  const unsigned out_mask=band==1?((occupied|3)^0x8000):
                          band==0?occupied:occupied^3;
  const unsigned degrees=band==1?3:band==0?4:5;
  const unsigned rows=band==1?25344:band==0?109824:192192;
  const unsigned block=band==2?32:64;
  const unsigned pair=band==0?1024:1;
  const uint8_t extra=band==1?0:band==0?4:4+11*5;
  std::vector<unsigned> path;
  std::vector<std::vector<unsigned>> indices;
  list_monomials(degrees,0,path,indices);
  assert(indices.size() == (band==1?286:band==0?1001:3003));
  std::vector<uint32_t> offsets(6*32*1025+1);
  const unsigned a=pair, b=(32+1)*1025+pair;
  for (unsigned j=0;j<offsets.size();++j) offsets[j]=(j>a)+(j>b);
  const Entry entries[2]={{7,-11,0,extra,1},{-7,11,0,extra,1}};
  void *ctx=nullptr;
  char err[512]={};
  assert(!fk_cubic_stream_open(0,4+band,width,1,1ULL<<30,
    offsets.data(),entries,2,&ctx,err,sizeof(err)));
  ResidentSourceEntry *device=nullptr;
  assert(cudaMalloc(&device,sizeof(ResidentSourceEntry))==cudaSuccess);
  std::vector<Gaussian> got(3*width*rows), wanted(got.size());
  float ms=0;
  const auto run=[&](unsigned slot,unsigned first,int sign) {
    for (unsigned lane=0;lane<width;++lane) {
      const int64_t value=lane==0?INT64_MIN:lane==1?INT64_MAX:-31;
      ResidentSourceEntry source{(uint64_t(slot)<<32)|occupied,value};
      assert(cudaMemcpy(device,&source,sizeof(source),cudaMemcpyHostToDevice)==cudaSuccess);
      std::array<ResidentMomentum,11> packed{};
      for (unsigned j=0;j<11;++j) {
        packed[j].pair=std::min(j,first)|(std::max(j,first)<<4);
        const int64_t weight=(int64_t(j)-5)*13+1;
        auto monomial=std::vector<unsigned>{first,j,slot==0?2U:0U};
        if (band!=1) monomial.push_back(4);
        if (band==2) monomial.push_back(5);
        std::sort(monomial.begin(),monomial.end());
        const unsigned ord=std::lower_bound(indices.begin(),indices.end(),monomial)-indices.begin();
        assert(indices.at(ord)==monomial);
        uint64_t hash;
        if (band==2)
          hash=mix_host(uint64_t(out_mask)^0x9a2d34c70041d15bULL^(uint64_t(ord)<<32));
        else {
          const uint64_t lead_base=(uint64_t(out_mask)<<43)^(1ULL<<9)
              ^0x02d1300000000001ULL^0x1000200000000005ULL;
          const uint64_t cubic_base=uint64_t(out_mask)^0x5e200f1013aa0000ULL;
          hash=mix_host((band==1?lead_base:cubic_base)^(uint64_t(2*ord+1)<<45)
                        ^0xe48f3bc0693145c5ULL);
        }
        const unsigned row=ord*block+(band==2?0:32)+(hash&31);
        // The selected quartic deletion swaps
        // an odd number of original exterior factors. The other events are even.
        const int s=sign*((hash>>63)?-1:1)*(band==2?-1:1);
        for (unsigned p=0;p<3;++p) {
          packed[j].weights[p]=residue(weight,primes[p]);
          auto &z=wanted[(p*width+lane)*rows+row];
          const uint32_t x=residue(__int128(value)*weight,primes[p]);
          z.re=residue(__int128(z.re)+__int128(s*7)*x,primes[p]);
          z.im=residue(__int128(z.im)-__int128(s*11)*x,primes[p]);
        }
      }
      if (fk_hook_stream_push_resident(ctx,device,1,0,lane,packed.data(),packed.size(),
                                      &ms,err,sizeof(err))) {
        std::fprintf(stderr,"%s\n",err); std::abort();
      }
    }
    assert(!fk_cubic_stream_read(ctx,got.data(),err,sizeof(err)));
    assert(!std::memcmp(got.data(),wanted.data(),got.size()*sizeof(Gaussian)));
  };
  run(0,0,1);
  assert(std::any_of(got.begin(),got.end(),[](auto x){return x.re||x.im;}));
  run(1,2,-1);
  assert(std::none_of(got.begin(),got.end(),[](auto x){return x.re||x.im;}));
  run(1,1,-1);
  assert(std::any_of(got.begin(),got.end(),[](auto x){return x.re||x.im;}));
  fk_cubic_stream_close(ctx);
  assert(cudaFree(device)==cudaSuccess);
  std::printf("band=%d width=%u gaussian_rows=%zu exact_route=1 cancellation=1 bad_axis_detected=1\n",
              band,width,got.size());
}
int main() {
  verify_monomial_ordinals<3>();
  verify_monomial_ordinals<4>();
  verify_monomial_ordinals<5>();
  setenv("ADYNKRA_GPU_RESIDENT_CUBIC_HOOK","1",1);
  setenv("ADYNKRA_GPU_SPARSE_LEADING_HOOK","2",1);
  for (int k=0;k<3;++k) for (unsigned w=1;w<=3;++w) verify(k,w);
}
