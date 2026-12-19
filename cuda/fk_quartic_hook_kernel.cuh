#pragma once
#include "fk_quadratic_hook_kernel.cuh"

namespace fk_quartic_hook {
using namespace fk_cubic_hook;
using fk_quadratic_hook::Gaussian64;
using fk_quadratic_hook::ResidentMomentum;
using fk_quadratic_hook::ResidentSourceEntry;
using fk_quadratic_hook::SparseEntry;
using fk_quadratic_hook::signed_source_mod;

constexpr uint32_t kRows = 6 * 1001 * 32;
static_assert(3003*32 <= kRows);
constexpr uint32_t kStripes = 8;
constexpr uint64_t kSalt = 0x9a2d34c70041d15bULL;

// Both pairs are sorted at the ABI boundary, including repeated axes.
__device__ __forceinline__ uint32_t quartic(uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
  const uint32_t low = min(a,c), high = max(b,d);
  const uint32_t x = max(a,c), y = min(b,d);
  const uint32_t mid1 = min(x,y), mid2 = max(x,y);
  const uint32_t q = 14 - low, r = 13 - low, s = 13 - mid1,
    t = 12 - mid1, u = 12 - mid2;
  return 1001 - q*(q-1)*(q-2)*(q-3)/24
      + (r*(r-1)*(r-2)-s*(s-1)*(s-2))/6
      + (t*(t-1)-u*(u-1))/2 + high-mid2;
}

template <unsigned Transverse = 0>
__global__ void accumulate_resident(const ResidentSourceEntry *__restrict__ source,
    uint32_t count,uint32_t lane,uint32_t width,
    const ResidentMomentum *__restrict__ momentum,uint32_t momentum_count,
    const uint32_t *__restrict__ offsets,const SparseEntry *__restrict__ entries,
    Gaussian64 *__restrict__ striped,uint32_t *__restrict__ invalid) {
  const uint32_t id = blockIdx.x * blockDim.x + threadIdx.x;
  if (id >= count) return;
  const auto t = source[id];
  const uint32_t mask = uint32_t(t.key);
  const uint64_t spinor = t.key >> 32;
  if (spinor >= 32 || __popc(mask) != 12 || !t.value ||
      (id && source[id-1].key >= t.key)) {
    atomicExch(invalid, 3U);
    return;
  }
  const uint32_t residues[3] = {signed_source_mod<kPrime0>(t.value),
      signed_source_mod<kPrime1>(t.value),signed_source_mod<kPrime2>(t.value)};
  auto *stripe = striped + uint64_t((id>>5)&(kStripes-1))*3*width*kRows;
  for (uint32_t j=offsets[spinor];j<offsets[spinor+1];++j) {
    const auto s=entries[j];
    const auto e=s.entry;
    const uint32_t removed=(1U<<s.g)|(1U<<s.f);
    if ((mask&removed)!=removed) continue;
    // g<f. Removing g cannot change the number of occupied indices above f.
    const bool parity=(greater(mask,s.g)+greater(mask,s.f))&1;
    const uint64_t x=(mask^removed)^kSalt;
    const uint32_t c=e.axis%11,d=e.axis/11;
    for (uint32_t m=0;m<momentum_count;++m) {
      const auto q=momentum[m];
      uint32_t base;
      if constexpr (Transverse) {
        uint32_t axes[5]={q.pair&15,q.pair>>4,c,d,(s.degree==0?2U:0U)+(Transverse-1)};
        base=fk_quadratic_hook::dressed_ordinal(axes);
      } else {
        base=s.degree*1001+quartic(q.pair&15,q.pair>>4,c,d);
      }
      const uint64_t h=mix(x^(uint64_t(base)<<32));
      const uint32_t row=base*32+(h&31);
      const bool flip=(h>>63)!=parity;
      const int re=flip ? -int(e.re):int(e.re),im=flip ? -int(e.im):int(e.im);
      #pragma unroll
      for (uint32_t p=0;p<3;++p) {
        const uint32_t prime=prime_at(p);
        const uint32_t w=uint64_t(residues[p])*q.weights[p]%prime;
        auto *out=stripe+(p*width+lane)*kRows+row;
        if (re) {
          uint32_t r=uint64_t(re<0?-re:re)*w%prime;
          if (r) atomicAdd(&out->re,static_cast<unsigned long long>(re<0?prime-r:r));
        }
        if (im) {
          uint32_t r=uint64_t(im<0?-im:im)*w%prime;
          if (r) atomicAdd(&out->im,static_cast<unsigned long long>(im<0?prime-r:r));
        }
      }
    }
  }
}
} // namespace fk_quartic_hook
