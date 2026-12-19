#pragma once

#include <cuda_runtime.h>
#include <cstdint>

namespace strict_pbw {

// This bound uses the pinned null chart: every charge has a single
// annihilator and at most one half-bracket creation in the transpose.
// One cubic has at most eight iterated terms and six Weyl corrections.
constexpr int max_terms=14;
struct Paths {
    uint32_t word[max_terms];
    int val[max_terms];
    int n=0;

    __device__ void add(uint32_t w,int v,int p) {
        v%=p;
        if (v<0) v+=p;
        if (!v) return;
        for (int i=0;i<n;++i) if (word[i]==w) {
            val[i]+=v;
            if (val[i]>=p) val[i]-=p;
            return;
        }
        word[n]=w;
        val[n++]=v;
    }
};

// partner[d] may be an arbitrary index if half[d] is zero. Indices and
// the at-most-one-nonzero hypothesis are checked before upload.
__device__ inline void transpose_left(Paths& out,uint32_t w,int v,int d,
                                     const int* partner,const int* half,int p) {
    unsigned mask=uint32_t(1)<<d;
    if (w&mask) out.add(w^mask,(__popc(w&(mask-1))&1)?-v:v,p);
    if (half[d]) {
        mask=uint32_t(1)<<partner[d];
        if (!(w&mask)) {
            v*=half[d];
            out.add(w|mask,(__popc(w&(mask-1))&1)?-v:v,p);
        }
    }
}

__device__ inline int bracket(const int* partner,const int* half,int a,int b) {
    return partner[a]==b?half[a]:0;
}

__device__ inline Paths pull(uint32_t w,int a,int b,int c,
                            const int* partner,const int* half,int p) {
    Paths first;
    transpose_left(first,w,1,a,partner,half,p);
    if (b<0) return first;
    Paths second;
    for (int i=0;i<first.n;++i)
        transpose_left(second,first.word[i],first.val[i],b,partner,half,p);
    Paths last;
    for (int i=0;i<second.n;++i)
        transpose_left(last,second.word[i],second.val[i],c,partner,half,p);
    transpose_left(last,w,-bracket(partner,half,a,b),c,partner,half,p);
    transpose_left(last,w, bracket(partner,half,a,c),b,partner,half,p);
    transpose_left(last,w,-bracket(partner,half,b,c),a,partner,half,p);
    return last;
}

}  // namespace strict_pbw
