/* Exact order-zero / order-one PBW scatter on a fixed normal Cartan block. */
#include <stdint.h>
#include <stddef.h>

typedef struct { uint32_t geometry, radical, active, coefficient; } Term;
typedef struct { uint32_t h, hole, coefficient; } Input;
typedef struct { uint32_t row, coefficient; } Projection;

static size_t locate(const uint32_t *key,size_t n,uint32_t x) {
    size_t a=0,b=n;
    while(a<b) {
        size_t m=(a+b)/2;
        if(key[m]<x) a=m+1; else b=m;
    }
    return a;
}

int fk_normal_cartan_scatter(uint32_t p,uint32_t nc,uint32_t nr,uint32_t nq,uint32_t order,
                            const uint32_t *io,const Input *inp,const uint8_t *fock,
                            const uint32_t *bo,const Term *terms,
                            const uint32_t *keys,const uint32_t *offset,const Projection *proj,
                            const uint8_t *next,const uint16_t *phase,uint16_t *output) {
    /* order 4 evaluates at t=1 and includes every possible contraction. */
    if(p<2 || p>=65536 || (order>1 && order!=4)) return 1;
    for(uint32_t c=0;c<nc;++c) {
        uint16_t *dst=output+(size_t)c*nr;
        for(uint32_t a=io[c];a<io[c+1];++a) {
            const Input x=inp[a];
            if(x.h>=144 || x.hole>65535 || x.coefficient>=p) return 2;
            const unsigned hsgn=__builtin_popcount(x.hole&0xaaaa)&1;
            const uint32_t m=65535^x.hole;
            for(uint32_t b=bo[x.h];b<bo[x.h+1];++b) {
                const Term y=terms[b];
                if(y.geometry>=256 || y.radical>65535 || y.coefficient>=p) return 3;
                if(order!=4 && (uint32_t)__builtin_popcount(m&y.radical)!=order) continue;
                const size_t a0=(size_t)y.active*256+fock[c];
                const uint32_t f=next[a0],z=m^y.radical;
                const uint32_t u=(y.geometry<<24)|((65535^z)<<8)|f;
                size_t i=locate(keys,nq,u);
                if(i==nq || keys[i]!=u) continue;
                unsigned sign=hsgn ^ ((__builtin_popcount(y.radical)*__builtin_popcount(f))&1);
                uint32_t state=m;
                for(uint32_t s=y.radical;s;s&=s-1) {
                    uint32_t a=s&(~s+1);
                    sign^=__builtin_popcount(state&(a-1))&1;
                    state^=a;
                }
                if(state!=z) return 4;
                uint32_t v=(uint32_t)((uint64_t)x.coefficient*y.coefficient%p);
                v=(uint32_t)((uint64_t)v*phase[a0]%p);
                if(sign && v) v=p-v;
                for(uint32_t a1=offset[i];a1<offset[i+1];++a1) {
                    Projection q=proj[a1];
                    if(q.row>=nr || q.coefficient>=p) return 5;
                    dst[q.row]=(uint16_t)((dst[q.row]+(uint64_t)v*q.coefficient)%p);
                }
            }
        }
    }
    return 0;
}
