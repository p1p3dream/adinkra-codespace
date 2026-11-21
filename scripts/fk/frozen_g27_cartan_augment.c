// Exact sparse scatter for radical complements in the frozen literal frame.
#include <stdint.h>
#include <stddef.h>
typedef struct { int32_t geo, active, coefficient; } term;
typedef struct { int32_t row, coeff; } projection;
typedef struct { int32_t h, rad, coefficient; } input;

static int augment(
    uint32_t p, uint32_t nc, uint32_t nr, uint32_t missing,
    const uint32_t *input_offsets, const input *inputs, const uint8_t *column_fock,
    const uint32_t *bank_offsets, const term *bank, const uint16_t *rad_index,
    const uint8_t *geo_missing, const uint32_t *geo_base, const uint32_t *proj_offsets,
    const projection *proj, const uint8_t *next_fock, const uint16_t *q_phase,
    uint16_t *out,const uint32_t *bands,const uint64_t *occupied) {
    for (uint32_t c=0;c<nc;++c) {
        uint16_t *dest=out+(size_t)c*nr;
        uint32_t ff=column_fock[c];
        for(uint32_t k=input_offsets[c];k<input_offsets[c+1];++k) {
            input x=inputs[k];
            uint32_t mask=x.rad;
            if(mask>65535 || (uint32_t)__builtin_popcount(mask)!=missing || x.h<0 || x.h>=144 ||
               x.coefficient<0 || (uint32_t)x.coefficient>=p) return 1;
            int orient=0;
            for(uint32_t s=mask;s;s&=s-1) orient^=__builtin_ctz(s)&1;
            for(uint32_t d=mask;;d=(d-1)&mask) {
                if(__builtin_popcount(d)<=3) {
                    const uint32_t rm=mask^d;
                    const int out_degree=__builtin_popcount(rm);
                    const int32_t rad=rad_index[d], om=rad_index[rm];
                    if(rad<0 || rad>=697) return 2;
                    const uint32_t idx=(uint32_t)x.h*697+rad;
                    // The caller selects the highest supported complement
                    // degree and uses UINT16_MAX for every absent index.
                    if(bank_offsets[idx+1]>bank_offsets[idx] && om==UINT16_MAX) return 3;
                    int sn=orient;
                    for (uint32_t s=d;s;s&=s-1) {
                        uint32_t j=__builtin_ctz(s);
                        sn^=(j-__builtin_popcount(rm&((1u<<j)-1)))&1;
                    }
                    for(uint32_t b=bank_offsets[idx];b<bank_offsets[idx+1];++b) {
                        term t=bank[b];
                        if(t.geo<0 || t.geo>=318 || t.active<0) return 4;
                        if(geo_missing[t.geo]!=out_degree) return 5;
                        uint32_t at=(uint32_t)t.active*256+ff;
                        uint32_t fo=next_fock[at];
                        uint32_t row;
                        if(bands) {
                            uint32_t cl=(geo_base[t.geo]>>8)+(uint32_t)om;
                            const uint64_t *bits=occupied+4*(size_t)cl;
                            const unsigned word=fo>>6;
                            uint64_t bit=UINT64_C(1)<<(fo&63);
                            if(!(bits[word]&bit))continue;
                            row=bands[cl]+(unsigned)__builtin_popcountll(bits[word]&(bit-1));
                            for(unsigned w=0;w<word;++w)row+=(unsigned)__builtin_popcountll(bits[w]);
                        } else {
                            row=geo_base[t.geo]+((uint32_t)om)*256+fo;
                        }
                        uint32_t lo=proj_offsets[row], hi=proj_offsets[row+1];
                        if(lo==hi) continue;
                        int sign=sn^((missing-out_degree)&__builtin_popcount(fo)&1);
                        uint32_t val=(uint32_t)x.coefficient*(uint32_t)t.coefficient%p;
                        val=val*(uint32_t)q_phase[at]%p;
                        if(sign && val) val=p-val;
                        for(uint32_t j=lo;j<hi;++j) {
                            projection pr=proj[j];
                            if(pr.row<0 || (uint32_t)pr.row>=nr) return 6;
                            uint32_t v=val*(uint32_t)pr.coeff%p;
                            uint32_t z=dest[pr.row]+v;
                            dest[pr.row]=(uint16_t)(z>=p?z-p:z);
                        }
                    }
                }
                if(!d) break;
            }
        }
    }
    return 0;
}

#define ARGS \
    uint32_t p, uint32_t nc, uint32_t nr, uint32_t missing, \
    const uint32_t *input_offsets, const input *inputs, const uint8_t *column_fock, \
    const uint32_t *bank_offsets, const term *bank, const uint16_t *rad_index, \
    const uint8_t *geo_missing, const uint32_t *geo_base, const uint32_t *proj_offsets, \
    const projection *proj, const uint8_t *next_fock, const uint16_t *q_phase, uint16_t *out
#define VALS p,nc,nr,missing,input_offsets,inputs,column_fock,bank_offsets,bank,rad_index, \
    geo_missing,geo_base,proj_offsets,proj,next_fock,q_phase,out

int frozen_g27_cartan_augment(ARGS) {
    return augment(VALS,NULL,NULL);
}

int frozen_g27_cartan_augment_compact(ARGS,const uint32_t *bands,const uint64_t *occupied) {
    if(!bands || !occupied) return 7;
    return augment(VALS,bands,occupied);
}
