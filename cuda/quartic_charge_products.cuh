#pragma once
#include "physical_section_generator_types.cuh"
namespace quartic_products {
using sections::Step;
constexpr int PAIRS=104720, ORBITS=1768, MONOMIALS=52360, CAP=256;
struct OrbitStats {unsigned bad,cubic_orbits,quartic_orbits,cubic_monomials,quartic_monomials;unsigned long long gamma_checks,conjugation_checks,covariance_checks,selection_checks;};
struct QuarticStats {unsigned bad,allowed,forbidden,min_dimension,max_dimension;unsigned long long witnesses,covariance_checks;};
struct Stats {unsigned bad,maximum,max_support;unsigned long long checks,nonzero;};
__device__ int bilinear(int a,int b,int word,const Step* rot,const int8_t* c){
    auto v=rot[word*32+b];
    int result=c[a*32+v.to]*v.sign;
    if(a!=b){auto u=rot[word*32+a];result+=c[b*32+u.to]*u.sign;}
    return result;
}
__device__ int coefficient(int code,int P,int Q,const Step* rot,const int8_t* c){
    int v[4]={code>>15,(code>>10)&31,(code>>5)&31,code&31};
    int seen[6],used=0,result=0;
    for(int a=0;a<4;++a)for(int b=a+1;b<4;++b){
        int pair=v[a]*32+v[b]; bool duplicate=false;
        for(int t=0;t<used;++t)if(seen[t]==pair)duplicate=true;
        if(duplicate)continue;
        seen[used++]=pair; int rest[2],n=0;
        for(int t=0;t<4;++t)if(t!=a&&t!=b)rest[n++]=v[t];
        result+=bilinear(v[a],v[b],P,rot,c)*bilinear(rest[0],rest[1],Q,rot,c);
    }
    return result;
}
// Independent ordered-matrix expansion, with each distinct permutation once.
__device__ int expanded(int code,int P,int Q,const Step* rot,const int8_t* c){
    int v[4]={code>>15,(code>>10)&31,(code>>5)&31,code&31},result=0;
    for(int a=0;a<4;++a){
        if(a&&v[a]==v[a-1])continue;
        for(int b=0;b<4;++b){
            if(b==a)continue; bool duplicate=false;
            for(int t=0;t<b;++t)if(t!=a&&v[t]==v[b])duplicate=true;
            if(duplicate)continue;
            for(int d=0;d<4;++d){
                if(d==a||d==b)continue; duplicate=false;
                for(int t=0;t<d;++t)if(t!=a&&t!=b&&v[t]==v[d])duplicate=true;
                if(duplicate)continue;
                int e=0;while(e==a||e==b||e==d)++e;
                auto x=rot[P*32+v[b]],y=rot[Q*32+v[e]];
                result+=c[v[a]*32+x.to]*x.sign*c[v[d]*32+y.to]*y.sign;
            }
        }
    }
    return result;
}
__global__ void index(const unsigned* dimensions,const int16_t* witness,const int* reps,
                      const int* monomials,int* offsets,int* pair_K,int* pair_code,
                      int* pair_orbit,Stats* stats){
    int K=blockIdx.x*blockDim.x+threadIdx.x;if(K>=2048)return;
    unsigned offset=0;for(int j=0;j<K;++j)offset+=dimensions[j];
    offsets[K]=offset;unsigned used=0;
    if(offset+dimensions[K]>PAIRS){atomicAdd(&stats->bad,1u);return;}
    for(int o=0;o<ORBITS;++o)if(witness[K*ORBITS+o]==-1){
        if(used>=dimensions[K]||reps[o]<0||reps[o]>=MONOMIALS){atomicAdd(&stats->bad,1u);return;}
        int at=offset+used++;pair_K[at]=K;pair_code[at]=monomials[reps[o]];pair_orbit[at]=o;
    }
    if(used!=dimensions[K]||(!K&&dimensions[K]>187))atomicAdd(&stats->bad,1u);
    if(K==2047&&offset+used!=PAIRS)atomicAdd(&stats->bad,1u);
}
__global__ void weights(const int* pair_K,const int* pair_code,const Step* rot,const int8_t* c,
                        int8_t* values,Stats* stats){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(PAIRS)*2048)return;
    int pair=x/2048,P=x%2048;
    int value=coefficient(pair_code[pair],P,pair_K[pair]^P,rot,c);
    if(abs(value)>127){atomicAdd(&stats->bad,1u);return;}
    values[x]=value;atomicMax(&stats->maximum,unsigned(abs(value)));
}
__global__ void verify_weights(const int* pair_K,const int* pair_code,const Step* rot,
                              const int8_t* c,const int8_t* values,Stats* stats){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(PAIRS)*2048)return;
    int pair=x/2048,P=x%2048,Q=pair_K[pair]^P;
    if(values[x]!=expanded(pair_code[pair],P,Q,rot,c)||values[x]!=values[size_t(pair)*2048+Q])
        atomicAdd(&stats->bad,1u);
    unsigned mask=__activemask();
    if((threadIdx.x&31)==__ffs(mask)-1)atomicAdd(&stats->checks,(unsigned long long)__popc(mask));
}
__global__ void lists(const int8_t* values,int16_t* words,int8_t* signs,unsigned* counts,Stats* stats){
    int pair=blockIdx.x*blockDim.x+threadIdx.x;if(pair>=PAIRS)return;
    unsigned n=0;
    for(int P=0;P<2048;++P)if(values[size_t(pair)*2048+P]){
        if(n>=CAP){atomicAdd(&stats->bad,1u);return;}
        words[pair*CAP+n]=P;signs[pair*CAP+n]=values[size_t(pair)*2048+P];++n;
    }
    counts[pair]=n;atomicMax(&stats->max_support,n);atomicAdd(&stats->nonzero,(unsigned long long)n);
}
}
