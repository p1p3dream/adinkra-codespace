#pragma once
// Exact paired antisymmetrization of the bound primitive exterior scalar.
#ifndef PBW_EXPECTED_GRADE
#define PBW_EXPECTED_GRADE 16
#endif
#ifndef PBW_ALLOWED_GRADE2
#define PBW_ALLOWED_GRADE2 PBW_EXPECTED_GRADE
#endif
#ifndef PBW_MAX_SOURCE_ABS
#define PBW_MAX_SOURCE_ABS 100000
#endif
#define main primitive_scalar_fixture_producer_main
#include "primitive_degree16_scalar.cu"
#undef main
namespace pbw16 {
using namespace scalar_constraint_probe;
struct Term {unsigned ann,cre,both,parity,free;int scale,direct_sign;};
struct Stats {unsigned bad,clifford_bad,matrix_bad,max_block,blocks,rank,nonzero,controls;unsigned long long cells,contributions,max_entry;};
__device__ int metric(int a){return (__popc(unsigned(a&21))+__popc(unsigned(a)))&1?1:-1;}
__device__ int act(int generator,unsigned&state){int a=generator<16?generator:31-generator;bool occupied=(state>>a)&1;bool ann=generator<16;if(occupied!=ann)return 0;int c=(__popc(state&((1u<<a)-1))&1)?-1:1;if(ann)c*=2*metric(a);state^=1u<<a;return c;}
__global__ void clifford(Stats*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;unsigned n=32*32*65536u;if(i>=n)return;unsigned u=i&65535,a=(i>>16)/32,b=(i>>16)%32,v=u,w=u;int cb=act(b,v),ab=cb?cb*act(a,v):0;int ca=act(a,w),ba=ca?ca*act(b,w):0;int expected=(a+b==31)?2*metric(min(a,b)):0;if((ab&&v!=u)||(ba&&w!=u)){if(!(ab&&ba&&v==w&&ab+ba==0))atomicAdd(&z->clifford_bad,1u);}else if(ab+ba!=expected)atomicAdd(&z->clifford_bad,1u);}
__global__ void group(const uint64_t*keys,const unsigned*states,unsigned*inverse,unsigned*start,unsigned*size,unsigned*counts,Stats*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=65536)return;unsigned l=lower_bound_u64(keys,65536,keys[i]),r=upper_bound_u64(keys,65536,keys[i]);inverse[states[i]]=i;start[i]=l;size[i]=r-l;counts[i]=r-l;atomicMax(&z->max_block,r-l);if(i==l)atomicAdd(&z->blocks,1u);}
__global__ void terms(const unsigned*m,const long long*x,unsigned n,Term*t,Stats*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;unsigned a=m[i]&65535,b=__brev(m[i])&65535,ann=a&~b,cre=b&~a,both=a&b,jw=both;int inv=0,scale=1;for(int k=0;k<16;++k){if(((ann|cre)>>k)&1)jw^=(1u<<k)-1;if(((ann|both)>>k)&1)scale*=metric(k);if((b>>k)&1)inv+=__popc((a>>(k+1)))+__popc((b>>(k+1)));}scale*=1u<<__popc(ann);if(inv&1)scale=-scale;if((__popc(m[i])!=PBW_EXPECTED_GRADE&&__popc(m[i])!=PBW_ALLOWED_GRADE2)||llabs(x[i])>PBW_MAX_SOURCE_ABS)atomicAdd(&z->bad,1u);int seq[32],len=0,direct_inv=0;for(int k=0;k<16;++k){if(m[i]&(1u<<k))seq[len++]=k;if(m[i]&(1u<<(31-k)))seq[len++]=31-k;}for(int k=0;k<len;++k)for(int j=k+1;j<len;++j)direct_inv+=seq[k]>seq[j];t[i]={ann,cre,both,jw,unsigned(65535&~(ann|cre)),scale,(direct_inv&1)?-1:1};if(x[i])atomicAdd(&z->contributions,1ull<<__popc(t[i].free));}
__device__ unsigned deposit(unsigned x,unsigned mask){unsigned y=0;while(mask){unsigned bit=mask&-mask;if(x&1)y|=bit;x>>=1;mask^=bit;}return y;}
__device__ long long sequential(unsigned mask,unsigned u,unsigned&v,int direct_sign){long long c=direct_sign;v=u;for(int a=15;a>=0;--a){bool aa=(mask>>a)&1,bb=(mask>>(31-a))&1;if(aa&&bb)c*=metric(a)*(((v>>a)&1)?-1:1);else if(aa||bb){int d=act(aa?a:31-a,v);if(!d)return 0;c*=d;}}return c;}
__global__ void assemble(const unsigned*m,const long long*x,const Term*t,unsigned n,const unsigned*inverse,const unsigned*start,const unsigned*size,const unsigned*offset,long long*A,long long*B,Stats*z){for(unsigned i=blockIdx.x;i<n;i+=gridDim.x){if(!x[i])continue;Term h=t[i];unsigned count=1u<<__popc(h.free);for(unsigned k=threadIdx.x;k<count;k+=blockDim.x){unsigned u=h.ann|deposit(k,h.free),v=u^(h.ann|h.cre),ui=inverse[u],vi=inverse[v];if(vi<start[ui]||vi>=start[ui]+size[ui]){atomicAdd(&z->bad,1u);continue;}unsigned cell=offset[ui]+vi-start[ui];long long c=x[i]*h.scale*((__popc(u&h.parity)&1)?-1:1);unsigned vv;long long d=x[i]*sequential(m[i],u,vv,h.direct_sign);if(vv!=v||c!=d)atomicAdd(&z->bad,1u);atomicAdd((unsigned long long*)(A+cell),(unsigned long long)c);atomicAdd((unsigned long long*)(B+cell),(unsigned long long)d);}}}
__global__ void inspect(const long long*A,const long long*B,unsigned n,int*M,Stats*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;if(A[i]!=B[i])atomicAdd(&z->matrix_bad,1u);if(A[i])atomicAdd(&z->nonzero,1u);atomicMax(&z->max_entry,(unsigned long long)llabs(A[i]));long long c=A[i]%65521;if(c<0)c+=65521;M[i]=c;}
__device__ int power(int a,int n){int r=1;while(n){if(n&1)r=(long long)r*a%65521;a=(long long)a*a%65521;n>>=1;}return r;}
__global__ void rank_blocks(int*M,const unsigned*start,const unsigned*size,const unsigned*offset,unsigned*ranks,Stats*z){unsigned first=blockIdx.x;if(start[first]!=first)return;unsigned n=size[first],base=offset[first];__shared__ unsigned rank,pivot;__shared__ int inv;if(threadIdx.x==0)rank=0;__syncthreads();for(unsigned col=0;col<n;++col){if(threadIdx.x==0){pivot=n;for(unsigned r=rank;r<n;++r)if(M[base+r*n+col]){pivot=r;break;}if(pivot<n)inv=power(M[base+pivot*n+col],65519);}__syncthreads();unsigned selected=pivot;__syncthreads();if(selected==n)continue;for(unsigned j=threadIdx.x;j<n;j+=blockDim.x){int temp=M[base+rank*n+j];M[base+rank*n+j]=M[base+pivot*n+j];M[base+pivot*n+j]=temp;}__syncthreads();for(unsigned j=threadIdx.x;j<n;j+=blockDim.x)M[base+rank*n+j]=(long long)M[base+rank*n+j]*inv%65521;__syncthreads();for(unsigned r=rank+1+threadIdx.x;r<n;r+=blockDim.x){int c=M[base+r*n+col];for(unsigned j=col;j<n;++j){int v=M[base+r*n+j]-(long long)c*M[base+rank*n+j]%65521;if(v<0)v+=65521;M[base+r*n+j]=v;}}__syncthreads();if(threadIdx.x==0)++rank;__syncthreads();}if(threadIdx.x==0){ranks[first]=rank;atomicAdd(&z->rank,rank);}}
}
