#pragma once
#include "scalar_theta28_ambient_operator_library.cuh"
#include "scalar_reduced_exterior_catalog.cuh"
namespace source18 {
using theta29::Step;
constexpr int SOURCE=227480,GLOBAL=471435600,START=9080,NPHYS=218400,CELLS=55*SOURCE;
constexpr int K=14,E_TERMS=K*K,L_TERMS=K+(K*(K-1)/2)*16;
static_assert(E_TERMS==196 && L_TERMS==1470);
struct Result {unsigned bad;};
using reduced_exterior::binomial;
__global__ void masks(const int* tuples,const int* ids,const uint32_t* lut,const int* keys,const int* b,uint32_t* out,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=SOURCE)return;uint32_t bits=0;int key=0;for(int i=0;i<14;++i){int v=tuples[x*14+i];if(unsigned(v)>=32){atomicAdd(&r->bad,1u);return;}bits|=1u<<v;key^=v;}int id=reduced_exterior::rank(bits,32,14,b);if(__popc(bits)!=14||id!=ids[x]||reduced_exterior::index<14>(bits,lut,b)!=x||keys[x]!=key)atomicAdd(&r->bad,1u);out[x]=bits;}
__device__ bool replace(uint32_t& bits,int from,int to,int& sign){uint32_t old=1u<<from,now=1u<<to;if(!(bits&old))return false;int parity=__popc(bits&(old-1));bits^=old;if(bits&now)return false;parity+=__popc(bits&(now-1));bits|=now;if(parity&1)sign=-sign;return true;}
__device__ Step E(int input,int part,const Step* g,const int* nonets,const uint32_t* masks,const int* b,const uint32_t* inverse){int i=part/14,j=part%14,from=nonets[input*14+j];auto a=g[from],z=g[32+from];int coefficient=a.sign+z.sign;if(!coefficient)return {};uint32_t bits=masks[input];int sign=1;if(!replace(bits,from,a.to,sign))return {};int second=i==j?a.to:nonets[input*14+i];auto c=g[second];coefficient*=-c.sign;if(!replace(bits,second,c.to,sign))return {};int post=reduced_exterior::index<14>(bits,inverse,b);return post<0?Step{}:Step{post,coefficient*sign};}
struct PairTerm {int a,b,coefficient;};
struct Mixed {unsigned bad,maximum_pair_count;};
__device__ int pair32(int a,int b){return a*(63-a)/2+b-a-1;}
__device__ void pair14source(int x,int& a,int& b){a=0;while(x>=13-a){x-=13-a;++a;}b=a+1+x;}
__global__ void mixed_four(const Step* g,Step* out,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*32)return;int form=x/32,a,b;theta29::pair11(form,a,b);if(a==0||b==0||a==1||b==1)return;int axes[4]={0,1,a,b};auto w=full_susy::word(g,axes,4,x%32);w.sign=-w.sign;out[x]=w;}
__global__ void lower_two(const Step* g,Step* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*32)return;int a,b;theta29::pair11(x/32,a,b);int axes[2]={a,b};auto w=full_susy::word(g,axes,2,x%32);if(a==0)w.sign=-w.sign;out[x]=w;}
__global__ void pair_matrix(const Step* left,const Step* right,int* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=496)return;int a=0,t=x;while(t>=31-a){t-=31-a;++a;}int b=a+1+t;for(int form=0;form<55;++form){int u,v;theta29::pair11(form,u,v);for(int branch=0;branch<2;++branch){auto l=branch?right[form*32+a]:left[form*32+a],r=branch?left[form*32+b]:right[form*32+b];if(!l.sign||!r.sign||l.to==r.to)continue;int c=l.to,d=r.to,coefficient=l.sign*r.sign*(u==0?-1:1);if(c>d){auto q=c;c=d;d=q;coefficient=-coefficient;}out[x*496+pair32(c,d)]+=coefficient;}}}
__global__ void compact(const int* dense,int* count,PairTerm* out,Mixed* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=496)return;int n=0;for(int j=0;j<496;++j)if(dense[x*496+j]){int a=0,t=j;while(t>=31-a){t-=31-a;++a;}int b=a+1+t;if(n>=16||abs(dense[x*496+j])>220){atomicAdd(&r->bad,1u);return;}out[x*16+n++]={a,b,dense[x*496+j]};}count[x]=n;atomicMax(&r->maximum_pair_count,unsigned(n));}
__global__ void single(const Step* left,const Step* right,Step* out,Mixed* r){int col=threadIdx.x;if(col>=32)return;Step sum{};for(int form=0;form<55;++form){int a,b;theta29::pair11(form,a,b);auto u=right[form*32+col],v=left[form*32+u.to];int coefficient=u.sign*v.sign*(a==0?-1:1);if(!coefficient)continue;if(!sum.sign)sum={v.to,coefficient};else if(sum.to==v.to)sum.sign+=coefficient;else atomicAdd(&r->bad,1u);}if(abs(sum.sign)>110)atomicAdd(&r->bad,1u);out[col]=sum;}
__device__ Step L(int input,int part,const int* nonets,const uint32_t* masks,const int* b,const uint32_t* inverse,const int* count,const PairTerm* matrix,const Step* one){int sign=1,coefficient=0;uint32_t bits=masks[input];if(part<14){int from=nonets[input*14+part];auto w=one[from];if(!w.sign||!replace(bits,from,w.to,sign))return {};coefficient=w.sign;}else{int i,j;pair14source((part-14)/16,i,j);int row=pair32(nonets[input*14+i],nonets[input*14+j]),col=(part-14)%16;if(col>=count[row])return {};auto w=matrix[row*16+col];bits^=(1u<<nonets[input*14+i])|(1u<<nonets[input*14+j]);uint32_t a=1u<<w.a,z=1u<<w.b;if(bits&(a|z))return {};int parity=i+j-1+__popc(bits&(a-1))+__popc(bits&(z-1));sign=(parity&1)?-1:1;bits|=a|z;coefficient=w.coefficient;}int post=reduced_exterior::index<14>(bits,inverse,b);return post<0?Step{}:Step{post,sign*coefficient};}
}
