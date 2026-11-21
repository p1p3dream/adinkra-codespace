// Lorentz-module projector only, not a supersymmetry-commuting projector.
// Complex Euclidean Clifford conventions are explicitly local to this test.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
namespace {
constexpr uint32_t N=66*32;
struct Z {int re,im;};
struct Step {uint32_t to;Z value;};
struct Stats {uint32_t bad,clifford_bad,gamma_residuals,trace_residuals,rank;
 unsigned long long trace_numerator;int old_bounds[2],extended_bounds[2];uint32_t weyl_dimensions[4];};
void ck(cudaError_t e,const char*w){if(e!=cudaSuccess)throw std::runtime_error(std::string(w)+": "+cudaGetErrorString(e));}
template<class T>T*alloc(size_t n){T*p=nullptr;ck(cudaMalloc(&p,n*sizeof(T)),"allocate");return p;}
__device__ Z add(Z a,Z b){return {a.re+b.re,a.im+b.im};}
__device__ Z scale(Z a,int k){return {a.re*k,a.im*k};}
__device__ Z mul(Z a,Z b){return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re};}
__device__ Step gamma(uint32_t a,uint32_t f){
 if(a==10)return {f,{(__popc(f)&1)?-1:1,0}};
 uint32_t bit=1u<<(4-a/2);int sign=(__popc(f&~((bit<<1)-1))&1)?-1:1;
 if(a&1)return {f^bit,{0,sign*((f&bit)?-1:1)}};
 return {f^bit,{sign,0}};
}
__device__ Step product(uint32_t a,uint32_t b,uint32_t f){auto x=gamma(b,f);auto y=gamma(a,x.to);return {y.to,mul(y.value,x.value)};}
__device__ uint32_t pair(uint32_t a,uint32_t b){if(a>b){uint32_t t=a;a=b;b=t;}return a*11-a*(a-1)/2+(b-a);}
__device__ void axes(uint32_t k,uint32_t&a,uint32_t&b){for(a=0;a<11;++a){uint32_t count=11-a;if(k<count){b=a+k;return;}k-=count;}}
__global__ void clifford(Stats*s){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*11*32)return;
 uint32_t f=x%32,a=x/(11*32),b=(x/32)%11;auto ab=product(a,b,f),ba=product(b,a,f);
 if(ab.to!=ba.to)atomicAdd(&s->clifford_bad,1u);else{Z z=add(ab.value,ba.value);if(z.re!=int(a==b?2:0)||z.im||(a==b&&ab.to!=f))atomicAdd(&s->clifford_bad,1u);}
}
__global__ void build(Z*m,Stats*s){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=N*N)return;
 uint32_t row=x/N,col=x%N,t=row%32,f=col%32,a,b,u,v;axes(col/32,a,b);axes(row/32,u,v);
 Z z{13*int(row==col)-int(a==b&&u==v&&t==f),0};
 if(v==b){auto g=product(u,a,f);if(g.to==t)z=add(z,scale(g.value,-1));}
 if(a!=b&&v==a){auto g=product(u,b,f);if(g.to==t)z=add(z,scale(g.value,-1));}
 if(u==b){auto g=product(v,a,f);if(g.to==t)z=add(z,scale(g.value,-1));}
 if(a!=b&&u==a){auto g=product(v,b,f);if(g.to==t)z=add(z,scale(g.value,-1));}
 m[x]=z;if(row==col){atomicAdd(&s->trace_numerator,(unsigned long long)(long long)z.re);if(z.im)atomicAdd(&s->bad,1u);}
}
__global__ void annihilation(const Z*m,Stats*s){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;
 if(x<352*N){uint32_t col=x%N,v=(x/N)/32,t=(x/N)%32;Z z{};
  for(uint32_t a=0;a<11;++a){uint32_t f=a==10?t:t^(1u<<(4-a/2));auto g=gamma(a,f);z=add(z,mul(g.value,m[(pair(a,v)*32+f)*N+col]));}
  if(z.re||z.im)atomicAdd(&s->gamma_residuals,1u);}
 if(x<32*N){uint32_t col=x%N,t=x/N;Z z{};for(uint32_t a=0;a<11;++a)z=add(z,m[(pair(a,a)*32+t)*N+col]);
  if(z.re||z.im)atomicAdd(&s->trace_residuals,1u);}
}
__device__ int vw(uint32_t v,int a){return v==10?0:v/2==uint32_t(a)?(v&1?-2:2):0;}
__device__ uint64_t gcd(uint64_t a,uint64_t b){while(b){uint64_t t=a%b;a=b;b=t;}return a;}
__device__ void fraction(uint64_t a,uint64_t b,uint64_t&n,uint64_t&d,uint32_t&bad){
 uint64_t g=gcd(a,b);a/=g;b/=g;g=gcd(a,d);a/=g;d/=g;g=gcd(b,n);b/=g;n/=g;
 if(n>UINT64_MAX/a||d>UINT64_MAX/b){++bad;return;}n*=a;d*=b;
}
__global__ void summary(Stats*s){if(blockIdx.x||threadIdx.x)return;
 if(s->trace_numerator%13||s->trace_numerator/13!=1760)++s->bad;s->rank=s->trace_numerator/13;
 for(uint32_t v=0;v<11;++v)for(uint32_t f=0;f<32;++f){int f1=1-2*((f>>4)&1),f2=1-2*((f>>3)&1);
  s->old_bounds[0]=max(s->old_bounds[0],vw(v,0)+f1);s->old_bounds[1]=max(s->old_bounds[1],vw(v,0)+vw(v,1)+f1+f2);
  for(uint32_t w=0;w<11;++w){s->extended_bounds[0]=max(s->extended_bounds[0],vw(v,0)+vw(w,0)+f1);
   s->extended_bounds[1]=max(s->extended_bounds[1],vw(v,0)+vw(v,1)+vw(w,0)+vw(w,1)+f1+f2);}}
 // The highest x^2 tensor spinor vector lies in the gamma kernel.
 auto gx=gamma(0,0),gy=gamma(1,0);auto z=add(gx.value,mul({0,1},gy.value));
 if(gx.to!=gy.to||z.re||z.im||s->old_bounds[0]!=3||s->old_bounds[1]!=4||s->extended_bounds[0]!=5||s->extended_bounds[1]!=6)++s->bad;
 // Weyl dimensions bind the gamma kernel to its highest Cartan component.
 int highest[4][5]={{5,1,1,1,1},{3,1,1,1,1},{4,0,0,0,0},{1,1,1,1,1}};
 uint32_t expected[4]={1760,320,65,32};
 for(int k=0;k<4;++k){int r[5]={9,7,5,3,1},l[5];uint64_t n=1,d=1;
  for(int a=0;a<5;++a){l[a]=highest[k][a]+r[a];fraction(l[a],r[a],n,d,s->bad);}
  for(int a=0;a<5;++a)for(int b=a+1;b<5;++b)fraction(l[a]*l[a]-l[b]*l[b],r[a]*r[a]-r[b]*r[b],n,d,s->bad);
  if(d!=1||n!=expected[k])++s->bad;s->weyl_dimensions[k]=n;
 }
}
__global__ void mutate(Z*m){if(!blockIdx.x&&!threadIdx.x)++m[0].re;}
}
int main(int argc,char**argv){try{if(argc!=2)throw std::runtime_error("usage: h_spinor_1760_projector OUTPUT.json");
 auto*m=alloc<Z>(N*N);auto*ds=alloc<Stats>(1);auto*dm=alloc<Stats>(1);ck(cudaMemset(ds,0,sizeof(Stats)),"clear");ck(cudaMemset(dm,0,sizeof(Stats)),"mutation clear");
 float timings[3]{};int selected=128;
 for(int trial=0;trial<3;++trial){int block=128<<trial;cudaEvent_t a,b;ck(cudaEventCreate(&a),"event");ck(cudaEventCreate(&b),"event");
  ck(cudaMemset(ds,0,sizeof(Stats)),"benchmark clear");build<<<(N*N+block-1)/block,block>>>(m,ds);annihilation<<<(352*N+block-1)/block,block>>>(m,ds);
  ck(cudaEventRecord(a),"event");for(int rep=0;rep<3;++rep){ck(cudaMemset(ds,0,sizeof(Stats)),"benchmark clear");build<<<(N*N+block-1)/block,block>>>(m,ds);annihilation<<<(352*N+block-1)/block,block>>>(m,ds);}
  ck(cudaEventRecord(b),"event");ck(cudaEventSynchronize(b),"event");ck(cudaEventElapsedTime(timings+trial,a,b),"elapsed");timings[trial]/=3;
  if(timings[trial]<timings[selected==128?0:selected==256?1:2])selected=block;cudaEventDestroy(a);cudaEventDestroy(b);}
 ck(cudaMemset(ds,0,sizeof(Stats)),"final clear");clifford<<<(11*11*32+255)/256,256>>>(ds);build<<<(N*N+selected-1)/selected,selected>>>(m,ds);annihilation<<<(352*N+selected-1)/selected,selected>>>(m,ds);summary<<<1,1>>>(ds);
 Stats s{},mut{};ck(cudaMemcpy(&s,ds,sizeof(s),cudaMemcpyDeviceToHost),"receipt");mutate<<<1,1>>>(m);annihilation<<<(352*N+255)/256,256>>>(m,dm);ck(cudaMemcpy(&mut,dm,sizeof(mut),cudaMemcpyDeviceToHost),"mutation receipt");
 if(s.bad||s.clifford_bad||s.gamma_residuals||s.trace_residuals||s.rank!=1760||!mut.gamma_residuals||!mut.trace_residuals)throw std::runtime_error("projector gate");
 std::ofstream o(std::string(argv[1])+".tmp");o<<"{\"schema\":\"h-spinor-1760-projector-v1\",\"passed\":true,\"ambient_dimension\":2112,\"tracefree_dimension\":2080,\"gamma_traceless_projector_rank\":1760,\"tracefree_complement_dimension\":320,\"weyl_dimensions\":{\"20001\":1760,\"10001\":320,\"20000\":65,\"00001\":32},\"projector_denominator\":13,\"projector_trace_numerator\":"<<s.trace_numerator<<",\"clifford_residuals\":0,\"gamma_projector_residuals\":0,\"trace_projector_residuals\":0,\"idempotence_reason\":\"P_num=13I-BGamma-etaTrace, Gamma P_num=0 and Trace P_num=0 imply P_num^2=13P_num exactly.\",\"mutated_gamma_residuals\":"<<mut.gamma_residuals<<",\"mutated_trace_residuals\":"<<mut.trace_residuals<<",\"old_target_weight_bounds\":[3,4],\"extended_target_weight_bounds\":[5,6],\"matrix_workspace_bytes\":"<<uint64_t(N)*N*sizeof(Z)<<",\"build_and_annihilation_ms\":["<<timings[0]<<","<<timings[1]<<","<<timings[2]<<"],\"selected_block\":"<<selected<<",\"boundary\":\"Lorentz-module projector in an explicit complex Clifford convention only. Not a SUSY-invariant projector, not an off-shell construction, and not yet joined to the pinned physical gamma basis.\"}\n";
 o.close();if(!o||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("publish");std::cout<<"passed=true Lorentz_projector_rank=1760 target_bounds=5,6\n";return 0;
 }catch(std::exception const&e){std::cerr<<"H_SPINOR_PROJECTOR_FAIL "<<e.what()<<"\n";return 1;}}
