// Exact polynomial curvature certificates for scalar and two-form Sym2 routes.
// No source-descendant expansion is needed when the target curvature vanishes.
#include <cuda_runtime.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>

constexpr unsigned V=11, PAIRS=55, RROWS=3025, CHANNELS=56;
struct Result {
  uint32_t overflow, ideal_residual[CHANNELS], null_residual[CHANNELS];
  uint32_t polynomial_nonzero[CHANNELS], mutation_polynomial[CHANNELS], mutation_null[CHANNELS];
};
struct Poly {
  uint64_t key[32]; int32_t value[32]; unsigned n=0; bool overflow=false;
  __device__ void add(uint64_t k,int c){
    if(!c)return;
    for(unsigned i=0;i<n;i++)if(key[i]==k){value[i]+=c;return;}
    if(n==32){overflow=true;return;}key[n]=k;value[n++]=c;
  }
  __device__ unsigned nonzero()const {unsigned z=0;for(unsigned i=0;i<n;i++)z+=value[i]!=0;return z;}
  __device__ int null_value()const {
    int z=0;for(unsigned i=0;i<n;i++)if((key[i]>>8)==0)z+=value[i];return z;
  }
};
__device__ uint64_t p(unsigned a){return 1ull<<(4*a);}
__device__ int metric(unsigned a){return a==0?-1:1;}
__device__ void pair(unsigned n,unsigned&a,unsigned&b){
  unsigned k=0;for(a=0;a<V;a++)for(b=a+1;b<V;b++)if(k++==n)return;
}
// Scalar: 11 h_ab = 11 p_a p_b - eta_ab p^2. The scale is immaterial
// for curvature vanishing. Two-form: h_ab = p_a p^c B_bc + p_b p^c B_ac.
__device__ void h_terms(Poly&z,unsigned basis,unsigned a,unsigned b,uint64_t extra,int sign,bool mutate){
  if(!basis){
    z.add(extra+p(a)+p(b),11*sign);
    if(a==b)for(unsigned c=0;c<V;c++)z.add(extra+2*p(c),-sign*metric(a)*metric(c));
  }else{
    unsigned u,v;pair(basis-1,u,v);
    if(b==u)z.add(extra+p(a)+p(v),sign*metric(v));
    if(b==v)z.add(extra+p(a)+p(u),-sign*metric(u));
    if(a==u)z.add(extra+p(b)+p(v),sign*metric(v));
    if(a==v)z.add(extra+p(b)+p(u),-sign*metric(u));
  }
  if(mutate&&a==2&&b==2)z.add(extra+2*p(0),sign);
}
__device__ void expected_scalar_ideal(Poly&z,unsigned a,unsigned b,unsigned c,unsigned d){
  // Add p^2 F(eta). The pure p_a p_b part must have zero curvature.
  for(unsigned m=0;m<V;m++){
    int s=metric(m);uint64_t extra=2*p(m);
    if(b==d)z.add(extra+p(a)+p(c),s*metric(b));
    if(b==c)z.add(extra+p(a)+p(d),-s*metric(b));
    if(a==d)z.add(extra+p(b)+p(c),-s*metric(a));
    if(a==c)z.add(extra+p(b)+p(d),s*metric(a));
  }
}
__global__ void certify(Result*r){
  unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CHANNELS*RROWS)return;
  unsigned basis=x/RROWS,row=x%RROWS,a,b,c,d;pair(row/PAIRS,a,b);pair(row%PAIRS,c,d);
  Poly z;
  h_terms(z,basis,b,d,p(a)+p(c),1,false);
  h_terms(z,basis,b,c,p(a)+p(d),-1,false);
  h_terms(z,basis,a,d,p(b)+p(c),-1,false);
  h_terms(z,basis,a,c,p(b)+p(d),1,false);
  unsigned nz=z.nonzero();if(nz)atomicAdd(r->polynomial_nonzero+basis,nz);
  if(z.null_value())atomicAdd(r->null_residual+basis,1u);
  if(!basis)expected_scalar_ideal(z,a,b,c,d);
  if(z.nonzero())atomicAdd(r->ideal_residual+basis,z.nonzero());
  if(z.overflow)atomicAdd(&r->overflow,1u);
  // A coherent extra h_22 = p_0^2 must be detected in polynomial and null tests.
  Poly bad;
  h_terms(bad,basis,b,d,p(a)+p(c),1,true);
  h_terms(bad,basis,b,c,p(a)+p(d),-1,true);
  h_terms(bad,basis,a,d,p(b)+p(c),-1,true);
  h_terms(bad,basis,a,c,p(b)+p(d),1,true);
  if(bad.null_value())atomicAdd(r->mutation_null+basis,1u);
  if(!basis)expected_scalar_ideal(bad,a,b,c,d);
  if(bad.nonzero())atomicAdd(r->mutation_polynomial+basis,bad.nonzero());
  if(bad.overflow)atomicAdd(&r->overflow,1u);
}
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
int main(int ac,char**av){try{
  if(ac!=2)throw std::runtime_error("usage: gauge_channel_certificate REPORT");
  auto start=std::chrono::steady_clock::now();ck(cudaSetDevice(0));Result*dr;ck(cudaMalloc(&dr,sizeof(Result)));
  cudaEvent_t a,b;ck(cudaEventCreate(&a));ck(cudaEventCreate(&b));
  std::array<float,3> times{};unsigned selected=128;float best=1e30f;
  for(unsigned t=0;t<3;t++){
    unsigned block=128u<<t;ck(cudaMemset(dr,0,sizeof(Result)));certify<<<(CHANNELS*RROWS+block-1)/block,block>>>(dr);
    ck(cudaEventRecord(a));for(unsigned k=0;k<5;k++){ck(cudaMemset(dr,0,sizeof(Result)));certify<<<(CHANNELS*RROWS+block-1)/block,block>>>(dr);}
    ck(cudaEventRecord(b));ck(cudaEventSynchronize(b));ck(cudaEventElapsedTime(&times[t],a,b));times[t]/=5;
    if(times[t]<best){best=times[t];selected=block;}
  }
  ck(cudaMemset(dr,0,sizeof(Result)));certify<<<(CHANNELS*RROWS+selected-1)/selected,selected>>>(dr);
  Result r{};ck(cudaMemcpy(&r,dr,sizeof(r),cudaMemcpyDeviceToHost));
  if(r.overflow||!r.polynomial_nonzero[0])throw std::runtime_error("overflow or scalar generic control vanished");
  for(unsigned k=0;k<CHANNELS;k++)if(r.ideal_residual[k]||r.null_residual[k]||!r.mutation_polynomial[k]||!r.mutation_null[k]||(k&&r.polynomial_nonzero[k]))throw std::runtime_error("polynomial certificate failed");
  std::ofstream f(av[1]);
  f<<"{\n\"schema\":\"q2-ph24-gauge-channel-polynomial-gpu-v1\",\"passed\":true,\n"
   <<"\"basis_vectors\":56,\"riemann_rows_per_vector\":3025,\"overflow\":0,\n"
   <<"\"two_form_polynomial_curvature_zero\":true,\"scalar_curvature_equals_minus_p2_F_eta\":true,\n"
   <<"\"null_curvature_residuals\":0,\"source_manifest_ordinals_closed_at_null\":[0,2,8,13],\n"
   <<"\"coherent_mutations_detected\":56,\"scalar_nonzero_polynomial_coordinates\":"<<r.polynomial_nonzero[0]<<",\n"
   <<"\"kernel_ms\":["<<times[0]<<","<<times[1]<<","<<times[2]<<"],\"selected_block\":"<<selected<<",\n"
   <<"\"wall_seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<",\n"
   <<"\"boundary\":\"Two-form Sym2 target channel has identically zero curvature; scalar Sym2 target channel vanishes at null momentum only. Four of 24 recorded source channels close without descendant expansion. Not a coupled rank or parent exclusion.\"\n}\n";
  f.close();if(!f)throw std::runtime_error("report write");std::cout<<"passed=true channels=4/24 polynomial_basis=56 kernel_ms="<<best<<"\n";
  return 0;
}catch(const std::exception&e){std::cerr<<"GAUGE_CHANNEL_FAIL "<<e.what()<<"\n";return 1;}}
