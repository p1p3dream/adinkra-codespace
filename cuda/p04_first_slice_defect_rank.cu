// Exact modular rank screen for the frozen Euler defect at p=e0.
#include <cuda_runtime.h>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>

constexpr int F=352, Q=320, P0=32;
struct Edge { int col, value; };
void ck(cudaError_t e) { if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); }
template<class T> std::vector<T> read(std::ifstream& in,int n) {
  std::vector<T> v(n);in.read((char*)v.data(),n*sizeof(T));
  if(!in)throw std::runtime_error("short packed input");return v;
}
template<class T> T* send(const std::vector<T>& v) {
  T* p;ck(cudaMalloc(&p,v.size()*sizeof(T)));
  ck(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;
}
__global__ void build(const short* j,Edge* edges,int* counts,int* bad) {
  int r=blockIdx.x*blockDim.x+threadIdx.x;if(r>=F)return;int n=0;
  for(int c=0;c<F;++c) {int v=j[r*F+c];if(v){if(n<11)edges[r*11+n]={c,v};else atomicAdd(bad,1);++n;}}
  counts[r]=n;
}
__global__ void product(const Edge* edges,const int* counts,const short* k,int* d,
                        unsigned long long* boundary,unsigned long long* nonzero) {
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=F*F)return;
  int r=x/F,c=x%F,z=0;
  for(int i=0;i<counts[r];++i){Edge e=edges[r*11+i];z+=e.value*k[e.col*F+c];}
  d[x]=z;
  if(r>=P0&&c<P0&&z)atomicAdd(boundary,1ull);
  if(r>=P0&&c>=P0&&z)atomicAdd(nonzero,1ull);
}
__global__ void dense_check(const short* j,const short* k,const int* d,
                            unsigned long long* mismatch) {
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=F*F)return;
  int r=x/F,c=x%F,z=0;
  for(int t=0;t<F;++t)z+=int(j[r*F+t])*int(k[t*F+c]);
  if(z!=d[x])atomicAdd(mismatch,1ull);
}
__global__ void reduce(const int* d,int* a,int prime) {
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=Q*Q)return;
  int r=x/Q,c=x%Q,z=d[(r+P0)*F+c+P0]%prime;
  a[x]=z<0?z+prime:z;
}
__global__ void find_pivot(const int* a,int rank,int col,int* pivot) {
  int r=blockIdx.x*blockDim.x+threadIdx.x;
  if(r>=rank&&r<Q&&a[r*Q+col])atomicMin(pivot,r);
}
__global__ void swap_rows(int* a,int r,int pivot) {
  int c=threadIdx.x;if(c>=Q)return;
  int x=a[r*Q+c];a[r*Q+c]=a[pivot*Q+c];a[pivot*Q+c]=x;
}
__device__ int power(int base,int exp,int mod) {
  long long x=base,y=1;
  while(exp){if(exp&1)y=y*x%mod;x=x*x%mod;exp>>=1;}
  return int(y);
}
__global__ void row_factors(const int* a,int rank,int col,int prime,int* factor) {
  int r=blockIdx.x*blockDim.x+threadIdx.x;if(r>=Q)return;
  int inv=power(a[rank*Q+col],prime-2,prime);
  factor[r]=r>rank?int((long long)a[r*Q+col]*inv%prime):0;
}
__global__ void eliminate(int* a,const int* factor,int rank,int col,int prime) {
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=Q*Q)return;
  int r=x/Q,c=x%Q;if(r<=rank||c<col)return;
  long long z=(long long)a[x]-(long long)factor[r]*a[rank*Q+c];
  z%=prime;if(z<0)z+=prime;a[x]=int(z);
}
int main(int argc,char**argv){try{
  if(argc!=2&&argc!=3)throw std::runtime_error("usage: p04_first_slice_defect_rank PACKED_BINARY [DEFECT_BINARY]");
  std::ifstream in(argv[1],std::ios::binary);if(!in)throw std::runtime_error("missing packed input");
  in.seekg((231*352+352*231)*4);
  auto hk=read<short>(in,F*F);auto hj=read<short>(in,F*F);
  short* k=send(hk);short* j=send(hj);
  Edge* edges;int *counts,*overflow,*d,*a,*factor,*pivot;
  unsigned long long *boundary,*nonzero,*mismatch;
  ck(cudaMalloc(&edges,F*11*sizeof(Edge)));ck(cudaMalloc(&counts,F*sizeof(int)));
  ck(cudaMalloc(&overflow,sizeof(int)));ck(cudaMemset(overflow,0,sizeof(int)));
  ck(cudaMalloc(&d,F*F*sizeof(int)));ck(cudaMalloc(&a,Q*Q*sizeof(int)));
  ck(cudaMalloc(&factor,Q*sizeof(int)));ck(cudaMalloc(&pivot,sizeof(int)));
  ck(cudaMalloc(&boundary,sizeof(unsigned long long)));ck(cudaMemset(boundary,0,sizeof(unsigned long long)));
  ck(cudaMalloc(&nonzero,sizeof(unsigned long long)));ck(cudaMemset(nonzero,0,sizeof(unsigned long long)));
  ck(cudaMalloc(&mismatch,sizeof(unsigned long long)));ck(cudaMemset(mismatch,0,sizeof(unsigned long long)));
  build<<<(F+127)/128,128>>>(j,edges,counts,overflow);
  product<<<(F*F+255)/256,256>>>(edges,counts,k,d,boundary,nonzero);
  dense_check<<<(F*F+255)/256,256>>>(j,k,d,mismatch);
  ck(cudaGetLastError());int bad=0;unsigned long long b=0,n=0,m=0;
  ck(cudaMemcpy(&bad,overflow,sizeof(int),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&b,boundary,sizeof(b),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&n,nonzero,sizeof(n),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&m,mismatch,sizeof(m),cudaMemcpyDeviceToHost));
  if(bad)throw std::runtime_error("J9 adjacency overflow");
  if(m)throw std::runtime_error("dense/sparse product mismatch");
  if(argc==3){
    std::vector<int> host(F*F);ck(cudaMemcpy(host.data(),d,host.size()*sizeof(int),cudaMemcpyDeviceToHost));
    std::ofstream out(argv[2],std::ios::binary);out.write((char*)host.data(),host.size()*sizeof(int));
    if(!out)throw std::runtime_error("defect binary write failed");
  }
  printf("{\"schema\":\"offshell11-p04-first-slice-defect-rank-v1\",\"transverse_rows\":320,\"quotient_input_columns\":320,\"gauge_input_boundary_nonzero\":%llu,\"quotient_block_nonzero\":%llu,\"dense_sparse_mismatch\":%llu,\"modular_ranks\":[",b,n,m);
  const int primes[2]={65521,65519};
  for(int pi=0;pi<2;++pi){int prime=primes[pi],rank=0;
    reduce<<<(Q*Q+255)/256,256>>>(d,a,prime);
    for(int col=0;col<Q&&rank<Q;++col){int none=Q;
      ck(cudaMemcpy(pivot,&none,sizeof(int),cudaMemcpyHostToDevice));
      find_pivot<<<(Q+127)/128,128>>>(a,rank,col,pivot);
      int row;ck(cudaMemcpy(&row,pivot,sizeof(int),cudaMemcpyDeviceToHost));
      if(row==Q)continue;
      if(row!=rank)swap_rows<<<1,512>>>(a,rank,row);
      row_factors<<<(Q+127)/128,128>>>(a,rank,col,prime,factor);
      eliminate<<<(Q*Q+255)/256,256>>>(a,factor,rank,col,prime);
      ++rank;
    }
    if(pi)printf(",");printf("{\"prime\":%d,\"rank\":%d}",prime,rank);
  }
  printf("],\"scope\":\"frozen J9_00 KF_p0 at p=e0; modular lower bound unless rank reaches 320\"}\n");
  ck(cudaDeviceSynchronize());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
