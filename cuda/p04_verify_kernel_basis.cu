// Independent exact GPU multiplication check of the first-slice kernel basis.
#include <cuda_runtime.h>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>

constexpr int F=352,Q=320,K=175;
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T> std::vector<T> read(const char* path,size_t n){
  std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("input missing");
  std::vector<T> v(n);in.read((char*)v.data(),v.size()*sizeof(T));
  if(!in||in.peek()!=EOF)throw std::runtime_error("input length mismatch");return v;
}
template<class T> T* send(const std::vector<T>& v){T* p;ck(cudaMalloc(&p,v.size()*sizeof(T)));
  ck(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;}
__global__ void check(const int* d,const signed char* basis,unsigned long long* bad,
                      int* max_abs){
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=Q*K)return;
  int r=x/K,v=x%K,z=0;
  for(int c=0;c<Q;++c)z+=d[(r+32)*F+c+32]*int(basis[v*Q+c]);
  if(z)atomicAdd(bad,1ull);
  atomicMax(max_abs,abs(z));
}
int main(int argc,char**argv){try{
  if(argc!=3)throw std::runtime_error("usage: p04_verify_kernel_basis DEFECT_BINARY BASIS_BINARY");
  auto hd=read<int>(argv[1],F*F);auto hb=read<signed char>(argv[2],K*Q);
  int* d=send(hd);signed char* b=send(hb);
  unsigned long long* bad;int* mag;ck(cudaMalloc(&bad,sizeof(unsigned long long)));
  ck(cudaMalloc(&mag,sizeof(int)));ck(cudaMemset(bad,0,sizeof(unsigned long long)));
  ck(cudaMemset(mag,0,sizeof(int)));
  check<<<(Q*K+255)/256,256>>>(d,b,bad,mag);ck(cudaGetLastError());
  unsigned long long count;int max_abs;
  ck(cudaMemcpy(&count,bad,sizeof(count),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&max_abs,mag,sizeof(max_abs),cudaMemcpyDeviceToHost));
  printf("{\"schema\":\"offshell11-p04-kernel-gpu-check-v1\",\"dot_products\":%d,\"nonzero\":%llu,\"max_abs\":%d,\"passed\":%s}\n",Q*K,count,max_abs,count?"false":"true");
  return count?2:0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
