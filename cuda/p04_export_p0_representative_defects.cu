// Independent dense GPU products for six distinct support-count representatives.
#include <cuda_runtime.h>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>
constexpr int F=352,N=6;
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T> std::vector<T> slice(const char* path,long long offset,size_t count){
  std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("missing input");
  in.seekg(offset);std::vector<T> v(count);in.read((char*)v.data(),v.size()*sizeof(T));
  if(!in)throw std::runtime_error("short input");return v;}
template<class T> T* send(const std::vector<T>& v){T* p;ck(cudaMalloc(&p,v.size()*sizeof(T)));
  ck(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;}
__global__ void multiply(const short* j,const short* k,int* out){
  int rep=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=F*F)return;
  int r=x/F,c=x%F,pair=rep<3?rep:rep+13,z=0;
  for(int t=0;t<F;++t)z+=int(j[(pair*F+r)*F+t])*int(k[t*F+c]);
  out[rep*F*F+x]=z;
}
int main(int argc,char**argv){try{
  if(argc!=4)throw std::runtime_error("usage: p04_export_p0_representative_defects EULER_PAYLOAD HOMOTOPY_PAYLOAD OUTPUT");
  auto hk=slice<short>(argv[1],7104824,F*F);
  auto hj=slice<short>(argv[2],2725936,528ull*F*F);
  short* k=send(hk);short* j=send(hj);int* d;ck(cudaMalloc(&d,N*F*F*sizeof(int)));
  multiply<<<dim3((F*F+255)/256,N),256>>>(j,k,d);ck(cudaGetLastError());
  std::vector<int> h(N*F*F);ck(cudaMemcpy(h.data(),d,h.size()*sizeof(int),cudaMemcpyDeviceToHost));
  std::ofstream out(argv[3],std::ios::binary);out.write((char*)h.data(),h.size()*sizeof(int));
  if(!out)throw std::runtime_error("output write");
  printf("{\"schema\":\"offshell11-p04-p0-representative-export-v1\",\"pairs\":[0,1,2,16,17,18],\"shape\":[6,352,352],\"bytes\":%zu}\n",h.size()*sizeof(int));
  return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
