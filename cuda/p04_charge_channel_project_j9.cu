// Exact charge-channel projection of the pinned J9 Euler homotopies.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>
constexpr int F=352,CH=528,SPIN=32;
struct Edge{int pair,sign;};
struct Stats{unsigned long long nonzero,not_divisible_32;int max_abs,sample_33_33;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T> T* send(const std::vector<T>& v){T* p;ck(cudaMalloc(&p,v.size()*sizeof(T)));
  ck(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;}
__global__ void project(const short* j,const Edge* edges,int* projected,Stats* stats){
  int ch=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x,z=0;
  if(x<F*F){for(int t=0;t<SPIN;++t){Edge e=edges[ch*SPIN+t];
      z+=e.sign*int(j[e.pair*F*F+x]);}
    projected[ch*F*F+x]=z;
    if(x==33*F+33)stats[ch].sample_33_33=z;
  }
  int t=threadIdx.x;__shared__ unsigned long long nz[256],div[256];
  __shared__ int maximum[256];
  nz[t]=x<F*F&&z!=0;div[t]=x<F*F&&z%32!=0;maximum[t]=abs(z);
  __syncthreads();for(int step=128;step;step>>=1){if(t<step){
    nz[t]+=nz[t+step];div[t]+=div[t+step];maximum[t]=max(maximum[t],maximum[t+step]);}
    __syncthreads();}
  if(t==0){atomicAdd(&stats[ch].nonzero,nz[0]);
    atomicAdd(&stats[ch].not_divisible_32,div[0]);
    atomicMax(&stats[ch].max_abs,maximum[0]);}
}
int main(int argc,char**argv){try{
  if(argc!=3&&argc!=4)throw std::runtime_error("usage: p04_charge_channel_project_j9 HOMOTOPY_PAYLOAD CHANNEL_EDGES [OUTPUT_BINARY]");
  std::ifstream source(argv[1],std::ios::binary),edge_file(argv[2],std::ios::binary);
  if(!source||!edge_file)throw std::runtime_error("missing input");
  source.seekg(2725936);std::vector<short> hj(size_t(CH)*F*F);
  source.read((char*)hj.data(),hj.size()*2);if(!source)throw std::runtime_error("short J9 input");
  std::vector<Edge> he(CH*SPIN);edge_file.read((char*)he.data(),he.size()*sizeof(Edge));
  if(!edge_file||edge_file.peek()!=EOF)throw std::runtime_error("bad channel edge input");
  for(auto e:he)if(e.pair<0||e.pair>=CH||abs(e.sign)!=1)throw std::runtime_error("invalid edge");
  short* j=send(hj);Edge* edges=send(he);int* projected;Stats* stats;
  ck(cudaMalloc(&projected,size_t(CH)*F*F*sizeof(int)));
  ck(cudaMalloc(&stats,CH*sizeof(Stats)));ck(cudaMemset(stats,0,CH*sizeof(Stats)));
  project<<<dim3((F*F+255)/256,CH),256>>>(j,edges,projected,stats);ck(cudaGetLastError());
  std::vector<Stats> hs(CH);ck(cudaMemcpy(hs.data(),stats,hs.size()*sizeof(Stats),cudaMemcpyDeviceToHost));
  if(argc==4){std::vector<int> out(size_t(CH)*F*F);
    ck(cudaMemcpy(out.data(),projected,out.size()*sizeof(int),cudaMemcpyDeviceToHost));
    std::ofstream file(argv[3],std::ios::binary);file.write((char*)out.data(),out.size()*sizeof(int));
    if(!file)throw std::runtime_error("projected write failed");}
  unsigned long long total_nonzero=0,total_nonintegral=0;int active[3]={0,0,0};
  for(int ch=0;ch<CH;++ch){total_nonzero+=hs[ch].nonzero;
    total_nonintegral+=hs[ch].not_divisible_32;
    if(hs[ch].nonzero)active[ch<11?0:ch<66?1:2]++;}
  printf("{\"schema\":\"offshell11-p04-charge-channel-j9-v1\",\"channels\":528,\"matrix_cells_per_channel\":%d,\"active_by_grade\":[%d,%d,%d],\"total_nonzero_numerators\":%llu,\"not_divisible_32\":%llu,\"channel_data\":[",F*F,active[0],active[1],active[2],total_nonzero,total_nonintegral);
  for(int ch=0;ch<CH;++ch){auto s=hs[ch];if(ch)printf(",");
    printf("[%llu,%llu,%d,%d]",s.nonzero,s.not_divisible_32,s.max_abs,s.sample_33_33);}
  printf("],\"fields\":[\"nonzero\",\"not_divisible_32\",\"max_abs\",\"sample_33_33\"]}\n");
  return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
