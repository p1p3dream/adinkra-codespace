// Exact GPU screen of every frozen charge-pair Euler defect at p=e0.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>

constexpr int F=352,PAIRS=528,WIDTH=64;
struct Edge { int col,value; };
struct Stats { unsigned long long all_nonzero,boundary,quotient,quotient_abs_sum;
               int max_abs,cell_33_33; };
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T> std::vector<T> slice(const char* path,long long offset,size_t count){
  std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("missing source");
  in.seekg(offset);std::vector<T> v(count);in.read((char*)v.data(),v.size()*sizeof(T));
  if(!in)throw std::runtime_error("short source");return v;
}
template<class T> T* send(const std::vector<T>& v){T* p;ck(cudaMalloc(&p,v.size()*sizeof(T)));
  ck(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;}
__global__ void rows(const short* j,Edge* edges,int* counts,int* over,int* max_degree){
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=PAIRS*F)return;
  int n=0;for(int c=0;c<F;++c){int v=j[x*F+c];
    if(v){if(n<WIDTH)edges[x*WIDTH+n]={c,v};else atomicAdd(over,1);++n;}}
  counts[x]=n;atomicMax(max_degree,n);
}
__global__ void screen(const Edge* edges,const int* counts,const short* k,Stats* stats){
  int pair=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;
  int z=0,r=0,c=0;
  if(x<F*F){r=x/F;c=x%F;
    for(int t=0;t<counts[pair*F+r];++t){Edge e=edges[(pair*F+r)*WIDTH+t];
      z+=e.value*int(k[e.col*F+c]);}
    if(r==33&&c==33)stats[pair].cell_33_33=z;
  }
  int t=threadIdx.x;
  __shared__ unsigned long long all[256],boundary[256],quotient[256],abs_sum[256];
  __shared__ int maximum[256];
  bool nz=x<F*F&&z!=0;
  all[t]=nz;boundary[t]=nz&&r>=32&&c<32;
  quotient[t]=nz&&r>=32&&c>=32;
  abs_sum[t]=(r>=32&&c>=32&&x<F*F)?(unsigned long long)abs(z):0;
  maximum[t]=abs(z);
  __syncthreads();
  for(int step=128;step;step>>=1){if(t<step){all[t]+=all[t+step];
    boundary[t]+=boundary[t+step];quotient[t]+=quotient[t+step];
    abs_sum[t]+=abs_sum[t+step];maximum[t]=max(maximum[t],maximum[t+step]);}
    __syncthreads();}
  if(t==0){atomicAdd(&stats[pair].all_nonzero,all[0]);
    atomicAdd(&stats[pair].boundary,boundary[0]);
    atomicAdd(&stats[pair].quotient,quotient[0]);
    atomicAdd(&stats[pair].quotient_abs_sum,abs_sum[0]);
    atomicMax(&stats[pair].max_abs,maximum[0]);}
}
int main(int argc,char**argv){try{
  if(argc!=3)throw std::runtime_error("usage: p04_all_pairs_p0_defect EULER_PAYLOAD FERMION_HOMOTOPY_PAYLOAD");
  auto hk=slice<short>(argv[1],7104824,F*F);
  auto hj=slice<short>(argv[2],2725936,size_t(PAIRS)*F*F);
  short* k=send(hk);short* j=send(hj);Edge* edges;int *counts,*over,*max_degree;
  Stats* stats;ck(cudaMalloc(&edges,size_t(PAIRS)*F*WIDTH*sizeof(Edge)));
  ck(cudaMalloc(&counts,PAIRS*F*sizeof(int)));
  ck(cudaMalloc(&over,sizeof(int)));ck(cudaMemset(over,0,sizeof(int)));
  ck(cudaMalloc(&max_degree,sizeof(int)));ck(cudaMemset(max_degree,0,sizeof(int)));
  ck(cudaMalloc(&stats,PAIRS*sizeof(Stats)));ck(cudaMemset(stats,0,PAIRS*sizeof(Stats)));
  rows<<<(PAIRS*F+127)/128,128>>>(j,edges,counts,over,max_degree);
  int h_over,h_max;ck(cudaMemcpy(&h_over,over,sizeof(int),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&h_max,max_degree,sizeof(int),cudaMemcpyDeviceToHost));
  if(h_over)throw std::runtime_error("J9 row width exceeded");
  screen<<<dim3((F*F+255)/256,PAIRS),256>>>(edges,counts,k,stats);
  ck(cudaGetLastError());std::vector<Stats> out(PAIRS);
  ck(cudaMemcpy(out.data(),stats,out.size()*sizeof(Stats),cudaMemcpyDeviceToHost));
  if(out[0].quotient!=1790||out[0].boundary||out[0].cell_33_33!=-108)
    throw std::runtime_error("first-pair anchor mismatch");
  unsigned long long total_boundary=0,total_quotient=0;
  for(auto s:out){total_boundary+=s.boundary;total_quotient+=s.quotient;}
  printf("{\"schema\":\"offshell11-p04-all-pairs-p0-screen-v1\",\"pairs\":%d,\"cells_per_pair\":%d,\"max_j9_row_degree\":%d,\"total_boundary_nonzero\":%llu,\"total_quotient_nonzero\":%llu,\"pair_data\":[",PAIRS,F*F,h_max,total_boundary,total_quotient);
  for(int i=0;i<PAIRS;++i){auto s=out[i];if(i)printf(",");
    printf("[%llu,%llu,%llu,%llu,%d,%d]",s.all_nonzero,s.boundary,s.quotient,
           s.quotient_abs_sum,s.max_abs,s.cell_33_33);}
  printf("],\"pair_data_fields\":[\"all_nonzero\",\"boundary_nonzero\",\"quotient_nonzero\",\"quotient_abs_sum\",\"max_abs\",\"cell_33_33\"]}\n");
  ck(cudaDeviceSynchronize());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
