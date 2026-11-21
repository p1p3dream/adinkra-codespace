// Exact charge-channel gauge-quotient screen for the frozen fermion defect.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>

constexpr int F=352,PAIRS=528,MOMENTA=11,WIDTH=64;
struct Edge { int col,value; };
struct ChannelEdge { int pair,sign; };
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
__global__ void channel_project(const short* j,const ChannelEdge* basis,int* projected){
  int ch=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;
  if(x>=F*F)return;int z=0;
  for(int t=0;t<32;++t){ChannelEdge e=basis[ch*32+t];z+=e.sign*int(j[e.pair*F*F+x]);}
  projected[ch*F*F+x]=z;
}
__global__ void rows(const int* j,Edge* edges,int* counts,int* over,int* max_degree){
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=PAIRS*F)return;
  int n=0;for(int c=0;c<F;++c){int v=j[x*F+c];
    if(v){if(n<WIDTH)edges[x*WIDTH+n]={c,v};else atomicAdd(over,1);++n;}}
  counts[x]=n;atomicMax(max_degree,n);
}
__global__ void gauge_choice(const Edge* edges,const int* counts,const short* k,
                             int* h,unsigned long long* nonzero){
  int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=PAIRS*32*F)return;
  int pair=x/(32*F),spin=(x/F)%32,col=x%F,z=0;
  for(int t=0;t<counts[pair*F+spin];++t){Edge e=edges[(pair*F+spin)*WIDTH+t];
    z+=e.value*int(k[e.col*F+col]);}
  h[x]=z;if(z)atomicAdd(nonzero,1ull);
}
__global__ void screen(const Edge* edges,const int* counts,const short* k,
                       const int* h,Stats* stats,unsigned long long* p0_gauge_bad){
  int pair=blockIdx.y,p=blockIdx.z,x=blockIdx.x*blockDim.x+threadIdx.x;
  Stats* target=stats+p*PAIRS+pair;
  int z=0,r=0,c=0;
  if(x<F*F){r=x/F;c=x%F;
    for(int t=0;t<counts[pair*F+r];++t){Edge e=edges[(pair*F+r)*WIDTH+t];
      z+=e.value*int(k[(p*F+e.col)*F+c]);}
    if(r/32==p)z-=h[(pair*32+r%32)*F+c];
    if(r==33&&c==33)target->cell_33_33=z;
    if(p==0&&r<32&&z)atomicAdd(p0_gauge_bad,1ull);
  }
  int t=threadIdx.x;
  __shared__ unsigned long long all[256],boundary[256],quotient[256],abs_sum[256];
  __shared__ int maximum[256];
  bool nz=x<F*F&&z!=0;
  all[t]=nz;boundary[t]=nz&&r/32!=p&&c/32==p;
  quotient[t]=nz&&r/32!=p&&c/32!=p;
  abs_sum[t]=(r/32!=p&&c/32!=p&&x<F*F)?(unsigned long long)abs(z):0;
  maximum[t]=abs(z);
  __syncthreads();
  for(int step=128;step;step>>=1){if(t<step){all[t]+=all[t+step];
    boundary[t]+=boundary[t+step];quotient[t]+=quotient[t+step];
    abs_sum[t]+=abs_sum[t+step];maximum[t]=max(maximum[t],maximum[t+step]);}
    __syncthreads();}
  if(t==0){atomicAdd(&target->all_nonzero,all[0]);
    atomicAdd(&target->boundary,boundary[0]);
    atomicAdd(&target->quotient,quotient[0]);
    atomicAdd(&target->quotient_abs_sum,abs_sum[0]);
    atomicMax(&target->max_abs,maximum[0]);}
}
int main(int argc,char**argv){try{
  if(argc!=4)throw std::runtime_error("usage: p04_charge_channel_defect EULER_PAYLOAD FERMION_HOMOTOPY_PAYLOAD CHANNEL_EDGES");
  auto hk=slice<short>(argv[1],7104824,MOMENTA*F*F);
  auto hj=slice<short>(argv[2],2725936,size_t(PAIRS)*F*F);
  auto he=slice<ChannelEdge>(argv[3],0,PAIRS*32);
  for(auto e:he)if(e.pair<0||e.pair>=PAIRS||abs(e.sign)!=1)throw std::runtime_error("invalid channel edge");
  short* k=send(hk);short* j=send(hj);ChannelEdge* basis=send(he);
  int* projected;ck(cudaMalloc(&projected,size_t(PAIRS)*F*F*sizeof(int)));
  channel_project<<<dim3((F*F+255)/256,PAIRS),256>>>(j,basis,projected);
  ck(cudaGetLastError());ck(cudaFree(j));ck(cudaFree(basis));
  Edge* edges;int *counts,*over,*max_degree;
  Stats* stats;int* h;unsigned long long *h_nonzero,*p0_gauge_bad;
  ck(cudaMalloc(&edges,size_t(PAIRS)*F*WIDTH*sizeof(Edge)));
  ck(cudaMalloc(&counts,PAIRS*F*sizeof(int)));
  ck(cudaMalloc(&over,sizeof(int)));ck(cudaMemset(over,0,sizeof(int)));
  ck(cudaMalloc(&max_degree,sizeof(int)));ck(cudaMemset(max_degree,0,sizeof(int)));
  ck(cudaMalloc(&stats,MOMENTA*PAIRS*sizeof(Stats)));ck(cudaMemset(stats,0,MOMENTA*PAIRS*sizeof(Stats)));
  ck(cudaMalloc(&h,PAIRS*32*F*sizeof(int)));
  ck(cudaMalloc(&h_nonzero,sizeof(unsigned long long)));ck(cudaMemset(h_nonzero,0,sizeof(unsigned long long)));
  ck(cudaMalloc(&p0_gauge_bad,sizeof(unsigned long long)));ck(cudaMemset(p0_gauge_bad,0,sizeof(unsigned long long)));
  rows<<<(PAIRS*F+127)/128,128>>>(projected,edges,counts,over,max_degree);
  int h_over,h_max;ck(cudaMemcpy(&h_over,over,sizeof(int),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&h_max,max_degree,sizeof(int),cudaMemcpyDeviceToHost));
  if(h_over)throw std::runtime_error("J9 row width exceeded");
  gauge_choice<<<(PAIRS*32*F+255)/256,256>>>(edges,counts,k,h,h_nonzero);
  screen<<<dim3((F*F+255)/256,PAIRS,MOMENTA),256>>>(edges,counts,k,h,stats,p0_gauge_bad);
  ck(cudaGetLastError());std::vector<Stats> out(MOMENTA*PAIRS);
  ck(cudaMemcpy(out.data(),stats,out.size()*sizeof(Stats),cudaMemcpyDeviceToHost));
  unsigned long long hn=0,p0bad=0;
  ck(cudaMemcpy(&hn,h_nonzero,sizeof(hn),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&p0bad,p0_gauge_bad,sizeof(p0bad),cudaMemcpyDeviceToHost));
  if(p0bad)throw std::runtime_error("canonical p0 gauge row mismatch");
  unsigned long long total_boundary=0,total_quotient=0,total_residual_nonzero=0;
  for(auto s:out){total_boundary+=s.boundary;total_quotient+=s.quotient;
    total_residual_nonzero+=s.all_nonzero;}
  if(total_boundary)throw std::runtime_error("gauge-input boundary mismatch");
  unsigned long long by_grade[3]={0,0,0};int active[3]={0,0,0};
  for(int ch=0;ch<PAIRS;++ch){int g=ch<11?0:ch<66?1:2;unsigned long long count=0;
    for(int p=0;p<MOMENTA;++p)count+=out[p*PAIRS+ch].all_nonzero;
    by_grade[g]+=count;if(count)active[g]++;}
  printf("{\"schema\":\"offshell11-p04-charge-channel-defect-v1\",\"channels\":%d,\"momenta\":%d,\"cells_per_channel_momentum\":%d,\"max_projected_j9_row_degree\":%d,\"gauge_choice_nonzero\":%llu,\"p0_gauge_row_bad\":%llu,\"total_boundary_nonzero\":%llu,\"total_quotient_nonzero\":%llu,\"total_residual_nonzero\":%llu,\"active_by_grade\":[%d,%d,%d],\"residual_nonzero_by_grade\":[%llu,%llu,%llu],\"momentum_data\":[",PAIRS,MOMENTA,F*F,h_max,hn,p0bad,total_boundary,total_quotient,total_residual_nonzero,active[0],active[1],active[2],by_grade[0],by_grade[1],by_grade[2]);
  for(int p=0;p<MOMENTA;++p){if(p)printf(",");printf("[");
    for(int i=0;i<PAIRS;++i){auto s=out[p*PAIRS+i];if(i)printf(",");
      printf("[%llu,%llu,%llu,%llu,%d,%d]",s.all_nonzero,s.boundary,s.quotient,
             s.quotient_abs_sum,s.max_abs,s.cell_33_33);}
    printf("]");}
  printf("],\"channel_data_fields\":[\"all_nonzero\",\"boundary_nonzero\",\"quotient_nonzero\",\"quotient_abs_sum\",\"max_abs\",\"cell_33_33\"]}\n");
  ck(cudaDeviceSynchronize());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
