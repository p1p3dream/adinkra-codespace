// Full exact GPU check of the fitted internal Lorentz-coordinate adapter.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <vector>
constexpr int F=352,CH=528,P=11,WIDTH=64,N=CH*P*F*F;
struct ChannelEdge{int pair,sign;};
struct Edge{int col,value;};
struct Action{signed char to,sign;};
static_assert(sizeof(Action)==2);
struct Stats{unsigned long long covered,bad;int first,max_abs;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>std::vector<T> slice(const char* path,long long offset,size_t count){
  std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("missing input");
  in.seekg(offset);std::vector<T> v(count);in.read((char*)v.data(),v.size()*sizeof(T));
  if(!in)throw std::runtime_error("short input");return v;}
template<class T>T* send(const std::vector<T>& v){T* p;ck(cudaMalloc(&p,v.size()*sizeof(T)));
  ck(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;}
__global__ void channel_project(const short* j,const ChannelEdge* basis,int* projected){
  int ch=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=F*F)return;
  int z=0;for(int t=0;t<32;++t){ChannelEdge e=basis[ch*32+t];
    z+=e.sign*int(j[e.pair*F*F+x]);}
  projected[ch*F*F+x]=z;
}
__global__ void adjacency(const int* j,Edge* edges,int* counts,int* over,int* max_degree){
  int row=blockIdx.x*blockDim.x+threadIdx.x;if(row>=CH*F)return;int n=0;
  for(int c=0;c<F;++c){int v=j[row*F+c];
    if(v){if(n<WIDTH)edges[row*WIDTH+n]={c,v};else atomicAdd(over,1);++n;}}
  counts[row]=n;atomicMax(max_degree,n);
}
__device__ int expected(int ch,int p,int out_vector,int out_spin,int in_vector,int in_spin,
                        const Action* gamma,const Action* form,const signed char* form_sign,
                        const unsigned char* counts,const unsigned char* orders,const int* coeff,
                        int wrong_sign){
  int grade=ch<11?0:ch<66?1:2,total=0;
  for(int map=0;map<counts[grade];++map){int spin=in_spin,sign=1;
    const unsigned char* order=orders+(grade*14+map)*4;
    for(int t=3;t>=0;--t){int factor=order[t];Action a;
      if(factor==0)a=form[ch*32+spin];
      else if(factor==1)a=gamma[p*32+spin];
      else if(factor==2)a=gamma[out_vector*32+spin];
      else a=gamma[in_vector*32+spin];
      spin=int(a.to);sign*=int(a.sign);
    }
    if(spin==out_spin)total+=coeff[grade*14+map]*sign;
  }
  int correction=(out_vector==0?-1:1)*(wrong_sign?1:int(form_sign[ch]));
  return correction*total;
}
__global__ void verify(const Edge* edges,const int* counts,const short* k,
                       const Action* gamma,const Action* form,const signed char* form_sign,
                       const unsigned char* map_counts,const unsigned char* orders,const int* coeff,
                       int momentum_count,int wrong_sign,Stats* stats){
  int ch=blockIdx.y,p=blockIdx.z,x=blockIdx.x*blockDim.x+threadIdx.x;
  int difference=0;
  if(x<F*F){int row=x/F,col=x%F,z=0;
    for(int t=0;t<counts[ch*F+row];++t){Edge e=edges[(ch*F+row)*WIDTH+t];
      z+=e.value*int(k[(p*F+e.col)*F+col]);}
    int prediction=expected(ch,p,row/32,row%32,col/32,col%32,gamma,form,form_sign,
                            map_counts,orders,coeff,wrong_sign);
    difference=z-prediction;
  }
  __shared__ unsigned long long covered[256],bad[256];
  __shared__ int first[256],maximum[256];int t=threadIdx.x;
  covered[t]=x<F*F;bad[t]=x<F*F&&difference!=0;
  first[t]=x<F*F&&difference?((p*CH+ch)*F*F+x):N;
  maximum[t]=abs(difference);
  __syncthreads();for(int step=128;step;step>>=1){if(t<step){
    covered[t]+=covered[t+step];bad[t]+=bad[t+step];
    first[t]=min(first[t],first[t+step]);maximum[t]=max(maximum[t],maximum[t+step]);}
    __syncthreads();}
  if(t==0){atomicAdd(&stats->covered,covered[0]);atomicAdd(&stats->bad,bad[0]);
    atomicMin(&stats->first,first[0]);atomicMax(&stats->max_abs,maximum[0]);}
}
int main(int argc,char**argv){try{
  if(argc!=6)throw std::runtime_error("usage: p04_full_clifford_adapter_check EULER HOMOTOPY CHANNEL_EDGES ADAPTER MOMENTA(1|11)");
  int momentum_count=std::atoi(argv[5]);if(momentum_count!=1&&momentum_count!=11)throw std::runtime_error("bad momentum count");
  auto hk=slice<short>(argv[1],7104824,P*F*F);
  auto hj=slice<short>(argv[2],2725936,size_t(CH)*F*F);
  auto he=slice<ChannelEdge>(argv[3],0,CH*32);
  std::ifstream adapter(argv[4],std::ios::binary);char magic[8];adapter.read(magic,8);
  if(!adapter||std::memcmp(magic,"P04ADP1\0",8))throw std::runtime_error("bad adapter magic");
  std::vector<Action> hg(P*32),hf(CH*32);
  std::vector<signed char> hs(CH);std::vector<unsigned char> hc(3),ho(3*14*4);
  std::vector<int> hcoef(3*14);
  adapter.read((char*)hg.data(),hg.size()*sizeof(Action));
  adapter.read((char*)hf.data(),hf.size()*sizeof(Action));
  adapter.read((char*)hs.data(),hs.size());adapter.read((char*)hc.data(),hc.size());
  adapter.read((char*)ho.data(),ho.size());adapter.read((char*)hcoef.data(),hcoef.size()*4);
  if(!adapter||adapter.peek()!=EOF||hc[0]!=10||hc[1]!=13||hc[2]!=14)
    throw std::runtime_error("bad adapter layout");
  short* k=send(hk);short* j=send(hj);ChannelEdge* channel=send(he);
  Action* gamma=send(hg);Action* form=send(hf);signed char* form_sign=send(hs);
  unsigned char* map_counts=send(hc);unsigned char* orders=send(ho);int* coeff=send(hcoef);
  int* projected;ck(cudaMalloc(&projected,size_t(CH)*F*F*sizeof(int)));
  channel_project<<<dim3((F*F+255)/256,CH),256>>>(j,channel,projected);
  ck(cudaGetLastError());ck(cudaFree(j));ck(cudaFree(channel));
  Edge* edges;int *counts,*over,*max_degree;Stats* stats;
  ck(cudaMalloc(&edges,size_t(CH)*F*WIDTH*sizeof(Edge)));
  ck(cudaMalloc(&counts,CH*F*sizeof(int)));
  ck(cudaMalloc(&over,sizeof(int)));ck(cudaMemset(over,0,sizeof(int)));
  ck(cudaMalloc(&max_degree,sizeof(int)));ck(cudaMemset(max_degree,0,sizeof(int)));
  ck(cudaMalloc(&stats,sizeof(Stats)));
  adjacency<<<(CH*F+127)/128,128>>>(projected,edges,counts,over,max_degree);
  int bad_rows,max_degree_host;ck(cudaMemcpy(&bad_rows,over,sizeof(int),cudaMemcpyDeviceToHost));
  ck(cudaMemcpy(&max_degree_host,max_degree,sizeof(int),cudaMemcpyDeviceToHost));
  if(bad_rows)throw std::runtime_error("adjacency width exceeded");
  int modes=momentum_count==1?2:1;
  printf("{\"schema\":\"offshell11-p04-full-clifford-adapter-check-v1\",\"momenta\":%d,\"channels\":528,\"max_projected_j9_row_degree\":%d,\"modes\":[",momentum_count,max_degree_host);
  for(int mode=0;mode<modes;++mode){Stats init{};init.first=N;
    ck(cudaMemcpy(stats,&init,sizeof(init),cudaMemcpyHostToDevice));
    verify<<<dim3((F*F+255)/256,CH,momentum_count),256>>>(edges,counts,k,gamma,form,form_sign,
      map_counts,orders,coeff,momentum_count,mode,stats);
    ck(cudaGetLastError());Stats result;
    ck(cudaMemcpy(&result,stats,sizeof(result),cudaMemcpyDeviceToHost));
    if(mode)printf(",");printf("{\"name\":\"%s\",\"covered\":%llu,\"bad\":%llu,\"first\":%d,\"max_abs\":%d}",
      mode?"wrong_form_eta_sign":"fitted_adapter",result.covered,result.bad,
      result.first==N?-1:result.first,result.max_abs);
    if(result.covered!=(unsigned long long)momentum_count*CH*F*F||
       (mode==0&&result.bad)||(mode==1&&!result.bad))return 2;
  }
  printf("],\"passed\":true}\n");return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
