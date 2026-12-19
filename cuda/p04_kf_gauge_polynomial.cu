// Coefficientwise exact check of KF(p) Kpsi(p)=0 for the frozen free operator.
#include <cuda_runtime.h>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <vector>
constexpr int P=11,F=352,S=32,PAIRS=66,N=PAIRS*F*S;
struct Stats { unsigned long long covered,bad;int first,max_abs; };
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
__global__ void check(const short* k,int mode,Stats* out){
  int x=blockIdx.x*blockDim.x+threadIdx.x,z=0;
  if(x<N){int pair=x/(F*S),r=(x/S)%F,spin=x%S,i=0;
    while(pair>=P-i){pair-=P-i;++i;}
    int j=i+pair;
    z=int(k[(i*F+r)*F+j*S+spin])+int(k[(j*F+r)*F+i*S+spin]);
    if(mode==1&&i==0&&j==0&&r==0&&spin==0)z+=2;
  }
  int t=threadIdx.x;__shared__ unsigned long long covered[256],bad[256];
  __shared__ int first[256],maximum[256];
  covered[t]=x<N;bad[t]=x<N&&z!=0;first[t]=x<N&&z?x:N;maximum[t]=abs(z);
  __syncthreads();for(int step=128;step;step>>=1){if(t<step){
    covered[t]+=covered[t+step];bad[t]+=bad[t+step];
    first[t]=min(first[t],first[t+step]);maximum[t]=max(maximum[t],maximum[t+step]);}
    __syncthreads();}
  if(t==0){atomicAdd(&out->covered,covered[0]);atomicAdd(&out->bad,bad[0]);
    atomicMin(&out->first,first[0]);atomicMax(&out->max_abs,maximum[0]);}
}
int main(int argc,char**argv){try{
  if(argc!=2)throw std::runtime_error("usage: p04_kf_gauge_polynomial EULER_PAYLOAD");
  std::ifstream in(argv[1],std::ios::binary);if(!in)throw std::runtime_error("missing input");
  in.seekg(7104824);std::vector<short> h(P*F*F);in.read((char*)h.data(),h.size()*2);
  if(!in)throw std::runtime_error("short input");short* k;Stats* d;
  ck(cudaMalloc(&k,h.size()*2));ck(cudaMemcpy(k,h.data(),h.size()*2,cudaMemcpyHostToDevice));
  ck(cudaMalloc(&d,sizeof(Stats)));printf("{\"schema\":\"offshell11-p04-kf-gauge-polynomial-v1\",\"coefficient_cells\":%d,\"modes\":[",N);
  for(int mode=0;mode<2;++mode){Stats init{};init.first=N;
    ck(cudaMemcpy(d,&init,sizeof(init),cudaMemcpyHostToDevice));
    check<<<(N+255)/256,256>>>(k,mode,d);ck(cudaGetLastError());Stats s;
    ck(cudaMemcpy(&s,d,sizeof(s),cudaMemcpyDeviceToHost));
    if(mode)printf(",");printf("{\"name\":\"%s\",\"covered\":%llu,\"bad\":%llu,\"first\":%d,\"max_abs\":%d}",
      mode?"entry_plus_one":"baseline",s.covered,s.bad,s.first==N?-1:s.first,s.max_abs);
    if(s.covered!=N||(mode==0&&s.bad)||(mode==1&&(s.bad!=1||s.max_abs!=2)))return 2;
  }
  printf("],\"passed\":true}\n");return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
