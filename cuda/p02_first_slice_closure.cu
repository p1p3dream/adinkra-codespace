// Exact full-grid first-slice closure diagnostic on pinned coefficient blocks.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <vector>

constexpr int B=231,F=352,NB=B*B,NF=F*F,N=NB+NF;
struct Edge { int index, value; };
struct Stats { unsigned long long covered, bad; int first, max_abs, b00, f33, b01; };
void ck(cudaError_t e) { if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); }
template<class T> T* device(const std::vector<T>& h) { T* p; ck(cudaMalloc(&p,h.size()*sizeof(T))); ck(cudaMemcpy(p,h.data(),h.size()*sizeof(T),cudaMemcpyHostToDevice)); return p; }
template<class T> std::vector<T> read(std::ifstream& f,size_t n) { std::vector<T> v(n); f.read((char*)v.data(),n*sizeof(T)); if(!f) throw std::runtime_error("short packed input"); return v; }

template<int ROWS,int COLS,int WIDTH,class T>
__global__ void adjacency(const T* a,Edge* e,int* counts,int* error) {
  int row=blockIdx.x*blockDim.x+threadIdx.x; if(row>=ROWS) return;
  int count=0;
  for(int col=0;col<COLS;++col) { int value=int(a[row*COLS+col]);
    if(value) { if(count<WIDTH) e[row*WIDTH+count]={col,value}; else atomicAdd(error,1); ++count; }
  }
  counts[row]=count;
}

__global__ void closure(const int* bf,const int* s,const short* kf,const short* j9,
                        const int* h9,const long long* hb,const Edge* be,const int* bn,
                        const Edge* se,const int* sn,const Edge* je,const int* jn,
                        int mode,Stats* st) {
  int x=blockIdx.x*blockDim.x+threadIdx.x;
  int residual=0;
  if(x<N) {
    if(x<NB) {
      int row=x/B,col=x%B,prod=0;
      for(int k=0;k<bn[row];++k) { Edge e=be[row*3+k];
        int v=e.value + int(mode==3 && row==0 && e.index==0);
        int w=s[e.index*B+col] + int(mode==4 && e.index==0 && col==1);
        prod+=v*w;
      }
      int r=2*prod-12*int(row==col),den=row<66?12:9;
      long long gauge=0;
      if(row<11) gauge=(row==0?2:1)*hb[row*B+col];
      else if(row>=66 && row<111) {
        int t=row-66,a=1; while(t>=10-a){t-=10-a;++a;}
        int b=a+1+t,parameter=11+a*(21-a)/2+b-a-1;
        gauge=hb[parameter*B+col];
      }
      residual=den*r-int(mode==1?0:gauge);
    } else {
      int y=x-NB,row=y/F,col=y%F,prod=0,euler=0;
      for(int k=0;k<sn[row];++k) { Edge e=se[row*8+k]; prod+=e.value*bf[e.index*F+col]; }
      for(int k=0;k<jn[row];++k) { Edge e=je[row*11+k]; euler+=e.value*kf[e.index*F+col]; }
      int r=2*prod-12*int(row==col);
      int gauge=row<32?h9[row*F+col]:0;
      residual=9*r-int(mode==2?0:euler)-gauge;
    }
    if(x==0) st->b00=residual;
    if(x==1) st->b01=residual;
    if(x==NB+33*F+33) st->f33=residual;
  }
  __shared__ unsigned long long cov[256],bad[256];
  __shared__ int first[256],mag[256];
  int t=threadIdx.x; cov[t]=x<N; bad[t]=x<N&&residual!=0;
  first[t]=x<N&&residual!=0?x:N; mag[t]=abs(residual);
  __syncthreads();
  for(int step=128;step;step>>=1) { if(t<step) { cov[t]+=cov[t+step];bad[t]+=bad[t+step];
    first[t]=min(first[t],first[t+step]);mag[t]=max(mag[t],mag[t+step]); } __syncthreads(); }
  if(t==0) { atomicAdd(&st->covered,cov[0]);atomicAdd(&st->bad,bad[0]);
    atomicMin(&st->first,first[0]);atomicMax(&st->max_abs,mag[0]); }
}

int main(int argc,char**argv) { try {
  if(argc!=2) throw std::runtime_error("usage: p02_first_slice_closure PACKED_BINARY");
  std::ifstream f(argv[1],std::ios::binary); if(!f) throw std::runtime_error("missing packed input");
  auto hbf=read<int>(f,B*F);auto hs=read<int>(f,F*B);
  auto hkf=read<short>(f,F*F);auto hj9=read<short>(f,F*F);
  auto hh9=read<int>(f,32*F);auto hhb=read<long long>(f,66*B);auto htr=read<int>(f,1);
  if(htr[0]!=1||f.peek()!=EOF) throw std::runtime_error("bad translation or trailing bytes");
  int *bf=device(hbf),*s=device(hs),*h9=device(hh9); short *kf=device(hkf),*j9=device(hj9);
  long long* hb=device(hhb); Edge *be,*se,*je; int *bn,*sn,*jn,*err;
  ck(cudaMalloc(&be,B*3*sizeof(Edge))); ck(cudaMalloc(&se,F*8*sizeof(Edge)));
  ck(cudaMalloc(&je,F*11*sizeof(Edge)));ck(cudaMalloc(&bn,B*sizeof(int)));
  ck(cudaMalloc(&sn,F*sizeof(int)));ck(cudaMalloc(&jn,F*sizeof(int)));ck(cudaMalloc(&err,sizeof(int)));
  ck(cudaMemset(err,0,sizeof(int)));
  adjacency<B,F,3><<<(B+127)/128,128>>>(bf,be,bn,err);
  adjacency<F,B,8><<<(F+127)/128,128>>>(s,se,sn,err);
  adjacency<F,F,11><<<(F+127)/128,128>>>(j9,je,jn,err);
  ck(cudaGetLastError()); int he=0;ck(cudaMemcpy(&he,err,sizeof(int),cudaMemcpyDeviceToHost));
  if(he) throw std::runtime_error("adjacency width exceeded");
  Stats* d;ck(cudaMalloc(&d,sizeof(Stats)));
  const char* names[]={"baseline","omit_boson_gauge","omit_fermion_euler","BF_plus_one","six_FB_plus_one"};
  bool passed=true; printf("{\"schema\":\"offshell11-p02-first-slice-gpu-v1\",\"cells\":%d,\"modes\":[",N);
  for(int mode=0;mode<5;++mode) {
    Stats init{};init.first=N;ck(cudaMemcpy(d,&init,sizeof(init),cudaMemcpyHostToDevice));
    closure<<<(N+255)/256,256>>>(bf,s,kf,j9,h9,hb,be,bn,se,sn,je,jn,mode,d);
    ck(cudaGetLastError());Stats result;ck(cudaMemcpy(&result,d,sizeof(result),cudaMemcpyDeviceToHost));
    if(mode) printf(",");
    printf("{\"name\":\"%s\",\"covered\":%llu,\"bad\":%llu,\"first\":%d,\"max_abs\":%d,\"b00\":%d,\"f33\":%d,\"b01\":%d}",
           names[mode],result.covered,result.bad,result.first==N?-1:result.first,result.max_abs,result.b00,result.f33,result.b01);
    if(result.covered!=N) passed=false;
    if(mode==0&&(result.bad||result.b00||result.f33||result.b01)) passed=false;
    if(mode==1&&result.b00!=-144) passed=false;
    if(mode==2&&result.f33!=-108) passed=false;
    if(mode==3&&result.b01!=72) passed=false;
    if(mode==4&&result.b01!=-48) passed=false;
  }
  printf("],\"passed\":%s}\n",passed?"true":"false");
  ck(cudaDeviceSynchronize()); return passed?0:2;
} catch(const std::exception& e) { fprintf(stderr,"%s\n",e.what());return 1; } }
