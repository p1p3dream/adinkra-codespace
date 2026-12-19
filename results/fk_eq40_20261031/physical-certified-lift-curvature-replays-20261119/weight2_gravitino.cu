// Exact local gravitino extraction and matched-vector gauge screen.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#define CUDA(call) do{const auto e=(call);if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}while(0)

constexpr int N=11,S=32,C=31,B=64,Cols=10, N3=4960, N1=21*S, M=2*N3+N1;
constexpr int Rows=N*S*M,Tiles=(Rows+4095)/4096;
struct Case{int kind,start[3];};
struct Term{int k,l,v,p,c;};
__constant__ int8_t glit[12*S];
__constant__ Case cases[C];
struct LiftInput { int8_t derivative, numerator; };
static_assert(sizeof(LiftInput)==2);
__constant__ LiftInput certified_lift[N*N*S];

__device__ __forceinline__ int sgn(int x){return x>0?1:-1;}
__device__ __forceinline__ int idx(int x){return abs(x)-1;}
__device__ __forceinline__ int eta(int a){return a?1:-1;}
__device__ __forceinline__ int act(int a,int x){return sgn(x)*glit[a*S+idx(x)];}

__global__ void tables(int8_t* word,int8_t* lower){
  const int id=blockIdx.x*blockDim.x+threadIdx.x;
  int mask=id/S,v=act(N,id%S+1);
  while(mask){int a=31-__clz(unsigned(mask));mask^=1<<a;v=eta(a)*act(a,v);}
  word[id]=v;
  if(id<N*S)lower[id]=act(N,act(id/S,id%S+1));
}
__device__ __forceinline__ int inverse_projection_gamma(int b,int v,int s){
  return eta(b)*act(b,act(v,s+1));
}
__device__ __forceinline__ unsigned mix(unsigned x){
  x^=x>>16;x*=0x7feb352dU;x^=x>>15;x*=0x846ca68bU;return x^(x>>16);
}
__device__ __forceinline__ void pick(int* dest,unsigned spin,int p,int z,int v,int s,int val){
  unsigned h=mix(spin ^ mix(1u+p+13u*(s+S*(v+12*z))));
  atomicAdd(dest+(h&(B-1)),(h&1024u)?val:-val);
}
__global__ void sketch(const int8_t* word,const Term* terms,int* out){
  const int n=blockIdx.y,id=blockIdx.x*blockDim.x+threadIdx.x;
  const Case g=cases[n];const int block=g.kind==0 ? 1024:32;
  if(id>=(g.start[2]-g.start[1])*block)return; // psi_1
  Term t=terms[g.start[1]+id/block];
  int s=id&31,z=word[t.l*S+s],val=t.c*sgn(z);unsigned spin=0;
  if(g.kind==0){
    int e=(id>>5)&31,d=word[t.k*S+e];
    if(idx(d)==e)return;
    spin=(1u<<idx(d))|(1u<<e);val*=sgn(d)*(idx(d)>e?1:-1);
  }
  if(g.kind==2){pick(out+n*B,1u<<s,11,idx(z),11,0,val);return;}
  pick(out+n*B,spin,t.p,idx(z),t.v,s,11*val);
  for(int b=0;b<N;b++){
    int e=inverse_projection_gamma(b,t.v,s);
    pick(out+n*B,spin,t.p,idx(z),b,idx(e),-sgn(e)*val);
  }
}

__device__ __forceinline__ int rank3(unsigned m){
  int a=__ffs(m)-1;m&=m-1;
  int b=__ffs(m)-1;m&=m-1;
  int c=__ffs(m)-1;
  return a+b*(b-1)/2+c*(c-1)*(c-2)/6;
}
__device__ __forceinline__ void store(int* out,unsigned spin,int p,int q,int val){
  const int r=q<0 ? p*N3+rank3(spin) :
    2*N3+S*(min(p,q)==0 ? max(p,q) : 10+max(p,q))+(__ffs(spin)-1);
  atomicAdd(out+r,val);
}
// Left-multiply into descending PBW; q=i*p/2.
template<int L> __device__ __forceinline__ void expand(
    const int8_t* lower,int* out,unsigned spin,int p,int q,int val,const int* deriv){
  if constexpr(L==0)store(out,spin,p,q,val);
  else{
    int a=deriv[L-1], eps=1;
    for(unsigned m=spin&(0xfffffffeu<<a);m;m^=1u<<(31-__clz(m))){
      int b=31-__clz(m);
      #pragma unroll
      for(int k=0;k<N;k++){
        const int w=lower[k*S+b];
        if(idx(w)==a)expand<L-1>(lower,out,spin^(1u<<b),p,k,2*eps*val*sgn(w),deriv);
      }
      eps=-eps;
    }
    if(spin&(1u<<a)){
      #pragma unroll
      for(int k=0;k<N;k++){
        const int w=lower[k*S+a];
        if(idx(w)==a)expand<L-1>(lower,out,spin^(1u<<a),p,k,eps*val*sgn(w),deriv);
      }
    }else expand<L-1>(lower,out,spin|(1u<<a),p,q,eps*val,deriv);
  }
}
__global__ void gauge(const int8_t* word,const int8_t* lower,const Term* ts,int* matrix,int n,int a){
  const Case g=cases[n];const int id=blockIdx.x*blockDim.x+threadIdx.x;
  const int block=N*(g.kind==0?1024:32);
  if(id>=(g.start[a+1]-g.start[a])*block)return;
  const Term t=ts[g.start[a]+id/block];
  int b=id%N,s=(id/N)&31,z=word[t.l*S+s],val=t.c*sgn(z)*(a?1:-1);
  int* out=matrix+(b*S+idx(z))*M;
  if(g.kind==2){store(out,1u<<s,1-a,b,-val);return;}
  const auto gk=certified_lift[(b*N+t.v)*S+s];
  if(g.kind==1){
    store(out,1u<<gk.derivative,1-a,t.p,gk.numerator*val);
    return;
  }
  int e=((id/N)>>5)&31,d=word[t.k*S+e],ds[2]={idx(d),e};
  expand<2>(lower,out,1u<<gk.derivative,1-a,-1,gk.numerator*val*sgn(d),ds);
}
__global__ void peaks(const int* matrix,int* out){
  int c=blockIdx.y,n=0;
  for(int r=blockIdx.x*blockDim.x+threadIdx.x;r<Rows;r+=gridDim.x*blockDim.x)
    n=max(n,abs(matrix[c*Rows+r]));
  for(int off=16;off;off>>=1)n=max(n,__shfl_down_sync(0xffffffff,n,off));
  if(!(threadIdx.x&31))atomicMax(out+c,n);
}
__global__ void gram(const int* matrix,long long* out){
  int a=blockIdx.y,b=blockIdx.z,offset=blockIdx.x*4096;
  if(b<a)return;
  long long sum=0;__shared__ long long scratch[8];
  for(int r=threadIdx.x;r<4096&&offset+r<Rows;r+=blockDim.x)
    sum+=(long long)matrix[a*Rows+offset+r]*matrix[b*Rows+offset+r];
  for(int off=16;off;off>>=1)sum+=__shfl_down_sync(0xffffffff,sum,off);
  if(!(threadIdx.x&31))scratch[threadIdx.x/32]=sum;
  __syncthreads();
  if(!threadIdx.x){for(int i=1;i<8;i++)sum+=scratch[i];out[(a*Cols+b)*Tiles+blockIdx.x]=sum;}
}

int main(int argc,char** argv) try{
  if(argc!=2&&argc!=2+Cols)return 1;
  std::ifstream f(argv[1],std::ios::binary);
  auto rd=[&](void* d,size_t n){if(!f.read((char*)d,n))throw std::runtime_error("input truncated");};
  int sizes[2];rd(sizes,sizeof sizes);if(sizes[0]!=C||sizes[1]<1||sizes[1]>100000)return 2;
  std::array<int8_t,12*S> gl{};rd(gl.data(),gl.size());
  for(int a=0;a<=N;a++){
    unsigned seen=0;
    for(int e=0;e<S;e++){
      int v=abs(gl[a*S+e]);if(v<1||v>S||(seen&(1u<<(v-1))))return 3;seen|=1u<<(v-1);
    }
  }
  std::array<Case,C> cs{};rd(cs.data(),sizeof cs);
  std::vector<Term> terms(sizes[1]);rd(terms.data(),terms.size()*sizeof(Term));

  std::array<LiftInput,N*N*S> lifts{};
  if(!f.read((char*)lifts.data(),sizeof(lifts))) return 19;
  for(const auto& cell:lifts)
    if(cell.derivative<0 || cell.derivative>=S || !cell.numerator || abs(cell.numerator)>11) return 20;
  CUDA(cudaMemcpyToSymbol(certified_lift,lifts.data(),sizeof(lifts)));
  if(f.peek()!=EOF)return 4;
  int last=0,largest=0;
  for(int i=0;i<C;i++){
    const Case c=cs[i];
    if(c.kind!=(i<26?0:i<30?1:2)||c.start[0]!=last||c.start[0]>c.start[1]||
       c.start[1]>c.start[2]||c.start[2]>sizes[1])return 5;
    last=c.start[2];long long bound=0;
    for(int t=c.start[0];t<c.start[2];t++){
      Term s=terms[t];
      if(s.k<0||s.k>=2048||s.l<0||s.l>=2048||
         s.v<0||s.v>=(i==30?12:11)||s.p<0||s.p>=(c.kind==1?11:12)||abs(s.c)>6)return 6;
      bound+=abs(s.c);
    }
    int n=c.kind==0?1024:32;
    if(bound*n*22*16>=2147483647LL)return 7;
    largest=std::max(largest,n*(c.start[2]-c.start[1]));
  }
  if(last!=sizes[1])return 8;
  int8_t *word,*lower;Term* ts;
  CUDA(cudaMemcpyToSymbol(glit,gl.data(),gl.size()));CUDA(cudaMemcpyToSymbol(cases,cs.data(),sizeof cs));
  CUDA(cudaMalloc(&word,2048*S));CUDA(cudaMalloc(&lower,N*S));
  CUDA(cudaMalloc(&ts,terms.size()*sizeof(Term)));CUDA(cudaMemcpy(ts,terms.data(),terms.size()*sizeof(Term),cudaMemcpyHostToDevice));
  tables<<<2048*S/128,128>>>(word,lower);
  if(argc==2){
    int* d;CUDA(cudaMalloc(&d,C*B*sizeof(int)));CUDA(cudaMemset(d,0,C*B*sizeof(int)));
    sketch<<<dim3((largest+127)/128,C),128>>>(word,ts,d);CUDA(cudaGetLastError());
    std::array<int,C*B> x{};CUDA(cudaMemcpy(x.data(),d,sizeof x,cudaMemcpyDeviceToHost));
    for(int i=0;i<C;i++){std::cout<<i;for(int j=0;j<B;j++)std::cout<<' '<<x[i*B+j];std::cout<<'\n';}
    CUDA(cudaFree(d));
  }else{
    int *m,*p;CUDA(cudaMalloc(&m,size_t(Cols)*Rows*sizeof(int)));CUDA(cudaMemset(m,0,size_t(Cols)*Rows*sizeof(int)));
    for(int i=0;i<Cols;i++){
      int n=std::stoi(argv[i+2]);if(n<0||n>=C||cs[n].kind!=(i<7?0:i<9?1:2))return 9;
      for(int a=0;a<2;a++){
        int items=(cs[n].start[a+1]-cs[n].start[a])*N*(cs[n].kind==0?1024:32);
        if(items)gauge<<<(items+127)/128,128>>>(word,lower,ts,m+i*Rows,n,a);
      }
    }
    CUDA(cudaMalloc(&p,Cols*sizeof(int)));CUDA(cudaMemset(p,0,Cols*sizeof(int)));
    peaks<<<dim3(256,Cols),256>>>(m,p);CUDA(cudaGetLastError());
    std::array<int,Cols> bound{};CUDA(cudaMemcpy(bound.data(),p,sizeof bound,cudaMemcpyDeviceToHost));
    std::cout<<"rows "<<Rows<<" peaks";
    for(int x:bound){if(x>1000000)return 10;std::cout<<' '<<x;}std::cout<<'\n';
    long long* g;CUDA(cudaMalloc(&g,Cols*Cols*Tiles*sizeof(long long)));
    gram<<<dim3(Tiles,Cols,Cols),256>>>(m,g);CUDA(cudaGetLastError());
    std::vector<long long> source(Cols*Cols*Tiles);
    CUDA(cudaMemcpy(source.data(),g,source.size()*sizeof(long long),cudaMemcpyDeviceToHost));
    for(int a=0;a<Cols;a++){for(int b=0;b<Cols;b++){
      const int start=(std::min(a,b)*Cols+std::max(a,b))*Tiles;
      long long v=0;for(int t=0;t<Tiles;t++)v+=source[start+t];
      if(b)std::cout<<' ';std::cout<<v;
    }std::cout<<'\n';}
    CUDA(cudaFree(g));CUDA(cudaFree(p));CUDA(cudaFree(m));
  }
  CUDA(cudaFree(ts));CUDA(cudaFree(lower));CUDA(cudaFree(word));return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 11;}
