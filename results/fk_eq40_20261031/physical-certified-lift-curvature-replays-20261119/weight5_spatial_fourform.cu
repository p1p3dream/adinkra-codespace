// Integer CUDA contraction and ordered-PBW curvature gauge audit.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#define CUDA(call) do { auto e=(call); if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); } while(0)
constexpr int N=11, S=32, C=57, B=64;
constexpr int R4=4*35960, R2=66*496, R0=286, R=(R4+R2+R0)*N;
struct Case { int kind, start[5]; };
struct Term { int k,l,v,p,c; };
__constant__ int8_t gamma_literal[12*S];
__constant__ Case cases[C];
struct LiftInput { int8_t derivative, numerator; };
static_assert(sizeof(LiftInput)==2);
__constant__ LiftInput certified_lift[N*N*S];

__device__ __forceinline__ int sg(int x){return x<0?-1:1;}
__device__ __forceinline__ int ix(int x){return abs(x)-1;}
__device__ __forceinline__ int eta(int x){return x?1:-1;}
__device__ __forceinline__ int act(int a,int x){return sg(x)*gamma_literal[a*S+ix(x)];}

__global__ void tables(int8_t* word,int8_t* lower) {
  int id=blockIdx.x*blockDim.x+threadIdx.x;
  if(id<2048*S) {
    int mask=id/S, v=act(N,id%S+1);
    while(mask){int a=31-__clz(unsigned(mask));mask ^= 1<<a;v=eta(a)*act(a,v);}
    word[id]=v;
  }
  if(id<N*S) lower[id]=act(N,act(id/S,id%S+1));
}
__device__ __forceinline__ uint32_t mix(uint32_t x) {
  x^=x>>16; x*=0x7feb352dU; x^=x>>15; x*=0x846ca68bU; return x^(x>>16);
}
__device__ __forceinline__ void pick(int* row,unsigned spin,int p,int u,int s,int val) {
  uint32_t h=mix(spin ^ mix(1u+p+13u*(s+32*u)));
  atomicAdd(row+(h&(B-1)),(h&1024u)?val:-val);
}
__device__ __forceinline__ int raw3_sign(int a,int b,int c) {
  if(a==b || a==c || b==c) return 0;
  return ((a<b)+(a<c)+(b<c))&1 ? -1 : 1;
}

__global__ void sketch(const int8_t* word,const Term* terms,int* out) {
  int n=blockIdx.y; const Case &g=cases[n];
  int id=blockIdx.x*blockDim.x+threadIdx.x;
  int chunk=g.kind==0 ? 1024 : 32;
  if(id>=(g.start[1]-g.start[0])*chunk || g.kind==2) return;
  const Term t=terms[g.start[0]+id/chunk];
  int s=id&31, f=word[t.l*S+s], value=t.c*sg(f);
  unsigned spin=1u<<ix(f);
  if(g.kind==0) {
    int e=(id>>5)&31, d=word[t.k*S+e];
    int parity=raw3_sign(ix(d),e,ix(f));
    if(!parity) return;
    spin|=(1u<<ix(d))|(1u<<e);
    value*=sg(d)*parity;
  }
  // Apply 11P' on the input. Invert the signed permutation on the
  // selected H row, so both this path and K use identical variance.
  int* row=out+n*B;
  pick(row,spin,t.p,t.v,s,11*value);
  for(int b=0;b<N;b++) {
    int e=eta(b)*act(b,act(t.v,s+1));
    pick(row,spin,t.p,b,ix(e),-sg(e)*value);
  }
}

__device__ __forceinline__ int choose2(int x){return x*(x-1)/2;}
__device__ __forceinline__ int choose3(int x){return x*(x-1)*(x-2)/6;}
__device__ __forceinline__ int choose4(int x){return x*(x-1)*(x-2)*(x-3)/24;}
__device__ __forceinline__ int form_rank(unsigned m) {
  int r=0,k=0;
  while(m){int a=__ffs(m)-1;m&=m-1;++k;
    r+=k==1?a:k==2?choose2(a):k==3?choose3(a):choose4(a);}
  return r;
}
__device__ __forceinline__ void sort_pair(int &a,int &b) {
  if(a>b){int c=a;a=b;b=c;}
}
__device__ __forceinline__ void store_row(
    int* out,int b,unsigned spin,int p,int val) {
  int a=p&15,d=(p>>4)&15,e=(p>>8)&15,r;
  if(spin && d==15) r=(a-1)*35960+form_rank(spin);
  else if(spin) { sort_pair(a,d); r=R4+(choose2(d+1)+a)*496+form_rank(spin); }
  else { sort_pair(a,d);sort_pair(d,e);sort_pair(a,d);
    r=R4+R2+choose3(e+2)+choose2(d+1)+a; }
  atomicAdd(out+b*(R4+R2+R0)+r,val);
}
__device__ __forceinline__ int pushp(int code,int p) {
  return (code&0xf0)==0xf0 ? ((code&0xf0f)|(p<<4)) : ((code&0xff)|(p<<8));
}

// Expand left multiplication of descending PBW words. Formal q=i p/2,
// so {D_a,D_b}=2(C Gamma^j)_ab q_j and D_a^2=(C Gamma^j)_aa q_j.
template<int L> __device__ __forceinline__ void expand(
    const int8_t* lower,int* out,int b,unsigned spin,int p,int val,const int* deriv) {
  if constexpr(L==0) store_row(out,b,spin,p,val);
  else {
    int a=deriv[L-1], sgn=1;
    for (unsigned m=spin & (0xfffffffeu << a);m;m^=1u<<(31-__clz(m))) {
      int d=31-__clz(m);
      #pragma unroll
      for(int j=0;j<N;j++){
        int z=lower[j*S+d];
        if(ix(z)==a) expand<L-1>(lower,out,b,spin^(1u<<d),pushp(p,j),2*sgn*val*sg(z),deriv);
      }
      sgn=-sgn;
    }
    if(spin&(1u<<a)){
      #pragma unroll
      for(int j=0;j<N;j++){
        int z=lower[j*S+a];
        if(ix(z)==a) expand<L-1>(lower,out,b,spin^(1u<<a),pushp(p,j),sgn*val*sg(z),deriv);
      }
    } else expand<L-1>(lower,out,b,spin|(1u<<a),p,sgn*val,deriv);
  }
}

__global__ void gauge(const int8_t* word,const int8_t* lower,const Term* terms,
                      int* out,int n,int omit) {
  const Case &g=cases[n];
  int chunk=(g.kind==0 ? 1024 : 32)*N;
  int id=blockIdx.x*blockDim.x+threadIdx.x;
  if(id>=(g.start[omit+1]-g.start[omit])*chunk) return;
  const Term t=terms[g.start[omit]+id/chunk];
  int b=id%N, s=(id/N)&31, e=((id/N)>>5)&31;
  int value=t.c*((omit&1)?-1:1);
  int p=0xff0|(omit+1);
  if(g.kind==2){
    int d=word[t.k*S+s], deriv[2]={ix(d),s};
    // The existing scalar column includes the factor 11*i/2.
    expand<2>(lower,out,b,0,pushp(p,b),-11*value*sg(d),deriv);
    return;
  }
  int f=word[t.l*S+s];
  const auto gk=certified_lift[(b*N+t.v)*S+s];
  value*=sg(f);
  if(g.kind==0){
    int d=word[t.k*S+e], deriv[3]={ix(d),e,ix(f)};
    expand<3>(lower,out,b,1u<<gk.derivative,p,gk.numerator*value*sg(d),deriv);
  } else {
    int deriv[1]={ix(f)};
    expand<1>(lower,out,b,1u<<gk.derivative,pushp(p,t.p),gk.numerator*value,deriv);
  }
}

constexpr int Tiles=(R+4095)/4096;
__global__ void bound(const int* matrix,unsigned* stats){
  int b=blockIdx.y, local=0;
  for(int i=blockIdx.x*blockDim.x+threadIdx.x;i<R;i+=gridDim.x*blockDim.x)
    local=max(local,abs(matrix[b*R+i]));
  for(int offset=16;offset;offset>>=1) local=max(local,__shfl_down_sync(0xffffffff,local,offset));
  if(!(threadIdx.x&31)) atomicMax(stats+b,unsigned(local));
}
__global__ void gram(const int* matrix,long long* partial) {
  int a=blockIdx.y,b=blockIdx.z;
  if(b<a) return;
  long long acc=0;
  int start=blockIdx.x*4096;
  for(int j=threadIdx.x;j<4096 && start+j<R;j+=blockDim.x)
    acc+= (long long)matrix[a*R+start+j]*matrix[b*R+start+j];
  __shared__ long long tmp[8];
  for(int offset=16;offset;offset>>=1) acc+=__shfl_down_sync(0xffffffff,acc,offset);
  if(!(threadIdx.x&31)) tmp[threadIdx.x>>5]=acc;
  __syncthreads();
  if(threadIdx.x<8){
    acc=tmp[threadIdx.x];
    for(int offset=4;offset;offset>>=1) acc+=__shfl_down_sync(0xff,acc,offset,8);
    if(!threadIdx.x) partial[(a*8+b)*Tiles+blockIdx.x]=acc;
  }
}

int main(int argc,char** argv) try {
  if(argc!=2 && argc!=10) return 1;
  std::ifstream in(argv[1],std::ios::binary);
  auto read=[&](auto* dst,size_t size){
    if(!in.read(reinterpret_cast<char*>(dst),size)) throw std::runtime_error("truncated input");};
  int sizes[2];read(sizes,sizeof sizes);
  if(sizes[0]!=C || sizes[1]<1 || sizes[1]>100000) return 2;
  std::array<int8_t,12*S> g{};read(g.data(),g.size());
  std::array<Case,C> cs{};read(cs.data(),sizeof cs);
  std::vector<Term> ts(sizes[1]);read(ts.data(),ts.size()*sizeof(Term));

  std::array<LiftInput,N*N*S> lifts{};
  if(!in.read((char*)lifts.data(),sizeof(lifts))) return 19;
  for(const auto& cell:lifts)
    if(cell.derivative<0 || cell.derivative>=S || !cell.numerator || abs(cell.numerator)>11) return 20;
  CUDA(cudaMemcpyToSymbol(certified_lift,lifts.data(),sizeof(lifts)));
  if(in.peek()!=EOF || cs.back().start[4]!=sizes[1]) return 3;
  for(int a=0;a<=N;a++){
    unsigned seen=0;
    for(int i=0;i<S;i++){int x=abs(g[a*S+i]);if(!x || x>S || (seen&(1u<<(x-1)))) return 4;seen|=1u<<(x-1);}
  }
  int last=0;
  for(int a=0;a<C;a++){
    const auto &c=cs[a];
    if(c.kind!=(a<51?0:a<56?1:2) || c.start[0]!=last) return 5;
    for(int i=1;i<=4;i++) if(c.start[i]<c.start[i-1] || c.start[i]>sizes[1]) return 5;
    last=c.start[4];
  }
  for(const auto& t:ts)
    if(t.k<0||t.k>=2048||t.l<0||t.l>=2048||t.v<0||t.v>N||t.p<0||t.p>N||abs(t.c)>6) return 6;
  int8_t *word,*lower;
  Term *terms;
  CUDA(cudaMemcpyToSymbol(gamma_literal,g.data(),g.size()));CUDA(cudaMemcpyToSymbol(cases,cs.data(),sizeof cs));
  CUDA(cudaMalloc(&word,2048*S));CUDA(cudaMalloc(&lower,N*S));CUDA(cudaMalloc(&terms,ts.size()*sizeof(Term)));
  CUDA(cudaMemcpy(terms,ts.data(),ts.size()*sizeof(Term),cudaMemcpyHostToDevice));
  tables<<<2048*S/128,128>>>(word,lower);
  if(argc==2){
    int maxitems=0;
    for(int i=0;i<C-1;i++) maxitems=std::max(maxitems,(cs[i].start[1]-cs[i].start[0])*(i<51?1024:32));
    int* x; CUDA(cudaMalloc(&x,C*B*sizeof(int)));CUDA(cudaMemset(x,0,C*B*sizeof(int)));
    sketch<<<dim3((maxitems+127)/128,C-1),128>>>(word,terms,x);
    CUDA(cudaGetLastError()); std::vector<int> result(C*B);
    CUDA(cudaMemcpy(result.data(),x,result.size()*sizeof(int),cudaMemcpyDeviceToHost));
    for(int i=0;i<C-1;i++){std::cout<<i;for(int j=0;j<B;j++)std::cout<<' '<<result[i*B+j];std::cout<<'\n';}
    CUDA(cudaFree(x));
  } else {
    int* x;CUDA(cudaMalloc(&x,size_t(8)*R*sizeof(int)));CUDA(cudaMemset(x,0,size_t(8)*R*sizeof(int)));
    for(int i=0;i<8;i++){
      int n=std::stoi(argv[i+2]);if(n<0||n>=C)return 7;
      if(cs[n].kind!=(i<4?0:i<7?1:2))return 8;
      // Bound even an individual atomic cell by absolute sum of all
      // emitted terms. Per raw monomial a fixed coefficient from all
      // paths is at most 64 (at most two contractions, six pair choices).
      long long bound=0;
      for(int t=cs[n].start[0];t<cs[n].start[4];t++) bound+=abs(ts[t].c);
      if(bound*(n<51?1024:32)*12*64>=2147483647LL) return 9;
      for(int omit=0;omit<4;omit++){
        int items=(cs[n].start[omit+1]-cs[n].start[omit])*(n<51?1024:32)*N;
        if(items)gauge<<<(items+127)/128,128>>>(word,lower,terms,x+i*R,n,omit);
      }
    }
    unsigned* dstat;CUDA(cudaMalloc(&dstat,8*sizeof(unsigned)));CUDA(cudaMemset(dstat,0,8*sizeof(unsigned)));
    bound<<<dim3(256,8),256>>>(x,dstat);
    std::array<unsigned,8> stats{};CUDA(cudaMemcpy(stats.data(),dstat,sizeof stats,cudaMemcpyDeviceToHost));
    std::cout<<"rows "<<R<<" max";
    for(auto s:stats){if((long double)s*s*R>9223372036854775807.0L)return 10;std::cout<<' '<<s;}
    std::cout<<'\n';
    long long* part;CUDA(cudaMalloc(&part,64*Tiles*sizeof(long long)));CUDA(cudaMemset(part,0,64*Tiles*sizeof(long long)));
    gram<<<dim3(Tiles,8,8),256>>>(x,part);CUDA(cudaGetLastError());
    std::vector<long long> gpart(64*Tiles);CUDA(cudaMemcpy(gpart.data(),part,gpart.size()*sizeof(long long),cudaMemcpyDeviceToHost));
    for(int a=0;a<8;a++){for(int b=0;b<8;b++){
      long long v=0;for(int t=0;t<Tiles;t++)v+=gpart[(std::min(a,b)*8+std::max(a,b))*Tiles+t];
      if(b)std::cout<<' ';std::cout<<v;
    }std::cout<<'\n';}
    CUDA(cudaFree(part));CUDA(cudaFree(dstat));CUDA(cudaFree(x));
  }
  CUDA(cudaFree(terms));CUDA(cudaFree(lower));CUDA(cudaFree(word));return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 11;}
