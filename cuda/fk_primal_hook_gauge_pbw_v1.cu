// Gauge and gamma-trace audit for the actual primal argument indices of F_X.
#define main earlier_hook_audit_main
#include "fk_vector_gradient_hook_variance_v1.cu"
#undef main

__device__ __forceinline__ int raw_contract(const int8_t* table,int I,int c,int b,int e,int mode){
  if(mode==0)return correction(table,I,c,b,e,0);
  int source = e+1;
  if(mode==1)source=eta(b)*perm(b,source);
  source=perm(c,source);
  return perm(N,sign(source)*table[I*S+index(source)]);
}

__device__ __forceinline__ int projected(const int8_t* table,int I,int c,int b,int e,
                                          int mode,int& d,int& malformed){
  int x=raw_contract(table,I,c,b,e,mode),degree=__popc(unsigned(I)),sum=0,den;
  d=index(x);
  if(I&(1<<c)){
    const int J=I^(1<<c);den=12-degree;
    for(int v=0;v<N;v++)if(!(J&(1<<v))){
      int a=raw_contract(table,J|(1<<v),v,b,e,mode);
      malformed |= index(a)!=d;
      sum+=ins(J,v)*ins(J,c)*sign(a);
    }
  }else{
    const int J=I|(1<<c);den=degree+1;
    for(int v=0;v<N;v++)if(J&(1<<v)){
      int K=J^(1<<v),a=raw_contract(table,K,v,b,e,mode);
      malformed |= index(a)!=d;
      sum+=eta(c)*eta(v)*ins(I,c)*ins(K,v)*sign(a);
    }
  }
  return den*sign(x)-sum;
}

struct PbwStats{
  unsigned long long entries, antisymmetric, momentum, trace, malformed, first;
};
__global__ void pbw(const int8_t* table,PbwStats* stats){
  const int degree5=blockIdx.y,mode=blockIdx.z;
  const int work=(degree5?462:55)*N*N*S;
  const unsigned lane=threadIdx.x&31;
  int ordinal=blockIdx.x*blockDim.x+threadIdx.x,q=ordinal;
  if(ordinal>=work)return; // all rows are warp-aligned
  int e=q%S;q/=S;
  int c=q%N;q/=N;
  int b=q%N;q/=N;
  int I=forms[q+(degree5?55:0)];
  int bad=0,d;
  int u=projected(table,I,c,b,e,mode,d,bad);
  unsigned wedge=0,momentum=0,trace=0;
  if(mode<2){
    int reverse;
    int v=projected(table,I,c,b,d,mode,reverse,bad);
    wedge=(d>e) && u!=(reverse==e?v:0);
    // If only the smaller-first entry is nonzero and the signed support is
    // not involutive, still count that ordered pair once.
    if(e>d && reverse!=e)wedge=u!=0;
    for(int k=0;k<N;k++){
      const int a=perm(N,perm(k,e+1));
      int local=(index(a)==d)?sign(a)*u:0;
      // Sum the symmetric contraction with C Gamma^k over both orders.
      for(int off=16;off;off>>=1)local+=__shfl_down_sync(0xffffffff,local,off);
      if(!lane) momentum+=local!=0;
    }
  }else trace=(b==0 && u!=0);
  PbwStats& out=stats[2*mode+degree5];
  unsigned w=__ballot_sync(0xffffffff,wedge);
  unsigned t=__ballot_sync(0xffffffff,trace);
  unsigned h=__ballot_sync(0xffffffff,bad);
  if(!lane){
    atomicAdd(&out.entries,32);
    if(w){
      atomicAdd(&out.antisymmetric,__popc(w));
      atomicMin(&out.first,(unsigned long long)(ordinal+__ffs(w)-1));
    }
    if(t)atomicAdd(&out.trace,__popc(t));
    if(h)atomicAdd(&out.malformed,__popc(h));
    if(momentum)atomicAdd(&out.momentum,momentum);
  }
}
int main(int argc,char** argv) try{
  if(argc!=2)return 1;
  std::array<int8_t,12*S> pack{};
  std::ifstream f(argv[1],std::ios::binary);
  if(!f.read((char*)pack.data(),pack.size())||f.peek()!=EOF)return 2;
  for(int a=0;a<=N;a++){
    unsigned seen=0;
    for(int s=0;s<S;s++){
      int i=abs(pack[a*S+s]);if(i<1||i>S||(seen&(1u<<(i-1))))return 3;seen|=1u<<(i-1);
    }
  }
  std::vector<uint16_t> masks;
  for(int d:{2,5})for(int i=1;i<Masks;i++)if(__builtin_popcount(i)==d)masks.push_back(i);
  CUDA(cudaMemcpyToSymbol(literal,pack.data(),pack.size()));
  CUDA(cudaMemcpyToSymbol(forms,masks.data(),Forms*sizeof(uint16_t)));
  int8_t* table;PbwStats* data;unsigned* bad;
  CUDA(cudaMalloc(&table,Masks*S));
  CUDA(cudaMalloc(&data,6*sizeof(PbwStats)));
  CUDA(cudaMalloc(&bad,sizeof(unsigned)));CUDA(cudaMemset(bad,0,sizeof(unsigned)));
  std::array<PbwStats,6> result{};
  for(auto& r:result)r.first=~0ull;
  CUDA(cudaMemcpy(data,result.data(),sizeof result,cudaMemcpyHostToDevice));
  words<<<Masks*S/128,128>>>(table);
  raw_audit<<<(Forms*(N+1)*S+127)/128,128>>>(table,bad);
  pbw<<<dim3((462*N*N*S+127)/128,2,3),128>>>(table,data);
  CUDA(cudaGetLastError());
  unsigned rejected;CUDA(cudaMemcpy(&rejected,bad,sizeof rejected,cudaMemcpyDeviceToHost));
  if(rejected)return 4;
  CUDA(cudaMemcpy(result.data(),data,sizeof result,cudaMemcpyDeviceToHost));
  for(int i=0;i<6;i++){
    const auto& r=result[i];
    if(r.malformed||r.entries!=(unsigned long long)(i%2?462:55)*N*N*S)return 5;
    if(i>=2&&(r.trace||r.antisymmetric||r.momentum))return 6;
    std::cout<<i/2<<' '<<(i%2?5:2)<<' '<<r.entries<<' '<<r.antisymmetric
             <<' '<<r.momentum<<' '<<r.trace<<' '<<r.first<<'\n';
  }
  CUDA(cudaFree(bad));CUDA(cudaFree(table));CUDA(cudaFree(data));return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 7;}
