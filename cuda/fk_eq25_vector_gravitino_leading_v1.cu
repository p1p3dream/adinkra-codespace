// Literal leading p_0 D^3 coefficient of the Eq. (25) gravitino curl.
#include <cuda_runtime.h>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#define CU(call) do{auto e=(call);if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}while(0)

constexpr int N=11,S=32,Rows=N*S*4960,Full=(1<<N)-1, Tiles=(Rows+4095)/4096;
__constant__ int8_t glit[12*S];
__device__ int sgn(int x){return x>0?1:-1;}
__device__ int idx(int x){return abs(x)-1;}
__device__ int eta(int i){return i?1:-1;}
__device__ int act(int g,int x){return sgn(x)*glit[g*S+idx(x)];}
__device__ __forceinline__ int word(const int8_t* table,int mask,int x){
  return sgn(x)*table[mask*S+idx(x)];
}
__global__ void words(int8_t* up,int8_t* lo){
  int id=blockIdx.x*blockDim.x+threadIdx.x,mask=id/S,v=id%S+1;
  for(unsigned m=mask;m;){
    int a=31-__clz(m);m^=1u<<a;v=act(a,v);
  }
  up[id]=v; lo[id]=(mask&1)?-v:v;
}
__device__ int inversion(int mask,int other){
  int parity=0;
  for(unsigned m=mask;m;m&=m-1){
    int a=__ffs(m)-1;parity^=__popc(unsigned(other)&((1u<<a)-1))&1;
  }
  return parity?-1:1;
}
__device__ int rank3(int a,int b,int c,int* sign){
  if(a==b||a==c||b==c)return -1;
  *sign=((a<b)+(a<c)+(b<c))&1 ? -1:1;
  unsigned m=(1u<<a)|(1u<<b)|(1u<<c);
  int i=__ffs(m)-1;m&=m-1;
  int j=__ffs(m)-1;m&=m-1;
  int k=__ffs(m)-1;
  return i+j*(j-1)/2+k*(k-1)*(k-2)/6;
}

// For K_H=P' D Xi, multiply K by 11. The bare rank-2 / rank-5 bilinears
// are symmetric and do not contribute to the two-D exterior symbol.
// Its trace/exterior contractions give -10, -1, -7, -1 multiples
// of Gamma_I(lower) Gamma_b C in the rank-1,3,4,6 channels.
__global__ void frame(const int8_t* upper,const int8_t* lower,int* m){
  int id=blockIdx.x*blockDim.x+threadIdx.x;
  if(id>=(1<<N)*S*S*N)return;
  int e=id%S; id/=S;
  int z=id%S; id/=S;
  int b=id%N; int j=id/N;
  int d=__popc(unsigned(j)), raw=j, weight=0, col=1;
  if(d==1)weight=-2;
  else if(d==3)weight=-1;
  else if(d==4)weight=240;
  else if(d==5){
    raw=Full^j;
    weight=inversion(raw,j)*((j&1)?-1:1);
    col=0;
  } else if(d==2){
    // The sole Lorentz-equivariant momentum-free Lambda2 compensator:
    // Gamma_{j b} C D^2 Xi^b. The other candidate, p wedge Xi,
    // has no contribution to this leading coefficient.
    if(j&(1<<b))return;
    raw=j|(1<<b);
    weight=(__popc(unsigned(j)>>(b+1))&1)?-1:1;
    col=2;
  } else return;
  int beta=word(lower,2,act(N,word(upper,j,z+1))); // a=1
  int alpha=col==2?word(lower,raw,act(N,e+1)):
      word(lower,raw,eta(b)*act(b,act(N,e+1)));
  int sign=1, r=rank3(idx(beta),idx(alpha),e,&sign);
  if(r>=0)atomicAdd(m+col*Rows+(b*S+z)*4960+r,weight*sgn(beta)*sgn(alpha)*sign);
}

__global__ void partial_gram(const int* matrix,long long* out){
  int a=blockIdx.y,b=blockIdx.z,offset=blockIdx.x*4096;
  if(b<a)return;
  long long sum=0;
  for(int r=threadIdx.x;r<4096&&offset+r<Rows;r+=blockDim.x)
    sum+=(long long)matrix[a*Rows+offset+r]*matrix[b*Rows+offset+r];
  for(int step=16;step;step>>=1)sum+=__shfl_down_sync(0xffffffff,sum,step);
  __shared__ long long shared[8];
  if(!(threadIdx.x&31))shared[threadIdx.x/32]=sum;
  __syncthreads();
  if(threadIdx.x==0){for(int i=1;i<8;i++)sum+=shared[i];out[(a*3+b)*Tiles+blockIdx.x]=sum;}
}

int main(int argc,char** argv) try {
  if(argc!=2)return 1;std::array<int8_t,12*S> g{};
  std::ifstream f(argv[1],std::ios::binary);
  if(!f.read((char*)g.data(),g.size())||f.peek()!=EOF)return 2;
  for(int a=0;a<=N;a++){
    unsigned seen=0;
    for(int e=0;e<S;e++){
      int z=abs(g[a*S+e]);if(z<1||z>S||(seen&(1u<<(z-1))))return 3;
      seen|=1u<<(z-1);
    }
  }
  int8_t *upper,*lower;int* matrix;long long* pg;
  CU(cudaMemcpyToSymbol(glit,g.data(),g.size()));
  CU(cudaMalloc(&upper,2048*S));CU(cudaMalloc(&lower,2048*S));
  CU(cudaMalloc(&matrix,3*Rows*sizeof(int)));CU(cudaMemset(matrix,0,3*Rows*sizeof(int)));
  CU(cudaMalloc(&pg,9*Tiles*sizeof(long long)));
  words<<<2048*S/128,128>>>(upper,lower);
  frame<<<((1<<N)*S*S*N+127)/128,128>>>(upper,lower,matrix);
  // A fixed tensor cell receives at most 6 permutations for each form.
  // Thus max |entry| is below 6*(11*2+165+330*240+462+55) < 480000;
  // both the tile Gram and its row sum are within signed i64.
  partial_gram<<<dim3(Tiles,3,3),256>>>(matrix,pg);CU(cudaGetLastError());
  std::vector<long long> p(9*Tiles);
  CU(cudaMemcpy(p.data(),pg,p.size()*sizeof(long long),cudaMemcpyDeviceToHost));
  std::cout<<Rows<<'\n';
  for(int i=0;i<3;i++){for(int j=0;j<3;j++){
    long long v=0;int off=(std::min(i,j)*3+std::max(i,j))*Tiles;
    for(int k=0;k<Tiles;k++)v+=p[off+k];
    if(j)std::cout<<' ';std::cout<<v;
  }std::cout<<'\n';}
  int samples[][3] = {{8,7,1774},{10,30,964},{4,31,2245}};
  for(const auto& sample:samples) {
    int offset=(sample[0]*S+sample[1])*4960+sample[2];
    std::cout<<"sample "<<sample[0]<<' '<<sample[1]<<' '<<sample[2];
    for(int c=0;c<3;c++){
      int entry;CU(cudaMemcpy(&entry,matrix+c*Rows+offset,sizeof entry,cudaMemcpyDeviceToHost));
      std::cout<<' '<<entry;
    }
    std::cout<<'\n';
  }
  CU(cudaFree(pg));CU(cudaFree(matrix));CU(cudaFree(lower));CU(cudaFree(upper));return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 4;}
