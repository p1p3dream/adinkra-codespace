// Direct row elimination over F_p(i), p=3 mod 4. Compatible with the leading,
// complete cubic, and stacked hook sketches. No rank proxy.
#include <cuda_runtime.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

#define CUDA(call) do{auto e=(call);if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}while(0)
struct G{uint32_t r,i;};
__device__ bool nz(G a){return a.r||a.i;}
__device__ uint32_t diff(uint32_t a,uint32_t b,uint32_t p){return a>=b?a-b:a+p-b;}
__device__ G mul(G a,G b,uint32_t p) {
  return {diff(uint64_t(a.r)*b.r%p,uint64_t(a.i)*b.i%p,p),
          uint32_t((uint64_t(a.r)*b.i+uint64_t(a.i)*b.r)%p)};
}
__device__ G inverse(G a,uint32_t p){
  uint64_t norm=(uint64_t(a.r)*a.r+uint64_t(a.i)*a.i)%p,y=1;
  for(uint32_t n=p-2;n;n>>=1){if(n&1)y=y*norm%p;norm=norm*norm%p;}
  return {uint32_t(a.r*y%p),uint32_t(uint64_t(a.i?p-a.i:0)*y%p)};
}
__global__ void find(const G* m,const uint8_t* used,int rows,int cols,int c,int* pivot) {
  int a=blockIdx.x*blockDim.x+threadIdx.x;
  if(a<rows&&!used[a]&&nz(m[a*cols+c]))atomicMin(pivot+c,a);
}
__global__ void normalize(G* m,uint8_t* used,int rows,int cols,int c,const int* piv,uint32_t p) {
  int row=piv[c];
  if(row>=rows)return;
  __shared__ G inv;
  if(!threadIdx.x){inv=inverse(m[row*cols+c],p);used[row]=1;}
  __syncthreads();
  const int j=c+threadIdx.x;
  if(j<cols)m[row*cols+j]=mul(m[row*cols+j],inv,p);
}
__global__ void reduce(G* m,const uint8_t* used,int rows,int cols,int c,const int* piv,uint32_t p){
  const int r=blockIdx.x*(blockDim.x/32)+(threadIdx.x/32),lane=threadIdx.x%32,row=piv[c];
  if(r>=rows||row>=rows||used[r])return;
  G coeff=lane?G{0,0}:m[r*cols+c];
  coeff.r=__shfl_sync(0xffffffff,coeff.r,0);coeff.i=__shfl_sync(0xffffffff,coeff.i,0);
  if(!nz(coeff))return;
  for(int j=c+lane;j<cols;j+=32){
    G v=m[r*cols+j],w=mul(coeff,m[row*cols+j],p);
    m[r*cols+j]={diff(v.r,w.r,p),diff(v.i,w.i,p)};
  }
}
int main(int argc,char** argv) try{
  if(argc<2||argc>3)return 1;
  std::ifstream f(argv[1],std::ios::binary);
  uint32_t head[3];
  if(!f.read((char*)head,sizeof head))return 2;
  const uint32_t p=head[0];
  const int rows=head[1],cols=head[2];
  if(!(p==1073741783||p==1073741723||p==1073741719)||
     (rows!=25344&&rows!=109824&&rows!=135168)||cols<1||cols>77)return 3;
  std::vector<uint32_t> ord(cols);
  if(!f.read((char*)ord.data(),cols*4))return 4;
  for(int i=0;i<cols;i++)if(ord[i]>=77||(i&&ord[i-1]>=ord[i]))return 4;
  std::vector<G> payload(size_t(rows)*cols);
  if(!f.read((char*)payload.data(),payload.size()*sizeof(G))||f.peek()!=EOF)return 5;
  for(G v:payload)if(v.r>=p||v.i>=p)return 6;
  G* data;uint8_t* used;int* candidates;
  CUDA(cudaMalloc(&data,payload.size()*sizeof(G)));
  CUDA(cudaMalloc(&used,rows));CUDA(cudaMemset(used,0,rows));
  CUDA(cudaMalloc(&candidates,cols*sizeof(int)));
  std::vector<int> piv(cols,rows);
  CUDA(cudaMemcpy(data,payload.data(),payload.size()*sizeof(G),cudaMemcpyHostToDevice));
  CUDA(cudaMemcpy(candidates,piv.data(),cols*sizeof(int),cudaMemcpyHostToDevice));
  cudaEvent_t start,end;CUDA(cudaEventCreate(&start));CUDA(cudaEventCreate(&end));
  CUDA(cudaEventRecord(start));
  for(int c=0;c<cols;c++){
    find<<<(rows+255)/256,256>>>(data,used,rows,cols,c,candidates);
    normalize<<<1,128>>>(data,used,rows,cols,c,candidates,p);
    reduce<<<(rows+7)/8,256>>>(data,used,rows,cols,c,candidates,p);
  }
  CUDA(cudaEventRecord(end));CUDA(cudaGetLastError());
  CUDA(cudaMemcpy(piv.data(),candidates,cols*sizeof(int),cudaMemcpyDeviceToHost));
  float ms;CUDA(cudaEventElapsedTime(&ms,start,end));
  int rank=0;for(int x:piv)rank+=x<rows;
  std::cout<<p<<" "<<rows<<" "<<cols<<" "<<rank<<"\n";
  for(int i=0;i<cols;i++)if(piv[i]<rows)std::cout<<ord[i]<<" "<<piv[i]<<"\n";
  if(argc==3){
    std::ofstream minor(argv[2],std::ios::binary);
    const uint32_t minor_head[2]={p,uint32_t(rank)};
    minor.write(reinterpret_cast<const char*>(minor_head),sizeof(minor_head));
    for(int i=0;i<cols;i++)if(piv[i]<rows){
      const uint32_t coordinates[2]={ord[i],uint32_t(piv[i])};
      minor.write(reinterpret_cast<const char*>(coordinates),sizeof(coordinates));
    }
    for(int i=0;i<cols;i++)if(piv[i]<rows)
      for(int j=0;j<cols;j++)if(piv[j]<rows){
        const G value=payload[size_t(piv[i])*cols+j];
        minor.write(reinterpret_cast<const char*>(&value),sizeof(value));
      }
    if(!minor)return 8;
  }
  std::cerr<<"device_milliseconds="<<ms<<"\n";
  CUDA(cudaEventDestroy(start));CUDA(cudaEventDestroy(end));
  CUDA(cudaFree(data));CUDA(cudaFree(used));CUDA(cudaFree(candidates));return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 7;}
