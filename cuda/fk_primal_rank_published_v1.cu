// Reuses the verified Gaussian field kernels, adding file-size support for
// authenticated leading, cubic inner-route, and joined canonical prefixes.
#define main fk_legacy_25344_rank_entry
#include "fk_p2_gaussian_rank_v1.cu"
#undef main

int main(int argc,char **argv) try {
  if(argc!=2)return 1;
  std::ifstream f(argv[1],std::ios::binary);
  uint32_t head[3];
  if(!f.read((char*)head,sizeof head))return 2;
  const uint32_t p=head[0];
  const int rows=head[1],cols=head[2];
  if(!(p==1073741783||p==1073741723||p==1073741719)||
     !(rows==25344||rows==278784||rows==304128)||cols<1||cols>77)return 3;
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
  std::cerr<<"device_milliseconds="<<ms<<"\n";
  CUDA(cudaEventDestroy(start));CUDA(cudaEventDestroy(end));
  CUDA(cudaFree(data));CUDA(cudaFree(used));CUDA(cudaFree(candidates));return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 7;}
