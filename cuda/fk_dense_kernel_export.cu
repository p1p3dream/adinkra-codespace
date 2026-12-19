// Exact GPU kernel export for the literal dense coefficient or augmented packet.
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

#ifndef FK_RANK_PRIME
#define FK_RANK_PRIME 257
#endif
constexpr int P=FK_RANK_PRIME;
extern "C" int fk_cartan_kernel_device(uint16_t*,int,int,int,uint16_t*,float*);
#define CUDA(x) do { auto s=(x); if(s!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(s)); } while(0)
int main(int argc,char** argv)try {
    if(argc!=6)throw std::runtime_error("usage: dense-kernel rows columns rank input.u16c output.bin");
    int m=std::stoi(argv[1]),n=std::stoi(argv[2]),r=std::stoi(argv[3]),k=n-r;
    if(m<1||n<2||r<1||r>m||k<1||k>65535)throw std::runtime_error("invalid dimensions");
    auto start=std::chrono::steady_clock::now();auto sec=[&](){
        return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    uint64_t sz=(uint64_t)m*n;std::vector<uint16_t> a(sz),z((uint64_t)n*k);
    FILE* f=fopen(argv[4],"rb");
    if(!f||fread(a.data(),2,sz,f)!=sz||fgetc(f)!=EOF||fclose(f)||
       *std::max_element(a.begin(),a.end())>=P)throw std::runtime_error("bad dense input");
    uint16_t* dev;CUDA(cudaMalloc(&dev,2*sz));CUDA(cudaMemcpy(dev,a.data(),2*sz,cudaMemcpyHostToDevice));
    float ms;int rank=fk_cartan_kernel_device(dev,m,n,r,z.data(),&ms);CUDA(cudaFree(dev));
    if(rank!=r)throw std::runtime_error("rank did not reach requested exact ceiling");
    FILE* o=fopen(argv[5],"wb");uint32_t h[]={P,(unsigned)n,(unsigned)k};
    if(!o||fwrite("FKBAS001",1,8,o)!=8||fwrite(h,4,3,o)!=3||
       fwrite(z.data(),2,z.size(),o)!=z.size()||fclose(o))throw std::runtime_error("kernel export failed");
    printf("{\"rows\":%d,\"columns\":%d,\"prime\":%d,\"rank\":%d,\"basis_columns\":%d,"
           "\"device_seconds\":%.6f,\"wall_seconds\":%.6f}\n",m,n,P,r,k,ms/1000,sec());
    return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 2;}
