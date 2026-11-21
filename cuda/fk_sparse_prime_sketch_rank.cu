// One-context exact row sketch and rank lower bound over F257.
// A deficient sketch is NOT a certificate of the unsketched nullity.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <vector>
#include <cuda_runtime.h>

extern "C" int fk_cartan_rank_device(uint16_t*,int,int,int,float*);
extern "C" int fk_cartan_kernel_device(uint16_t*,int,int,int,uint16_t*,float*);
extern "C" int fk_cartan_factor_device(uint16_t*,int,int,int,uint16_t*,int*,int*,int*,int*,float*);
constexpr unsigned lanes=4, block_size=256;
#ifndef FK_RANK_PRIME
#define FK_RANK_PRIME 257
#endif
constexpr unsigned P=FK_RANK_PRIME;
#if FK_RANK_PRIME > 1021
using SketchWord=unsigned long long;
#else
using SketchWord=uint32_t;
#endif
#define CUDA(expr) do { cudaError_t cuda_status=(expr); if(cuda_status!=cudaSuccess) throw std::runtime_error(#expr ": "+std::string(cudaGetErrorString(cuda_status))); } while(0)
__host__ __device__ uint32_t mix_row(uint32_t x) {
    x^=x>>16; x*=0x7feb352dU; x^=x>>15; x*=0x846ca68bU; return x^(x>>16);
}
__global__ void mix_cells(SketchWord *a,const uint64_t* coo,size_t count,unsigned m,unsigned d,uint32_t seed) {
    const size_t i=(size_t)blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=count)return;
    const uint64_t idx=coo[i]>>16;
    const unsigned r=idx%m, c=idx/m, x=coo[i]&65535;
    for(unsigned j=0;j<lanes;++j) {
        const uint32_t h=mix_row(r^mix_row(seed+j));
        const unsigned dst=h%d;
        const unsigned w=1+(mix_row(h^0x9e3779b9U)&255);
        atomicAdd(a+size_t(d)*c+dst,SketchWord((w*x)%P));
    }
}
__global__ void reduce_cells(uint16_t* a,const SketchWord* b,size_t n) {
    const size_t i=(size_t)blockDim.x*blockIdx.x+threadIdx.x;
    if(i<n)a[i]=b[i]%P;
}
unsigned parse(const char* s) {
    size_t i=0;
    unsigned long long n=std::stoull(s,&i);
    if(s[i]||!n||n>UINT32_MAX)throw std::runtime_error("invalid positive operand");
    return n;
}
int main(int argc,char** argv) try {
    using Clock=std::chrono::steady_clock;
    auto start=Clock::now();
    auto sec=[&](){return std::chrono::duration<double>(Clock::now()-start).count();};
    if(argc!=7 && argc!=8)
        throw std::runtime_error("usage: sketch source_rows n coo sketch_rows seed rank_ceiling [basis.bin]");
    unsigned m=parse(argv[1]),n=parse(argv[2]),d=parse(argv[4]),seed=parse(argv[5]),cap=parse(argv[6]);
    // At most four terms per original row and column, each reduced to [0,256].
    if((uint64_t)m*lanes*(P-1)>static_cast<SketchWord>(-1)||cap>n||cap>d||d>INT32_MAX||n>INT32_MAX)
        throw std::runtime_error("bound on accumulator, rank or dimensions");
    size_t cells=(size_t)n*d;
    size_t free_mem,total_mem;
    CUDA(cudaMemGetInfo(&free_mem,&total_mem));
    if(cells>free_mem/(2+sizeof(SketchWord)))throw std::runtime_error("insufficient sketch device memory");
    FILE* in=fopen(argv[3],"rb");
    uint64_t count;
    char magic[8];
    if(!in||fread(magic,1,8,in)!=8||memcmp(magic,"FKRCOO01",8)||
       fread(&count,8,1,in)!=1||count>(uint64_t)m*n||count>INT32_MAX)throw std::runtime_error("bad COO header");
    std::vector<uint64_t> a(count);
    if(fread(a.data(),8,count,in)!=count||fgetc(in)!=EOF||fclose(in))
        throw std::runtime_error("bad COO body");
    for(size_t i=0;i<a.size();++i) {
        uint64_t k=a[i]>>16;
        unsigned x=a[i]&65535;
        if(k>=(uint64_t)m*n||!x||x>=P||(i&&k<=(a[i-1]>>16)))
            throw std::runtime_error("invalid COO entry");
    }
    uint64_t* coo=nullptr;
    SketchWord* mix=nullptr;
    uint16_t* mat=nullptr;
    float stage;
    cudaEvent_t s,e;
    CUDA(cudaEventCreate(&s));CUDA(cudaEventCreate(&e));
    CUDA(cudaMalloc(&mat,2*cells));CUDA(cudaMalloc(&mix,sizeof(SketchWord)*cells));
    if(count) { CUDA(cudaMalloc(&coo,8*count));CUDA(cudaMemcpy(coo,a.data(),8*count,cudaMemcpyHostToDevice)); }
    auto setup=sec();
    CUDA(cudaEventRecord(s));
    CUDA(cudaMemset(mix,0,sizeof(SketchWord)*cells));
    if(count)mix_cells<<<(count+block_size-1)/block_size,block_size>>>(mix,coo,count,m,d,seed);
    reduce_cells<<<(cells+block_size-1)/block_size,block_size>>>(mat,mix,cells);
    CUDA(cudaGetLastError());CUDA(cudaEventRecord(e));CUDA(cudaEventSynchronize(e));CUDA(cudaEventElapsedTime(&stage,s,e));
    if(coo)CUDA(cudaFree(coo));
    CUDA(cudaFree(mix));
    // Optional row-for-row validation on small independent controls.
    if(const char* path=std::getenv("FK_SKETCH_EXPORT")) {
        std::vector<uint16_t> out(cells);
        CUDA(cudaMemcpy(out.data(),mat,2*cells,cudaMemcpyDeviceToHost));
        FILE* f=fopen(path,"wb");
        if(!f||fwrite(out.data(),2,cells,f)!=cells||fclose(f))throw std::runtime_error("cannot export sketch");
    }
    float ms;
    int r;
    if(const char* path=std::getenv("FK_SKETCH_FACTOR")) {
        if(argc==8)throw std::runtime_error("factor output and kernel basis output require separate runs");
        std::vector<uint16_t> lower(size_t(d)*cap),upper(cells);
        std::vector<int> piv(cap),swaps(cap),panels(cap);int len=0;
        r=fk_cartan_factor_device(mat,d,n,cap,lower.data(),piv.data(),swaps.data(),panels.data(),&len,&ms);
        if(r!=int(cap)||len<1||len>r)throw std::runtime_error("factor rank did not match exact ceiling");
        CUDA(cudaMemcpy(upper.data(),mat,2*cells,cudaMemcpyDeviceToHost));
        auto f=fopen(path,"wb");
        const uint32_t head[]={P,d,n,cap,unsigned(len)};
        if(!f||fwrite("FKRANKF1",1,8,f)!=8||fwrite(head,4,5,f)!=5||
            fwrite(piv.data(),4,r,f)!=size_t(r)||fwrite(swaps.data(),4,r,f)!=size_t(r)||
            fwrite(panels.data(),4,len,f)!=size_t(len)||fwrite(lower.data(),2,lower.size(),f)!=lower.size()||
            fwrite(upper.data(),2,upper.size(),f)!=upper.size()||fclose(f))
            throw std::runtime_error("cannot export factor packet");
    } else if(argc==8) {
        if(cap>=n || n-cap>65535)throw std::runtime_error("kernel requires supported positive nullity");
        std::vector<uint16_t> basis((size_t)n*(n-cap));
        r=fk_cartan_kernel_device(mat,d,n,cap,basis.data(),&ms);
        if(r!=int(cap))throw std::runtime_error("kernel rank did not match exact ceiling");
        FILE* out=fopen(argv[7],"wb");
        uint32_t head[]={P,n,n-cap};
        if(!out || fwrite("FKBAS001",1,8,out)!=8 || fwrite(head,4,3,out)!=3 ||
           fwrite(basis.data(),2,basis.size(),out)!=basis.size() || fclose(out))
            throw std::runtime_error("cannot export kernel");
    } else r=fk_cartan_rank_device(mat,d,n,cap,&ms);
    if(r<0)throw std::runtime_error("rank failed");
    CUDA(cudaFree(mat));CUDA(cudaEventDestroy(e));CUDA(cudaEventDestroy(s));
    printf("{\"prime\":%u,\"seed\":%u,\"lanes\":4,\"source_rows\":%u,\"columns\":%u,\"sketch_rows\":%u,"
           "\"input_nonzero\":%llu,\"rank_lower_bound\":%d,\"stop_rank\":%u,"
           "\"setup_seconds\":%.6f,\"sketch_event_seconds\":%.6f,\"rank_event_seconds\":%.6f,\"wall_seconds\":%.6f}\n",
           P,seed,m,n,d,(unsigned long long)count,r,cap,setup,stage*0.001f,ms*0.001f,sec());
    return 0;
} catch(const std::exception& e) {fprintf(stderr,"%s\n",e.what());return 2;}
