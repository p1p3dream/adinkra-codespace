// Exact batched modular rank for independent rectangular descendant blocks.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#define CU(x) do { cudaError_t e=(x); if (e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); } while(0)

struct Job { uint32_t start,rows,cols; };
static_assert(sizeof(Job)==12);
#if defined(FK_BATCH_MAX_ROWS) && defined(FK_BATCH_MAX_COLS)
constexpr int MAX_ROWS=FK_BATCH_MAX_ROWS, MAX_COLS=FK_BATCH_MAX_COLS, THREADS=256;
#elif defined(FK_TIMELIKE_MEDIUM_BLOCKS)
constexpr int MAX_ROWS=512, MAX_COLS=1024, THREADS=256;
#else
constexpr int MAX_ROWS=120, MAX_COLS=341, THREADS=256;
#endif

template<uint32_t P>
__device__ uint32_t mm(uint32_t x,uint32_t y) {
    return uint64_t(x)*y%P;
}

template<uint32_t P>
__device__ uint32_t inverse(uint32_t a) {
    uint32_t z=1;
    uint32_t p=P-2;
    while(p) {
        if(p&1)z=mm<P>(z,a);
        a=mm<P>(a,a);
        p>>=1;
    }
    return z;
}

template<uint32_t P>
__global__ void exact_rank(const int32_t* src,const Job* jobs,uint32_t* scratch,uint32_t* rank_out) {
    const Job j=jobs[blockIdx.x];
    const int rows=j.rows, cols=j.cols, tid=threadIdx.x;
    src+=j.start;
    uint32_t* A=scratch+j.start;
    __shared__ int pivot,rank;
    __shared__ uint32_t inv, factor[MAX_ROWS], top[MAX_COLS];
    for(int k=tid;k<rows*cols;k+=blockDim.x) {
        const int64_t x=src[k]%int64_t(P);
        A[k]=x<0?x+P:x;
    }
    if(tid==0)rank=0;
    __syncthreads();
    for(int col=0;col<cols && rank<rows;col++) {
        const int r=rank;
        if(tid==0) {
            pivot=r;
            while(pivot<rows && A[pivot*cols+col]==0) ++pivot;
            if(pivot<rows)inv=inverse<P>(A[pivot*cols+col]);
        }
        __syncthreads();
        const int q=pivot;
        __syncthreads();
        if(q==rows) continue; // uniform in the entire CTA

        for(int k=col+tid;k<cols;k+=blockDim.x) {
            uint32_t x=A[q*cols+k];
            uint32_t y=A[r*cols+k];
            A[q*cols+k]=y;
            A[r*cols+k]=x;
            top[k]=mm<P>(x,inv);
        }
        __syncthreads();
        // Freeze elimination factors before updating any matrix row.
        for(int l=tid;l<rows-r-1;l+=blockDim.x)factor[l]=A[(r+1+l)*cols+col];
        __syncthreads();
        const int width=cols-col-1, n=(rows-r-1)*width;
        for(int k=tid;k<n;k+=blockDim.x) {
            const int l=k/width, c=col+1+k%width;
            uint32_t& x=A[(r+1+l)*cols+c];
            const uint32_t y=mm<P>(factor[l],top[c]);
            x=x>=y?x-y:x+P-y;
        }
        if(tid==0)rank=r+1;
        __syncthreads();
    }
    if(tid==0)rank_out[blockIdx.x]=rank;
}

template<uint32_t P>
static void launch(int n,const int32_t* x,const Job* j,uint32_t* y,uint32_t* r) {
    exact_rank<P><<<n,THREADS>>>(x,j,y,r);
    CU(cudaGetLastError());
}

int main(int argc,char** argv) {
    try {
        if(argc!=2)throw std::runtime_error("usage: fk-primitive-batched-rank INPUT");
        std::ifstream f(argv[1],std::ios::binary);
        char magic[8];
        f.read(magic,8);
        if(!f || std::string(magic,8)!="FKPRMR01")throw std::runtime_error("wrong input magic");
        uint32_t n,count;
        f.read(reinterpret_cast<char*>(&n),4);
        f.read(reinterpret_cast<char*>(&count),4);
        if(!n || n>4096 || !count || count>200000000)throw std::runtime_error("wrong input dimension");
        std::vector<Job> jobs(n);
        f.read(reinterpret_cast<char*>(jobs.data()),n*sizeof(Job));
        std::vector<int32_t> data(count);
        f.read(reinterpret_cast<char*>(data.data()),count*4);
        if(!f || f.peek()!=EOF)throw std::runtime_error("wrong input length");
        uint32_t cursor=0;
        for(const auto& j:jobs) {
            if(j.start!=cursor || !j.rows || j.rows>MAX_ROWS || !j.cols || j.cols>MAX_COLS ||
               j.rows*j.cols>count-cursor)throw std::runtime_error("wrong job extent");
            cursor+=j.rows*j.cols;
        }
        if(cursor!=count)throw std::runtime_error("unclaimed input cells");
        int32_t* x;
        Job* jj;
        uint32_t *y,*r;
        CU(cudaMalloc(&x,count*4));
        CU(cudaMalloc(&jj,n*sizeof(Job)));
        CU(cudaMalloc(&y,count*4));
        CU(cudaMalloc(&r,n*4));
        CU(cudaMemcpy(x,data.data(),count*4,cudaMemcpyHostToDevice));
        CU(cudaMemcpy(jj,jobs.data(),n*sizeof(Job),cudaMemcpyHostToDevice));
        cudaEvent_t start,stop;
        CU(cudaEventCreate(&start));
        CU(cudaEventCreate(&stop));
        std::vector<uint32_t> result(n);
#ifdef FK_BATCH_SINGLE_PRIME
        constexpr uint32_t primes[]={FK_BATCH_SINGLE_PRIME};
#elif defined(FK_TIMELIKE_SPLIT_PRIMES)
        constexpr uint32_t primes[]={257,509};
#else
        constexpr uint32_t primes[]={1073741719,1073741723,1073741783};
#endif
        for(int slot=0;slot<int(sizeof(primes)/sizeof(primes[0]));slot++) {
            CU(cudaEventRecord(start));
            if(slot==0)launch<primes[0]>(n,x,jj,y,r);
#ifndef FK_BATCH_SINGLE_PRIME
            if(slot==1)launch<primes[1]>(n,x,jj,y,r);
#ifndef FK_TIMELIKE_SPLIT_PRIMES
            if(slot==2)launch<primes[2]>(n,x,jj,y,r);
#endif
#endif
            CU(cudaEventRecord(stop));
            CU(cudaEventSynchronize(stop));
            float ms=0;
            CU(cudaEventElapsedTime(&ms,start,stop));
            std::cerr<<"cuda_rank_ms "<<primes[slot]<<" "<<ms<<"\n";
            CU(cudaMemcpy(result.data(),r,n*4,cudaMemcpyDeviceToHost));
            std::cout<<primes[slot];
            for(uint32_t v:result)std::cout<<" "<<v;
            std::cout<<"\n";
        }
        CU(cudaEventDestroy(start));
        CU(cudaEventDestroy(stop));
        CU(cudaFree(x));
        CU(cudaFree(jj));
        CU(cudaFree(y));
        CU(cudaFree(r));
        return 0;
    } catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
}
