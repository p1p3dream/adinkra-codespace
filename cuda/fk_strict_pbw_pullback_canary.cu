#include "fk_strict_pbw_pullback.cuh"

namespace {
struct Input { uint32_t word; int32_t a,b,c; };
static_assert(sizeof(Input)==16);
constexpr int width=1+2*strict_pbw::max_terms;

__global__ void check(int n,int p,const Input* in,const int* matrix,uint32_t* out) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    Input u=in[i];
    auto q=strict_pbw::pull(u.word,u.a,u.b,u.c,matrix,matrix+32,p);
    out+=i*width;
    out[0]=q.n;
    for (int j=0;j<q.n;++j) {
        out[1+2*j]=q.word[j];
        out[2+2*j]=q.val[j];
    }
}
}

extern "C" int fk_strict_pull_canary(int n,int p,const Input* in,const int* matrix,
                                     uint32_t* out) {
    Input* din=nullptr;
    int* dm=nullptr;
    uint32_t* dout=nullptr;
    auto run=[&]()->cudaError_t {
        cudaError_t e;
        if ((e=cudaMalloc(&din,n*sizeof(Input)))!=cudaSuccess) return e;
        if ((e=cudaMalloc(&dm,64*sizeof(int)))!=cudaSuccess) return e;
        if ((e=cudaMalloc(&dout,n*width*sizeof(uint32_t)))!=cudaSuccess) return e;
        if ((e=cudaMemcpy(din,in,n*sizeof(Input),cudaMemcpyHostToDevice))!=cudaSuccess) return e;
        if ((e=cudaMemcpy(dm,matrix,64*sizeof(int),cudaMemcpyHostToDevice))!=cudaSuccess) return e;
        if ((e=cudaMemset(dout,0,n*width*sizeof(uint32_t)))!=cudaSuccess) return e;
        check<<<(n+127)/128,128>>>(n,p,din,dm,dout);
        if ((e=cudaGetLastError())!=cudaSuccess) return e;
        return cudaMemcpy(out,dout,n*width*sizeof(uint32_t),cudaMemcpyDeviceToHost);
    };
    auto e=run();
    if (din) cudaFree(din);
    if (dm) cudaFree(dm);
    if (dout) cudaFree(dout);
    return int(e);
}
