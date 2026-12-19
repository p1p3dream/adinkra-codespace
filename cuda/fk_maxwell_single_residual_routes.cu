// One exact modular source column, accumulated directly from immutable A3 routes.
#include <cuda_runtime.h>
#include <stdint.h>

__global__ void accumulate(const double* bank, int64_t stride, const int64_t* x,
                           const int3* route, const uint64_t* offsets, const int32_t* word,
                           const int32_t* form, const int32_t* phases, int64_t p, int64_t* out) {
    int id=blockIdx.x;
    int tid=threadIdx.x;
    int w=word[id], f=form[id];
    int64_t acc=0;
    const double* C=bank+stride*f;
    for(uint64_t j=offsets[w]+tid;j<offsets[w+1];j+=blockDim.x) {
        int3 a=route[j];
        int64_t z=(x[a.y]*phases[4+a.z])%p;
        acc+=((int64_t)C[a.x]*z)%p;
    }
    __shared__ int64_t red[256];
    red[tid]=acc;
    __syncthreads();
    for(int s=128;s>0;s/=2) {
        if(tid<s) red[tid]+=red[tid+s];
        __syncthreads();
    }
    if(tid==0) {
        int64_t v=red[0]%p, m=p/2;
        out[id]=(v>m)?v-p:((v<-m)?v+p:v);
    }
}

extern "C" int fk_maxwell_one_route_grid(const void* bank, int64_t stride, const void* x,
                                        const void* route, const void* offsets, const void* word,
                                        const void* form, const void* phases, int64_t p,
                                        int n, void* out, void* stream) {
    if(p<5 || p>=1<<21 || n<1 || stride<1) return cudaErrorInvalidValue;
    accumulate<<<n,256,0,(cudaStream_t)stream>>>((const double*)bank,stride,(const int64_t*)x,
        (const int3*)route,(const uint64_t*)offsets,(const int32_t*)word,(const int32_t*)form,
        (const int32_t*)phases,p,(int64_t*)out);
    return cudaGetLastError();
}

__global__ void accumulate_gaussian(const int64_t* real, const int64_t* imag, int64_t stride,
                           const int64_t* x, const int3* route, const uint64_t* offsets,
                           const int32_t* word, const int32_t* form, const int32_t* phases,
                           int64_t p, int64_t i, int64_t inv, int64_t* out) {
    int id=blockIdx.x, tid=threadIdx.x;
    int w=word[id], f=form[id];
    int64_t acc=0;
    const int64_t* r=real+stride*f;
    const int64_t* s=imag+stride*f;
    for(uint64_t j=offsets[w]+tid;j<offsets[w+1];j+=blockDim.x) {
        int3 a=route[j];
        int64_t z=(x[a.y]*phases[4+a.z])%p;
        int64_t c=(r[a.x]%p+i*(s[a.x]%p))%p;
        acc+=(c*z)%p;
    }
    __shared__ int64_t red[256];
    red[tid]=acc;
    __syncthreads();
    for(int s=128;s>0;s/=2) {
        if(tid<s) red[tid]+=red[tid+s];
        __syncthreads();
    }
    if(tid==0) {
        int64_t v=((red[0]%p)*inv)%p, m=p/2;
        out[id]=(v>m)?v-p:((v<-m)?v+p:v);
    }
}

extern "C" int fk_maxwell_gaussian_route_grid(const void* r, const void* s, int64_t stride,
                                    const void* x, const void* route, const void* offsets,
                                    const void* word, const void* form, const void* phases,
                                    int64_t p, int64_t i, int64_t inv, int n, void* out, void* stream) {
    if(p<5 || p>=1<<21 || i<1 || i>=p || inv<1 || inv>=p || n<1 || stride<1)
        return cudaErrorInvalidValue;
    accumulate_gaussian<<<n,256,0,(cudaStream_t)stream>>>((const int64_t*)r,(const int64_t*)s,stride,
        (const int64_t*)x,(const int3*)route,(const uint64_t*)offsets,(const int32_t*)word,
        (const int32_t*)form,(const int32_t*)phases,p,i,inv,(int64_t*)out);
    return cudaGetLastError();
}
