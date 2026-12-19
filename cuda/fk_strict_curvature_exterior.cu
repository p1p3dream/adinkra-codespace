// Exact CUDA carrier change for the literal cubic and linear A3 banks.
// The C ABI retains all buffers and both basis changes across Cartesian forms.
#include <cublas_v2.h>
#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <vector>
#include "fk_strict_pbw_pullback.cuh"

namespace {
constexpr int F = 320, S = 32, C = 4960, L = C + S, A = S*S*S, V = 352;
struct Coord { uint32_t h, raw; };
struct Request { uint32_t row, word, factor; };
struct Cell { uint32_t raw, residue; };
struct Projection {
    const uint16_t* bank;
    int first, last, width, output;
};
static_assert(sizeof(Coord)==8 && sizeof(Request)==12 && sizeof(Cell)==8);

void ck(cudaError_t e) {
    if (e != cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));
}
void ck(cublasStatus_t e) {
    if (e != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("cuBLAS failure");
}
template<class T> void alloc(T*& ptr, size_t n) { ck(cudaMalloc(&ptr, n*sizeof(T))); }

struct Work {
    cudaStream_t stream{};
    cudaEvent_t begin{}, end{};
    cublasHandle_t blas{};
    float *h{}, *s{}, *input{}, *carrier{}, *a{}, *b{};
    uint16_t *out{};
    int32_t *index{}, *linear_index{};
    int32_t *plan{}, *gamma{}, *typed{}, *bracket{}, *momentum{}, *raw{}, *scalar{};
    uint16_t* scalar_out{};
    uint32_t *words{}, *offsets{}, *active_count{};
    Coord* coords{};
    Request* requests{};
    int32_t *half{}, *partner{}, *ops{};
    unsigned long long* pulled{};
    Cell* active{};
    cudaEvent_t pull_end{};
    int nwords{}, ncols{}, nrows{}, nrequests{};
    uint64_t frame_grades{}, scale_grades{};
    int projection_width{};
    Projection* projection{};
    std::vector<Projection> host_projection;
    unsigned long long* project_sums{};
    uint16_t* projected{};
    uint16_t* rank_scratch{};
    int* device_rank{};
    int scale{};
    int p{};

    ~Work() {
        for (auto* q : {h,s,input,carrier,a,b}) if (q) cudaFree(q);
        if (out) cudaFree(out);
        if (index) cudaFree(index);
        if (linear_index) cudaFree(linear_index);
        for (auto* q : {plan,gamma,typed,bracket,momentum,raw,scalar}) if (q) cudaFree(q);
        if (scalar_out) cudaFree(scalar_out);
        for (auto* q : {words,offsets,active_count}) if (q) cudaFree(q);
        for (auto* q : {half,partner,ops}) if (q) cudaFree(q);
        if (coords) cudaFree(coords);
        if (requests) cudaFree(requests);
        if (pulled) cudaFree(pulled);
        if (active) cudaFree(active);
        for (const auto& d : host_projection) if (d.bank) cudaFree(const_cast<uint16_t*>(d.bank));
        if (projection) cudaFree(projection);
        if (project_sums) cudaFree(project_sums);
        if (projected) cudaFree(projected);
        if (rank_scratch) cudaFree(rank_scratch);
        if (device_rank) cudaFree(device_rank);
        if (pull_end) cudaEventDestroy(pull_end);
        if (begin) cudaEventDestroy(begin);
        if (end) cudaEventDestroy(end);
        if (blas) cublasDestroy(blas);
        if (stream) cudaStreamDestroy(stream);
    }

    template<class T> void put(T* dst, const T* src, size_t n) {
        ck(cudaMemcpyAsync(dst, src, n*sizeof(T), cudaMemcpyHostToDevice, stream));
    }

    void init(int p0, const float* ht, const float* sd, const int32_t* ex, const int32_t* tri) {
        p = p0;
        ck(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
        ck(cudaEventCreate(&begin));
        ck(cudaEventCreate(&end));
        ck(cublasCreate(&blas));
        ck(cublasSetStream(blas, stream));
        ck(cublasSetMathMode(blas, CUBLAS_PEDANTIC_MATH));
        alloc(h, F*F); alloc(s, S*S); alloc(input, F*L); alloc(carrier, F*L);
        alloc(a, F*A); alloc(b, F*A); alloc(out, F*L);
        alloc(index, A); alloc(linear_index, C);
        put(h, ht, F*F); put(s, sd, S*S);
        put(index, ex, A); put(linear_index, tri, C);
        ck(cudaStreamSynchronize(stream));
    }

    // Row-major left times (right or right-transposed). cuBLAS sees the
    // transpose of the result, so the operand order is reversed.
    void mul(const float* left, const float* right, float* y,
             int m, int k, int n, bool right_transposed, int ld_left) {
        constexpr float one=1, zero=0;
        ck(cublasSgemm(blas, right_transposed?CUBLAS_OP_T:CUBLAS_OP_N,
                       CUBLAS_OP_N, n, m, k, &one, right,
                       right_transposed?k:n, left, ld_left, &zero, y, n));
    }
};

__device__ int residue(float x, int p) { return static_cast<int>(x)%p; }

__global__ void expand(const float* c, const int32_t* index, float* dst, int p) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=F*A) return;
    int r=index[i%A], f=i/A;
    int v=r?residue(c[f*L+abs(r)-1],p):0;
    dst[i]=(r<0 && v)?p-v:v;
}

// Tiled transpose of [a,b*S+c] -> [b*S+c,a]. After three such rotations
// the original order is restored. Reduce before the next 32-term fold.
__global__ void rotate(const float* in, float* out, int p) {
    __shared__ int tile[32][33];
    int b = blockIdx.x*32 + threadIdx.x;
    int a = threadIdx.y;
    int f = blockIdx.y*A;
    for (int i=0;i<32;i+=8)
        tile[a+i][threadIdx.x]=residue(in[f+(a+i)*1024+b],p);
    __syncthreads();
    for (int i=0;i<32;i+=8)
        out[f+(blockIdx.x*32+a+i)*32+threadIdx.x]=tile[threadIdx.x][a+i];
}

__global__ void linear_reduce(const float* c, float* y, int p) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<F*S) y[i]=residue(c[(i/S)*L+C+i%S],p);
}
__global__ void collect(const float* cube, const float* line, const int32_t* tri,
                        uint16_t* y, int p) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=F*L) return;
    int j=i%L, f=i/L;
    y[i]=j<C?static_cast<uint16_t>(cube[f*A+tri[j]]):
             static_cast<uint16_t>(residue(line[f*S+j-C],p));
}

// Formal records already use signed literal Clifford coefficients. Each
// block owns a record; the 32 x 32 charge pairs need no expansion or upload.
__global__ void emit(const int32_t* plan, const int32_t* gamma, const int32_t* b,
                     const int32_t* mom, const int32_t* alternating, int scale,
                     int32_t* raw, int32_t* scalar) {
    const int32_t* r=plan+6*blockIdx.x;
    const int kind=r[0], k=r[1], l=r[2], v=r[3], axis=r[4], mul=r[5];
    if (kind==2) {
        const int s=threadIdx.x;
        if (s<S) {
            const int x=gamma[k*S+s];
            atomicAdd(&scalar[(abs(x)-1)*S+s],(x>0?mul:-mul)*scale);
        }
        return;
    }
    if (kind==1) {
        const int s=threadIdx.x;
        if (s<S) {
            const int x=gamma[l*S+s];
            atomicAdd(&raw[(v*S+s)*L+C+abs(x)-1],(x>0?mul:-mul)*mom[axis]);
        }
        return;
    }
    for (int n=threadIdx.x;n<S*S;n+=blockDim.x) {
        const int s=n/S,e=n%S;
        const int a0=gamma[k*S+e],f0=gamma[l*S+s];
        const int a=abs(a0)-1,f=abs(f0)-1;
        const int c=(a0>0)==(f0>0)?mul:-mul;
        int32_t* line=raw+(v*S+s)*L;
        const int wedge=alternating[(a*S+e)*S+f];
        if (wedge) atomicAdd(&line[abs(wedge)-1],wedge>0?c:-c);
        if (const int z=b[a*S+e]) atomicAdd(&line[C+f], c*z);
        if (const int z=b[a*S+f]) atomicAdd(&line[C+e],-c*z);
        if (const int z=b[e*S+f]) atomicAdd(&line[C+a], c*z);
    }
}

__device__ int norm(int x,int p) {
    x%=p;
    return x<0?x+p:x;
}
__global__ void raw_to_typed(const int32_t* raw,const int32_t* scalar,const int32_t* typed,
                              float* bank,uint16_t* z,int p) {
    const int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j<F*L) {
        const int r=j/L, col=j%L;
        const int a=typed[2*r],b=typed[2*r+1];
        int x=raw[(abs(a)-1)*L+col],y=raw[(abs(b)-1)*L+col];
        bank[j]=norm((a>0?x:-x)+(b>0?y:-y),p);
    }
    if (j<S*S) z[j]=norm(scalar[j],p);
}

void transform(Work& q, uint16_t* out) {
    q.mul(q.h,q.input,q.carrier,F,F,L,false,F);
    expand<<<(F*A+255)/256,256,0,q.stream>>>(q.carrier,q.index,q.a,q.p);
    for (int i=0;i<3;++i) {
        q.mul(q.a,q.s,q.b,F*S*S,S,S,true,S);
        rotate<<<dim3(32,F),dim3(32,8),0,q.stream>>>(q.b,q.a,q.p);
    }
    // a contains the cubic result. Reuse b and input for compact linear
    // storage rather than allocating another full bank.
    linear_reduce<<<(F*S+255)/256,256,0,q.stream>>>(q.carrier,q.b,q.p);
    q.mul(q.b,q.s,q.input,F,S,S,true,S);
    collect<<<(F*L+255)/256,256,0,q.stream>>>(q.a,q.input,q.linear_index,q.out,q.p);
    ck(cudaGetLastError());
    ck(cudaEventRecord(q.end,q.stream));
    if (out) ck(cudaMemcpyAsync(out,q.out,F*L*sizeof(uint16_t),cudaMemcpyDeviceToHost,q.stream));
}

void form_bank(Work& q, int first, int count, uint16_t* host) {
    ck(cudaEventRecord(q.begin,q.stream));
    ck(cudaMemsetAsync(q.raw,0,V*L*sizeof(int32_t),q.stream));
    ck(cudaMemsetAsync(q.scalar,0,S*S*sizeof(int32_t),q.stream));
    emit<<<count,256,0,q.stream>>>(q.plan+6*first,q.gamma,q.bracket,q.momentum,q.index,q.scale,
                                    q.raw,q.scalar);
    raw_to_typed<<<(F*L+255)/256,256,0,q.stream>>>(q.raw,q.scalar,q.typed,q.input,q.scalar_out,q.p);
    transform(q,host);
}

__global__ void scalar_float(const uint16_t* src,float* dst) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<S*S) dst[i]=src[i];
}
__global__ void scalar_reduce(const float* src,float* dst,int p) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<S*S) dst[i]=residue(src[i],p);
}

__device__ int locate(uint32_t w,const uint32_t* keys,int hi) {
    // Callers supply a nonempty sorted table. Do not read the endpoint.
    const int n=hi;
    int lo=0;
    while (lo<hi) {
        int m=lo+(hi-lo)/2;
        if (keys[m]<w) lo=m+1;
        else hi=m;
    }
    return lo<n && keys[lo]==w?lo:-1;
}

__device__ void scatter(const strict_pbw::Paths& paths,const Request& req,
                         const uint16_t* bank,int op,int value,int p,int nwords,int ncols,
                         const uint32_t* words,const uint32_t* offsets,const Coord* coords,
                         uint64_t grades,unsigned long long* dst) {
    for (int i=0;i<paths.n;++i) {
        const uint32_t w=paths.word[i];
        if (!paths.val[i] || !(grades&(1ull<<__popc(w)))) continue;
        int j=locate(w,words,nwords);
        if (j<0) continue;
        const uint32_t z=(paths.val[i]*req.factor)%p;
        for (uint32_t k=offsets[j];k<offsets[j+1];++k) {
            const Coord x=coords[k];
            if ((op<0)!=(x.h==F)) continue;
            int product=(op<0?value:bank[x.h*L+op])*z%p;
            if (product) atomicAdd(dst+size_t(req.row)*ncols+x.raw,
                                   static_cast<unsigned long long>(product));
        }
    }
}

__global__ void pull_frame(const Request* requests,const int32_t* ops,
                            const int* partner,const int* half,int p,int nwords,int ncols,
                            const uint32_t* words,const uint32_t* offsets,const Coord* coords,
                            uint64_t grades,const uint16_t* bank,unsigned long long* dst) {
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if (k>=L) return;
    const Request req=requests[blockIdx.y];
    auto a=strict_pbw::pull(req.word,ops[3*k],ops[3*k+1],ops[3*k+2],partner,half,p);
    scatter(a,req,bank,k,0,p,nwords,ncols,words,offsets,coords,grades,dst);
}

__global__ void pull_scale(const Request* requests,const int* partner,const int* half,
                            int p,int nwords,int ncols,const uint32_t* words,const uint32_t* offsets,
                            const Coord* coords,uint64_t grades,const float* scalar,
                            unsigned long long* dst) {
    const Request req=requests[blockIdx.y];
    int n=blockIdx.x*blockDim.x+threadIdx.x;
    if (n>S*S) return;
    strict_pbw::Paths paths;
    int v;
    if (n==S*S) {
        // Constant from expanding an ordered quadratic in Weyl monomials.
        v=0;
        for (int a=0;a<S;++a)
            if (half[a]) v+=residue(scalar[a*S+partner[a]],p)*half[a];
        v%=p;
        paths.add(req.word,1,p);
    } else {
        const int a=n/S,b=n%S;
        if (a>=b) return;
        v=norm(residue(scalar[n],p)-residue(scalar[b*S+a],p),p);
        if (!v) return;
        strict_pbw::Paths first;
        strict_pbw::transpose_left(first,req.word,1,a,partner,half,p);
        for (int i=0;i<first.n;++i)
            strict_pbw::transpose_left(paths,first.word[i],first.val[i],b,partner,half,p);
        paths.add(req.word,-strict_pbw::bracket(partner,half,a,b),p);
    }
    if (v)
        scatter(paths,req,nullptr,-1,v,p,nwords,ncols,words,offsets,coords,grades,dst);
}

__global__ void compact_row(const unsigned long long* row,int n,int p,
                            Cell* active,uint32_t* count) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    const uint32_t a=row[i]%p;
    if (a) active[atomicAdd(count,1u)]={uint32_t(i),a};
}

__global__ void project_row(const Cell* active,const uint32_t* count,const Projection* bands,
                            int nbands,unsigned long long* sums) {
    const uint32_t n=*count;
    for (uint32_t j=blockIdx.x;j<n;j+=gridDim.x) {
        const Cell x=active[j];
        int b=0;
        while (b+1<nbands && x.raw>=uint32_t(bands[b].last)) ++b;
        const Projection v=bands[b];
        if (!v.width) continue;
        const uint16_t* q=v.bank+size_t(x.raw-v.first)*v.width;
        for (int k=threadIdx.x;k<v.width;k+=blockDim.x) {
            const unsigned long long y=uint32_t(q[k])*x.residue;
            if (y) atomicAdd(sums+v.output+k,y);
        }
    }
}
__global__ void project_reduce(const unsigned long long* sums,uint16_t* out,int n,int p) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<n) out[i]=sums[i]%p;
}

template<int P>
__device__ int field_inverse(int a) {
    int out=1;
    for (int j=P-2;j;j>>=1) {
        if (j&1) out=out*a%P;
        a=a*a%P;
    }
    return out;
}

template<int P>
__global__ void projected_rank(uint16_t* A,int rows,int cols,int* out) {
    extern __shared__ uint16_t shared[];
    uint16_t* top=shared;
    uint16_t* factors=top+cols;
    __shared__ int rank,pivot,inverse;
    const int t=threadIdx.x;
    if (!t) rank=0;
    __syncthreads();
    for (int c=0;c<cols;++c) {
        const int r=rank;
        if (r==rows) break;
        if (!t) {
            int j=r;
            while (j<rows && !A[j*cols+c]) ++j;
            pivot=j;
            if (j<rows) inverse=field_inverse<P>(A[j*cols+c]);
        }
        __syncthreads();
        const int j=pivot;
        if (j<rows) {
            for (int k=c+t;k<cols;k+=blockDim.x) {
                int a=A[j*cols+k], b=A[r*cols+k];
                A[j*cols+k]=b;
                A[r*cols+k]=a;
                top[k]=a*inverse%P;
            }
            __syncthreads();
            const int width=cols-c-1, height=rows-r-1;
            for (int i=t;i<height;i+=blockDim.x) factors[i]=A[(r+1+i)*cols+c];
            __syncthreads();
            for (int i=t;i<width*height;i+=blockDim.x) {
                const int l=i/width,k=c+1+i%width;
                uint16_t& a=A[(r+1+l)*cols+k];
                const int d=factors[l]*top[k]%P;
                a=a>=d?a-d:a+P-d;
            }
            if (!t) rank=r+1;
        }
        // Uniform even on zero columns. No thread starts the next pivot
        // while any thread is still consuming the previous shared state.
        __syncthreads();
    }
    if (!t) *out=rank;
}

template<class Fn> int report(Fn act) {
    try { act(); return 0; }
    catch (const std::exception& e) {
        std::fprintf(stderr,"strict curvature CUDA: %s\n",e.what());
        return 1;
    }
}
}

extern "C" int fk_strict_create(void** out, int p, const float* ht, const float* sd,
                                const int32_t* ex, const int32_t* tri) {
    return report([&]{
        auto q=std::make_unique<Work>();
        q->init(p,ht,sd,ex,tri);
        *out=q.release();
    });
}

extern "C" int fk_strict_apply(void* ptr, const float* bank, uint16_t* out, float* ms) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        q.put(q.input,bank,F*L);
        ck(cudaEventRecord(q.begin,q.stream));
        transform(q,out);
        ck(cudaStreamSynchronize(q.stream));
        ck(cudaEventElapsedTime(ms,q.begin,q.end));
    });
}

extern "C" int fk_strict_load_plan(void* ptr, int n, int nmask, int scale,
                                   const int32_t* plan,const int32_t* gam,const int32_t* typed,
                                   const int32_t* bracket,const int32_t* momentum) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        if (q.plan) throw std::runtime_error("formal plan already resident");
        q.scale=scale;
        alloc(q.plan,6*n); alloc(q.gamma,S*nmask); alloc(q.typed,2*F);
        alloc(q.bracket,S*S); alloc(q.momentum,11); alloc(q.raw,V*L);
        alloc(q.scalar,S*S); alloc(q.scalar_out,S*S);
        q.put(q.plan,plan,6*n); q.put(q.gamma,gam,S*nmask); q.put(q.typed,typed,2*F);
        q.put(q.bracket,bracket,S*S); q.put(q.momentum,momentum,11);
        ck(cudaStreamSynchronize(q.stream));
    });
}

extern "C" int fk_strict_form(void* ptr, int first, int count,
                              uint16_t* out, uint16_t* scalar, float* ms) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        form_bank(q,first,count,out);
        ck(cudaMemcpyAsync(scalar,q.scalar_out,S*S*sizeof(uint16_t),cudaMemcpyDeviceToHost,q.stream));
        ck(cudaStreamSynchronize(q.stream));
        ck(cudaEventElapsedTime(ms,q.begin,q.end));
    });
}

extern "C" int fk_strict_load_pullback(void* ptr,int nrows,int ncols,int nwords,int nrequests,
                                       uint64_t frame,uint64_t scale,const uint32_t* words,
                                       const uint32_t* offsets,const Coord* coords,const Request* requests,
                                       const int32_t* partners,const int32_t* half,const int32_t* ops) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        if (!q.plan || q.p>509 || q.pulled || nrows<=0 || ncols<=0 || nwords<=0 || nrequests<=0)
            throw std::runtime_error("invalid pullback plan");
        const size_t n=size_t(nrows)*ncols;
        if (n*sizeof(unsigned long long)>(4ull<<30))
            throw std::runtime_error("pullback workspace exceeds 4 GiB");
        // Even if all requests hit one cell, its accumulator cannot wrap:
        // an operator hits one carrier coordinate at most once per request.
        if (uint64_t(nrequests)*(L+S*S+1)*(q.p-1)>=(1ull<<63))
            throw std::runtime_error("pullback accumulator bound");
        q.nrows=nrows; q.ncols=ncols; q.nwords=nwords; q.nrequests=nrequests;
        q.frame_grades=frame; q.scale_grades=scale;
        alloc(q.words,nwords); alloc(q.offsets,nwords+1); alloc(q.coords,ncols);
        alloc(q.requests,nrequests); alloc(q.partner,S); alloc(q.half,S); alloc(q.ops,L*3);
        alloc(q.pulled,n); alloc(q.active,ncols); alloc(q.active_count,1);
        q.put(q.words,words,nwords); q.put(q.offsets,offsets,nwords+1);
        q.put(q.coords,coords,ncols); q.put(q.requests,requests,nrequests);
        q.put(q.partner,partners,S); q.put(q.half,half,S); q.put(q.ops,ops,L*3);
        ck(cudaMemsetAsync(q.pulled,0,n*sizeof(unsigned long long),q.stream));
        ck(cudaEventCreate(&q.pull_end));
        ck(cudaStreamSynchronize(q.stream));
    });
}

extern "C" int fk_strict_form_pullback(void* ptr,int first,int count,int req_first,int req_count,
                                       uint16_t* controls,uint16_t* scalar,float* bank_ms,float* pull_ms) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        if (!q.pulled || req_first<0 || req_count<=0 || req_count>65535 ||
            req_first>q.nrequests-req_count)
            throw std::runtime_error("invalid form request slice");
        form_bank(q,first,count,controls);
        if (scalar)
            ck(cudaMemcpyAsync(scalar,q.scalar_out,S*S*sizeof(uint16_t),cudaMemcpyDeviceToHost,q.stream));
        const Request* req=q.requests+req_first;
        if (q.frame_grades)
            pull_frame<<<dim3((L+127)/128,req_count),128,0,q.stream>>>(req,q.ops,q.partner,q.half,
              q.p,q.nwords,q.ncols,q.words,q.offsets,q.coords,q.frame_grades,q.out,q.pulled);
        if (q.scale_grades) {
            scalar_float<<<4,256,0,q.stream>>>(q.scalar_out,q.input);
            q.mul(q.s,q.input,q.b,S,S,S,false,S);
            scalar_reduce<<<4,256,0,q.stream>>>(q.b,q.input,q.p);
            q.mul(q.input,q.s,q.a,S,S,S,true,S);
            pull_scale<<<dim3((S*S+128)/128,req_count),128,0,q.stream>>>(req,q.partner,q.half,
              q.p,q.nwords,q.ncols,q.words,q.offsets,q.coords,q.scale_grades,q.a,q.pulled);
        }
        ck(cudaGetLastError());
        ck(cudaEventRecord(q.pull_end,q.stream));
        ck(cudaStreamSynchronize(q.stream));
        ck(cudaEventElapsedTime(bank_ms,q.begin,q.end));
        ck(cudaEventElapsedTime(pull_ms,q.end,q.pull_end));
    });
}

extern "C" int fk_strict_pulled_row(void* ptr,int row,Cell* host,uint32_t* count) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        if (!q.pulled || row<0 || row>=q.nrows) throw std::runtime_error("invalid pullback row");
        ck(cudaMemsetAsync(q.active_count,0,sizeof(uint32_t),q.stream));
        compact_row<<<(q.ncols+255)/256,256,0,q.stream>>>(q.pulled+size_t(row)*q.ncols,
          q.ncols,q.p,q.active,q.active_count);
        ck(cudaGetLastError());
        ck(cudaMemcpyAsync(count,q.active_count,sizeof(uint32_t),cudaMemcpyDeviceToHost,q.stream));
        ck(cudaStreamSynchronize(q.stream));
        if (*count>uint32_t(q.ncols)) throw std::runtime_error("compaction bound violated");
        if (*count) {
            ck(cudaMemcpyAsync(host,q.active,*count*sizeof(Cell),cudaMemcpyDeviceToHost,q.stream));
            ck(cudaStreamSynchronize(q.stream));
        }
    });
}

extern "C" int fk_strict_start_projection(void* ptr,int out_width) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        if (!q.pulled || q.projection_width || out_width<=0 || out_width>8192 || q.nrows>512)
            throw std::runtime_error("invalid projection dimensions");
        q.projection_width=out_width;
        alloc(q.project_sums,out_width);
        alloc(q.projected,size_t(q.nrows)*out_width);
        alloc(q.rank_scratch,size_t(q.nrows)*out_width);
        alloc(q.device_rank,1);
    });
}

extern "C" int fk_strict_projection_band(void* ptr,int first,int last,int width,int output,
                                         const uint16_t* input) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        if (!q.projection_width || q.projection || width<0 || last<=first || last>q.ncols ||
            output<0 || width>q.projection_width-output ||
            (q.host_projection.empty() ? (first!=0 || output!=0) :
            (first!=q.host_projection.back().last ||
             output!=q.host_projection.back().output+q.host_projection.back().width)))
            throw std::runtime_error("projection band does not partition the rows");
        uint16_t* bank=nullptr;
        if (width) alloc(bank,size_t(last-first)*width);
        q.host_projection.push_back({bank,first,last,width,output});
        if (width) q.put(bank,input,size_t(last-first)*width);
        ck(cudaStreamSynchronize(q.stream));
    });
}

extern "C" int fk_strict_project(void* ptr,uint16_t* host,float* ms,int* rank,float* rank_ms) {
    return report([&]{
        auto& q=*static_cast<Work*>(ptr);
        if (!q.projection_width || q.projection || q.host_projection.empty() ||
            q.host_projection.back().last!=q.ncols ||
            q.host_projection.back().output+q.host_projection.back().width!=q.projection_width)
            throw std::runtime_error("incomplete projection bands");
        if (uint64_t(q.ncols)*(q.p-1)*(q.p-1)>=(1ull<<63))
            throw std::runtime_error("projection accumulation bound");
        alloc(q.projection,q.host_projection.size());
        q.put(q.projection,q.host_projection.data(),q.host_projection.size());
        ck(cudaEventRecord(q.begin,q.stream));
        for (int row=0;row<q.nrows;++row) {
            ck(cudaMemsetAsync(q.active_count,0,sizeof(uint32_t),q.stream));
            ck(cudaMemsetAsync(q.project_sums,0,q.projection_width*sizeof(unsigned long long),q.stream));
            compact_row<<<(q.ncols+255)/256,256,0,q.stream>>>(q.pulled+size_t(row)*q.ncols,
              q.ncols,q.p,q.active,q.active_count);
            project_row<<<256,128,0,q.stream>>>(q.active,q.active_count,q.projection,
              static_cast<int>(q.host_projection.size()),q.project_sums);
            project_reduce<<<(q.projection_width+255)/256,256,0,q.stream>>>(q.project_sums,
              q.projected+size_t(row)*q.projection_width,q.projection_width,q.p);
        }
        ck(cudaGetLastError());
        ck(cudaEventRecord(q.end,q.stream));
        const size_t bytes=size_t(q.nrows)*q.projection_width*sizeof(uint16_t);
        ck(cudaMemcpyAsync(q.rank_scratch,q.projected,bytes,cudaMemcpyDeviceToDevice,q.stream));
        const size_t shared=size_t(q.nrows+q.projection_width)*sizeof(uint16_t);
        if (q.p==257) projected_rank<257><<<1,256,shared,q.stream>>>(
            q.rank_scratch,q.nrows,q.projection_width,q.device_rank);
        else projected_rank<509><<<1,256,shared,q.stream>>>(
            q.rank_scratch,q.nrows,q.projection_width,q.device_rank);
        ck(cudaGetLastError());
        ck(cudaEventRecord(q.pull_end,q.stream));
        ck(cudaMemcpyAsync(host,q.projected,bytes,
                           cudaMemcpyDeviceToHost,q.stream));
        ck(cudaMemcpyAsync(rank,q.device_rank,sizeof(int),cudaMemcpyDeviceToHost,q.stream));
        ck(cudaStreamSynchronize(q.stream));
        ck(cudaEventElapsedTime(ms,q.begin,q.end));
        ck(cudaEventElapsedTime(rank_ms,q.end,q.pull_end));
    });
}

extern "C" void fk_strict_destroy(void* ptr) { delete static_cast<Work*>(ptr); }
