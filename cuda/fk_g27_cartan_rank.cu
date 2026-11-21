// Exact rectangular elimination over a small prime field (F_257 by default). Input is little-endian uint16 in
// column-major order. Only 32-column panels use scalar pivots; the large
// Schur updates use tensor GEMM without changing the arithmetic.
#include <cuda_fp16.h>
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <algorithm>
#include <chrono>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>

#define CUDA(x) do { auto e=(x); if(e!=cudaSuccess){fprintf(stderr,"%s: %s\n",#x,cudaGetErrorString(e));exit(1);} } while(0)
#define BLAS(x) do { auto e=(x); if(e!=CUBLAS_STATUS_SUCCESS){fprintf(stderr,"%s: status %d\n",#x,(int)e);exit(1);} } while(0)
#ifndef FK_RANK_PRIME
#define FK_RANK_PRIME 257
#endif
constexpr int P=FK_RANK_PRIME, W=P<=512?32:16, B=256;
static_assert(P>2 && P<=32749,"inverse table must fit in constant memory");
#if FK_RANK_PRIME > 1021
using DotOperand=double;
using DotAccumulator=double;
__device__ __forceinline__ DotOperand encode_dot(int x) {return double(x);}
__device__ __forceinline__ int decode_dot(DotOperand x) {return __double2int_rn(x);}
__device__ __forceinline__ int64_t decode_acc(DotAccumulator x) {return __double2ll_rn(x);}
static_assert(int64_t(W)*(P-1)*(P-1)<(1LL<<53),"FP64 dot products must be exact");
#else
using DotOperand=__half;
using DotAccumulator=float;
__device__ __forceinline__ DotOperand encode_dot(int x) {return __int2half_rn(x);}
__device__ __forceinline__ int decode_dot(DotOperand x) {return __half2int_rn(x);}
__device__ __forceinline__ int64_t decode_acc(DotAccumulator x) {return __float2int_rn(x);}
static_assert(W*(P-1)*(P-1)<(1<<24),"FP32 dot products must be exact");
#endif
static void dot_gemm(cublasHandle_t h,int m,int n,int k,DotOperand *l,int ld,
                     DotOperand *u,int ud,DotAccumulator *out) {
#if FK_RANK_PRIME > 1021
    const double one=1, zero=0;
    BLAS(cublasDgemm(h,CUBLAS_OP_N,CUBLAS_OP_N,m,n,k,&one,l,ld,u,ud,&zero,out,m));
#else
    const float one=1, zero=0;
    BLAS(cublasGemmEx(h,CUBLAS_OP_N,CUBLAS_OP_N,m,n,k,&one,l,CUDA_R_16F,ld,
         u,CUDA_R_16F,ud,&zero,out,CUDA_R_32F,m,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));
#endif
}
__constant__ unsigned short inverses[P];
static void load_inverses() {
    std::vector<uint16_t> iv(P);
    iv[1]=1;
    for(int i=2;i<P;++i)iv[i]=P-(uint64_t(P/i)*iv[P%i])%P;
    CUDA(cudaMemcpyToSymbol(inverses,iv.data(),iv.size()*sizeof(uint16_t)));
}
__device__ __forceinline__ unsigned short reduce(int64_t x) {
    int r=x%P;
    return r<0?r+P:r;
}
__global__ void find_pivot(const unsigned short *a,int m,int c,int base,int *state,int *columns,int *swaps) {
    __shared__ int b[B];
    int t=threadIdx.x, s=state[0];
    int pos=m;
    for (int r=base+s+t;r<m;r+=B)
        if (a[(size_t)c*m+r]) { pos=r; break; }
    b[t]=pos;
    __syncthreads();
    for (int k=B/2;k;k/=2) {
        if (t<k) b[t]=min(b[t],b[t+k]);
        __syncthreads();
    }
    if (t==0) {
        state[1]=b[0]; state[2]=base+s; state[3]=s;
        if (b[0]<m) {
            state[4]=inverses[a[(size_t)c*m+b[0]]]; state[0]=s+1;
            if(columns)columns[base+s]=c;
            if(swaps)swaps[base+s]=b[0];
        }
    }
}
__global__ void swap_rows(unsigned short *a,DotOperand *l,int m,int n,int first,const int *state) {
    int y=state[1], x=state[2], s=state[3];
    if (y==m || x==y) return;
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j<n-first) {
        size_t o=(size_t)(j+first)*m;
        unsigned short v=a[o+x]; a[o+x]=a[o+y]; a[o+y]=v;
    }
    if(j<s) {
        size_t o=(size_t)j*m;
        DotOperand v=l[o+x]; l[o+x]=l[o+y]; l[o+y]=v;
    }
}
__global__ void panel_column(unsigned short *a,DotOperand *l,int m,int c,const int *state) {
    int r=blockIdx.x*blockDim.x+threadIdx.x+state[2]+1;
    if(state[1]==m || r>=m) return;
    size_t o=(size_t)c*m+r;
    l[(size_t)state[3]*m+r]=encode_dot(reduce(int64_t(a[o])*state[4]));
    a[o]=0;
}
__global__ void panel_update(unsigned short *a,const DotOperand *l,int m,int c,const int *state) {
    int x=state[2], r=blockIdx.x*blockDim.x+threadIdx.x+x+1;
    if(state[1]==m || r>=m) return;
    int j=c+1+blockIdx.y;
    size_t o=(size_t)j*m;
    a[o+r]=reduce(int64_t(a[o+r])-int64_t(decode_dot(l[(size_t)state[3]*m+r]))*a[o+x]);
}
__global__ void stage_u(unsigned short *a,const DotOperand *l,DotOperand *u,int m,int n,int first,int base,int d) {
    int j=first+blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=n) return;
    int x[W];
    size_t ao=(size_t)j*m+base, uo=(size_t)(j-first)*W;
    for(int i=0;i<d;++i) {
        int64_t v=a[ao+i];
        for(int k=0;k<i;++k) v-=int64_t(decode_dot(l[(size_t)k*m+base+i]))*x[k];
        x[i]=reduce(v); a[ao+i]=x[i]; u[uo+i]=encode_dot(x[i]);
    }
}
__global__ void reduce_tile(unsigned short *a,const DotAccumulator *b,int m,int rows,int base,int first,int width) {
    int r=blockIdx.x*blockDim.x+threadIdx.x, j=blockIdx.y;
    if(r>=rows || j>=width) return;
    size_t o=(size_t)(first+j)*m+base+r;
    a[o]=reduce(int64_t(a[o])-decode_acc(b[(size_t)j*rows+r]));
}
__global__ void scatter_coo(unsigned short *a,const uint64_t *packed,size_t n) {
    size_t i=(size_t)blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) {
        uint64_t x=packed[i];
        a[x>>16]=(unsigned short)(x&65535);
    }
}
#ifdef FK_TIMELIKE_BANK_INPUT
struct BankInput {
    std::vector<uint32_t> offsets, tags, columns, base, sizes;
    std::vector<uint16_t> coeff, index;
    bool read(FILE* f,int m,int n) {
        uint32_t h[5]={};
        if(fread(h,4,5,f)!=5 || h[0]!=P || h[1]!=unsigned(m) || h[2]!=unsigned(n) ||
           !h[3] || h[3]>5000000 || h[4]!=220) return false;
        auto readvec=[f](auto& v,size_t d) {
            v.resize(d);return fread(v.data(),sizeof(v[0]),d,f)==d;
        };
        if(!readvec(offsets,322) || !readvec(tags,h[3]) || !readvec(coeff,h[3]) ||
           !readvec(columns,n) || !readvec(base,220) || !readvec(sizes,220) ||
           !readvec(index,65536) || fgetc(f)!=EOF) return false;
        if(offsets.front()!=0 || offsets.back()!=tags.size() ||
           !std::is_sorted(offsets.begin(),offsets.end()) || base.front()!=0) return false;
        for(size_t j=0;j+1<offsets.size();++j)
            if(uint64_t(offsets[j+1]-offsets[j])*(P-1)>=INT_MAX)return false;
        for(size_t j=0;j<tags.size();++j)
            if((tags[j]>>17)>=220 || !coeff[j] || coeff[j]>=P)return false;
        for(size_t j=0;j<columns.size();++j)if((columns[j]>>16)>=321)return false;
        uint64_t total=0;
        for(int j=0;j<220;++j){if(base[j]!=total)return false;total+=sizes[j];}
        return total==unsigned(m);
    }
};
__device__ int fock_step(unsigned mode,unsigned& s) {
    unsigned b=1u<<(mode&15);
    if(bool(s&b)!=(mode>=16))return 0;
    int sign=__popc(s&(b-1))&1?-1:1;
    s^=b;
    return sign;
}
__global__ void stage_bank(int* accum,int m,const uint32_t* offsets,const uint32_t* tags,
    const uint16_t* coeff,const uint32_t* columns,const uint32_t* base,const uint32_t* sizes,
    const uint16_t* index,int* errors) {
    unsigned c=blockIdx.x,x=columns[c],j=x>>16,s0=x&65535;
    for(uint32_t k=offsets[j]+threadIdx.x;k<offsets[j+1];k+=blockDim.x) {
        uint32_t y=tags[k],h=y>>17,s=s0;
        int arity=(y>>15)&3,sgn=1;
        for(int a=arity-1;a>=0 && sgn;--a)sgn*=fock_step((y>>(5*a))&31,s);
        if(!sgn)continue;
        unsigned i=index[s],r=base[h]+i;
        if(i>=sizes[h] || r>=unsigned(m)) { atomicExch(errors,1);continue; }
        atomicAdd(accum+size_t(c)*m+r,sgn*int(coeff[k]));
    }
}
__global__ void fold_bank(unsigned short* a,const int* acc,size_t count) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i<count)a[i]=reduce(acc[i]);
}
template<class T> T* copy_bank_vector(const std::vector<T>& v) {
    T* d=nullptr;
    CUDA(cudaMalloc(&d,v.size()*sizeof(T)));
    CUDA(cudaMemcpy(d,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));
    return d;
}
#endif
using Clock=std::chrono::steady_clock;
static double seconds(Clock::time_point t) {return std::chrono::duration<double>(Clock::now()-t).count();}
constexpr int TILE=2048;
__global__ void save_panel(const DotOperand *ll,uint16_t *out,int m,int base,int width) {
    int r=base+blockIdx.x*blockDim.x+threadIdx.x,c=blockIdx.y;
    if(r<m&&c<width)out[(size_t)(base+c)*m+r]=decode_dot(ll[(size_t)c*m+r]);
}
static int eliminate(unsigned short *a,int m,int n,int stop,int prefix,
                     DotOperand *ll,DotOperand *uu,DotAccumulator *tile,int *state,int *columns,cublasHandle_t handle,
                     int *swaps=nullptr,uint16_t *factors=nullptr,std::vector<int> *panels=nullptr) {
    int base=0;
    for(int j=0;j<n && base<stop;j+=W) {
        int end=std::min(j+W,n);
        CUDA(cudaMemset(state,0,5*sizeof(int)));
        CUDA(cudaMemset(ll,0,(size_t)m*W*sizeof(DotOperand)));
        int grid=(m-base+B-1)/B;
        for(int c=j;c<end;++c) {
            find_pivot<<<1,B>>>(a,m,c,base,state,columns,swaps);
            swap_rows<<<(n-j+B-1)/B,B>>>(a,ll,m,n,j,state);
            panel_column<<<grid,B>>>(a,ll,m,c,state);
            if(c+1<end) panel_update<<<dim3(grid,end-c-1),B>>>(a,ll,m,c,state);
        }
        int d=0;
        CUDA(cudaGetLastError());
        CUDA(cudaMemcpy(&d,state,sizeof(d),cudaMemcpyDeviceToHost));
        if(d<0 || d>W || d>m-base) return -1;
        if(d>0&&factors) {
            if(base+d>stop||!panels)return -1;
            panels->push_back(d);
            save_panel<<<dim3((m-base+B-1)/B,d),B>>>(ll,factors,m,base,d);
        }
        if(d>0 && end<n && (base+d<stop || prefix>=0)) {
            stage_u<<<(n-end+B-1)/B,B>>>(a,ll,uu,m,n,end,base,d);
            int rows=m-base-d;
            if(!rows) { base+=d; break; }
            for(int first=end;first<n;first+=TILE) {
                int width=std::min(TILE,n-first);
                dot_gemm(handle,rows,width,d,ll+base+d,m,uu+(size_t)(first-end)*W,W,tile);
                reduce_tile<<<dim3((rows+B-1)/B,width),B>>>(a,tile,m,rows,base+d,first,width);
            }
        }
        base+=d;
    }
    CUDA(cudaGetLastError());
    return base;
}
#ifdef FK_RANK_DEVICE_ONLY
__global__ void kernel_rhs(const uint16_t* a,uint16_t* x,int m,int n,int r,int k,const int* free) {
    int row=blockIdx.x*blockDim.x+threadIdx.x, j=blockIdx.y;
    if(row>=n||j>=k)return;
    x[(size_t)j*n+row]=row<r?reduce(-int(a[(size_t)free[j]*m+row])):0;
}
__global__ void kernel_diag(const uint16_t* a,uint16_t* x,DotOperand* u,int m,int n,int first,int h,int k,const int* pivot) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=k)return;
    uint16_t* z=x+(size_t)j*n;
    for(int s=h-1;s>=0;--s) {
        int i=first+s;
        int64_t v=z[i];
        for(int t=s+1;t<h;++t) v-=int64_t(a[(size_t)pivot[first+t]*m+i])*z[first+t];
        auto k0=reduce(int64_t(reduce(v))*inverses[a[(size_t)pivot[i]*m+i]]);
        z[i]=k0;
        u[(size_t)j*W+s]=encode_dot(k0);
    }
}
__global__ void kernel_left(const uint16_t* a,DotOperand* l,int m,int first,const int* pivot) {
    int i=blockIdx.x*blockDim.x+threadIdx.x, j=blockIdx.y;
    if(i<first)l[(size_t)j*m+i]=encode_dot(a[(size_t)pivot[first+j]*m+i]);
}
__global__ void kernel_pack(const uint16_t* x,uint16_t* out,int n,int r,int k,const int* pivot,const int* free) {
    int i=blockIdx.x*blockDim.x+threadIdx.x,j=blockIdx.y;
    if(i>=n || j>=k)return;
    auto p=i<r?pivot[i]:free[i-r];
    out[(size_t)p*k+j]=i<r?x[(size_t)j*n+i]:uint16_t(i-r==j);
}

extern "C" int fk_cartan_kernel_device(uint16_t *a,int m,int n,int cap,uint16_t* host,float* ms) {
    if(!a || !host || !ms || m<1 || n<2 || cap<1 || cap>m || cap>=n)return -1;
    load_inverses();
    int k=n-cap;
    DotOperand *l,*u;
    int *state,*pc,*fr;
    DotAccumulator *tile;
    uint16_t *x,*out;
    CUDA(cudaMalloc(&l,(size_t)m*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&u,(size_t)n*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&tile,(size_t)m*std::max(std::min(n,TILE),k)*sizeof(DotAccumulator)));
    CUDA(cudaMalloc(&state,5*sizeof(int)));
    CUDA(cudaMalloc(&pc,(size_t)std::min(m,n)*4));
    cublasHandle_t handle;
    BLAS(cublasCreate(&handle));
    BLAS(cublasSetMathMode(handle,CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION));
    cudaEvent_t tick,tock;
    CUDA(cudaEventCreate(&tick));CUDA(cudaEventCreate(&tock));CUDA(cudaEventRecord(tick));
    // Nonnegative prefix tells elimination to finish updating the final
    // panel against all free columns even after reaching the rank ceiling.
    int rank=eliminate(a,m,n,cap,0,l,u,tile,state,pc,handle);
    if(rank==cap) {
        std::vector<int> piv(rank),free;
        CUDA(cudaMemcpy(piv.data(),pc,(size_t)rank*4,cudaMemcpyDeviceToHost));
        for(int j=0,i=0;j<n;++j) {
            if(i<rank && piv[i]==j) ++i;
            else free.push_back(j);
        }
        if((int)free.size()!=k)return -1;
        CUDA(cudaMalloc(&fr,4*(size_t)k));
        CUDA(cudaMemcpy(fr,free.data(),4*(size_t)k,cudaMemcpyHostToDevice));
        CUDA(cudaMalloc(&x,2*(size_t)n*k));
        CUDA(cudaMalloc(&out,2*(size_t)n*k));
        kernel_rhs<<<dim3((n+B-1)/B,k),B>>>(a,x,m,n,rank,k,fr);
        for(int end=rank;end>0;) {
            int first=std::max(0,end-W),h=end-first;
            kernel_diag<<<(k+B-1)/B,B>>>(a,x,u,m,n,first,h,k,pc);
            if(first) {
                kernel_left<<<dim3((first+B-1)/B,h),B>>>(a,l,m,first,pc);
                dot_gemm(handle,first,k,h,l,m,u,W,tile);
                reduce_tile<<<dim3((first+B-1)/B,k),B>>>(x,tile,n,first,0,0,k);
            }
            end=first;
        }
        kernel_pack<<<dim3((n+B-1)/B,k),B>>>(x,out,n,rank,k,pc,fr);
        CUDA(cudaGetLastError());
        CUDA(cudaMemcpy(host,out,2*(size_t)n*k,cudaMemcpyDeviceToHost));
        CUDA(cudaFree(out));CUDA(cudaFree(x));CUDA(cudaFree(fr));
    }
    CUDA(cudaEventRecord(tock));CUDA(cudaEventSynchronize(tock));CUDA(cudaEventElapsedTime(ms,tick,tock));
    BLAS(cublasDestroy(handle));
    CUDA(cudaEventDestroy(tick));CUDA(cudaEventDestroy(tock));
    CUDA(cudaFree(pc));CUDA(cudaFree(state));CUDA(cudaFree(tile));CUDA(cudaFree(u));CUDA(cudaFree(l));
    return rank;
}
extern "C" int fk_cartan_rank_device(uint16_t *a,int m,int n,int cap,float *ms) {
    if(!a || !ms || m<1 || n<1 || cap<1 || cap>std::min(m,n))return -1;
    load_inverses();
    DotOperand *ll,*uu;
    DotAccumulator *tile;
    int *state;
    CUDA(cudaMalloc(&ll,(size_t)m*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&uu,(size_t)n*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&tile,(size_t)m*std::min(n,TILE)*sizeof(DotAccumulator)));
    CUDA(cudaMalloc(&state,5*sizeof(int)));
    cublasHandle_t handle;
    BLAS(cublasCreate(&handle));
    BLAS(cublasSetMathMode(handle,CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION));
    cudaEvent_t e0,e1;
    CUDA(cudaEventCreate(&e0));CUDA(cudaEventCreate(&e1));CUDA(cudaEventRecord(e0));
    int rank=eliminate(a,m,n,cap,-1,ll,uu,tile,state,nullptr,handle);
    CUDA(cudaEventRecord(e1));CUDA(cudaEventSynchronize(e1));CUDA(cudaEventElapsedTime(ms,e0,e1));
    BLAS(cublasDestroy(handle));
    CUDA(cudaEventDestroy(e0));CUDA(cudaEventDestroy(e1));
    CUDA(cudaFree(state));CUDA(cudaFree(tile));CUDA(cudaFree(uu));CUDA(cudaFree(ll));
    return rank;
}
// Export local lower factors BEFORE later panel exchanges, historical row
// swaps, and the final echelon upper block in a. The caller owns a.
extern "C" int fk_cartan_factor_device(uint16_t *a,int m,int n,int cap,
    uint16_t *lower,int *pivots,int *swaps,int *widths,int *width_count,float *ms) {
    if(!a||!lower||!pivots||!swaps||!widths||!width_count||!ms||
       m<1||n<1||cap<1||cap>std::min(m,n))return -1;
    load_inverses();
    DotOperand *ll,*uu;
    DotAccumulator *tile;
    int *state,*pc,*rs;
    uint16_t *L;
    CUDA(cudaMalloc(&ll,(size_t)m*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&uu,(size_t)n*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&tile,(size_t)m*std::min(n,TILE)*sizeof(DotAccumulator)));
    CUDA(cudaMalloc(&state,5*sizeof(int)));
    CUDA(cudaMalloc(&pc,(size_t)std::min(m,n)*4));CUDA(cudaMalloc(&rs,(size_t)std::min(m,n)*4));
    CUDA(cudaMalloc(&L,(size_t)m*cap*2));CUDA(cudaMemset(L,0,(size_t)m*cap*2));
    cublasHandle_t handle;BLAS(cublasCreate(&handle));
    BLAS(cublasSetMathMode(handle,CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION));
    cudaEvent_t tick,tock;CUDA(cudaEventCreate(&tick));CUDA(cudaEventCreate(&tock));CUDA(cudaEventRecord(tick));
    std::vector<int> panels;
    int rank=eliminate(a,m,n,cap,0,ll,uu,tile,state,pc,handle,rs,L,&panels);
    CUDA(cudaEventRecord(tock));CUDA(cudaEventSynchronize(tock));CUDA(cudaEventElapsedTime(ms,tick,tock));
    if(rank==cap) {
        CUDA(cudaMemcpy(lower,L,(size_t)m*rank*2,cudaMemcpyDeviceToHost));
        CUDA(cudaMemcpy(pivots,pc,(size_t)rank*4,cudaMemcpyDeviceToHost));
        CUDA(cudaMemcpy(swaps,rs,(size_t)rank*4,cudaMemcpyDeviceToHost));
        std::copy(panels.begin(),panels.end(),widths);*width_count=panels.size();
    }
    BLAS(cublasDestroy(handle));CUDA(cudaEventDestroy(tick));CUDA(cudaEventDestroy(tock));
    CUDA(cudaFree(L));CUDA(cudaFree(rs));CUDA(cudaFree(pc));CUDA(cudaFree(state));
    CUDA(cudaFree(tile));CUDA(cudaFree(uu));CUDA(cudaFree(ll));
    return rank;
}
#else
int main(int argc,char **argv) {
    auto start=Clock::now();
    if (argc<4 || argc==6 || argc>7) {
        fprintf(stderr,"Usage: %s rows cols input.u16c [repeats [leading_columns basis.u16c]]\n",argv[0]); return 2;
    }
    int m=atoi(argv[1]), n=atoi(argv[2]), times=argc>=5?atoi(argv[4]):1;
    int prefix=argc==7?atoi(argv[5]):-1;
    if(m<1 || n<1 || times<1) return 2;
    if(argc==7 && (prefix<0 || prefix>=n || times!=1)) return 2;
    size_t count=(size_t)m*n;
    std::vector<unsigned short> input;
    std::vector<uint64_t> packed;
    FILE *in=fopen(argv[3],"rb");
    if(!in)return 2;
    char magic[8]={0};
    bool header=fread(magic,1,8,in)==8;
    bool sparse=header && !memcmp(magic,"FKRCOO01",8);
    bool bank=false;
#ifdef FK_TIMELIKE_BANK_INPUT
    BankInput bk;
    bank=header && !memcmp(magic,"FKTMCO01",8);
    if(bank && !bk.read(in,m,n)) {fprintf(stderr,"Invalid timelike bank descriptor\n");return 2;}
#endif
    if(!bank && sparse) {
        uint64_t nrec=0;
        if(fread(&nrec,8,1,in)!=1 || nrec>count || nrec>INT_MAX) return 2;
        packed.resize(nrec);
        if(fread(packed.data(),8,nrec,in)!=nrec || fgetc(in)!=EOF) return 2;
        for(size_t i=0;i<packed.size();++i) {
            uint64_t idx=packed[i]>>16;
            uint32_t c=(uint32_t)packed[i]&65535;
            if(idx>=count || !c || c>=P || (i && idx<=(packed[i-1]>>16)))return 2;
        }
    } else if(!bank) {
        rewind(in);
        input.resize(count);
        if(fread(input.data(),2,count,in)!=count || fgetc(in)!=EOF) {
            fprintf(stderr,"Invalid input size: %s\n",argv[3]);return 2;
        }
        if(*std::max_element(input.begin(),input.end())>=P) {fprintf(stderr,"Invalid residue\n");return 2;}
    }
    fclose(in);
    double load=seconds(start);
    load_inverses();
    unsigned short *a;
    uint64_t *coords=nullptr;
    DotOperand *ll,*uu;
    DotAccumulator *tile;
    int *state;
    int *columns=nullptr;
    CUDA(cudaMalloc(&a,count*2));
    if(!packed.empty()) {
        CUDA(cudaMalloc(&coords,packed.size()*8));
        CUDA(cudaMemcpy(coords,packed.data(),packed.size()*8,cudaMemcpyHostToDevice));
    }
    CUDA(cudaMalloc(&ll,(size_t)m*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&uu,(size_t)n*W*sizeof(DotOperand)));
    CUDA(cudaMalloc(&tile,(size_t)m*std::min(n,TILE)*sizeof(DotAccumulator)));
    CUDA(cudaMalloc(&state,5*sizeof(int)));
#ifdef FK_TIMELIKE_BANK_INPUT
    uint32_t *b_offsets=nullptr,*b_tags=nullptr,*b_columns=nullptr,*b_base=nullptr,*b_sizes=nullptr;
    uint16_t *b_coeff=nullptr,*b_index=nullptr;
    if(bank) {
        b_offsets=copy_bank_vector(bk.offsets);
        b_tags=copy_bank_vector(bk.tags);
        b_columns=copy_bank_vector(bk.columns);
        b_base=copy_bank_vector(bk.base);
        b_sizes=copy_bank_vector(bk.sizes);
        b_coeff=copy_bank_vector(bk.coeff);
        b_index=copy_bank_vector(bk.index);
    }
#endif
    if(std::getenv("FK_RANK_PIVOTS"))CUDA(cudaMalloc(&columns,(size_t)std::min(m,n)*sizeof(int)));
    cublasHandle_t handle;
    BLAS(cublasCreate(&handle));
    BLAS(cublasSetMathMode(handle,CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION));
    auto setup=seconds(start)-load;
    cudaEvent_t e0,e1;
    CUDA(cudaEventCreate(&e0)); CUDA(cudaEventCreate(&e1));
    for(int iter=0;iter<times;++iter) {
        auto t=Clock::now();
#ifdef FK_TIMELIKE_BANK_INPUT
        if(bank) {
            int *acc=nullptr,*bad=nullptr;
            CUDA(cudaMalloc(&acc,count*sizeof(int)));
            CUDA(cudaMalloc(&bad,sizeof(int)));
            CUDA(cudaMemset(acc,0,count*sizeof(int)));
            CUDA(cudaMemset(bad,0,sizeof(int)));
            stage_bank<<<n,128>>>(acc,m,b_offsets,b_tags,b_coeff,b_columns,b_base,b_sizes,b_index,bad);
            fold_bank<<<(count+B-1)/B,B>>>(a,acc,count);
            CUDA(cudaGetLastError());
            int failed=0;
            CUDA(cudaMemcpy(&failed,bad,sizeof(int),cudaMemcpyDeviceToHost));
            CUDA(cudaFree(bad)); CUDA(cudaFree(acc));
            if(failed) {fprintf(stderr,"Unresolved Cartan output in device staging\n");return 3;}
            if(const char* file=std::getenv("FK_TIMELIKE_REPLAY_STAGED")) {
                std::vector<uint16_t> z(count);
                CUDA(cudaMemcpy(z.data(),a,count*2,cudaMemcpyDeviceToHost));
                FILE* out=fopen(file,"wb");
                if(!out || fwrite(z.data(),2,count,out)!=count || fclose(out))return 3;
            }
        } else
#endif
        if(sparse) {
            CUDA(cudaMemset(a,0,count*2));
            if(!packed.empty())scatter_coo<<<(packed.size()+B-1)/B,B>>>(a,coords,packed.size());
            CUDA(cudaGetLastError());
            CUDA(cudaDeviceSynchronize());
        } else CUDA(cudaMemcpy(a,input.data(),count*2,cudaMemcpyHostToDevice));
        double upload=seconds(t);
        CUDA(cudaEventRecord(e0));
        int base=eliminate(a,m,n,m,prefix,ll,uu,tile,state,columns,handle);
        if(base<0)return 3;
        CUDA(cudaEventRecord(e1)); CUDA(cudaEventSynchronize(e1));
        float ms=0;
        CUDA(cudaEventElapsedTime(&ms,e0,e1));
        if(prefix>=0) {
            if(base<=prefix) {
                fprintf(stderr,"No nonzero echelon basis after the fixed leading group\n"); return 3;
            }
            size_t h=(size_t)(base-prefix);
            std::vector<unsigned short> z(h*std::max(prefix,n-prefix));
            if(prefix) {
                CUDA(cudaMemcpy2D(z.data(),h*2,a+prefix,(size_t)m*2,h*2,prefix,cudaMemcpyDeviceToHost));
                if(std::any_of(z.begin(),z.begin()+h*prefix,[](auto x){return x!=0;})) {
                    fprintf(stderr,"Fixed leading rows are not zero in requested basis\n"); return 3;
                }
            }
            CUDA(cudaMemcpy2D(z.data(),h*2,a+(size_t)m*prefix+prefix,(size_t)m*2,h*2,n-prefix,cudaMemcpyDeviceToHost));
            FILE *out=fopen(argv[6],"wb");
            if(!out || fwrite(z.data(),2,h*(n-prefix),out)!=h*(n-prefix) || fclose(out)) {
                fprintf(stderr,"Cannot write echelon basis\n"); return 3;
            }
        }
        printf("{\"rows\":%d,\"columns\":%d,\"prime\":%d,\"rank\":%d,\"iteration\":%d,"
               "\"load_seconds\":%.6f,\"setup_seconds\":%.6f,\"upload_seconds\":%.6f,"
               "\"solve_event_seconds\":%.6f,\"upload_and_solve_wall_seconds\":%.6f}\n",
               m,n,P,base,iter,load,setup,upload,ms/1000.,seconds(t));
        fflush(stdout);
        if(columns) {
            std::vector<int> piv(base);
            CUDA(cudaMemcpy(piv.data(),columns,(size_t)base*sizeof(int),cudaMemcpyDeviceToHost));
            printf("[");
            for(int j=0;j<base;++j)printf("%s%d",j?",":"",piv[j]);
            printf("]\n");
            fflush(stdout);
        }
    }
    BLAS(cublasDestroy(handle));
#ifdef FK_TIMELIKE_BANK_INPUT
    if(bank) {
        CUDA(cudaFree(b_offsets));CUDA(cudaFree(b_tags));CUDA(cudaFree(b_columns));CUDA(cudaFree(b_base));
        CUDA(cudaFree(b_sizes));CUDA(cudaFree(b_coeff));CUDA(cudaFree(b_index));
    }
#endif
    if(coords)CUDA(cudaFree(coords));
    if(columns)CUDA(cudaFree(columns));
    CUDA(cudaFree(state));CUDA(cudaFree(tile));CUDA(cudaFree(uu));CUDA(cudaFree(ll));CUDA(cudaFree(a));
    CUDA(cudaEventDestroy(e0));CUDA(cudaEventDestroy(e1));
}
#endif
