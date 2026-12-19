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
static_assert(P==257 || P==509 || P==1021, "calibrated split Cartan primes");
__constant__ unsigned short inverses[P];
__device__ __forceinline__ unsigned short reduce(int x) {
    int r=x%P;
    return r<0?r+P:r;
}
__global__ void find_pivot(const unsigned short *a,int m,int c,int base,int *state,int *columns) {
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
        }
    }
}
__global__ void swap_rows(unsigned short *a,__half *l,int m,int n,int first,const int *state) {
    int y=state[1], x=state[2], s=state[3];
    if (y==m || x==y) return;
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if (j<n-first) {
        size_t o=(size_t)(j+first)*m;
        unsigned short v=a[o+x]; a[o+x]=a[o+y]; a[o+y]=v;
    }
    if(j<s) {
        size_t o=(size_t)j*m;
        __half v=l[o+x]; l[o+x]=l[o+y]; l[o+y]=v;
    }
}
__global__ void panel_column(unsigned short *a,__half *l,int m,int c,const int *state) {
    int r=blockIdx.x*blockDim.x+threadIdx.x+state[2]+1;
    if(state[1]==m || r>=m) return;
    size_t o=(size_t)c*m+r;
    l[(size_t)state[3]*m+r]=__int2half_rn(reduce(a[o]*state[4]));
    a[o]=0;
}
__global__ void panel_update(unsigned short *a,const __half *l,int m,int c,const int *state) {
    int x=state[2], r=blockIdx.x*blockDim.x+threadIdx.x+x+1;
    if(state[1]==m || r>=m) return;
    int j=c+1+blockIdx.y;
    size_t o=(size_t)j*m;
    a[o+r]=reduce((int)a[o+r]-__half2int_rn(l[(size_t)state[3]*m+r])*a[o+x]);
}
__global__ void stage_u(unsigned short *a,const __half *l,__half *u,int m,int n,int first,int base,int d) {
    int j=first+blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=n) return;
    int x[W];
    size_t ao=(size_t)j*m+base, uo=(size_t)(j-first)*W;
    for(int i=0;i<d;++i) {
        int v=a[ao+i];
        for(int k=0;k<i;++k) v-=__half2int_rn(l[(size_t)k*m+base+i])*x[k];
        x[i]=reduce(v); a[ao+i]=x[i]; u[uo+i]=__int2half_rn(x[i]);
    }
}
__global__ void reduce_tile(unsigned short *a,const float *b,int m,int rows,int base,int first,int width) {
    int r=blockIdx.x*blockDim.x+threadIdx.x, j=blockIdx.y;
    if(r>=rows || j>=width) return;
    size_t o=(size_t)(first+j)*m+base+r;
    a[o]=reduce((int)a[o]-__float2int_rn(b[(size_t)j*rows+r]));
}
__global__ void scatter_coo(unsigned short *a,const uint64_t *packed,size_t n) {
    size_t i=(size_t)blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) {
        uint64_t x=packed[i];
        a[x>>16]=(unsigned short)(x&65535);
    }
}
using Clock=std::chrono::steady_clock;
static double seconds(Clock::time_point t) {return std::chrono::duration<double>(Clock::now()-t).count();}
int main(int argc,char **argv) {
    auto start=Clock::now();
    if (argc<4 || argc==6 || argc>7) {
        fprintf(stderr,"Usage: %s rows cols input.u16c [repeats [leading_columns basis.u16c]]\n",argv[0]); return 2;
    }
    int m=atoi(argv[1]), n=atoi(argv[2]), times=argc>=5?atoi(argv[4]):1;
    int prefix=argc==7?atoi(argv[5]):-1;
    if(m<1 || n<1 || times<1) return 2;
    if(argc==7 && (prefix<0 || prefix>=n || times!=1)) return 2;
    static_assert(W*(P-1)*(P-1)<(1<<24),"FP32 dot products must be exact");
    size_t count=(size_t)m*n;
    std::vector<unsigned short> input,iv(P);
    std::vector<uint64_t> packed;
    FILE *in=fopen(argv[3],"rb");
    if(!in)return 2;
    char magic[8]={0};
    bool sparse=fread(magic,1,8,in)==8 && !memcmp(magic,"FKRCOO01",8);
    if(sparse) {
        uint64_t nrec=0;
        if(fread(&nrec,8,1,in)!=1 || nrec>count || nrec>INT_MAX) return 2;
        packed.resize(nrec);
        if(fread(packed.data(),8,nrec,in)!=nrec || fgetc(in)!=EOF) return 2;
        for(size_t i=0;i<packed.size();++i) {
            uint64_t idx=packed[i]>>16;
            uint32_t c=(uint32_t)packed[i]&65535;
            if(idx>=count || !c || c>=P || (i && idx<=(packed[i-1]>>16)))return 2;
        }
    } else {
        rewind(in);
        input.resize(count);
        if(fread(input.data(),2,count,in)!=count || fgetc(in)!=EOF) {
            fprintf(stderr,"Invalid input size: %s\n",argv[3]);return 2;
        }
        if(*std::max_element(input.begin(),input.end())>=P) {fprintf(stderr,"Invalid residue\n");return 2;}
    }
    fclose(in);
    double load=seconds(start);
    for(int i=1;i<P;++i) for(int j=1;j<P;++j) if(i*j%P==1){iv[i]=j;break;}
    CUDA(cudaMemcpyToSymbol(inverses,iv.data(),iv.size()*2));
    unsigned short *a;
    uint64_t *coords=nullptr;
    __half *ll,*uu;
    float *tile;
    int *state;
    int *columns=nullptr;
    constexpr int TILE=2048;
    CUDA(cudaMalloc(&a,count*2));
    if(!packed.empty()) {
        CUDA(cudaMalloc(&coords,packed.size()*8));
        CUDA(cudaMemcpy(coords,packed.data(),packed.size()*8,cudaMemcpyHostToDevice));
    }
    CUDA(cudaMalloc(&ll,(size_t)m*W*2));
    CUDA(cudaMalloc(&uu,(size_t)n*W*2));
    CUDA(cudaMalloc(&tile,(size_t)m*std::min(n,TILE)*4));
    CUDA(cudaMalloc(&state,5*sizeof(int)));
    if(std::getenv("FK_RANK_PIVOTS"))CUDA(cudaMalloc(&columns,(size_t)std::min(m,n)*sizeof(int)));
    cublasHandle_t handle;
    BLAS(cublasCreate(&handle));
    BLAS(cublasSetMathMode(handle,CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION));
    auto setup=seconds(start)-load;
    cudaEvent_t e0,e1;
    CUDA(cudaEventCreate(&e0)); CUDA(cudaEventCreate(&e1));
    for(int iter=0;iter<times;++iter) {
        auto t=Clock::now();
        if(sparse) {
            CUDA(cudaMemset(a,0,count*2));
            if(!packed.empty())scatter_coo<<<(packed.size()+B-1)/B,B>>>(a,coords,packed.size());
            CUDA(cudaGetLastError());
            CUDA(cudaDeviceSynchronize());
        } else CUDA(cudaMemcpy(a,input.data(),count*2,cudaMemcpyHostToDevice));
        double upload=seconds(t);
        CUDA(cudaEventRecord(e0));
        int base=0;
        for(int j=0;j<n && base<m;j+=W) {
            int end=std::min(j+W,n);
            CUDA(cudaMemset(state,0,5*sizeof(int)));
            CUDA(cudaMemset(ll,0,(size_t)m*W*2));
            int grid=(m-base+B-1)/B;
            for(int c=j;c<end;++c) {
                find_pivot<<<1,B>>>(a,m,c,base,state,columns);
                swap_rows<<<(n-j+B-1)/B,B>>>(a,ll,m,n,j,state);
                panel_column<<<grid,B>>>(a,ll,m,c,state);
                if(c+1<end) panel_update<<<dim3(grid,end-c-1),B>>>(a,ll,m,c,state);
            }
            int d=0;
            CUDA(cudaGetLastError());
            CUDA(cudaMemcpy(&d,state,sizeof(d),cudaMemcpyDeviceToHost));
            if(d<0 || d>W || d>m-base) return 3;
            if(d>0 && end<n && (base+d<m || prefix>=0)) {
                stage_u<<<(n-end+B-1)/B,B>>>(a,ll,uu,m,n,end,base,d);
                int rows=m-base-d;
                if(!rows) { base+=d; break; }
                for(int first=end;first<n;first+=TILE) {
                    int width=std::min(TILE,n-first);
                    const float one=1,zero=0;
                    BLAS(cublasGemmEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,rows,width,d,
                        &one,ll+base+d,CUDA_R_16F,m,uu+(size_t)(first-end)*W,CUDA_R_16F,W,
                        &zero,tile,CUDA_R_32F,rows,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));
                    reduce_tile<<<dim3((rows+B-1)/B,width),B>>>(a,tile,m,rows,base+d,first,width);
                }
            }
            base+=d;
        }
        CUDA(cudaGetLastError()); CUDA(cudaEventRecord(e1)); CUDA(cudaEventSynchronize(e1));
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
    if(coords)CUDA(cudaFree(coords));
    if(columns)CUDA(cudaFree(columns));
    CUDA(cudaFree(state));CUDA(cudaFree(tile));CUDA(cudaFree(uu));CUDA(cudaFree(ll));CUDA(cudaFree(a));
    CUDA(cudaEventDestroy(e0));CUDA(cudaEventDestroy(e1));
}
