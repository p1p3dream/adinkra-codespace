// Exact GPU action of a serialized finite B4 extremal-projector program.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <vector>
#include <climits>
#include <numeric>

#define CU(x) do {auto z=(x);if(z!=cudaSuccess){fprintf(stderr,"%s: %s\n",#x,cudaGetErrorString(z));exit(2);}}while(0)
constexpr int P=257, T=128;
template<class U> void readn(FILE *f,U *p,size_t n) {
    if(n && fread(p,sizeof(U),n,f)!=n) { fprintf(stderr,"truncated projection plan\n"); exit(2); }
}
template<class U> std::vector<U> vec(FILE *f,size_t n) {
    std::vector<U> v(n);readn(f,v.data(),n);return v;
}
uint32_t small(FILE *f){uint32_t v;readn(f,&v,1);return v;}

struct Graph {
    uint32_t src,dst,nnz; uint32_t *o,*s; uint16_t *c;
    Graph(FILE *f) {
        src=small(f);dst=small(f);nnz=small(f);
        auto h=vec<uint32_t>(f,(size_t)dst+1), u=vec<uint32_t>(f,nnz);
        auto c0=vec<uint16_t>(f,nnz);
        if(h[0] || h.back()!=nnz || !std::is_sorted(h.begin(),h.end()))exit(2);
        for(uint32_t j=0;j<dst;++j)if(h[j+1]-h[j]>32767)exit(2);
        if(nnz && (*std::max_element(u.begin(),u.end())>=src || *std::max_element(c0.begin(),c0.end())>=P))exit(2);
        CU(cudaMalloc(&o,((size_t)dst+1)*4));CU(cudaMemcpy(o,h.data(),((size_t)dst+1)*4,cudaMemcpyHostToDevice));
        CU(cudaMalloc(&s,std::max((size_t)nnz*4,(size_t)4)));CU(cudaMalloc(&c,std::max((size_t)nnz*2,(size_t)2)));
        if(nnz){CU(cudaMemcpy(s,u.data(),(size_t)nnz*4,cudaMemcpyHostToDevice));
                CU(cudaMemcpy(c,c0.data(),(size_t)nnz*2,cudaMemcpyHostToDevice));}
    }
    void release(){CU(cudaFree(o));CU(cudaFree(s));CU(cudaFree(c));}
};
__global__ void csr(const uint16_t* __restrict__ x,uint16_t* __restrict__ y,
                    const uint32_t* __restrict__ o,const uint32_t* __restrict__ s,
                    const uint16_t* __restrict__ c,uint32_t rows,uint32_t columns) {
    uint32_t k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=columns)return;
    for(uint32_t r=blockIdx.y;r<rows;r+=gridDim.y) {
        uint32_t total=0;
        for(uint32_t j=o[r];j<o[r+1];++j)
            total+=(uint32_t)c[j]*x[(size_t)s[j]*columns+k];
        y[(size_t)r*columns+k]=total%P;
    }
}
__global__ void join(uint16_t *r,const uint16_t* a,uint32_t scale,size_t n) {
    size_t i=(size_t)blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n)r[i]=((uint32_t)r[i]+scale*a[i])%P;
}
__global__ void nonzero(const uint16_t* a,size_t n,uint32_t *flag) {
    size_t i=(size_t)blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n && a[i])atomicExch(flag,1u);
}
void step(const Graph &g,const uint16_t *x,uint16_t *y,uint32_t n) {
    if (g.dst) csr<<<dim3((n+T-1)/T,std::min(g.dst,65535u)),T>>>(x,y,g.o,g.s,g.c,g.dst,n);
}
#ifdef FK_PROJECT_RESIDENT_RANK
extern "C" int fk_cartan_rank_device(uint16_t *a,int m,int n,int cap,float *ms);
#endif
#if defined(FK_PROJECT_RESIDENT_RANK) && defined(FK_PROJECT_SKETCH_RANK)
// Exact linear row map over F257. A cap-reaching sketch certifies full
// rank. A deficient sketch falls back to the unmodified literal matrix.
__global__ void sketch_rows(const uint16_t *a,uint16_t *b,uint32_t m,uint32_t n,
                            uint32_t buckets,uint32_t stride,uint32_t offset) {
    uint32_t col=blockIdx.x*blockDim.x+threadIdx.x;
    uint32_t row=blockIdx.y;
    if(col>=n)return;
    uint32_t acc=0;
    for(uint64_t j=row;j<m;j+=buckets) {
        uint32_t i=(stride*j+offset)%m;
        uint32_t h=i+0x9e3779b9u;
        h=(h^(h>>16))*0x21f0aaadu;h=(h^(h>>15))*0x735a2d97u;h^=h>>15;
        acc+=(1+(h&255))*uint32_t(a[(size_t)i*n+col]);
    }
    b[(size_t)row*n+col]=acc%P;
}
#endif
int main(int argc,char **argv) {
#ifdef FK_PROJECT_RESIDENT_RANK
    if(argc!=4 && argc!=5)return 2;
    char *end=nullptr;
    long limit=strtol(argv[3],&end,10);
    if(end==argv[3] || *end || limit<=0 || limit>INT_MAX)return 2;
    const char *path=argc==5?argv[4]:nullptr;
#else
    if(argc!=4)return 2;
    const char *path=argv[3];
#endif
    FILE *f=fopen(argv[1],"rb");
    if(!f)return 2;
    char magic[8];readn(f,magic,8);
    if(memcmp(magic,"FKHWCS01",8))return 2;
    uint32_t m=small(f), n=small(f), ng=small(f), nf=small(f);
    if(!m||!n||nf!=16||ng>1024)return 2;
#ifdef FK_PROJECT_RESIDENT_RANK
    if(m>INT_MAX || n>INT_MAX || limit>std::min(m,n))return 2;
#endif
    uint32_t hi=m;
    std::vector<Graph> G; G.reserve(ng);
    for(uint32_t i=0;i<ng;++i){G.emplace_back(f);hi=std::max(hi,std::max(G.back().src,G.back().dst));}
    FILE* raw=fopen(argv[2],"rb");if(!raw)return 2;
    auto X=vec<uint16_t>(raw,(size_t)m*n);
    if(fgetc(raw)!=EOF || *std::max_element(X.begin(),X.end())>=P)return 2;
    fclose(raw);
    uint16_t *V,*sum,*A,*B,*C,*D;
    CU(cudaMalloc(&V,(size_t)m*n*2));CU(cudaMalloc(&sum,(size_t)m*n*2));
    CU(cudaMalloc(&A,(size_t)hi*n*2));CU(cudaMalloc(&B,(size_t)hi*n*2));
    CU(cudaMalloc(&C,(size_t)hi*n*2));CU(cudaMalloc(&D,(size_t)hi*n*2));
    CU(cudaMemcpy(V,X.data(),(size_t)m*n*2,cudaMemcpyHostToDevice));
    uint32_t *flag;CU(cudaMalloc(&flag,sizeof(*flag)));
    cudaEvent_t e0,e1;CU(cudaEventCreate(&e0));CU(cudaEventCreate(&e1));CU(cudaEventRecord(e0));
    for(uint32_t g=0;g<nf;++g) {
        uint32_t nt=small(f);
        if(!nt)continue;
        CU(cudaMemcpyAsync(sum,V,(size_t)m*n*2,cudaMemcpyDeviceToDevice));
        const uint16_t* cur=V;uint32_t rows=m;
        uint16_t *next=A;
        for(uint32_t t=0;t<nt;++t) {
            uint32_t up=small(f),k=small(f),scale=small(f);
            if(up>=ng || G[up].src!=rows || k!=t+1 || !scale || scale>=P)return 2;
            step(G[up],cur,next,n);
            cur=next; next=next==A?B:A;rows=G[up].dst;
            const uint16_t *z=cur;uint16_t *dst=C;
            uint32_t nz=rows;
            for(uint32_t j=0;j<k;++j) {
                uint32_t dn=small(f);
                if(dn>=ng || G[dn].src!=nz)return 2;
                step(G[dn],z,dst,n);
                z=dst;dst=dst==C?D:C;nz=G[dn].dst;
            }
            if(nz!=m)return 2;
            join<<<((size_t)m*n+T-1)/T,T>>>(sum,z,scale,(size_t)m*n);
        }
        std::swap(V,sum);
    }
    CU(cudaMemset(flag,0,sizeof(*flag)));
    uint32_t nc=small(f);if(nc!=4)return 2;
    for(uint32_t j=0;j<nc;++j) {
        uint32_t up=small(f);
        if(up==UINT32_MAX)continue;
        if(up>=ng || G[up].src!=m)return 2;
        step(G[up],V,A,n);
        size_t size=(size_t)G[up].dst*n;
        if(size)nonzero<<<(size+T-1)/T,T>>>(A,size,flag);
    }
    if(fgetc(f)!=EOF)return 2;
    fclose(f);
    CU(cudaEventRecord(e1));CU(cudaEventSynchronize(e1));float ms;CU(cudaEventElapsedTime(&ms,e0,e1));
    uint32_t error;CU(cudaMemcpy(&error,flag,sizeof(*flag),cudaMemcpyDeviceToHost));
    if(error){fprintf(stderr,"nonzero simple-root residual\n");return 3;}
    if(path) {
        CU(cudaMemcpy(X.data(),V,(size_t)m*n*2,cudaMemcpyDeviceToHost));
        FILE *out=fopen(path,"wb");
        if(!out || fwrite(X.data(),2,(size_t)m*n,out)!=(size_t)m*n || fclose(out))return 2;
    }
    printf("{\"rows\":%u,\"columns\":%u,\"graphs\":%u,\"seconds\":%.6f,\"simple_raising_residual\":0}\n",m,n,ng,ms/1000);
    CU(cudaFree(sum));CU(cudaFree(A));CU(cudaFree(B));CU(cudaFree(C));CU(cudaFree(D));CU(cudaFree(flag));
    CU(cudaEventDestroy(e0));CU(cudaEventDestroy(e1));
    for(auto &g:G)g.release();
#ifdef FK_PROJECT_RESIDENT_RANK
    // The row-major m-by-n projector layout is already the column-major
    // layout of its n-by-m transpose. No copy or transpose is required.
    float rank_ms=0.;
    int rank=-1, sketch_rank=-1;
    uint32_t sketch_rows_used=0;
#ifdef FK_PROJECT_SKETCH_RANK
    if(limit<=4096) {
        uint32_t buckets=std::max(256u,4u*(uint32_t)limit);
        uint64_t terms=((uint64_t)m+buckets-1)/buckets;
        if(buckets<m && terms*256*256<=UINT32_MAX) {
            uint32_t stride=196661, offset=100019;
            while(std::gcd(m,stride)!=1)stride+=2;
            uint16_t *sketched=nullptr;
            CU(cudaMalloc(&sketched,(size_t)buckets*n*2));
            sketch_rows<<<dim3((n+63)/64,buckets),64>>>(V,sketched,m,n,buckets,stride,offset);
            CU(cudaGetLastError());
            sketch_rank=fk_cartan_rank_device(sketched,(int)n,buckets,(int)limit,&rank_ms);
            CU(cudaFree(sketched));
            sketch_rows_used=buckets;
            if(sketch_rank==limit)rank=sketch_rank;
        }
    }
#endif
    if(rank<0) {
        float full_ms=0.;
        rank=fk_cartan_rank_device(V,(int)n,(int)m,(int)limit,&full_ms);
        rank_ms+=full_ms;
        if(sketch_rank>rank)return 3;
    }
    if(rank<0 || rank>limit)return 3;
    printf("{\"rows\":%u,\"columns\":%u,\"prime\":257,\"rank\":%d,\"solve_event_seconds\":%.6f,"
           "\"structural_rank_cap\":%ld,\"resident_input_bytes\":%zu,\"projected_matrix_exported\":%s,"
           "\"sketch_rows\":%u,\"sketch_rank\":%d}\n",
           n,m,rank,rank_ms/1000.,limit,(size_t)m*n*2,path?"true":"false",sketch_rows_used,sketch_rank);
#endif
    CU(cudaFree(V));
}
