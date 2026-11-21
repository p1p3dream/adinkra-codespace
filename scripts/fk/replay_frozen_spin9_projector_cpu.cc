// Batched exact CPU baseline for the FKHWCS01 projector used by the CUDA worker.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <vector>

static constexpr unsigned P=257;

static void require(bool b) { if(!b) throw std::runtime_error("invalid projector input"); }

template<class T> static std::vector<T> get(FILE* f, size_t n) {
    std::vector<T> a(n);
    require(fread(a.data(),sizeof(T),n,f)==n);
    return a;
}

static uint32_t u32(FILE* f) { return get<uint32_t>(f,1)[0]; }

struct Graph {
    uint32_t src,dst,nnz;
    std::vector<uint32_t> ptr,col;
    std::vector<uint16_t> coeff;
    explicit Graph(FILE* f):src(u32(f)),dst(u32(f)),nnz(u32(f)),ptr(get<uint32_t>(f,dst+1)),
                           col(get<uint32_t>(f,nnz)),coeff(get<uint16_t>(f,nnz)) {
        require(!ptr[0] && ptr.back()==nnz && std::is_sorted(ptr.begin(),ptr.end()));
        for(uint32_t r=0;r<dst;++r) require(ptr[r+1]-ptr[r]<=32767);
        require(col.empty() || *std::max_element(col.begin(),col.end())<src);
        require(coeff.empty() || *std::max_element(coeff.begin(),coeff.end())<P);
    }

    void apply(const uint16_t* x,uint16_t* y,int n) const {
        // Independent output rows. Accumulate contiguous RHS lanes; the
        // inner loop vectorizes without atomics. Same uint32 bound as CUDA.
        #pragma omp parallel
        {
            std::vector<uint32_t> z(n);
            #pragma omp for schedule(static)
            for(uint32_t r=0;r<dst;++r) {
                std::fill(z.begin(),z.end(),0);
                for(uint32_t j=ptr[r];j<ptr[r+1];++j) {
                    const auto* q=x+size_t(col[j])*n;
                    const unsigned a=coeff[j];
                    #pragma omp simd
                    for(int k=0;k<n;++k) z[k]+=a*q[k];
                }
                #pragma omp simd
                for(int k=0;k<n;++k) y[size_t(r)*n+k]=uint16_t(z[k]%P);
            }
        }
    }
};

int main(int argc,char** argv) {
    try {
        require(argc==4);
        FILE* f=fopen(argv[1],"rb");
        require(f!=nullptr);
        auto magic=get<char>(f,8);
        require(!memcmp(magic.data(),"FKHWCS01",8));
        const auto m=u32(f),n=u32(f),ng=u32(f),nf=u32(f);
        require(m && n && ng<=1024 && nf==16 && n<=65536);
        std::vector<Graph> G;
        uint32_t mx=m;
        for(uint32_t i=0;i<ng;++i) {
            G.emplace_back(f);
            mx=std::max({mx,G.back().dst,G.back().src});
        }
        FILE* t=fopen(argv[2],"rb");
        require(t!=nullptr);
        const size_t cells=size_t(m)*n;
        auto val=get<uint16_t>(t,cells),sum=val;
        require(fgetc(t)==EOF && *std::max_element(val.begin(),val.end())<P);
        fclose(t);
        std::vector<uint16_t> A(size_t(mx)*n),B(A.size()),C(A.size()),D(A.size());
        auto started=std::chrono::steady_clock::now();
        for(unsigned g=0;g<nf;++g) {
            const unsigned nt=u32(f);
            if(!nt) continue;
            sum=val;
            const uint16_t* cur=val.data();
            auto* next=A.data();
            uint32_t r=m;
            for(unsigned j=0;j<nt;++j) {
                const unsigned up=u32(f),k=u32(f),scale=u32(f);
                require(up<ng && G[up].src==r && k==j+1 && scale>0 && scale<P);
                G[up].apply(cur,next,n);
                cur=next; next=next==A.data()?B.data():A.data(); r=G[up].dst;
                const uint16_t* q=cur;
                auto* into=C.data();
                auto nr=r;
                for(unsigned i=0;i<k;++i) {
                    const auto dn=u32(f);
                    require(dn<ng && G[dn].src==nr);
                    G[dn].apply(q,into,n);
                    q=into; into=into==C.data()?D.data():C.data(); nr=G[dn].dst;
                }
                require(nr==m);
                #pragma omp parallel for simd schedule(static)
                for(size_t s=0;s<cells;++s) sum[s]=uint16_t((sum[s]+scale*q[s])%P);
            }
            val.swap(sum);
        }
        const auto checks=u32(f);
        require(checks==4);
        for(unsigned i=0;i<checks;++i) {
            const auto j=u32(f);
            if(j==UINT32_MAX) continue;
            require(j<ng && G[j].src==m);
            G[j].apply(val.data(),A.data(),n);
            require(std::none_of(A.begin(),A.begin()+size_t(G[j].dst)*n,[](auto x){return x!=0;}));
        }
        require(fgetc(f)==EOF);
        fclose(f);
        const double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
        t=fopen(argv[3],"wb");
        require(t!=nullptr && fwrite(val.data(),sizeof(uint16_t),cells,t)==cells && fclose(t)==0);
        printf("{\"rows\":%u,\"columns\":%u,\"graphs\":%u,\"seconds\":%.6f,"
               "\"simple_raising_residual\":0}\n",m,n,ng,secs);
    } catch(const std::exception& e) { fprintf(stderr,"%s\n",e.what()); return 2; }
}
