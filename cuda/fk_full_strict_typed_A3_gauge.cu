// Full rectangular exact gauge replay, reusing the audited PBW kernels.
#define FK_DUAL_STRICT_KERNELS_ONLY
#include "fk_dual_strict_threeform_gauge_v1.cu"

constexpr int A3_ROWS=165;

static int ordinal(unsigned u) {
    int level=0, result=0;
    for(int a=0;a<11;++a) if(u&(1u<<a)) {
        ++level;
        int v=1;
        for(int j=1;j<=level;++j)v=v*(a-j+1)/j;
        result+=v;
    }
    if(level!=3 || result>=A3_ROWS)throw std::runtime_error("target form");
    return result;
}

int main(int argc,char** argv) try {
    const bool mut=argc==4 && std::string(argv[3])=="--scalar-sign-mutation";
    if(argc!=3 && !mut)throw std::runtime_error("usage FORMAL_PLAN PINNED_GAUGE [--scalar-sign-mutation]");
    std::ifstream src(argv[1],std::ios::binary), b(argv[2],std::ios::binary);
    auto read=[](std::istream& f,void* ptr,size_t n) {
        if(!f.read(reinterpret_cast<char*>(ptr),n))throw std::runtime_error("truncated input");
    };
    char tag[8];
    read(src,tag,8);
    if(std::string(tag,8)!="FKSTRA31")throw std::runtime_error("formal plan magic");
    uint32_t n;
    read(src,&n,4);
    if(n!=45705)throw std::runtime_error("formal plan count");
    read(b,tag,8);
    if(std::string(tag,8)!="FKDUA301")throw std::runtime_error("gauge fixture magic");
    uint32_t skip[3]; read(b,skip,sizeof(skip));
    std::array<int8_t,12*S> g;
    std::array<Lift,V*V*S> l;
    read(b,g.data(),sizeof(g)); read(b,l.data(),sizeof(l));
    for(int a=0;a<=V;++a) {
        unsigned seen=0;
        for(int s=0;s<S;++s) {
            int x=abs(g[a*S+s]);
            if(x<1||x>S||(seen&(1u<<(x-1))))throw std::runtime_error("gamma table");
            seen|=1u<<(x-1);
        }
    }
    for(const Lift& x:l)
        if(x.d<0||x.d>=S||!x.c||abs(x.c)>11)throw std::runtime_error("gauge lift table");
    std::array<std::vector<Term>,3> t;
    __int128 bound=0;
    for(uint32_t i=0;i<n;++i) {
        int32_t x[7]; read(src,x,sizeof(x));
        if(x[0]<0||x[0]>=2048||x[1]<0||x[1]>2||x[2]<0||x[2]>=2048||
           x[3]<0||x[3]>=2048||x[4]<0||x[4]>V||x[5]<0||x[5]>V||
           x[6]==0||llabs(int64_t(x[6]))>1000000)throw std::runtime_error("formal term");
        int kind=x[1];
        if((kind<=1&&x[4]>=V)||(kind==1&&x[5]>=V)||(kind==2&&(x[4]!=V||x[5]!=V)))
            throw std::runtime_error("formal term kind");
        t[kind].push_back({ordinal(x[0]),x[2],x[3],x[4],x[5],x[6]});
        bound+=__int128(llabs(int64_t(x[6])))*V*S*S*11*24*4;
    }
    if(src.peek()!=EOF || bound>std::numeric_limits<int64_t>::max())
        throw std::runtime_error("input length or signed integer capacity");
    CU(cudaMemcpyToSymbol(gamma_literal,g.data(),sizeof(g)));
    CU(cudaMemcpyToSymbol(lift,l.data(),sizeof(l)));
    Term* dev[3];
    for(int k=0;k<3;k++) {
        if(t[k].empty())throw std::runtime_error("empty term family");
        CU(cudaMalloc(&dev[k],t[k].size()*sizeof(Term)));
        CU(cudaMemcpy(dev[k],t[k].data(),t[k].size()*sizeof(Term),cudaMemcpyHostToDevice));
    }
    int8_t *w,*lg;
    unsigned long long *m,*top,*nnz;
    CU(cudaMalloc(&w,2048*S)); CU(cudaMalloc(&lg,V*S));
    CU(cudaMalloc(&m,size_t(A3_ROWS)*ROWS*sizeof(*m)));
    CU(cudaMemset(m,0,size_t(A3_ROWS)*ROWS*sizeof(*m)));
    CU(cudaMalloc(&top,A3_ROWS*sizeof(*top))); CU(cudaMemset(top,0,A3_ROWS*sizeof(*top)));
    CU(cudaMalloc(&nnz,A3_ROWS*sizeof(*nnz))); CU(cudaMemset(nnz,0,A3_ROWS*sizeof(*nnz)));
    cudaEvent_t start,end;
    CU(cudaEventCreate(&start)); CU(cudaEventCreate(&end));
    CU(cudaEventRecord(start));
    tables<<<2048*S/256,256>>>(w,lg);
    apply<0><<<(t[0].size()*S*S*V+255)/256,256>>>(dev[0],t[0].size(),w,lg,m,false);
    apply<1><<<(t[1].size()*S*V+255)/256,256>>>(dev[1],t[1].size(),w,lg,m,false);
    apply<2><<<(t[2].size()*S*V+255)/256,256>>>(dev[2],t[2].size(),w,lg,m,mut);
    peaks<<<dim3(256,A3_ROWS),256>>>(reinterpret_cast<const long long*>(m),top,nnz);
    CU(cudaGetLastError()); CU(cudaEventRecord(end)); CU(cudaEventSynchronize(end));
    float ms=0; CU(cudaEventElapsedTime(&ms,start,end));
    std::cerr<<"cuda_ms "<<ms<<"\n";
    std::array<unsigned long long,A3_ROWS> hmax,hcnt;
    CU(cudaMemcpy(hmax.data(),top,sizeof(hmax),cudaMemcpyDeviceToHost));
    CU(cudaMemcpy(hcnt.data(),nnz,sizeof(hcnt),cudaMemcpyDeviceToHost));
    std::cout<<"A3_rows "<<A3_ROWS<<" coefficients_per_row "<<ROWS<<" bound "<<wide(bound)<<"\n";
    for(int i=0;i<A3_ROWS;++i)std::cout<<i<<" "<<hcnt[i]<<" "<<hmax[i]<<"\n";
    for(auto ptr:dev)CU(cudaFree(ptr));
    CU(cudaFree(w)); CU(cudaFree(lg)); CU(cudaFree(m)); CU(cudaFree(top)); CU(cudaFree(nnz));
    CU(cudaEventDestroy(start)); CU(cudaEventDestroy(end));
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
