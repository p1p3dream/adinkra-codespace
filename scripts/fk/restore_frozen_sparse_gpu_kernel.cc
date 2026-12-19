// Restore a compact GPU field kernel and independently check the original sparse rows.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifndef FK_RANK_PRIME
#define FK_RANK_PRIME 257
#endif
constexpr unsigned P=FK_RANK_PRIME;
#if FK_RANK_PRIME > 1021
using RowAccumulator=uint64_t;
#else
using RowAccumulator=uint32_t;
#endif
constexpr uint32_t MAX_DOT=std::min<uint64_t>(65535,uint64_t(RowAccumulator(-1))/((P-1)*(P-1)));
template<class T> void read(std::istream& f,T* a,size_t n) {
    if(n&&!f.read(reinterpret_cast<char*>(a),sizeof(T)*n))throw std::runtime_error("short read");
}
template<class T> void write(std::ostream& f,const T* a,size_t n) {
    if(n&&!f.write(reinterpret_cast<const char*>(a),sizeof(T)*n))throw std::runtime_error("short write");
}
void expect(std::istream& f,const char* a) {
    char h[8];read(f,h,8);if(memcmp(h,a,8))throw std::runtime_error("wrong input magic");
}
struct Basis {
    uint32_t n=0,k=0;
    std::vector<uint16_t> data;
    uint16_t* row(uint32_t j) {return &data[(size_t)k*j];}
    void read_file(const char* p) {
        std::ifstream f(p,std::ios::binary);uint32_t h[3];expect(f,"FKBAS001");read(f,h,3);
        if(h[0]!=P || !h[1] || !h[2] || h[2]>h[1])throw std::runtime_error("bad basis dimensions");
        n=h[1];k=h[2];data.resize((size_t)n*k);read(f,data.data(),data.size());
        if(f.peek()!=EOF || *std::max_element(data.begin(),data.end())>=P)throw std::runtime_error("bad basis body");
    }
    void write_file(const char* p) {
        std::ofstream f(p,std::ios::binary);uint32_t h[]={P,n,k};
        write(f,"FKBAS001",8);write(f,h,3);write(f,data.data(),data.size());f.close();
        if(!f)throw std::runtime_error("cannot close basis");
    }
};
std::vector<uint32_t> restore(Basis& X,const char* plan,const char* compact) {
    std::ifstream f(plan,std::ios::binary);expect(f,"FKPEEL01");
    uint32_t h[4];read(f,h,4);
    uint32_t n=h[1],r=h[2],live=h[3];
    if(h[0]!=P||!n||r>n||live>n-r)throw std::runtime_error("bad peel header");
    std::vector<uint32_t> loc(r),free(n-r),order(n,UINT32_MAX);
    std::vector<uint64_t> ptr{0},cells,a;
    for(uint32_t i=0;i<r;++i) {
        uint32_t b[2];read(f,b,2);
        if(b[0]>=n||order[b[0]]!=UINT32_MAX||b[1]>MAX_DOT)throw std::runtime_error("bad peel pivot");
        loc[i]=b[0];order[b[0]]=i;
        a.resize(b[1]);read(f,a.data(),a.size());cells.insert(cells.end(),a.begin(),a.end());ptr.push_back(cells.size());
    }
    read(f,free.data(),free.size());if(f.peek()!=EOF)throw std::runtime_error("trailing plan bytes");
    for(uint32_t i=0;i<n-r;++i) {
        auto j=free[i];if(j>=n||order[j]!=UINT32_MAX)throw std::runtime_error("bad peel remap");
        order[j]=r+i;
    }
    for(uint32_t i=0;i<r;++i)for(uint64_t j=ptr[i];j<ptr[i+1];++j) {
        auto q=cells[j];if((q>>16)>=n||order[q>>16]<=i||!(q&65535)||(q&65535)>=P)
            throw std::runtime_error("nontriangular peel record");
    }
    Basis Z;Z.read_file(compact);
    if(Z.n!=live)throw std::runtime_error("compact basis does not match remap");
    X.n=n;X.k=Z.k+n-r-live;X.data.assign((size_t)n*X.k,0);
    std::vector<uint32_t> unit;
    for(uint32_t i=0;i<live;++i)std::copy(Z.row(i),Z.row(i)+Z.k,X.row(free[i]));
    // The GPU basis always has an identity block on its ordered free indices.
    for(uint32_t j=0;j<Z.k;++j) {
        uint32_t x=live;
        for(uint32_t i=0;i<live;++i) {
            auto a=Z.row(i);if(a[j]!=1)continue;
            if(std::count(a,a+Z.k,uint16_t(0))==Z.k-1){x=i;break;}
        }
        if(x==live)throw std::runtime_error("compact basis lacks an identity row");
        unit.push_back(free[x]);
    }
    for(uint32_t i=live;i<n-r;++i) {
        X.row(free[i])[Z.k+i-live]=1;unit.push_back(free[i]);
    }
    // Parallelize over disjoint basis-column tiles; the recurrence is
    // otherwise sequential in pivot order. All sums fit in uint32.
    constexpr uint32_t B=32;
    #pragma omp parallel for
    for(uint32_t u=0;u<X.k;u+=B) {
        uint32_t w=std::min(B,X.k-u);
        for(uint32_t i=r;i--;) {
            std::array<RowAccumulator,B> sum{};
            for(uint64_t j=ptr[i];j<ptr[i+1];++j) {
                auto q=cells[j];uint32_t c=q&65535;const uint16_t* row=X.row(q>>16)+u;
                for(uint32_t k=0;k<w;++k)sum[k]+=c*row[k];
            }
            uint16_t* row=X.row(loc[i])+u;
            for(uint32_t k=0;k<w;++k)row[k]=(P-sum[k]%P)%P;
        }
    }
    return unit;
}
uint64_t verify(Basis& X,const char* orig,uint32_t m) {
    std::ifstream f(orig,std::ios::binary);expect(f,"FKRCOO01");uint64_t nnz;read(f,&nnz,1);
    if(nnz>uint64_t(m)*X.n)throw std::runtime_error("bad original size");
    std::vector<uint64_t> a(nnz),ptr(m+1);
    read(f,a.data(),a.size());if(f.peek()!=EOF)throw std::runtime_error("trailing original bytes");
    uint64_t prev=0;
    for(size_t i=0;i<a.size();++i) {
        auto x=a[i]>>16;auto c=a[i]&65535;
        if(x>=uint64_t(m)*X.n||!c||c>=P||(i&&x<=prev))throw std::runtime_error("bad original COO entry");
        ++ptr[x%m+1];prev=x;
    }
    for(uint32_t i=0;i<m;++i) {
        if(ptr[i+1]>MAX_DOT)throw std::runtime_error("dot product exceeds verified bound");
        ptr[i+1]+=ptr[i];
    }
    std::vector<uint64_t> b(nnz);
    { auto pos=ptr;for(auto q:a){auto x=q>>16;b[pos[x%m]++]=((x/m)<<16)|(q&65535);} }
    uint64_t bad=0;
    #pragma omp parallel reduction(+:bad)
    {
        std::vector<RowAccumulator> sum(X.k);
        #pragma omp for schedule(dynamic,512)
        for(uint32_t i=0;i<m;++i) if(ptr[i]!=ptr[i+1]) {
            std::fill(sum.begin(),sum.end(),0);
            for(uint64_t j=ptr[i];j<ptr[i+1];++j) {
                auto q=b[j];uint32_t c=q&65535;const uint16_t* z=X.row(q>>16);
                for(uint32_t k=0;k<X.k;++k)sum[k]+=c*z[k];
            }
            for(auto z:sum)bad+=z%P!=0;
        }
    }
    return bad;
}
int main(int argc,char** argv)try {
    bool only=argc==5&&std::string(argv[1])=="verify";
    if(!only&&argc!=6)throw std::runtime_error("usage: restore rows input.coo basis.plan compact.bin output.bin, or restore verify rows input.coo basis.bin");
    auto start=std::chrono::steady_clock::now();
    auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    unsigned m=std::stoul(argv[only?2:1]);if(!m)throw std::runtime_error("missing original rows");
    Basis X;std::vector<uint32_t> id;
    if(only)X.read_file(argv[4]);else id=restore(X,argv[3],argv[4]);
    double s=sec();
    uint64_t bad=verify(X,argv[only?3:2],m);
    double v=sec()-s;
    if(!only&&!bad)X.write_file(argv[5]);
    std::cout<<"{\"prime\":"<<P<<",\"rows\":"<<m<<",\"columns\":"<<X.n<<",\"basis_columns\":"<<X.k
        <<",\"nonzero_original_residuals\":"<<bad<<",\"restore_seconds\":"<<s
        <<",\"verify_seconds\":"<<v<<",\"independent_identity_rows\":[";
    for(size_t i=0;i<id.size();++i){if(i)std::cout<<',';std::cout<<id[i];}
    std::cout<<"]}\n";return bad?3:0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
