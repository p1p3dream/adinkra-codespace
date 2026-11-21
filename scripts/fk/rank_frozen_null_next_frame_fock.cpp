// Exact sparse rank for the 16 independently graded active-Fock sectors.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <string>
#include <vector>

constexpr uint32_t P=65537;
struct Atom { uint8_t d,j; uint32_t c; };
struct RawRow { uint32_t ordinal,tag; std::vector<Atom> terms; };
using Pair=std::pair<uint16_t,uint32_t>;
static uint32_t mul(uint32_t a,uint32_t b) { return uint64_t(a)*b%P; }
static uint32_t inv(uint32_t a) {
    uint32_t z=1;
    for(uint32_t j=P-2;j;j>>=1) { if(j&1) z=mul(z,a); a=mul(a,a); }
    return z;
}
static int focktag(int m) {
    int t=0; for(int j=0;j<8;++j) if((m>>j)&1) t^=j;
    return t;
}
struct Input {
    std::vector<uint8_t> tags;
    std::vector<RawRow> rows;
};
static Input load(const char* path) {
    std::ifstream in(path,std::ios::binary);
    auto read=[&](void* p,std::size_t n) {
        if(!in.read(static_cast<char*>(p),n)) throw std::runtime_error("short input");
    };
    char magic[8]; read(magic,8);
    if(std::string(magic,8)!="FKNULF01") throw std::runtime_error("magic");
    uint32_t n,rows,prime; read(&n,4);read(&rows,4);read(&prime,4);
    if(!n||n>144||!rows||rows>6000||prime!=P) throw std::runtime_error("shape");
    Input out;
    out.tags.resize(n);
    read(out.tags.data(),n);
    for(auto t:out.tags) if(t>=32) throw std::runtime_error("frame tag");
    std::array<bool,6000> seen{};
    for(uint32_t i=0;i<rows;++i) {
        RawRow r;
        uint32_t len; read(&r.ordinal,4);read(&r.tag,4);read(&len,4);
        if(r.ordinal>=seen.size()||seen[r.ordinal]||r.tag>=32||!len||len>16*n)
            throw std::runtime_error("row");
        seen[r.ordinal]=true;
        for(uint32_t j=0;j<len;++j) {
            Atom a; read(&a.d,1);read(&a.j,1);read(&a.c,4);
            if(a.d>=16||a.j>=n||!a.c||a.c>=P||(out.tags[a.j]^a.d)!=r.tag)
                throw std::runtime_error("row atom");
            r.terms.push_back(a);
        }
        out.rows.push_back(std::move(r));
    }
    if(in.peek()!=EOF) throw std::runtime_error("trailing input");
    return out;
}

static void run(const Input& in,int sector,int parity,uint32_t root,std::ostream& out,std::ostream& bases) {
    const int Columns=static_cast<int>(in.tags.size())*16;
    std::array<std::array<std::vector<int>,2>,8> bucket{};
    std::array<uint16_t,256> offset{};
    for(int m=0;m<256;++m) {
        auto& b=bucket[focktag(m)][std::popcount(static_cast<unsigned>(m))&1];
        offset[m]=b.size(); b.push_back(m);
    }
    for(auto& by_parity:bucket) for(auto& b:by_parity)
        if(b.size()!=16) throw std::runtime_error("fock grading");
    std::vector<std::vector<Pair>> pivots(Columns);
    std::vector<uint32_t> work(Columns);
    std::vector<int> pivot_order;
    std::vector<std::array<uint32_t,3>> selected;
    uint32_t product=1;
    uint64_t visits=0,updates=0;
    for(const auto& r:in.rows) {
        for(int m:bucket[sector^((r.tag>>1)&7)][parity^1]) {
            ++visits;
            std::fill(work.begin(),work.end(),0);
            int start=Columns;
            for(auto a:r.terms) {
                int j=a.d>>1;
                const int ib=m^(1<<j);
                int minus=std::popcount(static_cast<unsigned>(m&((1<<j)-1)))&1;
                uint32_t c=a.c;
                if(a.d&1) { c=mul(c,root); minus^=((m>>j)&1)^1; }
                if(minus) c=P-c;
                if((focktag(ib)^((in.tags[a.j]>>1)&7))!=sector)
                    throw std::runtime_error("wrong sector");
                int col=16*a.j+offset[ib];
                uint32_t v=work[col]+c;
                work[col]=v<P?v:v-P;
                start=std::min(start,col);
            }
            for(int col=start;col<Columns;++col) {
                const auto v=work[col];
                if(!v) continue;
                auto& pivot=pivots[col];
                if(pivot.empty()) {
                    auto d=inv(v);
                    for(int k=col;k<Columns;++k) if(work[k])
                        pivot.emplace_back(static_cast<uint16_t>(k),mul(work[k],d));
                    pivot_order.push_back(col);
                    selected.push_back({r.ordinal,static_cast<uint32_t>(m),static_cast<uint32_t>(col)});
                    product=mul(product,v);
                    break;
                }
                updates+=pivot.size();
                for(auto [k,c]:pivot) {
                    const auto delta=mul(c,v);
                    work[k]=work[k]>=delta?work[k]-delta:work[k]+P-delta;
                }
            }
            if(selected.size()==Columns) break;
        }
        if(selected.size()==Columns) break;
    }
    int swaps=0;
    for(std::size_t j=0;j<pivot_order.size();++j)
        for(std::size_t i=0;i<j;++i) swaps^=(pivot_order[i]>pivot_order[j]);
    const auto det=swaps?P-product:product;
    out<<sector<<" "<<parity<<" "<<root<<" "<<selected.size()<<" "<<det<<" "<<visits<<" "<<updates<<"\n";
    for(auto [row,mask,col]:selected)out<<row<<" "<<mask<<" "<<col<<"\n";
    bases<<sector<<" "<<parity<<" "<<root<<" "<<Columns-selected.size()<<"\n";
    for(int free=0;free<Columns;++free) if(pivots[free].empty()) {
        std::fill(work.begin(),work.end(),0);
        work[free]=1;
        for(int col=Columns-1;col>=0;--col) if(!pivots[col].empty()) {
            uint32_t v=0;
            for(auto [k,c]:pivots[col]) if(k!=col&&work[k]) {
                const auto term=mul(c,work[k]);
                v+=term; if(v>=P) v-=P;
            }
            work[col]=v?P-v:0;
        }
        int count=std::count_if(work.begin(),work.end(),[](uint32_t v){return v!=0;});
        bases<<free<<" "<<count<<"\n";
        for(int i=0;i<Columns;++i) if(work[i]) bases<<i<<" "<<work[i]<<"\n";
    }
    std::cerr<<"sector "<<sector<<" parity "<<parity<<" root "<<root<<" rank "
             <<selected.size()<<" determinant "<<det<<" visits "<<visits<<"\n";
}

int main(int argc,char** argv) try {
    if(argc<3||argc>6) throw std::runtime_error("usage INPUT OUT [ROOT [SECTOR [PARITY]]]");
    const auto in=load(argv[1]);
    const int Columns=static_cast<int>(in.tags.size())*16;
    std::ofstream out(argv[2]), bases(std::string(argv[2])+".kernel");
    if(!out||!bases) throw std::runtime_error("output");
    const uint32_t root=argc>=4?std::stoul(argv[3]):256;
    const int s0=argc>=5?std::stoi(argv[4]):0, s1=argc>=5?s0+1:8;
    const int p0=argc>=6?std::stoi(argv[5]):0, p1=argc>=6?p0+1:2;
    if((root!=256&&root!=P-256)||s0<0||s1>8||p0<0||p1>2)
        throw std::runtime_error("bad selector");
    out<<"FKNULR01 "<<P<<" "<<Columns<<"\n";
    bases<<"FKNULK01 "<<P<<" "<<Columns<<"\n";
    for(int s=s0;s<s1;++s) for(int p=p0;p<p1;++p) run(in,s,p,root,out,bases);
    if(!out||!bases) throw std::runtime_error("write failed");
} catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
