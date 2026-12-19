// Merge already compiled A3 tables, rebasing only the source-coordinate index.
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Path=std::filesystem::path;
struct Edge{uint32_t operand,source;int32_t phase;};
struct Frame{uint32_t word,slot,scale;};
static_assert(sizeof(Edge)==12 && sizeof(Frame)==12);

template<class T> std::vector<T> read_vec(const Path& f){
    const auto b=std::filesystem::file_size(f);
    if(b%sizeof(T))throw std::runtime_error("unaligned operand: "+f.string());
    std::vector<T> x(b/sizeof(T));
    std::ifstream h(f,std::ios::binary);
    if(!h.read(reinterpret_cast<char*>(x.data()),b))throw std::runtime_error("short operand: "+f.string());
    return x;
}
template<class T> void put(std::ofstream& h,const std::vector<T>& x){
    if(!h.write(reinterpret_cast<const char*>(x.data()),x.size()*sizeof(T)))
        throw std::runtime_error("output failure");
}

struct Pack{
    std::vector<uint64_t> offsets;
    std::vector<uint32_t> words;
    std::vector<Frame> source;
    std::ifstream edges;
    uint32_t base=0;
    size_t at=0;
    Pack(const Path& d):
        offsets(read_vec<uint64_t>(d/"A3-route-offsets.u64")),
        words(read_vec<uint32_t>(d/"A3-words.u32")),
        source(read_vec<Frame>(d/"source-keys.u32")),
        edges(d/"A3-routes.bin",std::ios::binary) {
        if(!edges||offsets.size()!=words.size()+1 || offsets.front()!=0 ||
           !std::is_sorted(offsets.begin(),offsets.end())||
           offsets.back()>std::numeric_limits<uint64_t>::max()/sizeof(Edge) ||
           offsets.back()*sizeof(Edge)!=std::filesystem::file_size(d/"A3-routes.bin"))
            throw std::runtime_error("invalid route stream: "+d.string());
    }
};
int main(int argc,char** argv) try{
    if(argc<4)throw std::runtime_error("usage: route-merge out-dir input-dir input-dir [...]");
    const Path out=argv[1];
    auto words=read_vec<uint32_t>(out/"A3-words.u32");
    auto source=read_vec<Frame>(out/"source-keys.u32");
    auto phase=read_vec<int32_t>(out/"B-imag.i32");
    if(phase.size()!=1024||source.size()>UINT32_MAX)throw std::runtime_error("invalid source dimensions");
    std::unordered_map<uint32_t,size_t> index;
    for(size_t i=0;i<words.size();++i)if(!index.emplace(words[i],i).second)
        throw std::runtime_error("duplicate output word");
    std::vector<Pack> parts;
    size_t cursor=0;
    for(int j=2;j<argc;++j) {
        auto& p=parts.emplace_back(argv[j]);
        if(read_vec<int32_t>(Path(argv[j])/"B-imag.i32")!=phase)
            throw std::runtime_error("different Clifford contraction phase");
        if(cursor+p.source.size()>source.size())throw std::runtime_error("source overflow");
        if(!std::equal(p.source.begin(),p.source.end(),source.begin()+cursor,
            [](const Frame& a,const Frame& b){return a.word==b.word&&a.slot==b.slot&&a.scale==b.scale;}))
            throw std::runtime_error("source differs from exact concatenation");
        p.base=cursor;cursor+=p.source.size();
        size_t prev=0;bool first=true;
        for(auto k:p.words){
            const auto t=index.at(k);
            if(!first&&t<=prev)throw std::runtime_error("route stream is not a target subsequence");
            prev=t;first=false;
        }
    }
    if(cursor!=source.size())throw std::runtime_error("uncovered source coordinates");
    std::vector<uint64_t> O{0};
    std::vector<Edge> tmp;
    std::ofstream f(out/"A3-routes.bin.partial",std::ios::binary);
    size_t max=0;
    for(auto k:words){
        size_t count=0;
        for(auto& p:parts)if(p.at<p.words.size()&&p.words[p.at]==k){
            const auto n=p.offsets[p.at+1]-p.offsets[p.at]; ++p.at;
            tmp.resize(n);
            if(n&&!p.edges.read(reinterpret_cast<char*>(tmp.data()),n*sizeof(Edge)))
                throw std::runtime_error("short route leg");
            for(auto& q:tmp) {
                if(q.source>=p.source.size()||q.operand>=320*(4960+32)+497||
                   !q.phase||q.phase<-4||q.phase>4)throw std::runtime_error("invalid route leg");
                q.source+=p.base;
            }
            if(n)put(f,tmp);
            count+=n;
        }
        O.push_back(O.back()+count);max=std::max(max,count);
    }
    for(auto& p:parts)if(p.at!=p.words.size()||p.edges.peek()!=EOF)
        throw std::runtime_error("uncovered route data");
    f.close();
    if(!f)throw std::runtime_error("route close failed");
    std::ofstream off(out/"A3-route-offsets.u64.partial",std::ios::binary);
    put(off,O);off.close();
    if(!off)throw std::runtime_error("offset close failed");
    std::filesystem::rename(out/"A3-routes.bin.partial",out/"A3-routes.bin");
    std::filesystem::rename(out/"A3-route-offsets.u64.partial",out/"A3-route-offsets.u64");
    std::cout<<"{\"parts\":"<<parts.size()<<",\"source_coordinates\":"<<cursor
             <<",\"A3_words\":"<<words.size()<<",\"routes\":"<<O.back()
             <<",\"max_routes_per_word\":"<<max<<"}\n";
    return 0;
}catch(const std::exception& e){
    std::cerr<<e.what()<<'\n';return 2;
}
