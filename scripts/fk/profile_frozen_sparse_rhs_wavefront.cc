// Inspect exact saved sparse dependencies before committing device memory.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
template<class T> void read(std::istream& f,T* x,size_t n) {
    if(n&&!f.read(reinterpret_cast<char*>(x),sizeof(T)*n))throw std::runtime_error("short packet");
}
void tag(std::istream& f,const char* s) {
    char b[8];read(f,b,8);
    if(std::memcmp(b,s,8))throw std::runtime_error("bad header");
}
void count(std::vector<uint32_t>& h,uint32_t n) {
    if(h.size()<=n)h.resize(n+1);
    ++h[n];
}
void histogram(const char* label,const std::vector<uint32_t>& v) {
    uint64_t singleton=0,narrow=0,wide=0,pivot=0;
    for(auto k:v) {
        singleton+=k==1;
        narrow+=k>0&&k<32;
        wide+=k>=256;
        pivot+=k;
    }
    std::cout<<"\""<<label<<"\":{\"max_depth\":"<<v.size()-1
        <<",\"work_rows\":"<<pivot<<",\"largest_wavefront\":"<<*std::max_element(v.begin(),v.end())
        <<",\"singleton_levels\":"<<singleton<<",\"levels_below_one_warp\":"<<narrow
        <<",\"levels_at_least_one_256_thread_block\":"<<wide<<"}";
}
int main(int argc,char* argv[])try {
    if(argc!=3)throw std::runtime_error("usage: rhs.trace basis.plan");
    std::ifstream t(argv[1],std::ios::binary);tag(t,"FKRHS001");
    uint32_t a[6];read(t,a,6);
    const auto p=a[0],m=a[1],n=a[2],r=a[3],nr=a[4],nc=a[5];
    if(p!=257||!r||r>std::min(m,n)||nr>m-r||nc>n-r)throw std::runtime_error("invalid trace dimensions");
    std::vector<uint32_t> d(m,1),f,b,g,stamp(m,UINT32_MAX);
    std::vector<uint64_t> item;
    uint64_t updates=0;
    for(uint32_t i=0;i<r;++i) {
        uint32_t h[3];read(t,h,3);
        auto k=h[0];
        if(k>=m||!d[k]||!h[1]||h[1]>=p||h[2]>m-i-1)throw std::runtime_error("bad trace pivot");
        const auto z=d[k];d[k]=0;count(f,z);
        item.resize(h[2]);read(t,item.data(),item.size());
        updates+=item.size();
        for(uint64_t s:item) {
            auto u=s>>16,v=s&65535;
            if(u>=m||!d[u]||v==0||v>=p||stamp[u]==i)throw std::runtime_error("bad trace entry");
            stamp[u]=i; d[u]=std::max(d[u],z+1);
        }
    }
    uint64_t last=0;
    for(uint32_t i=0;i<nr;++i) {
        uint64_t s;read(t,&s,1);
        auto j=s>>16;
        if(j>=m||!d[j]||(i&&j<=last)||!(s&65535)||(s&65535)>=p)
            throw std::runtime_error("bad tail representative");
        count(g,d[j]);last=j;
    }
    if(t.peek()!=EOF)throw std::runtime_error("trailing trace");
    std::ifstream q(argv[2],std::ios::binary);tag(q,"FKPEEL01");
    uint32_t h[4];read(q,h,4);
    if(h[0]!=p||h[1]!=n||h[2]!=r||h[3]!=nc)throw std::runtime_error("invalid plan dimensions");
    std::vector<uint32_t> piv(r),free(n-r),seen(n,UINT32_MAX);
    std::vector<uint64_t> flat;
    std::vector<size_t> ptr{0};
    for(uint32_t i=0;i<r;++i) {
        uint32_t e[2];read(q,e,2);
        if(e[0]>=n||seen[e[0]]!=UINT32_MAX||e[1]>=n-i)throw std::runtime_error("bad plan pivot");
        piv[i]=e[0];seen[e[0]]=i;
        item.resize(e[1]);read(q,item.data(),item.size());flat.insert(flat.end(),item.begin(),item.end());ptr.push_back(flat.size());
    }
    read(q,free.data(),free.size());
    if(q.peek()!=EOF)throw std::runtime_error("trailing plan");
    d.assign(n,UINT32_MAX);
    for(auto j:free) {
        if(j>=n||seen[j]!=UINT32_MAX||d[j]!=UINT32_MAX)throw std::runtime_error("bad free coordinate");
        d[j]=0;
    }
    for(uint32_t i=r;i--;) {
        uint32_t depth=1;
        for(auto j=ptr[i];j<ptr[i+1];++j) {
            auto u=flat[j]>>16,v=flat[j]&65535;
            if(u>=n||!v||v>=p||d[u]==UINT32_MAX)throw std::runtime_error("bad triangular dependency");
            depth=std::max(depth,d[u]+1);
        }
        d[piv[i]]=depth;count(b,depth);
    }
    std::cout<<"{\"prime\":"<<p<<",\"rows\":"<<m<<",\"columns\":"<<n<<",\"sparse_rank\":"<<r
        <<",\"forward_edges\":"<<updates<<",\"backward_edges\":"<<flat.size()<<",";
    histogram("forward_pivots",f);std::cout<<",";
    histogram("forward_tail_before_all_pivots_finish",g);std::cout<<",";
    histogram("backward_pivots",b);std::cout<<"}\n";
    return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}
