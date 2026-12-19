#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>
namespace {
constexpr int P=65521;
constexpr uint64_t MOVE_CAP=15000000, CACHE_CAP=2000000;
using U=uint32_t;
using K=uint64_t;
using Edge=std::pair<int,int>;
struct Stop:std::runtime_error{
    size_t node; U mask; Stop(const char* s,size_t n,U m):std::runtime_error(s),node(n),mask(m){}
};
struct Eval {
    std::array<std::array<std::vector<Edge>,32>,5> roots;
    std::vector<Edge> tree;
    std::unordered_map<U,int> high;
    std::unordered_map<K,int> memo;
    uint64_t moves=0,qcount=0,hits=0;
    int value(int n,U m) {
        if (!n) {
            auto p=high.find(m);
            return p==high.end()?0:p->second;
        }
        K key=(K(n)<<32)|m;
        auto p=memo.find(key);
        if (p!=memo.end()) {++hits;return p->second;}
        auto [par,r]=tree.at(n);
        int64_t s=0;
        for (U b=m;b;b&=b-1) {
            int j=__builtin_ctz(b);
            U o=m^(1u<<j);
            for (auto [i,c]:roots[r][j]) {
                U bit=1u<<i;
                if (o&bit)continue;
                if (++moves>MOVE_CAP)throw Stop("dual-move-cap",n,m);
                auto npos=__builtin_popcount(o & (bit-1));
                auto jpos=__builtin_popcount(o & ((1u<<j)-1));
                int x=value(par,o|bit);
                s += ((npos+jpos)&1 ? -1:1)*int64_t(c)*x;
            }
        }
        s%=P;if(s<0)s+=P;
        if (memo.size()==CACHE_CAP)throw Stop("dual-cache-cap",n,m);
        memo.emplace(key,int(s));
        return int(s);
    }
};
}
int main(int argc,char**argv){
    int degree=argc==2?std::stoi(argv[1]):10;
    if(degree!=9&&degree!=10)return 2;
    Eval e;
    try {
        int n,r,h,q;
        if(!(std::cin>>n>>r>>h>>q)||n<1||r<1||r>100||h<1||q<0)return 2;
        for(auto &R:e.roots)for(auto &v:R){
            int j;std::cin>>j;if(j<0||j>32)return 2;
            while(j--){int i,c;std::cin>>i>>c;if(i<0||i>31||c<1||c>=P)return 2;v.emplace_back(i,c);}
        }
        for(int i=0;i<n;++i){
            int j,g;std::cin>>j>>g;
            if(i ? (j<0 || j>=i || g<0 || g>4):(j!=-1||g!=-1))return 2;
            e.tree.emplace_back(j,g);
        }
        for(int i=0;i<h;++i){
            U m;int c;std::cin>>m>>c;
            if(c<1||c>=P||__builtin_popcount(m)!=degree||!e.high.emplace(m,c).second)return 2;
        }
        std::vector<int64_t> val(r,0);
        for(int i=0;i<q;++i){
            int n0,j,c;U m;std::cin>>j>>n0>>m>>c;
            if(j<0||j>=r||n0<0||n0>=n||c<1||c>=P||__builtin_popcount(m)!=degree)return 2;
            val[j]=(val[j]+int64_t(c)*e.value(n0,m))%P;
            ++e.qcount;
        }
        if(!std::cin)return 2;
        std::cout<<"ok "<<e.moves<<" "<<e.memo.size()<<" "<<e.hits<<" "<<e.qcount<<"\n";
        for(auto x:val)std::cout<<x<<" ";
        std::cout<<"\n";return 0;
    } catch(const Stop&x) {
        std::cout<<x.what()<<" "<<e.moves<<" "<<e.memo.size()<<" "<<e.hits<<" "<<e.qcount
                 <<" "<<x.node<<" "<<x.mask<<"\n";return 0;
    }
}
