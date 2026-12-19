#include <array>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>
namespace {
constexpr uint64_t MOVE_CAP=15000000, CACHE_CAP=2000000;
using U=uint32_t;using K=uint64_t;using E=std::pair<int,int>;
using T=mpz_class;
struct Stop:std::runtime_error{
    size_t node;U mask;Stop(const char* s,size_t n,U m):std::runtime_error(s),node(n),mask(m){}
};
struct Eval {
    std::array<std::array<std::vector<E>,32>,5> roots;
    std::vector<E> tree;
    std::unordered_map<U,T> high;
    std::unordered_map<K,T> memo;
    uint64_t moves=0,qcount=0,hits=0;
    const T zero=0;
    const T& value(int n,U m) {
        if(!n){
            auto p=high.find(m);return p==high.end()?zero:p->second;
        }
        K key=(K(n)<<32)|m;
        auto p=memo.find(key);
        if(p!=memo.end()){++hits;return p->second;}
        auto [par,r]=tree.at(n);
        T s=0;
        for(U b=m;b;b&=b-1){
            int j=__builtin_ctz(b);U o=m^(1u<<j);
            for(auto [i,c]:roots[r][j]){
                U bit=1u<<i;if(o&bit)continue;
                if(++moves>MOVE_CAP)throw Stop("exact-dual-move-cap",n,m);
                auto sub=__builtin_popcount(o&(bit-1))+__builtin_popcount(o&((1u<<j)-1));
                auto& v=value(par,o|bit);
                if(c==((sub&1)?-1:1))s+=v;else s-=v;
            }
        }
        if(memo.size()==CACHE_CAP)throw Stop("exact-dual-cache-cap",n,m);
        return memo.emplace(key,std::move(s)).first->second;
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
            while(j--){int i,c;std::cin>>i>>c;if(i<0||i>31||(c!=1&&c!=-1))return 2;v.emplace_back(i,c);}
        }
        for(int i=0;i<n;++i){
            int j,g;std::cin>>j>>g;
            if(i ? (j<0 || j>=i || g<0 || g>4):(j!=-1||g!=-1))return 2;
            e.tree.emplace_back(j,g);
        }
        for(int i=0;i<h;++i){
            U m;T c;std::cin>>m>>c;
            if(c==0||__builtin_popcount(m)!=degree||!e.high.emplace(m,std::move(c)).second)return 2;
        }
        std::vector<std::pair<T,T>> val(r,{T(0),T(0)});
        for(int i=0;i<q;++i){
            int t,j;U m;T a,b;std::cin>>j>>t>>m>>a>>b;
            if(j<0||j>=r||t<0||t>=n||(a==0&&b==0)||__builtin_popcount(m)!=degree)return 2;
            auto& c=e.value(t,m);
            if(a!=0)mpz_addmul(val[j].first.get_mpz_t(),c.get_mpz_t(),a.get_mpz_t());
            if(b!=0)mpz_addmul(val[j].second.get_mpz_t(),c.get_mpz_t(),b.get_mpz_t());
            ++e.qcount;
        }
        if(!std::cin)return 2;
        std::cout<<"ok "<<e.moves<<" "<<e.memo.size()<<" "<<e.hits<<" "<<e.qcount<<"\n";
        for(auto& v:val)std::cout<<v.first<<" "<<v.second<<"\n";
        return 0;
    }catch(const Stop&x){
        std::cout<<x.what()<<" "<<e.moves<<" "<<e.memo.size()<<" "<<e.hits<<" "<<e.qcount
                 <<" "<<x.node<<" "<<x.mask<<"\n";return 0;
    }
}
