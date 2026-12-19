// Exact factored native evaluation of a small number of right covectors.
// Move and memo caps match the existing exact exterior transpose.
#include <array>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
constexpr uint64_t MOVE_CAP=15000000,CACHE_CAP=2000000;
using U=uint32_t; using K=uint64_t; using Z=mpz_class;
using Pair=std::pair<int,int>;
struct Stop:std::runtime_error {
    int n; U m;
    Stop(const char* why,int n_,U m_):std::runtime_error(why),n(n_),m(m_){}
};
struct Eval {
    std::array<std::array<std::vector<Pair>,32>,5> roots;
    std::vector<Pair> tree;
    std::unordered_map<U,Z> high;
    std::unordered_map<K,Z> memo;
    uint64_t moves=0,hits=0;
    Z zero=0;
    const Z& value(int n,U m) {
        if(!n) {
            auto p=high.find(m);
            return p==high.end()?zero:p->second;
        }
        K k=(K(n)<<32)|m;
        auto p=memo.find(k);if(p!=memo.end()){++hits;return p->second;}
        auto [par,r]=tree.at(n);
        Z x=0;
        for(U b=m;b;b&=b-1) {
            int j=__builtin_ctz(b); U o=m^(1u<<j);
            for(auto [i,s]:roots[r][j]) {
                U bit=1u<<i;
                if(o&bit)continue;
                if(++moves>MOVE_CAP)throw Stop("exact-dual-move-cap",n,m);
                int parity=__builtin_popcount(o&(bit-1))+__builtin_popcount(o&((1u<<j)-1));
                if(s==((parity&1)?-1:1))x+=value(par,o|bit);
                else x-=value(par,o|bit);
            }
        }
        if(memo.size()==CACHE_CAP)throw Stop("exact-dual-cache-cap",n,m);
        return memo.emplace(k,std::move(x)).first->second;
    }
};
struct ProjectionTerm {int n; Z re,im;};
}
int main() {
    Eval e;
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        int nt,nh,np,nq;
        if(!(std::cin>>nt>>nh>>np>>nq)||nt<1||nh<1||np<1||nq<0)return 2;
        for(auto &R:e.roots)for(auto &v:R){
            int j;std::cin>>j;if(j<0||j>32)return 2;
            while(j--){int i,c;std::cin>>i>>c;if(i<0||i>31||(c!=1&&c!=-1))return 2;v.emplace_back(i,c);}
        }
        for(int i=0;i<nt;++i){
            int j,g;std::cin>>j>>g;
            if(i ? (j<0||j>=i||g<0||g>4):(j!=-1||g!=-1))return 2;
            e.tree.emplace_back(j,g);
        }
        for(int i=0;i<nh;++i){
            U m;Z c;std::cin>>m>>c;
            if(c==0||__builtin_popcount(m)!=9||!e.high.emplace(m,std::move(c)).second)return 2;
        }
        std::vector<std::vector<ProjectionTerm>> p(np);
        for(auto &P:p){
            int k;std::cin>>k;if(k<0||k>nt)return 2;
            while(k--){
                ProjectionTerm a;std::cin>>a.n>>a.re>>a.im;
                if(a.n<0||a.n>=nt||(a.re==0&&a.im==0))return 2;
                P.push_back(std::move(a));
            }
        }
        std::vector<std::pair<Z,Z>> out(nq);
        for(int i=0;i<nq;++i){
            int a;U m;std::cin>>a>>m;if(a<0||a>=np||__builtin_popcount(m)!=9)return 2;
            for(auto &t:p[a]){
                const auto& c=e.value(t.n,m);
                if(t.re!=0)mpz_addmul(out[i].first.get_mpz_t(),c.get_mpz_t(),t.re.get_mpz_t());
                if(t.im!=0)mpz_addmul(out[i].second.get_mpz_t(),c.get_mpz_t(),t.im.get_mpz_t());
            }
        }
        if(!std::cin)return 2;
        std::cout<<"ok "<<e.moves<<" "<<e.memo.size()<<" "<<e.hits<<" "<<nq<<"\n";
        for(auto& v:out)std::cout<<v.first<<" "<<v.second<<"\n";
        return 0;
    } catch(const Stop& x) {
        std::cout<<x.what()<<" "<<e.moves<<" "<<e.memo.size()<<" "<<e.hits<<" "<<x.n<<" "<<x.m<<"\n";
        return 0;
    }
}
