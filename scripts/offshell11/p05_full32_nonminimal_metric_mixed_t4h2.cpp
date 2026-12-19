// Merge six insertions in the full adjoint bra, with all shared slots retained.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
constexpr int P=65521;
using U=std::uint64_t;
struct Move { int j,sg; };
struct Moment { std::array<int,6> a; int coeff; };
Move maps[2][9][32];
int red(long long x) { int n=x%P; return n<0?n+P:n; }
U encode(std::array<int,12>& v, int& sign) {
    std::sort(v.begin(),v.begin()+3);
    std::uint32_t theta=0;
    for(int j=3;j<11;++j) {
        auto bit=std::uint32_t(1)<<v[j];
        if(theta&bit) return 0;
        if(__builtin_popcount(theta>>(v[j]))&1) sign=-sign;
        theta|=bit;
    }
    return U(theta)|(U(v[0])<<32)|(U(v[1])<<37)|(U(v[2])<<42)|(U(v[11])<<47);
}
int main() {
    for(auto& family:maps) for(auto& axis:family) for(auto& m:axis)
        std::cin>>m.j>>m.sg;
    size_t n;
    std::cin>>n;
    std::vector<Moment> mt(n);
    for(auto& m:mt) {
        for(auto& a:m.a) std::cin>>a;
        std::cin>>m.coeff;
    }
    std::cin>>n;
    std::unordered_map<U,int> out;
    out.reserve(400000);
    std::array<int,3> counts{};
    for(size_t it=0;it<n;++it) {
        std::array<int,12> seed{};
        int c;
        for(auto& a:seed) std::cin>>a;
        std::cin>>c;
        for(int a=0;a<12;++a) for(int b=a+1;b<12;++b)
        for(int d=b+1;d<12;++d) for(int e=d+1;e<12;++e)
        for(int f=0;f<12;++f) for(int h=f+1;h<12;++h) {
            const unsigned am=(1<<a)|(1<<b)|(1<<d)|(1<<e);
            const unsigned bm=(1<<f)|(1<<h);
            const unsigned toggled=am^bm;
            if(toggled&((1<<11)|7)) continue;
            int bal=0;
            for(int u=3;u<11;++u)
                if(toggled&(1<<u)) bal+=(seed[u]<16)?1:-1;
            if(bal) continue;
            ++counts[__builtin_popcount(am&bm)];
            const std::array<int,6> pos={a,b,d,e,f,h};
            for(const auto& m:mt) {
                auto vals=seed;
                int sg=1;
                for(int v=0;v<6;++v) {
                    int p=pos[v];
                    auto mv=maps[v>=4][m.a[v]][vals[p]];
                    vals[p]=mv.j;
                    sg*=mv.sg;
                }
                const auto key=encode(vals,sg);
                if(!key) continue;
                auto [iter,ins]=out.try_emplace(key,0);
                iter->second=red(iter->second+1LL*c*m.coeff*sg);
                if(!iter->second) out.erase(iter);
            }
        }
    }
    std::cout<<counts[0]<<" "<<counts[1]<<" "<<counts[2]<<"\n";
    for(auto [k,v]:out) std::cout<<k<<" "<<v<<"\n";
}
