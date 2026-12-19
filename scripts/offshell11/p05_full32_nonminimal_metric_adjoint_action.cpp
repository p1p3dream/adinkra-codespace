// Exact sparse relative-Casimir action on lambda^3 theta^8 spectator cochains.
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <utility>
#include <vector>
#include <algorithm>
#include <cstdlib>
using U=std::uint64_t;
using Map=std::unordered_map<U,int>;
constexpr int P=65521;
constexpr int N=12;
struct Two { int a,b,c; };
std::vector<Two> table[32][32];
int red(long long x) { int y=x%P; return y<0?y+P:y; }
U encode(std::array<int,N> v, int& sign) {
    std::sort(v.begin(),v.begin()+3);
    std::uint32_t theta=0;
    for(int j=3;j<11;++j) {
        std::uint32_t bit=std::uint32_t(1)<<v[j];
        if(theta&bit) return 0;
        if(__builtin_popcount(theta>>(v[j]))&1) sign=-sign;
        theta|=bit;
    }
    return U(theta) | (U(v[0])<<32) | (U(v[1])<<37) | (U(v[2])<<42) | (U(v[11])<<47);
}
std::array<int,N> decode(U k) {
    std::array<int,N> a{};
    for(int j=0;j<3;++j) a[j]=(k>>(32+5*j))&31;
    a[11]=(k>>47)&31;
    std::uint32_t th=std::uint32_t(k);
    for(int j=3;j<11;++j) { a[j]=__builtin_ctz(th);th&=th-1; }
    return a;
}
void add(Map& m,U k,int v) {
    if(k==0 || v==0) return;
    auto res=m.try_emplace(k,v);
    if(!res.second) {
        int x=res.first->second+v;
        if(x>=P) x-=P;
        if(x==0) m.erase(res.first);
        else res.first->second=x;
    }
}
void report(int step,const Map& m) {
    long long s1=0,s2=0;
    for (auto [k,c]:m) {
        s1+=1LL*(k%P)*c;
        s2+=1LL*(k%(P-2))*c;
    }
    std::cout<<step<<" "<<m.size()<<" full "<<red(s1)<<" "<<red(s2)<<"\n";
}
int main(int argc, char** argv) {
    const size_t cap=argc>1?std::strtoull(argv[1],nullptr,10):1000000;
    const int max_steps=argc>2?std::atoi(argv[2]):6;
    const int nops=argc>3?std::atoi(argv[3]):18;
    const int inv2=(P+1)/2;
    int o,p,a,b,x,y,c;
    std::cin>>o;
    for(int i=0;i<o;++i) {
        std::cin>>a>>b>>x>>y>>c;
        table[a][b].push_back({x,y,red(-1LL*c*inv2)});
    }
    std::cin>>p;
    Map old;
    for(int i=0;i<p;++i) {
        std::array<int,N> arr;
        for(int& z:arr) std::cin>>z;
        int f=1;
        std::cin>>c;
        U k=encode(arr,f);
        add(old,k,red(c*f));
    }
    report(0,old);
    for(int step=1;step<=max_steps;++step) {
        Map acc;
        acc.reserve(std::min(cap, old.size()*30));
        for(auto [k,r]:old) {
            const auto dat=decode(k);
            add(acc,k,red(1LL*(nops*N/4)*r));
            for(int i=0;i<N;++i) for(int j=i+1;j<N;++j) {
                for(auto z:table[dat[i]][dat[j]]) {
                    auto arr=dat;
                    arr[i]=z.a; arr[j]=z.b;
                    int f=1;
                    const U nk=encode(arr,f);
                    add(acc,nk,red(1LL*f*r*z.c));
                }
            }
            if(acc.size()>cap) {
                std::cout<<step<<" limit "<<cap<<"\n";
                return 0;
            }
        }
        report(step,acc);
        old=std::move(acc);
    }
}
