// N[3,1] conditional frame moment, folded in a finite Spin(9) quotient.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <cstdlib>
using U=std::uint64_t;
using Map=std::unordered_map<U,int>;
constexpr int P=65521;
struct Move {int j,sg;};
Move spin[2][9][32],group[16][32];
std::uint32_t killed[16];
int ngrp,nker;
struct M6 { std::array<int,6> i;int c;};
struct M4 { std::array<int,4> i;int c;};
int red(long long x){int t=x%P;return t<0?t+P:t;}
void add(Map& m,U k,long long c) {
    if(!k || !c)return;
    auto r=m.try_emplace(k,0);
    r.first->second=red(r.first->second+c);
    if(!r.first->second)m.erase(r.first);
}
U pack(std::array<int,12> s,int& sg){
    std::sort(s.begin(),s.begin()+3);
    std::uint32_t w=0;
    for(int k=3;k<11;++k){
        auto b=std::uint32_t(1)<<s[k];
        if(w&b)return 0;
        if(__builtin_popcount(w>>s[k])&1)sg=-sg;
        w|=b;
    }
    return U(w)|(U(s[0])<<32)|(U(s[1])<<37)|(U(s[2])<<42)|(U(s[11])<<47);
}
std::array<int,12> unpack(U k){
    std::array<int,12> s{};
    for(int j=0;j<3;++j)s[j]=(k>>(32+5*j))&31;
    s[11]=(k>>47)&31;
    std::uint32_t w=std::uint32_t(k);
    for(int j=3;j<11;++j){s[j]=__builtin_ctz(w);w&=w-1;}
    return s;
}
void fold(const Map& raw,Map& dst,size_t& dropped){
    for(auto [key,c]:raw){
        auto old=unpack(key);
        std::uint32_t parity=std::uint32_t(key)^(std::uint32_t(1)<<old[11]);
        for(int j=0;j<3;++j)parity^=std::uint32_t(1)<<old[j];
        bool zero=false;
        for(int g=0;g<nker;++g){
            if(__builtin_popcount(killed[g]&parity)&1){zero=true;break;}
        }
        if(zero){++dropped;continue;}
        U smallest=~U(0);
        int sign_at_min=0;
        for(int g=0;g<ngrp;++g){
            auto z=old;
            int s=1;
            for(int j=0;j<12;++j){auto a=group[g][old[j]];z[j]=a.j;s*=a.sg;}
            auto k=pack(z,s);
            if(k<smallest){smallest=k;sign_at_min=s;}
            else if(k==smallest && s!=sign_at_min)sign_at_min=0;
        }
        if(!sign_at_min){++dropped;continue;}
        add(dst,smallest,c*sign_at_min);
    }
}
int main(int argc,char**argv){
    size_t cap=argc>1?std::strtoull(argv[1],nullptr,10):2000000;
    for(auto& f:spin)for(auto& n:f)for(auto& m:n)std::cin>>m.j>>m.sg;
    std::cin>>ngrp>>nker;
    if(ngrp>16||nker>16)return 2;
    for(int a=0;a<ngrp;++a)for(auto& m:group[a])std::cin>>m.j>>m.sg;
    for(int a=0;a<nker;++a)std::cin>>killed[a];
    int n;
    std::cin>>n;
    std::vector<M6> t6(n);
    for(auto& z:t6){for(auto& i:z.i)std::cin>>i;std::cin>>z.c;}
    std::cin>>n;
    std::vector<M4> t4(n);
    for(auto& z:t4){for(auto& i:z.i)std::cin>>i;std::cin>>z.c;}
    std::cin>>n;
    size_t patterns=0,dropped=0,peak=0;
    Map quot;
    for(int r=0;r<n;++r){
        std::array<int,12> seed{};
        int w;
        for(auto& a:seed)std::cin>>a;
        std::cin>>w;
        Map raw;
        raw.reserve(std::min(cap,size_t(350000)));
        for(int a=3;a<11;++a) for(int b=a+1;b<11;++b)
        for(int c=b+1;c<11;++c) for(int d=c+1;d<11;++d){
            const unsigned odd=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d);
            if((seed[a]<16)+(seed[b]<16)+(seed[c]<16)+(seed[d]<16)!=2)continue;
            for(int e=0;e<12;++e)for(int f=e+1;f<12;++f){
                if(odd&((1u<<e)|(1u<<f)))continue;
                ++patterns;
                const std::array<int,6> p={a,b,c,d,e,f};
                for(auto m:t6){
                    auto s=seed;int sg=1;
                    for(int j=0;j<6;++j){
                        auto z=spin[0][m.i[j]][s[p[j]]];s[p[j]]=z.j;sg*=z.sg;
                    }
                    for(int n2=0;n2<9;++n2){
                        auto z=s;
                        auto l=spin[1][n2][s[e]],r=spin[1][n2][s[f]];
                        z[e]=l.j;z[f]=r.j;
                        int g=sg*l.sg*r.sg;
                        U key=pack(z,g);
                        add(raw,key,1LL*w*m.c*g);
                    }
                }
                // In the conditional subtraction, the same axis is used in
                // both planes: Gamma0 Gamma_n Gamma1 Gamma_n=-Gamma0 Gamma1.
                const int dk=((seed[e]<16)==(seed[f]<16))?1:-1;
                for(auto m:t4){
                    auto s=seed;int sg=dk;
                    for(int j=0;j<4;++j){
                        auto z=spin[0][m.i[j]][s[p[j]]];s[p[j]]=z.j;sg*=z.sg;
                    }
                    U key=pack(s,sg);
                    add(raw,key,1LL*w*m.c*sg);
                }
                peak=std::max(peak,raw.size());
                if(peak>cap){std::cout<<"cap "<<patterns<<" "<<peak<<"\n";return 0;}
            }
        }
        fold(raw,quot,dropped);
        std::cerr<<"seed "<<r+1<<"/"<<n<<": raw "<<raw.size()<<", reduced "<<quot.size()<<"\n";
    }
    std::cout<<"done "<<patterns<<" "<<peak<<" "<<dropped<<"\n";
    for(auto [k,v]:quot)std::cout<<k<<" "<<v<<"\n";
}
