// Bounded exact prefix of the factored axis-independent N[3,2] term.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using U=std::uint64_t;
using Map=std::unordered_map<U,int>;
constexpr int P=65521;
struct Move{int j,sg;};
struct Pair{int j,k,c;};
Move group[16][32];
uint32_t kernel[16];
std::vector<Pair> pairs[2][32][32];
int ngrp,nker;
int md(long long x){int a=x%P;return a<0?a+P:a;}
void add(Map&m,U k,long long c){
    if(!k||!c)return;
    auto z=m.try_emplace(k,0);
    z.first->second=md(z.first->second+c);
    if(!z.first->second)m.erase(z.first);
}
U pack(std::array<int,12>s,int&sg){
    std::sort(s.begin(),s.begin()+3);
    uint32_t w=0;
    for(int j=3;j<11;++j){
        auto b=uint32_t(1)<<s[j];
        if(w&b)return 0;
        if(__builtin_popcount(w>>s[j])&1)sg=-sg;
        w|=b;
    }
    return U(w)|(U(s[0])<<32)|(U(s[1])<<37)|(U(s[2])<<42)|(U(s[11])<<47);
}
std::array<int,12> unpack(U k){
    std::array<int,12>s{};
    for(int j=0;j<3;++j)s[j]=(k>>(32+5*j))&31;
    s[11]=(k>>47)&31;
    uint32_t w=uint32_t(k);
    for(int j=3;j<11;++j){s[j]=__builtin_ctz(w);w&=w-1;}
    return s;
}
void fold(Map&src,Map&out){
    for(auto [k,c]:src){
        auto x=unpack(k);
        uint32_t mask=uint32_t(k)^(uint32_t(1)<<x[11]);
        for(int j=0;j<3;++j)mask^=uint32_t(1)<<x[j];
        bool bad=false;
        for(int j=0;j<nker;++j)if(__builtin_popcount(mask&kernel[j])&1){bad=true;break;}
        if(bad)continue;
        U lo=~U(0);int slo=0;
        for(int g=0;g<ngrp;++g){
            auto y=x;
            int s=1;
            for(int j=0;j<12;++j){auto a=group[g][x[j]];y[j]=a.j;s*=a.sg;}
            const U l=pack(y,s);
            if(l<lo){lo=l;slo=s;}
            else if(l==lo&&s!=slo)slo=0;
        }
        if(slo)add(out,lo,c*slo);
    }
    src.clear();
}
bool action(int axis,const Map& in,Map&out,size_t cap,size_t&raw_peak,size_t&fold_peak){
    Map buf;
    buf.reserve(150000);
    auto flush=[&](){
        raw_peak=std::max(raw_peak,buf.size());
        fold(buf,out);
        fold_peak=std::max(fold_peak,out.size());
        return out.size()<=cap;
    };
    for(auto [k,c]:in){
        add(buf,k,27*c);
        auto x=unpack(k);
        for(int i=0;i<12;++i)for(int j=i+1;j<12;++j)
            for(auto p:pairs[axis][x[i]][x[j]]){
                auto y=x;y[i]=p.j;y[j]=p.k;int s=1;
                U dst=pack(y,s);add(buf,dst,1LL*c*p.c*s);
            }
        if(buf.size()>=150000&&!flush())return false;
    }
    return flush();
}
int main(int argc,char**argv){
    size_t cap=argc>1?std::stoull(argv[1]):450000;
    std::cin>>ngrp>>nker;
    if(ngrp>16||nker>16)return 2;
    for(int i=0;i<ngrp;++i)for(auto&m:group[i])std::cin>>m.j>>m.sg;
    for(int j=0;j<nker;++j)std::cin>>kernel[j];
    for(int f=0;f<2;++f){
        int n;std::cin>>n;
        for(int j=0;j<n;++j){
            int a,b,x,y,c;std::cin>>a>>b>>x>>y>>c;
            pairs[f][a][b].push_back({x,y,c});
        }
    }
    Map seed;
    int n;std::cin>>n;
    for(int i=0;i<n;++i){
        std::array<int,12> a{};for(int&j:a)std::cin>>j;int c,s=1;std::cin>>c;
        U k=pack(a,s);add(seed,k,c*s);
    }
    // The quotient is folded after each relative Casimir action.
    Map old;fold(seed,old);
    std::cout<<"seed "<<old.size()<<"\n";
    size_t raw_peak=0,fold_peak=0;
    for(int axis:{1,0}){
        int d=axis?2:3;
        std::vector<int> c(d+1);
        for(auto& a:c)std::cin>>a;
        Map acc;
        auto plus=[&](const Map&m,int a){
            for(auto[k,v]:m)add(acc,k,1LL*a*v);
            return acc.size()<=cap;
        };
        if(!plus(old,c[0]))return 3;
        for(int j=1;j<=d;++j){
            Map next;
            bool ok=action(axis,old,next,cap,raw_peak,fold_peak);
            std::cout<<"power "<<axis<<" "<<j<<" "<<next.size()<<" "<<raw_peak<<" "<<fold_peak
                     <<" "<<(ok?"full":"cap")<<std::endl;
            if(!ok)return 0;
            if(!plus(next,c[j])){
                std::cout<<"sum_cap "<<axis<<" "<<j<<" "<<acc.size()<<"\n";return 0;
            }
            old=std::move(next);
        }
        old=std::move(acc);
        std::cout<<"axis_done "<<axis<<" "<<old.size()<<"\n";
    }
    std::cout<<"operator_done "<<old.size()<<"\n";
}
