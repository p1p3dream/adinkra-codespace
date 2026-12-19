// External rank-one Casimir step with exact reachability pruning.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <string>
using U=std::uint64_t;
constexpr int P=65521;
using Map=std::unordered_map<U,int>;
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
    std::sort(s.begin(),s.begin()+3);uint32_t w=0;
    for(int j=3;j<11;++j){
        auto b=uint32_t(1)<<s[j]; if(w&b)return 0;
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
            auto y=x;int s=1;
            for(int j=0;j<12;++j){auto a=group[g][x[j]];y[j]=a.j;s*=a.sg;}
            const U l=pack(y,s);
            if(l<lo){lo=l;slo=s;}
            else if(l==lo&&s!=slo)slo=0;
        }
        if(slo)add(out,lo,c*slo);
    }
    src.clear();
}
int main(int argc,char**argv){
    // args: input bin, run prefix, axis, max flips to target, per-step disk bytes,
    // and per-step elementary insertion count.
    if(argc!=7)return 2;
    const int axis=std::stoi(argv[3]), reach=std::stoi(argv[4]);
    const U disk=std::stoull(argv[5]), ops=std::stoull(argv[6]);
    std::cin>>ngrp>>nker;
    if(ngrp>16||nker>16)return 3;
    for(int i=0;i<ngrp;++i)for(auto&m:group[i])std::cin>>m.j>>m.sg;
    for(int j=0;j<nker;++j)std::cin>>kernel[j];
    for(int f=0;f<2;++f){
        int n;std::cin>>n;
        for(int j=0;j<n;++j){
            int a,b,x,y,c;std::cin>>a>>b>>x>>y>>c;
            pairs[f][a][b].push_back({x,y,c});
        }
    }
    std::ifstream in(argv[1],std::ios::binary);
    if(!in)return 4;
    size_t raw_peak=0,fold_peak=0,runs=0;
    U trials=0,bytes=0,processed=0;
    Map raw;
    auto flush=[&](){
        raw_peak=std::max(raw_peak,raw.size());
        Map folded;
        fold(raw,folded);
        fold_peak=std::max(fold_peak,folded.size());
        if(folded.empty())return true;
        if(bytes+12*folded.size()>disk)return false;
        std::vector<std::pair<U,int>> v(folded.begin(),folded.end());
        std::sort(v.begin(),v.end());
        auto p=std::string(argv[2])+"-"+std::to_string(runs++)+".bin";
        std::ofstream f(p,std::ios::binary);
        for(auto [k,c]:v){uint32_t r=c;f.write(reinterpret_cast<char*>(&k),8);f.write(reinterpret_cast<char*>(&r),4);}
        if(!f)std::exit(5);
        bytes+=12*folded.size();
        return true;
    };
    const auto done=[&](const char* msg){
        std::cout<<msg<<" "<<processed<<" "<<trials<<" "<<runs<<" "<<bytes<<" "
                 <<raw_peak<<" "<<fold_peak<<"\n";
        return 0;
    };
    U k;uint32_t c;
    while(in.read(reinterpret_cast<char*>(&k),8)){
        if(!in.read(reinterpret_cast<char*>(&c),4))return 6;
        ++processed;
        auto x=unpack(k);
        int bad=0,r=0, d[12];
        for(int i=0;i<12;++i){
            d[i]=(x[i]<16)?-1:1;
            if(i<3||i==11)bad+=(x[i]<16);
            else r+=(x[i]<16);
        }
        if(bad+std::abs(r-6)<=reach)add(raw,k,27*c);
        for(int i=0;i<12;++i)for(int j=i+1;j<12;++j){
            int bi=(i<3||i==11),bj=(j<3||j==11);
            if(bad+bi*d[i]+bj*d[j]+std::abs(r+(1-bi)*d[i]+(1-bj)*d[j]-6)>reach)continue;
            const auto& l=pairs[axis][x[i]][x[j]];
            trials+=l.size();
            if(trials>ops)return done("word_cap");
            for(auto p:l){
                auto y=x;y[i]=p.j;y[j]=p.k;int s=1;
                U dst=pack(y,s);add(raw,dst,1LL*c*p.c*s);
            }
        }
        if(raw.size()>=150000&&!flush())return done("disk_cap");
    }
    if(!flush())return done("disk_cap");
    return done("done");
}
