// Streaming, integral, sparse evaluator of the already bound six-stage circuit.
#include <array>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>
#include <fstream>
#include <string>
using U=std::uint64_t;
constexpr int P=65521;
int md(long long a){int b=a%P;return b<0?b+P:b;}
struct Cell{uint16_t r,c; int v;};
std::vector<Cell> mat[6][32][32];
const int widths[6]={352,352,231,66,11,1};
const int degrees[6]={0,1,1,2,3,4};
std::array<uint16_t,231> base;
struct Slot{U key=~U(0);};
struct Cache{
    int width=0;
    size_t size=0;
    std::vector<Slot> k;
    std::vector<uint16_t> val;
    uint64_t hit=0, miss=0;
    void init(size_t n,int w){size=n;width=w;k.resize(n);val.resize(n*w);}
    size_t pos(U a)const{
        a^=a>>30;a*=UINT64_C(0xbf58476d1ce4e5b9);
        a^=a>>27;a*=UINT64_C(0x94d049bb133111eb);
        a^=a>>31;return a&(size-1);
    }
};
Cache cs[5];
const uint16_t* pref(int stage,uint32_t w,uint32_t lam,int& scalar){
    if(stage<0)return base.data();
    const U key=(U(w)<<20)|lam;
    Cache* c=(stage<5?&cs[stage]:nullptr);
    size_t pos=0;
    if(c){
        pos=c->pos(key);
        if(c->k[pos].key==key){++c->hit;return &c->val[pos*c->width];}
        ++c->miss;
    }
    long long acc[352]{};
    int sign=1;
    uint32_t rem=w;
    while(rem){
        int t=__builtin_ctz(rem);
        rem&=rem-1;
        const auto child=w^(uint32_t(1)<<t);
        if(stage==0||stage==2){
            auto v=pref(stage-1,child,lam,scalar);
            for(auto x:mat[stage][t][0])acc[x.r]+=1LL*sign*x.v*v[x.c];
        }else{
            int prev=-1;
            for(int j=0;j<degrees[stage];++j){
                const int a=(lam>>(5*j))&31;
                if(a==prev)continue;
                prev=a;
                const auto cut=(lam&((1u<<(5*j))-1))|((lam>>(5*(j+1)))<<(5*j));
                auto v=pref(stage-1,child,cut,scalar);
                for(auto x:mat[stage][t][a])acc[x.r]+=1LL*sign*x.v*v[x.c];
            }
        }
        sign=-sign;
    }
    if(!c){scalar=md(acc[0]);return nullptr;}
    auto v=&c->val[pos*c->width];
    for(int i=0;i<widths[stage];++i)v[i]=md(acc[i]);
    c->k[pos].key=key;
    return v;
}
int main(int argc,char**argv){
    if(argc!=4)return 2;
    std::ifstream src(argv[1]);
    std::ifstream req(argv[2],std::ios::binary);
    const uint64_t stride=std::stoull(argv[3]);
    if(!src||!req||!stride)return 3;
    int n;
    src>>n;
    for(auto&i:base){int x;src>>x;i=md(x);}
    for(int k=0;k<n;++k){
        int j,t,a,m;src>>j>>t>>a>>m;
        auto& M=mat[j][t][a];M.resize(m);
        for(auto& p:M){int x,y;src>>x>>y>>p.v;p.r=x;p.c=y;}
    }
    cs[0].init(256,352);cs[1].init(16384,352);cs[2].init(65536,231);
    cs[3].init(131072,66);cs[4].init(131072,11);
    U a,last=0;
    uint32_t c;
    int scalar=0,sum=0,all=0;
    uint64_t count=0,begin=0,first=0;
    while(req.read(reinterpret_cast<char*>(&a),8)){
        if(!req.read(reinterpret_cast<char*>(&c),4))return 4;
        if(a<=last||!c||c>=P)return 5;
        last=a;
        if(count==begin)first=a;
        uint32_t word=0,lam=0;
        for(int j=0;j<6;++j)word|=1u<<((a>>(20+5*j))&31);
        for(int j=0;j<4;++j)lam|=((a>>(5*(3-j)))&31)<<(5*j);
        if(__builtin_popcount(word)!=6)return 6;
        pref(5,word,lam,scalar);
        sum=md(sum+1LL*c*scalar);
        ++count;
        if(count%stride==0){
            all=md(all+sum);
            std::cout<<"range "<<begin<<" "<<count<<" "<<first<<" "<<last<<" "<<sum<<" "<<all<<std::endl;
            sum=0;begin=count;
        }
    }
    if(count!=begin){
        all=md(all+sum);
        std::cout<<"range "<<begin<<" "<<count<<" "<<first<<" "<<last<<" "<<sum<<" "<<all<<std::endl;
    }
    std::cout<<"done "<<count<<" "<<all;
    for(auto& c:cs)std::cout<<" "<<c.hit<<" "<<c.miss;
    std::cout<<std::endl;
}
