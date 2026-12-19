// Quartic-quartic conditional frame moment, with bounded signed-orbit spills.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <string>
#include <unordered_map>
#include <vector>
#include <cstdlib>
using U=std::uint64_t;
using Map=std::unordered_map<U,int>;
constexpr int P=65521;
struct Move{int j,sg;};
Move spin[2][9][32],group[16][32];
std::uint32_t killed[16];
std::vector<int> slots[4];
struct Moment{std::array<int,6> a;int c;};
std::vector<Moment> moments[7];
int ngrp,nker;
int mod(long long x){int t=x%P;return t<0?t+P:t;}
void add(Map& m,U k,long long c) {
    if(!k||!c)return;
    auto r=m.try_emplace(k,0);
    r.first->second=mod(r.first->second+c);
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
    std::array<int,12>s{};
    for(int j=0;j<3;++j)s[j]=(k>>(32+5*j))&31;
    s[11]=(k>>47)&31;
    std::uint32_t w=std::uint32_t(k);
    for(int j=3;j<11;++j){s[j]=__builtin_ctz(w);w&=w-1;}
    return s;
}
void fold(const Map& raw,Map& dst,size_t& dropped) {
    for(auto [key,c]:raw){
        auto old=unpack(key);
        auto parity=std::uint32_t(key)^(std::uint32_t(1)<<old[11]);
        for(int j=0;j<3;++j)parity^=std::uint32_t(1)<<old[j];
        bool zero=false;
        for(int g=0;g<nker;++g)if(__builtin_popcount(killed[g]&parity)&1){zero=true;break;}
        if(zero){++dropped;continue;}
        U best=~U(0);int sb=0;
        for(int g=0;g<ngrp;++g){
            auto z=old;int sign=1;
            for(int j=0;j<12;++j){
                auto a=group[g][old[j]];z[j]=a.j;sign*=a.sg;
            }
            auto k=pack(z,sign);
            if(k<best){best=k;sb=sign;}
            else if(k==best&&sign!=sb)sb=0;
        }
        if(!sb){++dropped;continue;}
        add(dst,best,c*sb);
    }
}
void write_run(const std::string& root,size_t run,const Map& map){
    if(map.empty())return;
    std::vector<std::pair<U,int>> v(map.begin(),map.end());
    std::sort(v.begin(),v.end());
    std::ofstream f(root+"/bra-run-"+std::to_string(run)+".bin",std::ios::binary);
    for(auto [k,a]:v){
        uint32_t c=a;
        f.write(reinterpret_cast<const char*>(&k),8);
        f.write(reinterpret_cast<const char*>(&c),4);
    }
    if(!f)std::exit(8);
}
struct Pattern{
    int sign=1,n=0,ind=0;
    std::array<int,6> p{},which{};
    std::array<int,4> independent{};
};
Pattern construct(unsigned am,unsigned bm,unsigned attach,const std::array<int,12>& seed){
    Pattern p;
    const unsigned collapse=am&attach;
    // A_n B_n=-K on a common slot. K is -1 on radical, +1 on active.
    for(int j=0;j<12;++j)if((collapse>>j)&1)p.sign*=seed[j]<16?1:-1;
    for(int j=0;j<12;++j)if(((am&~collapse)>>j)&1){
        p.p[p.n]=j;p.which[p.n++]=0;
    }
    for(int j=0;j<12;++j)if(((attach&~collapse)>>j)&1){
        p.p[p.n]=j;p.which[p.n++]=1;
    }
    for(int j=0;j<12;++j)if(((bm&~attach)>>j)&1)p.independent[p.ind++]=j;
    return p;
}
int main(int argc,char**argv){
    if(argc!=3)return 2;
    const std::string root=argv[1];
    const auto cap=std::strtoull(argv[2],nullptr,10);
    for(auto& f:spin)for(auto& n:f)for(auto& m:n)std::cin>>m.j>>m.sg;
    std::cin>>ngrp>>nker;
    if(ngrp>16||nker>16)return 3;
    for(int g=0;g<ngrp;++g)for(auto& m:group[g])std::cin>>m.j>>m.sg;
    for(int g=0;g<nker;++g)std::cin>>killed[g];
    for(int n=0;n<=6;n+=2){
        int t;std::cin>>t;moments[n].resize(t);
        for(auto& m:moments[n]){
            for(int k=0;k<n;++k)std::cin>>m.a[k];
            std::cin>>m.c;
        }
    }
    std::vector<unsigned> choices;
    for(unsigned w=0;w<4096;++w)if(__builtin_popcount(w)==4)choices.push_back(w);
    int n;std::cin>>n;
    std::array<size_t,5> count{};
    size_t peak=0,dropped=0,runs=0;
    Map acc;
    auto flush=[&](){
        if(acc.empty())return;
        Map reduced;
        fold(acc,reduced,dropped);
        if(!reduced.empty())write_run(root,runs++,reduced);
        acc.clear();
    };
    const int inv80use=64702;
    if(mod(inv80use*80)!=1)return 7;
    for(int row=0;row<n;++row){
        std::array<int,12> seed{};
        int c;for(auto& i:seed)std::cin>>i;std::cin>>c;
        auto work=[&](const Pattern&p,int weight){
            for(auto& a:moments[p.n]){
                auto st=seed;int sg=p.sign;
                for(int k=0;k<p.n;++k){
                    int i=p.p[k];auto z=spin[p.which[k]][a.a[k]][st[i]];
                    st[i]=z.j;sg*=z.sg;
                }
                const int b=mod(1LL*c*weight*inv80use*a.c*sg);
                if(!p.ind){
                    int u=1;U key=pack(st,u);add(acc,key,b*u);
                }else if(p.ind==2){
                    for(int axis=0;axis<9;++axis){
                        auto s=st;
                        int x=p.independent[0],y=p.independent[1];
                        auto j=spin[1][axis][s[x]],k=spin[1][axis][s[y]];
                        s[x]=j.j;s[y]=k.j;
                        int f=j.sg*k.sg;
                        U key=pack(s,f);add(acc,key,b*f);
                    }
                }else{
                    if(p.ind!=4)std::exit(6);
                    for(auto& m:moments[4]){
                        auto s=st;int f=1;
                        for(int k=0;k<4;++k){
                            int i=p.independent[k];auto z=spin[1][m.a[k]][s[i]];
                            s[i]=z.j;f*=z.sg;
                        }
                        U key=pack(s,f);
                        // moments[4] has the 1/99 for an n fourth moment;
                        // for independent m here undo it to get the sum of pairings.
                        add(acc,key,1LL*b*f*mod(99*m.c));
                    }
                }
                peak=std::max(peak,acc.size());
                if(acc.size()>=cap)flush();
            }
        };
        for(unsigned a:choices)for(unsigned b:choices){
            unsigned odd=a^b;
            if(odd&((1u<<11)|7u))continue;
            int balance=0;
            for(int j=3;j<11;++j)if((odd>>j)&1)balance+=(seed[j]<16?1:-1);
            if(balance)continue;
            int d=__builtin_popcount(a&b);
            if(d<2)std::exit(4);
            ++count[d];
            work(construct(a,b,0,seed),1);
            for(int i=0;i<12;++i)if((b>>i)&1)
                for(int j=i+1;j<12;++j)if((b>>j)&1)
                    work(construct(a,b,(1u<<i)|(1u<<j),seed),-1);
            work(construct(a,b,b,seed),3);
        }
        flush();
        std::cerr<<"N22 seed "<<row+1<<"/"<<n<<" done; folded runs "<<runs<<"\n";
    }
    std::cout<<"done "<<n<<" "<<count[2]<<" "<<count[3]<<" "<<count[4]
             <<" "<<peak<<" "<<dropped<<" "<<runs<<"\n";
}
