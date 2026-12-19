#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_set>
#include <vector>
using U=uint64_t;
struct A {
    U p;uint16_t s;
    bool operator==(const A&b)const{return p==b.p&&s==b.s;}
    unsigned at(unsigned i)const{return (p>>(4*i))&15;}
};
struct Hash {
    size_t operator()(const A&v)const{
        U r=v.p^(0x9e3779b97f4a7c15ull*v.s);
        r^=r>>30;r*=0xbf58476d1ce4e5b9ull;r^=r>>27;r*=0x94d049bb133111ebull;return r^(r>>31);
    }
};
A mul(const A&g,const A&v){
    A t{0,v.s};
    for(unsigned i=0;i<16;++i){
        unsigned j=v.at(i);
        t.p|=U(g.at(j))<<(4*i);
        t.s^=((g.s>>j)&1)<<i;
    }
    return t;
}
int main(int argc,char**){
    const bool keep_v=argc==1;
    unsigned n;if(!(std::cin>>n)||n>256)return 2;
    std::vector<A> input;
    for(unsigned j=0;j<n;++j){
        A q{0,0};
        for(unsigned i=0;i<16;++i){
            unsigned t,s;std::cin>>t>>s;
            if(t>=16||s>1)return 2;
            q.p|=U(t)<<(4*i);q.s|=s<<i;
        }
        input.push_back(q);
    }
    A e{0xfedcba9876543210ull,0};
    std::vector<A> q{e},g;
    std::vector<unsigned> ids;
    std::unordered_set<A,Hash> seen{e};
    U work=0;
    auto step=[&](const A&a,const A&b){
        if(++work>15000000ull)return false;
        A c=mul(a,b);
        if(seen.insert(c).second)q.push_back(c);
        return q.size()<=2000000;
    };
    for(unsigned j=0;j<n;++j){
        A a=input[j];
        if(seen.count(a))continue;
        auto old=q.size();
        g.push_back(a);ids.push_back(j);
        for(size_t k=0;k<old;++k)if(!step(a,q[k]))return 3;
        for(size_t k=old;k<q.size();++k)for(auto b:g)if(!step(b,q[k]))return 3;
    }
    std::cout<<q.size()<<" "<<work<<" "<<ids.size()<<"\n";
    for(auto j:ids)std::cout<<j<<" ";std::cout<<"\n";
    for(auto a:q){
        if(keep_v && a.at(4)!=4)continue;
        bool fix=(a.at(0)==0 && a.at(2)==2);
        bool swp=(a.at(0)==2 && a.at(2)==0);
        bool equal=((a.s>>0)&1)==((a.s>>2)&1);
        if(!(fix&&equal)&&!(swp&&!equal))continue;
        for(unsigned i=0;i<16;++i)std::cout<<a.at(i)<<" "<<((a.s>>i)&1)<<" ";
        std::cout<<"\n";
    }
}
