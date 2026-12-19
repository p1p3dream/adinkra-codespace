// Independent ordinary sparse dictionary check, including all simple raises.
#include "fk_b5_extremal_plan.hpp"
#include <algorithm>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <unordered_map>

using namespace fk_b5;
using Vec=std::unordered_map<Key,unsigned>;
void add(Vec& t,Key k,unsigned x,unsigned p) {
    auto v=t.try_emplace(k,0).first;
    const unsigned z=(v->second+x)%p;
    if(z)v->second=z;
    else t.erase(v);
}
Vec step(const Vec& v,const Action& a,unsigned p) {
    Vec t; t.reserve(2*v.size());
    for(auto [key,x]:v) {
        uint32_t m=key>>9, h=key&511, z=m&a.spin_columns;
        while(z) {
            uint32_t j=__builtin_ctz(z), b=1u<<j;
            z^=b;
            for(unsigned k=a.offsets[j];k<a.offsets[j+1];++k){
                auto [r,y]=a.terms[k];
                uint32_t d=1u<<r;
                if(m&d)continue;
                unsigned c=(x*y)%p;
                const uint32_t X=std::max(d,b),Y=std::min(d,b);
                if(__builtin_popcount(m&(X-Y)&~Y)&1)c=p-c;
                add(t,(Key(m^b^d)<<9)|h,c,p);
            }
        }
        uint32_t j=spin+h;
        for(unsigned k=a.offsets[j];k<a.offsets[j+1];++k) {
            auto [r,y]=a.terms[k];
            add(t,(Key(m)<<9)|r,(x*y)%p,p);
        }
    }
    return t;
}
int main(int argc,char** argv) try {
    if(argc!=2&&argc!=3)throw std::runtime_error("usage: replay plan [projected.bin]");
    auto start=std::chrono::steady_clock::now();
    auto A=load(argv[1]);
    const auto P=A.p;
    Vec v;
    for(auto q:A.seed)add(v,q.key,q.value,P);
    std::vector<size_t> counts;
    for(const auto& q:A.factors) {
        Vec ret=v;
        unsigned factor=1;
        for(int k=1;k<=q.cap;++k) {
            v=step(v,q.raise,P);
            if(v.empty())break;
            Vec y=v;
            for(int z=0;z<k;++z)y=step(y,q.lower,P);
            factor=(P-factor)*inv(k*(q.shift+k)%P,P)%P;
            for(auto [key,c]:y)add(ret,key,factor*c%P,P);
        }
        v=std::move(ret);
        counts.push_back(v.size());
    }
    int simple=0;
    for(const auto& q:A.factors)if(q.simple){
        if(!step(v,q.raise,P).empty())throw std::runtime_error("nonzero simple raise");
        ++simple;
    }
    unsigned result=0;
    std::vector<unsigned> samples;
    for(auto [key,x]:A.readout){
        auto z=v.find(key);
        unsigned b=z==v.end()?0:z->second;
        samples.push_back(b);
        result=(result+x*b)%P;
    }
    if(argc==3) {
        std::vector<std::pair<Key,unsigned>> rows(v.begin(),v.end());
        std::sort(rows.begin(),rows.end());
        std::ofstream out(argv[2],std::ios::binary);
        for(auto [key,x]:rows) {
            out.write(reinterpret_cast<char*>(&key),sizeof(key));
            out.write(reinterpret_cast<char*>(&x),sizeof(x));
        }
        if(!out)throw std::runtime_error("cannot export projected vector");
    }
    std::cout<<"{\"prime\":"<<P<<",\"functional_residue\":"<<result
             <<",\"final_support\":"<<v.size()<<",\"simple_raises_zero\":"<<simple<<",\"supports\":[";
    for(unsigned j=0;j<counts.size();++j)std::cout<<(j?",":"")<<counts[j];
    std::cout<<"],\"functional_coordinates\":[";
    for(unsigned j=0;j<samples.size();++j)std::cout<<(j?",":"")<<samples[j];
    std::cout<<"],\"wall_seconds\":"<<std::setprecision(9)<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 2;}
