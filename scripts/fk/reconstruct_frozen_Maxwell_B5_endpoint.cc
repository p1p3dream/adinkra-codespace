// Exact integer numerator replay of the B5 extremal projector.
#include "fk_b5_extremal_plan.hpp"
#include <algorithm>
#include <chrono>
#include <climits>
#include <gmpxx.h>
#include <iostream>
#include <memory>
#include <unordered_map>

using namespace fk_b5;
using Vec=std::unordered_map<Key,mpz_class>;
struct ExactTerm {unsigned to;long value;};
struct Adj {
    std::array<unsigned,spin+frame+1> begin{};
    unsigned mask=0;
    std::vector<ExactTerm> terms;
};
void drop_zeros(Vec& v) {
    for(auto i=v.begin();i!=v.end();)if(i->second==0) i=v.erase(i); else ++i;
}
void addscaled(Vec& v,Key k,const mpz_class& x,long c) {
    auto& z=v[k];
    if(c==1)z+=x;
    else if(c==-1)z-=x;
    else if(c>0)mpz_addmul_ui(z.get_mpz_t(),x.get_mpz_t(),c);
    else if(c<0)mpz_submul_ui(z.get_mpz_t(),x.get_mpz_t(),-c);
}
Vec step(const Vec& v,const Adj& a) {
    Vec t; t.reserve(2*v.size());
    for(const auto& [kk,x]:v) {
        uint32_t m=kk>>9,h=kk&511,z=m&a.mask;
        while(z) {
            uint32_t j=__builtin_ctz(z), b=1u<<j;
            z^=b;
            for(unsigned k=a.begin[j];k<a.begin[j+1];++k) {
                auto [r,c]=a.terms[k];
                uint32_t d=1u<<r;
                if(m&d)continue;
                const uint32_t X=std::max(d,b),Y=std::min(d,b);
                if(__builtin_popcount(m&(X-Y)&~Y)&1)c=-c;
                addscaled(t,(Key(m^b^d)<<9)|h,x,c);
            }
        }
        uint32_t j=spin+h;
        for(unsigned k=a.begin[j];k<a.begin[j+1];++k) {
            auto [r,y]=a.terms[k];
            addscaled(t,(Key(m)<<9)|r,x,y);
        }
    }
    drop_zeros(t);
    return t;
}
void reduce(Vec& v,mpz_class& denom) {
    mpz_class d=denom;
    for(const auto& [k,c]:v) {
        mpz_gcd(d.get_mpz_t(),d.get_mpz_t(),c.get_mpz_t());
        if(d==1)return;
    }
    if(d>1){
        for(auto& [k,c]:v) mpz_divexact(c.get_mpz_t(),c.get_mpz_t(),d.get_mpz_t());
        mpz_divexact(denom.get_mpz_t(),denom.get_mpz_t(),d.get_mpz_t());
    }
}
struct ExactFactor {unsigned cap,shift,simple,dE,dF;Adj E,F;};
struct Dyadic {unsigned to;int sign,exp;};
struct Trie {
    mpz_class weight=0;
    std::array<std::unique_ptr<Trie>,roots> child{};
};

int transfer(unsigned grade,const std::array<ExactFactor,roots>& factors,
             const char* source,const char* plan,const char* output) {
    using Clock=std::chrono::steady_clock;
    const auto start=Clock::now();
    auto sec=[&]{return std::chrono::duration<double>(Clock::now()-start).count();};
    std::ifstream f(source),op(plan);
    mpz_class denom,d,coeff;
    Vec v;
    Key k,prev=0;
    if(!(f>>denom)||denom<=0)throw std::runtime_error("bad projected denominator");
    while(f>>k){
        if(k<=prev||k>>41||((k&511)>=frame)||unsigned(__builtin_popcount(uint32_t(k>>9)))!=grade||
           !(f>>coeff)||coeff==0)throw std::runtime_error("bad projected coefficient");
        prev=k;v.emplace(k,coeff);
    }
    if(!f.eof()||v.empty())throw std::runtime_error("empty or malformed projected vector");
    std::string magic;
    unsigned n;
    if(!(op>>magic>>n>>d)||magic!="FK_B5_TRANSPORT_Q1"||n<1||n>4096||d<=0)
        throw std::runtime_error("bad exact transport header");
    Trie T;
    for(unsigned l=0;l<n;++l) {
        unsigned m;
        if(!(op>>coeff>>m)||coeff==0||m>80)throw std::runtime_error("bad exact word coefficient");
        auto* node=&T;
        for(unsigned i=0;i<m;++i){
            unsigned j;
            if(!(op>>j)||j>=roots||!factors[j].simple)throw std::runtime_error("not a simple lowering");
            auto& x=node->child[j];
            if(!x)x=std::make_unique<Trie>();
            node=x.get();
        }
        if(node->weight!=0)throw std::runtime_error("duplicate exact lowering word");
        node->weight=coeff;
    }
    std::array<Dyadic,spin> S;
    std::array<Dyadic,frame> H;
    auto perm=[&](auto& table,int bound){
        std::vector<bool> visited(table.size());
        for(auto& q:table){
            if(!(op>>q.to>>q.sign>>q.exp)||q.to>=table.size()||visited[q.to]||
                (q.sign!=1&&q.sign!=-1)||q.exp<-bound||q.exp>bound)
                throw std::runtime_error("bad exact inverse rotor");
            visited[q.to]=true;
        }
    };
    perm(S,1);perm(H,1);
    if(op>>magic)throw std::runtime_error("trailing exact transport data");
    Vec a;
    unsigned terminals=0,transitions=0;
    auto propagate=[&](auto&& self,const Trie& t,const Vec& x)->void {
        if(t.weight!=0) {
            if(t.weight.fits_slong_p() && t.weight.get_si()!=LONG_MIN)
                for(const auto& [k,c]:x)addscaled(a,k,c,t.weight.get_si());
            else
                for(const auto& [k,c]:x) {
                    auto& y=a[k];
                    mpz_addmul(y.get_mpz_t(),c.get_mpz_t(),t.weight.get_mpz_t());
                }
            ++terminals;
        }
        for(unsigned j=0;j<roots;++j)if(t.child[j]){
            self(self,*t.child[j],step(x,factors[j].F));
            ++transitions;
        }
    };
    propagate(propagate,T,v);
    if(terminals!=n)throw std::runtime_error("missing exact transport terms");
    Vec outv;outv.reserve(a.size());
    for(auto& [k,c]:a)if(c!=0){
        const auto h=H[k&511];
        uint32_t m=k>>9,outmask=0;
        int parity=0,sgn=h.sign,shift=int(grade)+1+h.exp;
        while(m){
            unsigned j=__builtin_ctz(m);
            m&=m-1;
            const auto s=S[j];
            auto bit=1u<<s.to;
            parity^=__builtin_popcount(outmask&~(bit-1));
            outmask|=bit;
            sgn*=s.sign;shift+=s.exp;
        }
        if(shift<0)throw std::runtime_error("negative rotor numerator shift");
        if((parity&1)?sgn>0:sgn<0)c=-c;
        mpz_mul_2exp(c.get_mpz_t(),c.get_mpz_t(),shift);
        if(!outv.emplace((Key(outmask)<<9)|h.to,std::move(c)).second)
            throw std::runtime_error("noninjective exact rotor");
    }
    denom*=d;mpz_mul_2exp(denom.get_mpz_t(),denom.get_mpz_t(),grade+1);
    if(outv.empty())throw std::runtime_error("zero exact transported vector");
    reduce(outv,denom);
    std::vector<Key> keys;
    keys.reserve(outv.size());
    for(const auto& z:outv)keys.push_back(z.first);
    std::sort(keys.begin(),keys.end());
    std::ofstream out(output);
    out<<denom<<'\n';
    for(auto k:keys)out<<k<<'\t'<<outv.at(k)<<'\n';
    out.close();
    if(!out)throw std::runtime_error("cannot export exact transported vector");
    std::cout<<"{\"shared_denominator\":\""<<denom<<"\",\"final_support\":"<<keys.size()
             <<",\"transport_terms\":"<<terminals<<",\"shared_prefix_transitions\":"<<transitions
             <<",\"wall_seconds\":"<<sec()<<"}\n";
    return 0;
}
int main(int argc,char** argv) try {
    const bool transporting=argc==6&&std::string(argv[1])=="--transport";
    const bool checking=argc==4&&std::string(argv[1])=="--verify-lift";
    if(argc!=3&&!transporting&&!checking)throw std::runtime_error("usage: exact-project plan vector.tsv | --verify-lift plan vector.tsv | --transport plan vector.tsv transport-plan anchor.tsv");
    using Clock=std::chrono::steady_clock;
    const auto start=Clock::now();
    auto sec=[&]{return std::chrono::duration<double>(Clock::now()-start).count();};
    std::ifstream in(argv[(transporting||checking)?2:1]);
    std::string magic;
    unsigned n,grade=19;
    if(!(in>>magic>>n)||!(magic=="FK_AST_B5_Q1"||magic=="FK_AST_B5_Q2")||n!=roots)
        throw std::runtime_error("wrong exact plan");
    if(magic=="FK_AST_B5_Q2"&&(!(in>>grade)||grade<16||grade>31))
        throw std::runtime_error("wrong exterior grade");
    std::array<ExactFactor,roots> factors;
    for(auto& f:factors) {
        if(!(in>>f.cap>>f.shift>>f.simple>>f.dE>>f.dF)||f.cap>9||!f.shift||f.simple>1||
             !f.dE||!f.dF||f.dE>1024||f.dF>1024)throw std::runtime_error("invalid exact factor");
        for(Adj* a:{&f.E,&f.F}) {
            for(unsigned len:{spin,frame}) {
                if(!(in>>n)||n>len*len)throw std::runtime_error("invalid terms");
                unsigned offset=len==spin?0:spin;
                for(unsigned z=0;z<n;++z){
                    unsigned u,v;
                    long x;
                    if(!(in>>u>>v>>x)||u>=len||v>=len||!x||x<-1024||x>1024)throw std::runtime_error("invalid exact term");
                    a->begin[offset+u+1]++;
                    a->terms.push_back({v,x});
                    if(!offset)a->mask|=1u<<u;
                }
            }
            for(unsigned i=1;i<a->begin.size();++i)a->begin[i]+=a->begin[i-1];
        }
    }
    if(transporting)return transfer(grade,factors,argv[3],argv[4],argv[5]);
    if(checking){
        std::ifstream f(argv[3]);
        mpz_class den,x;
        if(!(f>>den)||den<=0)throw std::runtime_error("invalid proposed denominator");
        Vec v;
        Key k,last=0;
        while(f>>k){
            if(k<=last||k>>41||(k&511)>=frame||unsigned(__builtin_popcount(uint32_t(k>>9)))!=grade||
               !(f>>x)||x==0)throw std::runtime_error("invalid proposed coordinate");
            last=k;v.emplace(k,x);
        }
        if(!f.eof()||v.empty())throw std::runtime_error("empty or malformed proposed vector");
        unsigned checks=0;
        for(const auto& q:factors)if(q.simple) {
            if(!step(v,q.E).empty())throw std::runtime_error("proposed vector failed exact raising");
            ++checks;
        }
        if(checks!=5)throw std::runtime_error("incorrect exact simple-root coverage");
        std::cout<<"{\"simple_raises_exact_zero\":"<<checks<<",\"shared_denominator\":\""<<den
                 <<"\",\"final_support\":"<<v.size()<<",\"verified_seconds\":"<<sec()<<"}\n";
        return 0;
    }
    Vec v;
    auto read_key=[&](){
        unsigned m,h;
        if(!(in>>m>>h)||unsigned(__builtin_popcount(m))!=grade||h>=frame)throw std::runtime_error("invalid key");
        return (Key(m)<<9)|h;
    };
    if(!(in>>n)||!n||n>1000)throw std::runtime_error("invalid seed count");
    for(unsigned j=0;j<n;++j) {
        Key k=read_key();
        if(!(in>>v[k]))throw std::runtime_error("bad seed value");
    }
    if(!(in>>n)||!n||n>1000)throw std::runtime_error("invalid readout count");
    std::vector<Key> probes;
    for(unsigned j=0;j<n;++j)probes.push_back(read_key());
    mpz_class denom=1;
    for(unsigned j=0;j<roots;++j) {
        const auto& f=factors[j];
        std::vector<mpz_class> d(f.cap+1,1);
        for(unsigned k=1;k<=f.cap;++k)d[k]=d[k-1]*(k*(f.shift+k)*f.dE*f.dF);
        Vec y;
        Vec w;
        if(f.cap)y=step(v,f.E);
        for(unsigned k=1;k<=f.cap&&!y.empty();++k) {
            w=step(y,f.F);
            for(unsigned s=1;s<k;++s)w=step(w,f.F);
            mpz_class ratio=d[k]/d[k-1];
            for(auto& [key,x]:v)x*=ratio;
            for(auto& [key,x]:w)addscaled(v,key,x,k&1?-1:1);
            denom*=ratio;
            if(k<f.cap)y=step(y,f.E);
        }
        drop_zeros(v);
        reduce(v,denom);
        std::cerr<<"factor "<<j+1<<" support "<<v.size()<<" denom bits "<<mpz_sizeinbase(denom.get_mpz_t(),2)
                 <<" seconds "<<sec()<<'\n';
    }
    unsigned simple=0;
    for(const auto& f:factors)if(f.simple){
        if(!step(v,f.E).empty())throw std::runtime_error("exact simple raise failure");
        ++simple;
    }
    const auto wall=sec();
    std::vector<Key> all;
    all.reserve(v.size());
    for(auto& [k,x]:v)all.push_back(k);
    std::sort(all.begin(),all.end());
    std::ofstream out(argv[2]);
    out<<denom<<'\n';
    for(auto k:all) out<<k<<'\t'<<v.at(k)<<'\n';
    if(!out)throw std::runtime_error("cannot export exact vector");
    std::cout<<"{\"shared_denominator\":\""<<denom<<"\",\"final_support\":"<<v.size()
             <<",\"simple_raises_exact_zero\":"<<simple<<",\"wall_seconds_before_export\":"<<wall<<",\"probe_numerators\":[";
    for(unsigned j=0;j<probes.size();++j) {
        auto z=v.find(probes[j]);
        std::cout<<(j?",\"":"\"")<<(z==v.end()?mpz_class(0):z->second)<<'"';
    }
    std::cout<<"]}\n";
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 2;}
