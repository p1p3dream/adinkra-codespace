// Shared frozen input wire for the sparse B5 extremal-projector replays.
#ifndef FK_B5_EXTREMAL_PLAN_HPP
#define FK_B5_EXTREMAL_PLAN_HPP
#include <array>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fk_b5 {
using Key=unsigned long long;
constexpr unsigned spin=32, frame=320, roots=25;
struct Term{uint32_t dst,val;};
struct Action {
    std::array<uint32_t,spin+frame+1> offsets{};
    uint32_t spin_columns=0;
    std::vector<Term> terms;
};
struct Factor {
    int cap=0, shift=0, simple=0;
    Action raise,lower;
};
struct Coefficient {Key key;uint32_t value;};
struct Plan {
    int p;
    unsigned exterior_grade=19;
    std::array<Factor,roots> factors;
    std::vector<Coefficient> seed, readout;
};
constexpr std::array<unsigned,4> wide_primes{65521,65519,65497,65479};
inline uint32_t inv(int x,int p) {
    if(x<=0||x>=p) throw std::runtime_error("bad denominator");
    uint32_t d=1,t=static_cast<uint32_t>(x),q=static_cast<uint32_t>(p);
    for(int e=p-2;e;e/=2,t=t*t%q)if(e&1)d=d*t%q;
    return d;
}
inline Plan load(const std::string& path) {
    std::ifstream f(path);
    std::string magic;
    Plan a{};
    unsigned n;
    if(!(f>>magic>>a.p>>n)||!(magic=="FK_AST_B5_1"||magic=="FK_AST_B5_2")||n!=roots)
        throw std::runtime_error("bad header");
    bool good=a.p==241||a.p==257;
    for(const unsigned p:wide_primes)good|=unsigned(a.p)==p;
    if(!good)throw std::runtime_error("unsupported prime");
    if(magic=="FK_AST_B5_2"&&(!(f>>a.exterior_grade)||a.exterior_grade<16||a.exterior_grade>31))
        throw std::runtime_error("invalid exterior grade");
    auto slots=[&](Action& q,int start,int len){
        unsigned n,u,v,w;
        if(!(f>>n)||n>(unsigned)(len*len))throw std::runtime_error("invalid action count");
        int prev=-1, prev_dst=-1;
        for(unsigned j=0;j<n;++j) {
            if(!(f>>u>>v>>w)||u>=(unsigned)len||v>=(unsigned)len||u==v||!w||w>=(unsigned)a.p||
               int(u)<prev||(int(u)==prev&&int(v)<=prev_dst))throw std::runtime_error("invalid action term");
            prev=u;prev_dst=v;
            q.offsets[start+u+1]++;
            q.terms.push_back({v,w});
            if(!start)q.spin_columns|=1u<<u;
        }
    };
    unsigned simple=0;
    for(auto& q:a.factors) {
        if(!(f>>q.cap>>q.shift>>q.simple)||q.cap<0||q.cap>9||q.shift<1||
           q.shift+q.cap>=a.p||!(q.simple==0||q.simple==1))throw std::runtime_error("bad root factors");
        simple+=q.simple;
        for(Action* A:{&q.raise,&q.lower}) {
            slots(*A,0,spin);slots(*A,spin,frame);
            for(unsigned j=1;j<A->offsets.size();++j)A->offsets[j]+=A->offsets[j-1];
        }
    }
    if(simple!=5)throw std::runtime_error("bad simple-root count");
    for(auto* s:{&a.seed,&a.readout}) {
        unsigned n,r,h,x;
        Key last=0;
        if(!(f>>n)||!n||n>1000000)throw std::runtime_error("invalid vector count");
        for(unsigned j=0;j<n;++j) {
            if(!(f>>r>>h>>x)||unsigned(__builtin_popcount(r))!=a.exterior_grade||h>=frame||x>=(unsigned)a.p||
               (j&&((Key(r)<<9)|h)<=last))throw std::runtime_error("invalid endpoint term");
            last=(Key(r)<<9)|h;
            if(x)s->push_back({last,x});
        }
    }
    std::string extra;
    if(f>>extra)throw std::runtime_error("trailing data");
    return a;
}
}
#endif
