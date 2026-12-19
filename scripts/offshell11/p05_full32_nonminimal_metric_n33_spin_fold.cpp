// Signed coinvariants using a stabilizer chain on (spectator,lambda multiset), then theta.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using U = uint64_t;
constexpr int P=65521;
struct Lift {
    std::array<uint8_t,32> p;
    uint32_t neg=0;
    Lift inverse() const {
        Lift x;
        for (int i=0;i<32;i++) {
            x.p[p[i]]=i;
            if (neg>>i&1) x.neg |= uint32_t(1)<<p[i];
        }
        return x;
    }
};
struct Top {uint32_t canonical=1u<<20; uint16_t trans=0, orbit=0;};
using Theta=std::pair<uint32_t,int>;
uint32_t top_move(uint32_t t,const Lift &g) {
    std::array<int,3> l={g.p[t&31],g.p[(t>>5)&31],g.p[(t>>10)&31]};
    std::sort(l.begin(),l.end());
    return l[0]|l[1]<<5|l[2]<<10|g.p[t>>15]<<15;
}
uint32_t top_parity(uint32_t t) {
    return (1u<<(t&31))^(1u<<((t>>5)&31))^(1u<<((t>>10)&31))^(1u<<(t>>15));
}
Theta theta_move(uint32_t m,const Lift& g) {
    uint32_t z=0;
    int p=__builtin_popcount(m & g.neg);
    while (m) {
        unsigned i=__builtin_ctz(m), j=g.p[i];
        p+=__builtin_popcount(z>>j);
        z |= 1u<<j;
        m &= m-1;
    }
    return {z,(p&1)?-1:1};
}
std::pair<U,int> move(U k,const Lift &g) {
    uint32_t top=k>>32;
    auto [m,s]=theta_move(uint32_t(k),g);
    if (__builtin_parity(top_parity(top)&g.neg)) s=-s;
    return {(U(top_move(top,g))<<32)|m,s};
}
struct Chain {
    std::vector<Lift> rep,inv,gens;
    std::vector<uint32_t> kernel;
    std::vector<Top> tops;
    std::vector<std::vector<uint16_t>> stabs;
    std::vector<std::unordered_map<uint32_t,Theta>> memo;
    U cached=0,trials=0,killed=0,zero_stab=0;
    size_t max_stab=0;
    Chain() : tops(1u<<20) {
        int n,d,k;
        if (!(std::cin>>n>>d>>k) || n!=21504 || d<1 || d>32 || k!=50)
            throw std::runtime_error("bad signed table shape");
        auto read=[]() {
            Lift g;
            uint32_t seen=0;
            for (int i=0;i<32;i++) {
                int a;
                if (!(std::cin>>a) || a<0 || a>63 || ((a&31)<16)!=(i<16) || ((seen>>(a&31))&1))
                    throw std::runtime_error("bad lift");
                g.p[i]=a&31;seen|=1u<<(a&31);
                if(a&32) g.neg|=1u<<i;
            }
            return g;
        };
        for (int i=0;i<n;i++) {
            auto x=read(); rep.push_back(x);inv.push_back(x.inverse());
        }
        for(int i=0;i<d;i++){
            uint32_t x;
            if(!(std::cin>>x))throw std::runtime_error("bad diagonal kernel");
            kernel.push_back(x);
        }
        for(int i=0;i<k;i++)gens.push_back(read());
        for(unsigned t=0;t<(1u<<20);t++){
            unsigned a=t&31,b=(t>>5)&31,c=(t>>10)&31;
            if(a>b||b>c||tops[t].canonical!=(1u<<20))continue;
            unsigned j=stabs.size();stabs.emplace_back();
            for(unsigned i=0;i<rep.size();i++){
                auto x=top_move(t,rep[i]);
                if(x<t)throw std::runtime_error("top representative not minimal");
                if(x==t)stabs[j].push_back(i);
                if(tops[x].canonical==(1u<<20))
                    tops[x]={t,uint16_t(i),uint16_t(j)};
                else if(tops[x].canonical!=t)throw std::runtime_error("inconsistent top orbit");
            }
            if(stabs[j].empty())throw std::runtime_error("empty stabilizer");
            max_stab=std::max(max_stab,stabs[j].size());
        }
        memo.resize(stabs.size());
    }
    bool killed_diag(U k) const {
        auto m=uint32_t(k)^top_parity(k>>32);
        for(auto x:kernel)if(__builtin_parity(m&x))return true;
        return false;
    }
    std::pair<U,int> canon(U k,bool count=false) {
        if(killed_diag(k)){
            if(count)++killed;
            return {0,0};
        }
        uint32_t t=k>>32;
        auto tv=tops[t];
        if(tv.canonical==(1u<<20))throw std::runtime_error("bad top input");
        const auto &u=inv[tv.trans];
        auto [m,sg]=theta_move(uint32_t(k),u);
        if(__builtin_parity(top_parity(t)&u.neg))sg=-sg;
        auto &c=memo[tv.orbit];
        auto got=c.find(m);
        Theta ans;
        if(got!=c.end())ans=got->second;
        else{
            ans={~uint32_t(0),0};
            auto flip=top_parity(tv.canonical);
            for(auto j:stabs[tv.orbit]){
                auto &g=rep[j];
                auto [z,q]=theta_move(m,g);
                if(__builtin_parity(flip&g.neg))q=-q;
                if(z<ans.first)ans={z,q};
                else if(z==ans.first&&q!=ans.second)ans.second=0;
            }
            if(count)trials+=stabs[tv.orbit].size();
            if(cached<900000){c.emplace(m,ans);++cached;}
        }
        if(!ans.second){
            if(count)++zero_stab;
            return {0,0};
        }
        return {(U(tv.canonical)<<32)|ans.first,sg*ans.second};
    }
    std::pair<U,int> brute(U k) const {
        if(killed_diag(k))return {0,0};
        std::pair<U,int> ans={~U(0),0};
        for(const auto &g:rep){
            auto [z,s]=move(k,g);
            if(z<ans.first)ans={z,s};
            else if(z==ans.first&&s!=ans.second)ans.second=0;
        }
        if(!ans.second)return {0,0};
        return ans;
    }
    void control(U k){
        auto a=canon(k);
        if(a!=brute(k))throw std::runtime_error("stabilizer chain and direct orbit disagree");
        for(auto &g:gens){
            auto [q,s]=move(k,g);
            auto b=canon(q);b.second*=s;
            if(a!=b)throw std::runtime_error("signed generator relation not preserved");
        }
    }
};
#ifndef P05_N33_FOLD_NO_MAIN
int main(int argc,char **argv){
    try{
        if(argc!=4)return 2;
        U quota=std::stoull(argv[3]);
        Chain c;
        std::ifstream in(argv[1],std::ios::binary);
        if(!in)return 3;
        std::vector<U> counts(1u<<20);
        U n=0,k,last=0,tests=0;
        uint32_t v;
        while(in.read(reinterpret_cast<char*>(&k),8)){
            if(!in.read(reinterpret_cast<char*>(&v),4)||k<=last||!v||v>=P)
                throw std::runtime_error("bad B input record");
            last=k;
            if(n%131071==0){c.control(k);++tests;}
            auto t=c.tops[k>>32].canonical;
            if(t>=counts.size())throw std::runtime_error("invalid canonical top");
            ++counts[t];
            ++n;
        }
        if(!in.eof())throw std::runtime_error("B read failed");
        std::vector<std::pair<unsigned,unsigned>> cuts;
        unsigned begin=0;
        U load=0,maxbin=0;
        for(unsigned j=0;j<counts.size();j++){
            maxbin=std::max(maxbin,counts[j]);
            if(load+counts[j]>450000){
                if(j==begin||counts[j]>450000)
                    throw std::runtime_error("one canonical top exceeds the raw bucket bound: "+
                                             std::to_string(j)+":"+std::to_string(counts[j]));
                cuts.emplace_back(begin,j);begin=j;load=0;
            }
            load+=counts[j];
        }
        cuts.emplace_back(begin,counts.size());
        std::ofstream m(argv[2],std::ios::binary);
        if(!m)throw std::runtime_error("fold output open failure");
        U hist[5][9]={}, output=0, visited=0, peak=0, written=0;
        for(auto [lo,hi]:cuts){
            std::unordered_map<U,int> out;
            in.clear();in.seekg(0);
            U used=0;
            while(in.read(reinterpret_cast<char*>(&k),8)){
                if(!in.read(reinterpret_cast<char*>(&v),4))throw std::runtime_error("truncated bucket input");
                auto t=c.tops[k>>32].canonical;
                if(t<lo||t>=hi)continue;
                ++used;
                auto [q,s]=c.canon(k,true);
                if(s){
                    unsigned a=out[q]+(s<0?P-v:v);
                    if(a>=P)a-=P;
                    if(a)out[q]=a;else out.erase(q);
                }
                if(out.size()>450000)throw std::runtime_error("folded bucket exceeds live key cap");
                peak=std::max(peak,U(out.size()));
            }
            visited+=used;
            std::vector<std::pair<U,int>> a(out.begin(),out.end());
            std::sort(a.begin(),a.end());
            for(auto [q,z]:a){
                unsigned b=0,r=__builtin_popcount(unsigned(q)&0xffff);
                for(unsigned j:{36,41,46,51})b+=((q>>j)&1)==0;
                ++hist[b][r];
                if(12*(output+1)<=quota){
                    uint32_t x=z;
                    m.write(reinterpret_cast<const char*>(&q),8);
                    m.write(reinterpret_cast<const char*>(&x),4);
                    ++written;
                }
                ++output;
            }
        }
        m.close();
        if(!m||visited!=n)throw std::runtime_error("fold output or bucket coverage failure");
        std::cout<<"{\"input_terms\":"<<n<<",\"output_terms\":"<<output<<",\"diag_killed_inputs\":"<<c.killed
                 <<",\"negative_stabilizer_killed_inputs\":"<<c.zero_stab<<",\"top_orbits\":"<<c.stabs.size()
                 <<",\"maximum_theta_stabilizer_size\":"<<c.max_stab<<",\"theta_cache_entries\":"<<c.cached
                 <<",\"theta_trial_visits\":"<<c.trials<<",\"direct_orbit_controls\":"<<tests
                 <<",\"top_buckets\":"<<cuts.size()<<",\"largest_single_top_input\":"<<maxbin
                 <<",\"peak_folded_bucket_keys\":"<<peak<<",\"written_terms\":"<<written
                 <<",\"histogram\":[";
        for(int i=0;i<5;i++){
            if(i)std::cout<<',';
            std::cout<<'[';
            for(int j=0;j<9;j++)std::cout<<(j?",":"")<<hist[i][j];
            std::cout<<']';
        }
        std::cout<<"]}\n";
        return 0;
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
#endif
