#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
struct Item { std::uint32_t mask; std::int64_t value; };
std::vector<Item> read(const std::string& path) {
    std::ifstream in(path,std::ios::binary); if(!in) throw std::runtime_error("open");
    char magic[8]; in.read(magic,8); std::uint32_t n; in.read((char*)&n,4);
    std::vector<Item> out(n);for(auto& x:out){in.read((char*)&x.mask,4);in.read((char*)&x.value,8);}
    if(!in)throw std::runtime_error("short");return out;
}
std::string dec(__int128 v){if(!v)return "0";bool neg=v<0;if(neg)v=-v;std::string s;while(v){s.push_back(char('0'+v%10));v/=10;}if(neg)s.push_back('-');std::reverse(s.begin(),s.end());return s;}
int main(int argc,char** argv){
    if(argc!=7)return 2;
    int d=std::stoi(argv[3]), nrad=std::stoi(argv[4]);
    if(d<0||d>32||nrad<0||nrad>d)return 3;
    auto functional=read(argv[1]);
    std::array<int,128> opt{};std::ifstream in(argv[2],std::ios::binary);in.read((char*)opt.data(),512);if(!in)throw std::runtime_error("options");
    std::array<std::unordered_map<std::uint32_t,std::int64_t>,2> sources;
    for(int j=0;j<2;++j)for(auto x:read(argv[5+j]))sources[j][x.mask]=x.value;
    std::vector<std::uint32_t> choices;
    std::uint32_t bound=1u<<d;
    for(std::uint32_t x=0;x<bound;++x)if(__builtin_popcount(x)==nrad)choices.push_back(x);
    std::array<__int128,2> sums{0,0};
    for(auto const& item:functional){
        if(__builtin_popcount(item.mask)!=d)throw std::runtime_error("degree");
        std::array<int,32> bits{};int count=0;
        for(int k=0;k<32;++k)if(item.mask&(1u<<k))bits[count++]=k;
        for(auto select:choices){
            std::uint32_t output=0;int coefficient=1;
            for(int k=0;k<d;++k){
                bool radical=(select>>k)&1;
                int index=opt[4*bits[k]+(radical?0:2)];
                int value=opt[4*bits[k]+(radical?1:3)];
                std::uint32_t bit=1u<<index;
                if(output&bit){coefficient=0;break;}
                if(index<31 && (__builtin_popcount(output>>(index+1))&1))coefficient=-coefficient;
                coefficient*=value;output|=bit;
            }
            if(!coefficient)continue;
            for(int j=0;j<2;++j){auto it=sources[j].find(output);
                if(it!=sources[j].end())sums[j]+=(__int128)item.value*coefficient*it->second;}
        }
    }
    __int128 divisor=(__int128)1<<(d/2);
    for(int j=0;j<2;++j){if(sums[j]%divisor)throw std::runtime_error("denominator");std::cout<<dec(sums[j]/divisor)<<(j?'\n':' ');}
}
