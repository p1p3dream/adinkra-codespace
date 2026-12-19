// Exact exterior Spin-rotor expansion restricted to an arbitrary radical degree.
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>
#include <algorithm>

struct Record { uint32_t mask; int64_t value; };
struct Choice { int32_t radical, radical_coeff, active, active_coeff; };

template <class T> T read(std::ifstream& in) {
    T x{};
    in.read(reinterpret_cast<char*>(&x), sizeof(T));
    if (!in) throw std::runtime_error("short input");
    return x;
}

int main(int argc, char** argv) {
    if (argc != 4 && argc != 5) return 2;
    const int target_radical = argc == 5 ? std::atoi(argv[4]) : 4;
    if (target_radical < -1 || target_radical > 16) return 2;
    std::ifstream input(argv[1], std::ios::binary), options(argv[2],std::ios::binary);
    if (!input || !options) return 3;
    char magic[8]; input.read(magic,8);
    if (std::string(magic,8)!="P06F14I1" && std::string(magic,8)!="P06H14J1") return 4;
    const auto count = read<uint32_t>(input);
    std::array<Choice,32> choice{};
    options.read(reinterpret_cast<char*>(choice.data()),sizeof(Choice)*choice.size());
    if (!options) return 5;
    std::vector<uint32_t> comb;
    int source_degree=-1;
    std::unordered_map<uint32_t,int64_t> result;
    result.reserve(500000);
    uint64_t candidates=0,nonzero=0;
    for (uint32_t n=0;n<count;n++) {
        auto mask=read<uint32_t>(input);
        auto value=read<int64_t>(input);
        const int degree=__builtin_popcount(mask);
        if (degree<1 || degree>18) return 7;
        if (source_degree<0) {
            source_degree=degree;
            for (uint32_t c=0;c<(1U<<degree);c++)
                if (target_radical==-1 || __builtin_popcount(c)==target_radical) comb.push_back(c);
            if (comb.empty()) return 6;
        } else if (source_degree!=degree) return 7;
        std::array<int,18> old{}; int p=0;
        for (int i=0;i<32;i++) if ((mask>>i)&1U) old[p++]=i;
        for (auto c:comb) {
            uint32_t out=0; int64_t coeff=value;
            for (int k=0;k<degree;k++) {
                const auto &o=choice[old[k]];
                const bool radial=((c>>k)&1U)!=0;
                const int index=radial?o.radical:o.active;
                const int factor=radial?o.radical_coeff:o.active_coeff;
                if (index<0 || index>=32 || factor==0) return 8;
                if ((out>>index)&1U) {coeff=0;break;}
                if (index<31 && (__builtin_popcount(out>>(index+1))&1U)) coeff=-coeff;
                coeff*=factor; out|=1U<<index;
            }
            candidates++;
            if (coeff) {result[out]+=coeff;nonzero++;}
        }
    }
    std::vector<Record> rows;
    rows.reserve(result.size());
    for (auto [mask,value]:result) if (value) {
        if ((target_radical>=0 && __builtin_popcount(mask&65535U)!=target_radical)
            || __builtin_popcount(mask)!=source_degree) return 9;
        rows.push_back({mask,value});
    }
    std::sort(rows.begin(),rows.end(),[](const auto&a,const auto&b){return a.mask<b.mask;});
    std::ofstream output(argv[3],std::ios::binary);
    output.write("P06F14O1",8);
    auto size=static_cast<uint32_t>(rows.size());
    output.write(reinterpret_cast<const char*>(&size),4);
    for (auto r:rows) {
        output.write(reinterpret_cast<const char*>(&r.mask),4);
        output.write(reinterpret_cast<const char*>(&r.value),8);
    }
    std::cout << "input="<<count<<" candidates="<<candidates<<" nonzero="<<nonzero
              <<" output="<<rows.size()<<"\n";
}
