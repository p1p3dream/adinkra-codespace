// Full modular residual check for a streamed sparse raising matrix and kernel basis.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

template <typename T> T read(std::ifstream& in) {
    T value{};
    in.read(reinterpret_cast<char*>(&value),sizeof(T));
    if (!in) throw std::runtime_error("truncated input");
    return value;
}

int main(int argc,char** argv) {
    try {
        if (argc!=3) throw std::runtime_error("usage: matrix mod_basis");
        std::ifstream matrix(argv[1],std::ios::binary),mod(argv[2],std::ios::binary);
        if (!matrix || !mod) throw std::runtime_error("open failed");
        char mm[8],bm[8];matrix.read(mm,8);mod.read(bm,8);
        if (std::string(mm,8)!="B4KERN01" || std::string(bm,8)!="B4MOD001")
            throw std::runtime_error("magic mismatch");
        const auto mv=read<uint32_t>(matrix),width=read<uint32_t>(matrix),rows=read<uint32_t>(matrix);
        const auto nnz=read<uint64_t>(matrix);
        const auto bv=read<uint32_t>(mod),prime=read<uint32_t>(mod),bwidth=read<uint32_t>(mod);
        const auto rank=read<uint32_t>(mod),nullity=read<uint32_t>(mod),brows=read<uint32_t>(mod);
        if (mv!=1 || bv!=1 || width!=bwidth || rows!=brows || rank+nullity!=width)
            throw std::runtime_error("header mismatch");
        std::vector<std::vector<uint32_t>> vectors(nullity,std::vector<uint32_t>(width));
        for (auto& vector:vectors) {
            const auto free=read<uint32_t>(mod);
            mod.read(reinterpret_cast<char*>(vector.data()),width*sizeof(uint32_t));
            if (!mod || vector[free]!=1) throw std::runtime_error("basis free coordinate");
        }
        if (mod.get()!=EOF) throw std::runtime_error("basis trailing bytes");
        uint64_t seen=0;
        for (uint32_t row=0;row<rows;++row) {
            const auto count=read<uint32_t>(matrix);seen+=count;
            std::vector<std::pair<uint32_t,int32_t>> entries(count);
            for (auto& entry:entries) {
                entry.first=read<uint32_t>(matrix);
                entry.second=read<int32_t>(matrix);
                if (entry.first>=width) throw std::runtime_error("column range");
            }
            for (uint32_t copy=0;copy<nullity;++copy) {
                int64_t sum=0;
                for (const auto& entry:entries)
                    sum+=int64_t(entry.second)*vectors[copy][entry.first];
                auto residual=sum%int64_t(prime);
                if (residual<0) residual+=prime;
                if (residual) {
                    std::cout << "{\"passed\":false,\"row\":" << row
                              << ",\"copy\":" << copy << ",\"residual\":"
                              << residual << ",\"prime\":" << prime << "}\n";
                    return 2;
                }
            }
        }
        if (seen!=nnz || matrix.get()!=EOF) throw std::runtime_error("matrix length");
        std::cout << "{\"passed\":true,\"rows\":" << rows
                  << ",\"nullity\":" << nullity << ",\"prime\":"
                  << prime << "}\n";
        return 0;
    } catch(const std::exception& e) {
        std::cerr << e.what() << '\n';return 1;
    }
}
