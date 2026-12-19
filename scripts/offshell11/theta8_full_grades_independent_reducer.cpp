// Independent exact sparse reducer for the fixed theta8 source j2..j5 outputs.
#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

struct Action { uint8_t vector, spinor; int8_t real, imag; };
struct Source { uint32_t form, mask; int32_t real, imag; };
struct Value { int64_t real=0, imag=0; };

template<typename T> T read_one(std::ifstream& in) {
    T value{};
    if (!in.read(reinterpret_cast<char*>(&value), sizeof(T))) throw std::runtime_error("short read");
    return value;
}

int main(int argc, char** argv) try {
    if (argc < 4 || argc > 6) throw std::runtime_error("usage: actions grade source1 [source2] [source3]");
    int target_grade=std::stoi(argv[2]);
    if (target_grade<2 || target_grade>5) throw std::runtime_error("bad target grade");
    std::ifstream act(argv[1], std::ios::binary);
    char magic[8];
    act.read(magic, 8);
    if (std::memcmp(magic, "TH8ACT01", 8)) throw std::runtime_error("bad action magic");
    auto forms=read_one<uint32_t>(act), charges=read_one<uint32_t>(act), width=read_one<uint32_t>(act);
    if (forms!=330 || charges!=32 || width!=11) throw std::runtime_error("bad action shape");
    std::vector<Action> actions(size_t(forms)*charges*width);
    if (!act.read(reinterpret_cast<char*>(actions.data()), actions.size()*sizeof(Action)))
        throw std::runtime_error("short action payload");
    if (act.peek()!=EOF) throw std::runtime_error("action trailing bytes");
    std::unordered_map<uint64_t, Value> output;
    output.reserve(target_grade==2 || target_grade==5 ? 2900000 : 7600000);
    uint64_t source_records=0, emissions=0;
    for (int arg=3; arg<argc; ++arg) {
        std::ifstream in(argv[arg], std::ios::binary);
        in.read(magic, 8);
        if (std::memcmp(magic, "TH8PHY01", 8)) throw std::runtime_error("bad source magic");
        uint64_t count=read_one<uint64_t>(in);
        for (uint64_t n=0; n<count; ++n) {
            Source source=read_one<Source>(in);
            if (source.form>=330 || std::popcount(source.mask)!=8)
                throw std::runtime_error("bad source record");
            source_records++;
            uint32_t bits=source.mask;
            while (bits) {
                uint32_t bit=bits & -bits;
                bits ^= bit;
                uint32_t target=source.mask ^ bit;
                if (std::popcount(target & 65535u)!=target_grade) continue;
                unsigned charge=std::countr_zero(bit);
                int parity=(std::popcount(source.mask & (bit-1)) & 1) ? -1 : 1;
                const Action* row=&actions[(size_t(source.form)*32+charge)*11];
                for (int j=0;j<11;++j) {
                    const auto& a=row[j];
                    uint64_t key=(uint64_t(a.vector)<<37)|(uint64_t(a.spinor)<<32)|target;
                    Value& v=output[key];
                    v.real += parity*(int64_t(source.real)*a.real-int64_t(source.imag)*a.imag);
                    v.imag += parity*(int64_t(source.real)*a.imag+int64_t(source.imag)*a.real);
                    emissions++;
                }
            }
        }
        if (in.peek()!=EOF) throw std::runtime_error("source trailing bytes");
        std::cerr << "group=" << arg-2 << " records=" << count
                  << " keys=" << output.size() << '\n';
    }
    uint64_t nonzero=0;
    for (const auto& [key,v]: output) {
        if (v.real || v.imag) {
            if (nonzero++<3) std::cerr << "nonzero " << key << ' ' << v.real << ' ' << v.imag << '\n';
        }
    }
    std::cout << "source_records=" << source_records << " emissions=" << emissions
              << " keys=" << output.size() << " nonzero=" << nonzero << '\n';
    uint64_t expected_keys=(target_grade==2 || target_grade==5) ? 2844160 : 7430192;
    if (output.size()!=expected_keys || nonzero)
        return 2;
    return 0;
} catch (const std::exception& error) {
    std::cerr << "J3_INDEPENDENT_FAIL " << error.what() << '\n';
    return 1;
}
