#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

struct Record { std::uint32_t mask; std::int64_t value; };

std::vector<Record> read_records(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("open records");
    char magic[8]; in.read(magic, 8);
    std::uint32_t count = 0; in.read(reinterpret_cast<char*>(&count), 4);
    std::vector<Record> result(count);
    for (auto& item : result) {
        in.read(reinterpret_cast<char*>(&item.mask), 4);
        in.read(reinterpret_cast<char*>(&item.value), 8);
    }
    if (!in) throw std::runtime_error("short records");
    return result;
}

std::string decimal(__int128 number) {
    if (!number) return "0";
    bool negative = number < 0;
    if (negative) number = -number;
    std::string out;
    while (number) { out.push_back(char('0' + number % 10)); number /= 10; }
    if (negative) out.push_back('-');
    std::reverse(out.begin(), out.end());
    return out;
}

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    auto functional = read_records(argv[1]);
    std::ifstream opt(argv[2], std::ios::binary);
    if (!opt) throw std::runtime_error("open options");
    std::array<std::int32_t, 128> options{};
    opt.read(reinterpret_cast<char*>(options.data()), 512);
    if (!opt) throw std::runtime_error("short options");
    std::array<std::unordered_map<std::uint32_t, std::int64_t>, 2> sources;
    for (int j = 0; j < 2; ++j)
        for (auto item : read_records(argv[3 + j])) sources[j][item.mask] = item.value;
    std::vector<std::uint16_t> choose;
    for (int x = 0; x < 65536; ++x)
        if (__builtin_popcount(unsigned(x)) == 8) choose.push_back(std::uint16_t(x));
    if (choose.size() != 12870) throw std::runtime_error("choose count");
    std::array<__int128, 2> sums{0, 0};
    for (const auto& item : functional) {
        if (__builtin_popcount(item.mask) != 16) throw std::runtime_error("degree");
        std::array<int, 16> input{};
        int place = 0;
        for (int bit = 0; bit < 32; ++bit) if (item.mask & (1u << bit)) input[place++] = bit;
        for (auto select : choose) {
            std::uint32_t output = 0;
            int coefficient = 1;
            for (int k = 0; k < 16; ++k) {
                int branch = (select >> k) & 1;
                int index = options[4 * input[k] + (branch ? 0 : 2)];
                int value = options[4 * input[k] + (branch ? 1 : 3)];
                std::uint32_t bit = 1u << index;
                if (output & bit) { coefficient = 0; break; }
                if (index < 31 && (__builtin_popcount(output >> (index + 1)) & 1))
                    coefficient = -coefficient;
                coefficient *= value;
                output |= bit;
            }
            if (!coefficient) continue;
            for (int j = 0; j < 2; ++j) {
                auto it = sources[j].find(output);
                if (it != sources[j].end()) {
                    sums[j] += __int128(item.value) * coefficient * it->second;
                }
            }
        }
    }
    for (int j = 0; j < 2; ++j) {
        if (sums[j] % 256) throw std::runtime_error("rotor denominator");
        std::cout << decimal(sums[j] / 256) << (j ? '\n' : ' ');
    }
}
