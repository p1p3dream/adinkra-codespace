// Independent 16-block exterior transform. Each local 2x2 block is wedged
// first; global input/output shuffle parities are applied afterward.
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

struct Choice { int32_t lower, lower_coeff, upper, upper_coeff; };
struct Local { uint8_t count; uint8_t out[2]; int32_t coeff[2]; };

template <typename T> T take(std::ifstream &stream) {
    T value{};
    stream.read(reinterpret_cast<char *>(&value), sizeof(value));
    if (!stream) throw std::runtime_error("short binary input");
    return value;
}

int shuffle_sign(uint32_t mask) {
    int crossings = 0;
    for (int j = 0; j < 16; ++j)
        if (mask & (1u << (16 + j)))
            crossings += __builtin_popcount((mask & 0xffffu) &
                                            (0xffffu << (j + 1)));
    return (crossings & 1) ? -1 : 1;
}

void visit(int block, uint32_t output, int64_t coeff,
           const std::array<Local, 16> &locals, int target_radical,
           std::map<uint32_t, int64_t> &result) {
    if (block == 16) {
        if (target_radical >= 0 &&
            __builtin_popcount(output & 0xffffu) != target_radical) return;
        result[output] += coeff * shuffle_sign(output);
        return;
    }
    const auto &local = locals[block];
    for (int i = 0; i < local.count; ++i)
        visit(block + 1, output | (uint32_t(local.out[i] & 1) << block)
              | (uint32_t((local.out[i] >> 1) & 1) << (16 + block)),
              coeff * local.coeff[i], locals, target_radical, result);
}

int main(int argc, char **argv) {
    if (argc != 5) return 2;
    std::ifstream input(argv[1], std::ios::binary);
    std::ifstream optfile(argv[2], std::ios::binary);
    if (!input || !optfile) return 3;
    char magic[8]; input.read(magic, 8);
    if (std::string(magic, 8) != "P06F14I1") return 4;
    auto count = take<uint32_t>(input);
    std::array<Choice, 32> choice{};
    optfile.read(reinterpret_cast<char *>(choice.data()), sizeof(choice));
    if (!optfile) return 5;
    int target_radical = std::stoi(argv[4]);
    std::map<uint32_t, int64_t> result;
    for (uint32_t record = 0; record < count; ++record) {
        uint32_t mask = take<uint32_t>(input);
        int64_t source_coeff = take<int64_t>(input);
        std::array<Local, 16> locals{};
        for (int j = 0; j < 16; ++j) {
            bool lo = (mask >> j) & 1, hi = (mask >> (16+j)) & 1;
            if (!lo && !hi) locals[j] = {1, {0, 0}, {1, 0}};
            else if (lo != hi) {
                const auto &c = choice[lo ? j : 16+j];
                if (c.lower != j || c.upper != 16+j) return 6;
                locals[j] = {2, {1, 2}, {c.lower_coeff, c.upper_coeff}};
            } else {
                const auto &a = choice[j], &b = choice[16+j];
                if (a.lower != j || a.upper != 16+j ||
                    b.lower != j || b.upper != 16+j) return 7;
                int det = a.lower_coeff * b.upper_coeff
                        - a.upper_coeff * b.lower_coeff;
                locals[j] = {1, {3, 0}, {det, 0}};
            }
        }
        visit(0, 0, source_coeff * shuffle_sign(mask), locals,
              target_radical, result);
    }
    std::ofstream output(argv[3], std::ios::binary);
    output.write("P06F14O1", 8);
    uint32_t support = 0;
    for (auto [mask, coeff] : result) if (coeff) ++support;
    output.write(reinterpret_cast<const char *>(&support), 4);
    for (auto [mask, coeff] : result) if (coeff) {
        output.write(reinterpret_cast<const char *>(&mask), 4);
        output.write(reinterpret_cast<const char *>(&coeff), 8);
    }
    std::cout << "input=" << count << " output=" << support << "\n";
}
