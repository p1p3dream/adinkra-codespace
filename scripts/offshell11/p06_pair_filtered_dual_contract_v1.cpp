// Exact pair-factorized formal-to-unit exterior contraction at fixed radial N.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

struct Choice { int32_t low, low_coeff, high, high_coeff; };
struct Record { uint32_t mask; int64_t value; };

template <typename T> T take(std::ifstream &stream) {
    T value{};
    stream.read(reinterpret_cast<char *>(&value), sizeof(value));
    if (!stream) throw std::runtime_error("short binary input");
    return value;
}

std::vector<Record> records(const char *path) {
    std::ifstream stream(path, std::ios::binary);
    if (!stream) throw std::runtime_error("missing input");
    char magic[8]; stream.read(magic, 8);
    if (std::string(magic, 8) != "P06F14I1") throw std::runtime_error("wrong magic");
    auto count = take<uint32_t>(stream);
    std::vector<Record> out;
    out.reserve(count);
    for (uint32_t i = 0; i < count; ++i)
        out.push_back({take<uint32_t>(stream), take<int64_t>(stream)});
    return out;
}

int shuffle_sign(uint32_t mask) {
    int crossings = 0;
    for (int j = 0; j < 16; ++j)
        if (mask & (1u << (16 + j)))
            crossings += __builtin_popcount((mask & 0xffffu) & (0xffffu << (j + 1)));
    return (crossings & 1) ? -1 : 1;
}

uint32_t group_key(uint32_t mask) {
    uint32_t low = mask & 65535u, high = mask >> 16;
    return ((low & high) << 16) | (low ^ high);
}

int matrix_entry(const std::array<Choice, 32> &choice, int pair, int output, int input) {
    const auto &c = choice[pair + 16 * input];
    if (c.low != pair || c.high != pair + 16) throw std::runtime_error("not pair-local");
    return output ? c.high_coeff : c.low_coeff;
}

__int128 coeff(uint32_t source, uint32_t target, int N,
               const std::array<Choice, 32> &H, const std::array<Choice, 32> &S) {
    if (group_key(source) != group_key(target)) return 0;
    std::array<__int128, 17> poly{}; poly[0] = 1;
    int max_degree = 0;
    for (int j = 0; j < 16; ++j) {
        int sl = (source >> j) & 1u, sh = (source >> (j + 16)) & 1u;
        int tl = (target >> j) & 1u, th = (target >> (j + 16)) & 1u;
        if (!sl && !sh) continue;
        int a = 0, b = 0;
        if (sl && sh) {
            int hd = matrix_entry(H, j, 0, 0) * matrix_entry(H, j, 1, 1)
                   - matrix_entry(H, j, 0, 1) * matrix_entry(H, j, 1, 0);
            int sd = matrix_entry(S, j, 0, 0) * matrix_entry(S, j, 1, 1)
                   - matrix_entry(S, j, 0, 1) * matrix_entry(S, j, 1, 0);
            b = hd * sd;
        } else {
            int input = sh ? 1 : 0, output = th ? 1 : 0;
            a = matrix_entry(S, j, output, 1) * matrix_entry(H, j, 1, input);
            b = matrix_entry(S, j, output, 0) * matrix_entry(H, j, 0, input);
        }
        for (int k = max_degree + 1; k >= 0; --k) {
            __int128 old = k <= max_degree ? poly[k] : 0;
            __int128 lower = k ? poly[k - 1] : 0;
            poly[k] = a * old + b * lower;
        }
        ++max_degree;
    }
    return (N <= max_degree ? poly[N] : 0) * shuffle_sign(source) * shuffle_sign(target);
}

std::string decimal(__int128 value) {
    if (value == 0) return "0";
    bool negative = value < 0;
    if (negative) value = -value;
    std::string out;
    while (value) { out.push_back('0' + value % 10); value /= 10; }
    if (negative) out.push_back('-');
    std::reverse(out.begin(), out.end());
    return out;
}

int main(int argc, char **argv) {
    if (argc != 6) return 2;
    try {
        auto formal = records(argv[1]), dual = records(argv[2]);
        std::array<Choice, 32> H{}, S{};
        std::ifstream hfile(argv[3], std::ios::binary), sfile(argv[4], std::ios::binary);
        hfile.read(reinterpret_cast<char *>(H.data()), sizeof(H));
        sfile.read(reinterpret_cast<char *>(S.data()), sizeof(S));
        if (!hfile || !sfile) throw std::runtime_error("short options");
        int N = std::stoi(argv[5]);
        std::map<uint32_t, std::vector<Record>> grouped;
        for (auto rec : dual) grouped[group_key(rec.mask)].push_back(rec);
        __int128 total = 0;
        uint64_t pairs = 0, nonzero = 0;
        for (auto src : formal) {
            auto it = grouped.find(group_key(src.mask));
            if (it == grouped.end()) continue;
            for (auto dst : it->second) {
                ++pairs;
                __int128 c = coeff(src.mask, dst.mask, N, H, S);
                if (c) { total += c * src.value * dst.value; ++nonzero; }
            }
        }
        std::cout << "formal=" << formal.size() << " dual=" << dual.size()
                  << " matching_pairs=" << pairs << " nonzero_pairs=" << nonzero
                  << " numerator=" << decimal(total) << "\n";
    } catch (const std::exception &e) {
        std::cerr << e.what() << "\n";
        return 3;
    }
}
