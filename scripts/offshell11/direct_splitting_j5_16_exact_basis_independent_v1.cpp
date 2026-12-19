// Independent exact integer residual scan for a B4KERN raising matrix.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

template <typename T> T get(std::ifstream& f) {
    T v{};
    f.read(reinterpret_cast<char*>(&v), sizeof(v));
    if (!f) throw std::runtime_error("truncated input");
    return v;
}

int main(int argc, char** argv) {
    if (argc != 3) return 2;
    std::ifstream matrix(argv[1], std::ios::binary), basis_file(argv[2], std::ios::binary);
    if (!matrix || !basis_file) return 3;
    char magic[8];
    matrix.read(magic, 8);
    if (std::string(magic, 8) != "B4KERN01") return 4;
    const auto version = get<uint32_t>(matrix), width = get<uint32_t>(matrix), rows = get<uint32_t>(matrix);
    const auto nnz = get<uint64_t>(matrix);
    if (version != 1) return 5;
    basis_file.read(magic, 8);
    if (std::string(magic, 8) != "B4EXACT1") return 6;
    const auto n = get<uint32_t>(basis_file), bw = get<uint32_t>(basis_file);
    if (bw != width) return 7;
    std::vector<int32_t> basis(uint64_t(n) * width);
    basis_file.read(reinterpret_cast<char*>(basis.data()), basis.size() * sizeof(int32_t));
    if (!basis_file || basis_file.peek() != EOF) return 8;
    uint64_t visited = 0;
    int32_t mutation_delta = 0;
    for (uint32_t r = 0; r < rows; ++r) {
        auto count = get<uint32_t>(matrix);
        visited += count;
        std::vector<uint32_t> cols(count);
        std::vector<int32_t> coeff(count);
        for (uint32_t j = 0; j < count; ++j) {
            cols[j] = get<uint32_t>(matrix);
            coeff[j] = get<int32_t>(matrix);
            if (cols[j] >= width || (j && cols[j] <= cols[j-1]) || !coeff[j]) return 9;
        }
        for (uint32_t k = 0; k < n; ++k) {
            int64_t value = 0;
            for (uint32_t j = 0; j < count; ++j)
                value += int64_t(coeff[j]) * basis[uint64_t(k) * width + cols[j]];
            if (value) return 10;
            if (!mutation_delta && r == 0 && k == 0)
                for (uint32_t j = 0; j < count; ++j)
                    if (basis[cols[j]]) { mutation_delta = basis[cols[j]]; break; }
        }
    }
    if (visited != nnz || matrix.peek() != EOF || !mutation_delta) return 11;
    std::cout << "{\"width\":" << width << ",\"rows\":" << rows
              << ",\"nonzero_entries\":" << visited << ",\"basis_vectors\":" << n
              << ",\"exact_zero_residual_checks\":" << uint64_t(n)*rows
              << ",\"first_row_single_entry_mutation_delta\":" << mutation_delta << "}\n";
}
