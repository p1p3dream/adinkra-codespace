// Independent full modular-kernel residual verifier for sparse B4 raising maps.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

template <class T> T take(std::ifstream& f) {
    T value{};
    f.read(reinterpret_cast<char*>(&value), sizeof(value));
    if (!f) throw std::runtime_error("truncated binary");
    return value;
}

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::runtime_error("usage: matrix kernel");
        std::ifstream matrix(argv[1], std::ios::binary), kernel(argv[2], std::ios::binary);
        if (!matrix || !kernel) throw std::runtime_error("open");
        char magic[8];
        matrix.read(magic, 8);
        if (std::string(magic, 8) != "B4KERN01") throw std::runtime_error("matrix magic");
        const auto mv = take<uint32_t>(matrix), width = take<uint32_t>(matrix);
        const auto rows = take<uint32_t>(matrix);
        const auto nnz = take<uint64_t>(matrix);
        kernel.read(magic, 8);
        if (std::string(magic, 8) != "B4MOD001") throw std::runtime_error("kernel magic");
        const auto kv = take<uint32_t>(kernel), prime = take<uint32_t>(kernel);
        const auto kwidth = take<uint32_t>(kernel), rank = take<uint32_t>(kernel);
        const auto nullity = take<uint32_t>(kernel), krows = take<uint32_t>(kernel);
        if (mv != 1 || kv != 1 || prime != 65521 || kwidth != width ||
            rank + nullity != width || krows != rows) throw std::runtime_error("header mismatch");
        std::vector<uint32_t> free_columns(nullity);
        std::vector<uint32_t> basis(uint64_t(nullity) * width);
        for (uint32_t k = 0; k < nullity; ++k) {
            free_columns[k] = take<uint32_t>(kernel);
            kernel.read(reinterpret_cast<char*>(&basis[uint64_t(k) * width]),
                        uint64_t(width) * sizeof(uint32_t));
            if (!kernel || free_columns[k] >= width) throw std::runtime_error("kernel size");
        }
        if (kernel.peek() != EOF) throw std::runtime_error("kernel trailing bytes");
        for (uint32_t k = 0; k < nullity; ++k)
            for (uint32_t l = 0; l < nullity; ++l)
                if (basis[uint64_t(k) * width + free_columns[l]] != (k == l))
                    throw std::runtime_error("free-column identity");
        uint64_t checked = 0, residual_checks = 0;
        uint32_t mutation_row = 0, mutation_col = 0, mutation_vector = 0, mutation_delta = 0;
        bool mutated = false;
        for (uint32_t row = 0; row < rows; ++row) {
            const auto count = take<uint32_t>(matrix);
            checked += count;
            std::vector<uint32_t> cols(count);
            std::vector<int32_t> coefficients(count);
            for (uint32_t j = 0; j < count; ++j) {
                cols[j] = take<uint32_t>(matrix);
                coefficients[j] = take<int32_t>(matrix);
                if (cols[j] >= width || (j && cols[j] <= cols[j - 1]) ||
                    !coefficients[j] || coefficients[j] < -2 || coefficients[j] > 2)
                    throw std::runtime_error("invalid sparse row");
            }
            for (uint32_t k = 0; k < nullity; ++k) {
                int64_t dot = 0;
                for (uint32_t j = 0; j < count; ++j)
                    dot += int64_t(coefficients[j]) * basis[uint64_t(k) * width + cols[j]];
                if ((dot % prime + prime) % prime) throw std::runtime_error("nonzero modular residual");
                ++residual_checks;
                if (!mutated) for (uint32_t j = 0; j < count; ++j) {
                    auto delta = basis[uint64_t(k) * width + cols[j]];
                    if (delta) {
                        mutation_row = row; mutation_col = cols[j]; mutation_vector = k;
                        mutation_delta = delta; mutated = true; break;
                    }
                }
            }
        }
        if (checked != nnz || matrix.peek() != EOF || !mutated)
            throw std::runtime_error("matrix count or mutation");
        std::cout << "{\"prime\":" << prime << ",\"width\":" << width
                  << ",\"rows\":" << rows << ",\"entries\":" << checked
                  << ",\"reported_rank\":" << rank << ",\"kernel_vectors\":" << nullity
                  << ",\"zero_residual_checks\":" << residual_checks
                  << ",\"one_entry_plus_one_mutation\":{\"row\":" << mutation_row
                  << ",\"column\":" << mutation_col << ",\"kernel_vector\":"
                  << mutation_vector << ",\"delta\":" << mutation_delta << "}}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
