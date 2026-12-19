// Sparse finite-field kernel preflight for exact Spin9 raising matrices.
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Entry = std::pair<uint32_t, uint32_t>;

template <typename T> T read_value(std::ifstream& in) {
    T value{};
    in.read(reinterpret_cast<char*>(&value), sizeof(T));
    if (!in) throw std::runtime_error("truncated input");
    return value;
}

template <typename T> void write_value(std::ofstream& out, T value) {
    out.write(reinterpret_cast<const char*>(&value), sizeof(T));
    if (!out) throw std::runtime_error("output write failed");
}

uint32_t power(uint32_t a, uint32_t e, uint32_t p) {
    uint64_t result = 1;
    uint64_t base = a;
    while (e) {
        if (e & 1) result = result * base % p;
        base = base * base % p;
        e >>= 1;
    }
    return static_cast<uint32_t>(result);
}

void subtract_into(const std::vector<Entry>& row,
                   const std::vector<Entry>& pivot,
                   uint32_t scale, uint32_t p,
                   std::vector<Entry>& next) {
    next.clear();
    next.reserve(row.size() + pivot.size());
    const uint32_t c = 65536u - p;
    size_t i = 0, j = 0;
    while (i < row.size() || j < pivot.size()) {
        uint32_t column;
        uint32_t a = 0, b = 0;
        if (j == pivot.size() ||
            (i < row.size() && row[i].first < pivot[j].first)) {
            column = row[i].first;
            a = row[i++].second;
        } else if (i == row.size() || pivot[j].first < row[i].first) {
            column = pivot[j].first;
            b = pivot[j++].second;
        } else {
            column = row[i].first;
            a = row[i++].second;
            b = pivot[j++].second;
        }
        uint32_t product = scale * b;
        uint32_t reduced = (product & 65535u) + c * (product >> 16);
        reduced = (reduced & 65535u) + c * (reduced >> 16);
        if (reduced >= p) reduced -= p;
        const uint32_t value = a >= reduced ? a - reduced : a + p - reduced;
        if (value) next.emplace_back(column, value);
    }
}

int main(int argc, char** argv) {
    try {
        if (argc != 5) throw std::runtime_error("usage: binary matrix prime output target_rank");
        const uint32_t p = std::stoul(argv[2]);
        const uint32_t target_rank = std::stoul(argv[4]);
        if (p != 65519 && p != 65521 && p != 65497 && p != 65479 && p != 65447)
            throw std::runtime_error("supported primes");
        std::ifstream in(argv[1], std::ios::binary);
        if (!in) throw std::runtime_error("input open failed");
        char magic[8];
        in.read(magic, 8);
        if (std::string(magic, 8) != "B4KERN01") throw std::runtime_error("input magic");
        const auto version = read_value<uint32_t>(in);
        const auto width = read_value<uint32_t>(in);
        const auto nrows = read_value<uint32_t>(in);
        const auto nnz = read_value<uint64_t>(in);
        if (version != 1 || width == 0 || nrows == 0 || target_rank > width)
            throw std::runtime_error("input header/target rank");
        std::vector<std::vector<Entry>> pivots(width);
        std::vector<uint32_t> work(width, 0);
        uint64_t entries = 0, fill_processed = 0;
        uint32_t rank = 0;
        uint32_t processed_rows = 0;
        for (uint32_t r = 0; r < nrows; ++r) {
            const auto count = read_value<uint32_t>(in);
            entries += count;
            std::priority_queue<uint32_t, std::vector<uint32_t>, std::greater<uint32_t>> active;
            uint32_t previous = 0;
            for (uint32_t i = 0; i < count; ++i) {
                const auto column = read_value<uint32_t>(in);
                const auto signed_value = read_value<int32_t>(in);
                if (column >= width || (i && column <= previous)) throw std::runtime_error("unsorted row");
                previous = column;
                int64_t value = signed_value % static_cast<int64_t>(p);
                if (value < 0) value += p;
                if (value) {
                    work[column] = static_cast<uint32_t>(value);
                    active.push(column);
                }
            }
            while (!active.empty()) {
                const auto lead = active.top();
                active.pop();
                if (!work[lead]) continue;
                const auto& prior = pivots[lead];
                if (prior.empty()) {
                    std::vector<Entry> row;
                    row.emplace_back(lead, work[lead]);
                    work[lead] = 0;
                    while (!active.empty()) {
                        const auto column = active.top();
                        active.pop();
                        if (!work[column]) continue;
                        row.emplace_back(column, work[column]);
                        work[column] = 0;
                    }
                    const auto inverse = power(row.front().second, p - 2, p);
                    for (auto& item : row)
                        item.second = static_cast<uint32_t>(uint64_t(item.second) * inverse % p);
                    pivots[lead] = std::move(row);
                    ++rank;
                    break;
                }
                const uint32_t factor = work[lead];
                fill_processed += prior.size();
                const uint32_t c = 65536u - p;
                for (const auto& item : prior) {
                    const uint32_t product = factor * item.second;
                    uint32_t reduced = (product & 65535u) + c * (product >> 16);
                    reduced = (reduced & 65535u) + c * (reduced >> 16);
                    if (reduced >= p) reduced -= p;
                    const uint32_t old = work[item.first];
                    const uint32_t value = old >= reduced ? old - reduced : old + p - reduced;
                    if (!old && value) active.push(item.first);
                    work[item.first] = value;
                }
            }
            processed_rows = r + 1;
            if (processed_rows % 20000 == 0)
                std::cerr << "progress rows=" << processed_rows << "/" << nrows
                          << " rank=" << rank << "/" << target_rank
                          << " fill=" << fill_processed << '\n';
            if (rank == target_rank) break;
        }
        if (processed_rows == nrows && entries != nnz)
            throw std::runtime_error("nnz mismatch");
        if (rank != target_rank)
            throw std::runtime_error("target rank not reached");
        const auto nullity = width - rank;
        std::ofstream out(argv[3], std::ios::binary);
        if (!out) throw std::runtime_error("output open failed");
        out.write("B4MOD001", 8);
        write_value<uint32_t>(out, 1);
        write_value<uint32_t>(out, p);
        write_value<uint32_t>(out, width);
        write_value<uint32_t>(out, rank);
        write_value<uint32_t>(out, nullity);
        write_value<uint32_t>(out, nrows);
        for (uint32_t free = 0; free < width; ++free) {
            if (!pivots[free].empty()) continue;
            std::vector<uint32_t> vector(width, 0);
            vector[free] = 1;
            for (uint32_t lead = width; lead-- > 0;) {
                if (pivots[lead].empty()) continue;
                uint64_t sum = 0;
                const auto& pivot = pivots[lead];
                for (size_t i = 1; i < pivot.size(); ++i) {
                    sum += uint64_t(pivot[i].second) * vector[pivot[i].first];
                    if (sum > (uint64_t(1) << 60)) sum %= p;
                }
                vector[lead] = static_cast<uint32_t>((p - sum % p) % p);
            }
            write_value<uint32_t>(out, free);
            out.write(reinterpret_cast<const char*>(vector.data()),
                      static_cast<std::streamsize>(width) * sizeof(uint32_t));
        }
        if (!out) throw std::runtime_error("output write failed");
        std::cout << "{\"prime\":" << p << ",\"width\":" << width
                  << ",\"rows\":" << nrows << ",\"nnz\":" << nnz
                  << ",\"rank\":" << rank << ",\"nullity\":" << nullity
                  << ",\"processed_rows\":" << processed_rows
                  << ",\"fill_processed\":" << fill_processed << "}\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
