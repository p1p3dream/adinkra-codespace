#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

static void set_fraction(fmpq *value, const std::string &num,
                         const std::string &den) {
    const std::string text = num + "/" + den;
    if (fmpq_set_str(value, text.c_str(), 10) != 0) {
        throw std::runtime_error("invalid rational " + text);
    }
}

static std::string fraction_text(const fmpq *value) {
    char *raw = fmpq_get_str(nullptr, 10, value);
    std::string result(raw);
    flint_free(raw);
    return result;
}

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: dual_flint MATRIX.tsv RHS.tsv OUTPUT.tsv\n";
        return 2;
    }
    flint_set_num_threads(2);
    std::ifstream source(argv[1]);
    int rows = 0, columns = 0, nonzero = 0;
    if (!(source >> rows >> columns >> nonzero) || rows != 559 || columns != 683) {
        throw std::runtime_error("matrix header");
    }
    fmpq_mat_t matrix;
    fmpq_mat_init(matrix, rows, columns);
    std::vector<std::pair<int, int>> entries;
    entries.reserve(nonzero);
    for (int i = 0; i < nonzero; ++i) {
        int row, column;
        std::string numerator, denominator;
        if (!(source >> row >> column >> numerator >> denominator) ||
            row < 0 || row >= rows || column < 0 || column >= columns) {
            throw std::runtime_error("matrix entry");
        }
        set_fraction(fmpq_mat_entry(matrix, row, column), numerator, denominator);
        entries.emplace_back(row, column);
    }
    std::string extra;
    if (source >> extra) throw std::runtime_error("trailing matrix entries");

    std::ifstream rhs_file(argv[2]);
    int rhs_columns = 0, pivot_count = 0, rhs_count = 0;
    if (!(rhs_file >> rhs_columns >> pivot_count >> rhs_count) ||
        rhs_columns != columns || pivot_count != rows || rhs_count != 2) {
        throw std::runtime_error("RHS header");
    }
    std::vector<int> pivots;
    pivots.reserve(rows);
    fmpq_mat_t rhs_all;
    fmpq_mat_init(rhs_all, columns, 2);
    for (int i = 0; i < columns; ++i) {
        int column, is_pivot;
        std::string n0, d0, n1, d1;
        if (!(rhs_file >> column >> is_pivot >> n0 >> d0 >> n1 >> d1) ||
            column != i || (is_pivot != 0 && is_pivot != 1)) {
            throw std::runtime_error("RHS entry");
        }
        if (is_pivot) pivots.push_back(i);
        set_fraction(fmpq_mat_entry(rhs_all, i, 0), n0, d0);
        set_fraction(fmpq_mat_entry(rhs_all, i, 1), n1, d1);
    }
    if (rhs_file >> extra || static_cast<int>(pivots.size()) != rows) {
        throw std::runtime_error("RHS pivot count or trailing entries");
    }

    fmpq_mat_t square, rhs_pivot, solution;
    fmpq_mat_init(square, rows, rows);
    fmpq_mat_init(rhs_pivot, rows, 2);
    fmpq_mat_init(solution, rows, 2);
    for (int pivot = 0; pivot < rows; ++pivot) {
        const int column = pivots[pivot];
        for (int row = 0; row < rows; ++row) {
            fmpq_set(fmpq_mat_entry(square, pivot, row),
                     fmpq_mat_entry(matrix, row, column));
        }
        for (int right = 0; right < 2; ++right) {
            fmpq_set(fmpq_mat_entry(rhs_pivot, pivot, right),
                     fmpq_mat_entry(rhs_all, column, right));
        }
    }
    std::cerr << "solving exact " << rows << "x" << rows << " system\n";
    if (!fmpq_mat_solve_multi_mod(solution, square, rhs_pivot)) {
        throw std::runtime_error("exact solve singular");
    }
    std::cerr << "verifying all " << columns << " columns\n";
    fmpq_mat_t response;
    fmpq_mat_init(response, columns, 2);
    for (auto [row, column] : entries) {
        for (int right = 0; right < 2; ++right) {
            fmpq_addmul(fmpq_mat_entry(response, column, right),
                        fmpq_mat_entry(matrix, row, column),
                        fmpq_mat_entry(solution, row, right));
        }
    }
    for (int column = 0; column < columns; ++column) {
        for (int right = 0; right < 2; ++right) {
            if (!fmpq_equal(fmpq_mat_entry(response, column, right),
                            fmpq_mat_entry(rhs_all, column, right))) {
                std::cerr << "nonzero dual residual at column " << column
                          << " right " << right << "\n";
                return 1;
            }
        }
    }
    std::ofstream output(argv[3]);
    output << rows << " " << 2 << " " << columns << " " << nonzero << "\n";
    int supports[2] = {0, 0};
    for (int row = 0; row < rows; ++row) {
        output << row;
        for (int right = 0; right < 2; ++right) {
            const fmpq *value = fmpq_mat_entry(solution, row, right);
            if (!fmpq_is_zero(value)) supports[right]++;
            output << " " << fraction_text(value);
        }
        output << "\n";
    }
    std::cout << "exact duals verified on all " << columns
              << " columns; supports " << supports[0] << ", " << supports[1]
              << "\n";
    fmpq_mat_clear(response);
    fmpq_mat_clear(solution);
    fmpq_mat_clear(rhs_pivot);
    fmpq_mat_clear(square);
    fmpq_mat_clear(rhs_all);
    fmpq_mat_clear(matrix);
    flint_cleanup_master();
    return 0;
}
