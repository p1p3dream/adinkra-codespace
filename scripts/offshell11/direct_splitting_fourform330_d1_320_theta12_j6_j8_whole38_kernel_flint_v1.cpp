#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char **argv) {
    if (argc != 3) {
        std::cerr << "usage: dual_flint INPUT.tsv OUTPUT.tsv\n";
        return 2;
    }
    flint_set_num_threads(2);
    std::ifstream in(argv[1]);
    int n = 0, rhs_count = 0;
    if (!(in >> n >> rhs_count) || n != 194 || rhs_count != 18)
        throw std::runtime_error("invalid matrix header");
    fmpq_mat_t matrix, rhs, solution;
    fmpq_mat_init(matrix, n, n);
    fmpq_mat_init(rhs, n, 18);
    fmpq_mat_init(solution, n, 18);
    for (int row = 0; row < n; ++row) {
        for (int column = 0; column < n + rhs_count; ++column) {
            std::string token;
            if (!(in >> token)) throw std::runtime_error("short matrix");
            fmpq *cell = column < n ? fmpq_mat_entry(matrix, row, column)
                                    : fmpq_mat_entry(rhs, row, column - n);
            if (fmpq_set_str(cell, token.c_str(), 10))
                throw std::runtime_error("invalid rational");
        }
    }
    std::string extra;
    if (in >> extra) throw std::runtime_error("trailing matrix data");
    if (!fmpq_mat_solve_multi_mod(solution, matrix, rhs))
        throw std::runtime_error("singular pivot matrix");
    std::ofstream out(argv[2]);
    out << n << " " << rhs_count << "\n";
    for (int row = 0; row < n; ++row) {
        for (int column = 0; column < rhs_count; ++column) {
            char *value=fmpq_get_str(nullptr, 10,
                                     fmpq_mat_entry(solution,row,column));
            if (column) out << "\t";
            out << value;
            flint_free(value);
        }
        out << "\n";
    }
    fmpq_mat_clear(solution);
    fmpq_mat_clear(rhs);
    fmpq_mat_clear(matrix);
    return 0;
}
