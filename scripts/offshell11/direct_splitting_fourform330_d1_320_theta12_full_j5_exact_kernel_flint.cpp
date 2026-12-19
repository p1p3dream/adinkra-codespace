#include <flint/flint.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>

#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

static void setq(fmpq *x, const std::string &n, const std::string &d) {
    if (fmpq_set_str(x, (n + "/" + d).c_str(), 10))
        throw std::runtime_error("bad rational");
}

static std::string showq(const fmpq *x) {
    char *s = fmpq_get_str(nullptr, 10, x);
    std::string out(s);
    flint_free(s);
    return out;
}

int main(int argc, char **argv) {
    if (argc != 4) {
        std::cerr << "usage: exact_kernel ALLROWS.tsv PIVOTS.txt OUTPUT.tsv\n";
        return 2;
    }
    flint_set_num_threads(2);
    std::ifstream input(argv[1]);
    int rows, columns, nonzero;
    if (!(input >> rows >> columns >> nonzero) || rows != 1200 || columns != 683)
        throw std::runtime_error("bad matrix header");
    fmpq_mat_t matrix;
    fmpq_mat_init(matrix, rows, columns);
    std::vector<std::vector<int>> entries_by_column(columns);
    for (int i = 0; i < nonzero; ++i) {
        int row, col;
        std::string n, d;
        if (!(input >> row >> col >> n >> d) || row < 0 || row >= rows ||
            col < 0 || col >= columns)
            throw std::runtime_error("bad entry");
        setq(fmpq_mat_entry(matrix, row, col), n, d);
        entries_by_column[col].push_back(row);
    }
    std::string trailing;
    if (input >> trailing) throw std::runtime_error("trailing matrix");

    std::ifstream pivots_in(argv[2]);
    int count;
    if (!(pivots_in >> count) || count != 551)
        throw std::runtime_error("bad pivot count");
    std::vector<int> pivot_rows(count), pivot_cols(count), is_pivot(633);
    for (int i = 0; i < count; ++i) {
        if (!(pivots_in >> pivot_rows[i] >> pivot_cols[i]) ||
            pivot_rows[i] < 0 || pivot_rows[i] >= rows ||
            pivot_cols[i] < 0 || pivot_cols[i] >= 633 ||
            is_pivot[pivot_cols[i]])
            throw std::runtime_error("bad pivot");
        is_pivot[pivot_cols[i]] = 1;
    }
    if (pivots_in >> trailing) throw std::runtime_error("trailing pivots");
    std::vector<int> tested_cols;
    for (int col = 0; col < 633; ++col)
        if (!is_pivot[col]) tested_cols.push_back(col);
    for (int col = 633; col < columns; ++col) tested_cols.push_back(col);
    if (tested_cols.size() != 132) throw std::runtime_error("RHS count");

    fmpq_mat_t square, rhs, solution;
    fmpq_mat_init(square, count, count);
    fmpq_mat_init(rhs, count, 132);
    fmpq_mat_init(solution, count, 132);
    for (int i = 0; i < count; ++i)
        for (int j = 0; j < count; ++j)
            fmpq_set(fmpq_mat_entry(square, i, j),
                     fmpq_mat_entry(matrix, pivot_rows[i], pivot_cols[j]));
    for (int i = 0; i < count; ++i)
        for (int j = 0; j < 132; ++j)
            fmpq_set(fmpq_mat_entry(rhs, i, j),
                     fmpq_mat_entry(matrix, pivot_rows[i], tested_cols[j]));
    std::cerr << "exact 551x551 solve, 132 right sides\n";
    if (!fmpq_mat_solve_multi_mod(solution, square, rhs))
        throw std::runtime_error("pivot square singular");

    fmpq_mat_t residual;
    fmpq_mat_init(residual, rows, 50);
    fmpq_t tmp;
    fmpq_init(tmp);
    for (int j = 0; j < 132; ++j) {
        if (j % 16 == 0) std::cerr << "verifying column " << j << "/132\n";
        const int col = tested_cols[j];
        if (col < 633) {
            std::vector<fmpq*> values(rows);
            for (int row = 0; row < rows; ++row) {
                values[row] = new fmpq;
                fmpq_init(values[row]);
                fmpq_set(values[row], fmpq_mat_entry(matrix, row, col));
            }
            for (int pivot = 0; pivot < count; ++pivot) {
                const fmpq *coefficient = fmpq_mat_entry(solution, pivot, j);
                if (fmpq_is_zero(coefficient)) continue;
                for (int row : entries_by_column[pivot_cols[pivot]]) {
                    fmpq_mul(tmp, fmpq_mat_entry(matrix, row, pivot_cols[pivot]), coefficient);
                    fmpq_sub(values[row], values[row], tmp);
                }
            }
            for (int row = 0; row < rows; ++row) {
                if (!fmpq_is_zero(values[row]))
                    throw std::runtime_error("correction relation fails row " +
                                             std::to_string(row) + " column " +
                                             std::to_string(col));
                fmpq_clear(values[row]);
                delete values[row];
            }
        } else {
            const int source = col - 633;
            for (int row : entries_by_column[col])
                fmpq_set(fmpq_mat_entry(residual, row, source),
                         fmpq_mat_entry(matrix, row, col));
            for (int pivot = 0; pivot < count; ++pivot) {
                const fmpq *coefficient = fmpq_mat_entry(solution, pivot, j);
                if (fmpq_is_zero(coefficient)) continue;
                for (int row : entries_by_column[pivot_cols[pivot]]) {
                    fmpq_mul(tmp, fmpq_mat_entry(matrix, row, pivot_cols[pivot]), coefficient);
                    fmpq_sub(fmpq_mat_entry(residual, row, source),
                             fmpq_mat_entry(residual, row, source), tmp);
                }
            }
        }
    }
    std::cerr << "all 82 correction dependencies verified on 1200 rows\n";
    fmpq_mat_t reduced;
    fmpq_mat_init(reduced, rows, 50);
    const slong rank = fmpq_mat_rref(reduced, residual);
    std::cerr << "source quotient rank " << rank << "/50\n";
    if (rank != 8) throw std::runtime_error("unexpected quotient rank");
    std::vector<int> source_pivots;
    for (int row = 0; row < rank; ++row) {
        int pivot = -1;
        for (int col = 0; col < 50; ++col)
            if (!fmpq_is_zero(fmpq_mat_entry(reduced, row, col))) {
                pivot = col;
                break;
            }
        if (pivot < 0) throw std::runtime_error("empty rref row");
        source_pivots.push_back(pivot);
    }
    std::vector<int> source_is_pivot(50);
    for (int pivot : source_pivots) source_is_pivot[pivot] = 1;
    std::ofstream output(argv[3]);
    output << "42 50 8 551 1200\n";
    std::ofstream correction_output(std::string(argv[3]) + ".corrections");
    correction_output << "42 633 1200\n";
    std::ofstream null_output(std::string(argv[3]) + ".correction_null");
    null_output << "82 633 1200\n";
    for (int test = 0; test < 82; ++test) {
        null_output << tested_cols[test] << " " << tested_cols[test] << ":1";
        for (int pivot = 0; pivot < count; ++pivot) {
            const fmpq *coefficient = fmpq_mat_entry(solution, pivot, test);
            if (fmpq_is_zero(coefficient)) continue;
            fmpq_neg(tmp, coefficient);
            null_output << " " << pivot_cols[pivot] << ":" << showq(tmp);
        }
        null_output << "\n";
    }
    int verified = 0;
    for (int free = 0; free < 50; ++free) {
        if (source_is_pivot[free]) continue;
        for (int row = 0; row < rows; ++row) {
            fmpq_set(tmp, fmpq_mat_entry(residual, row, free));
            fmpq_t term;
            fmpq_init(term);
            for (int pivot_row = 0; pivot_row < rank; ++pivot_row) {
                fmpq_mul(term,
                         fmpq_mat_entry(residual, row, source_pivots[pivot_row]),
                         fmpq_mat_entry(reduced, pivot_row, free));
                fmpq_sub(tmp, tmp, term);
            }
            fmpq_clear(term);
            if (!fmpq_is_zero(tmp))
                throw std::runtime_error("kernel residual fails row " +
                                         std::to_string(row) + " free " +
                                         std::to_string(free));
            verified++;
        }
        output << free;
        for (int pivot_row = 0; pivot_row < rank; ++pivot_row)
            output << " " << source_pivots[pivot_row] << ":"
                   << showq(fmpq_mat_entry(reduced, pivot_row, free));
        output << "\n";
        correction_output << free;
        for (int pivot = 0; pivot < count; ++pivot) {
            fmpq_t correction;
            fmpq_init(correction);
            fmpq_set(correction, fmpq_mat_entry(solution, pivot, 82 + free));
            for (int pivot_row = 0; pivot_row < rank; ++pivot_row) {
                fmpq_mul(tmp,
                         fmpq_mat_entry(solution, pivot, 82 + source_pivots[pivot_row]),
                         fmpq_mat_entry(reduced, pivot_row, free));
                fmpq_sub(correction, correction, tmp);
            }
            fmpq_neg(correction, correction);
            if (!fmpq_is_zero(correction))
                correction_output << " " << pivot_cols[pivot] << ":"
                                  << showq(correction);
            fmpq_clear(correction);
        }
        correction_output << "\n";
    }
    std::cout << "verified 82 correction relations; source quotient rank "
              << rank << "; kernel dimension " << 50-rank
              << "; kernel target identities " << verified << "\n";
    fmpq_clear(tmp);
    fmpq_mat_clear(reduced);
    fmpq_mat_clear(residual);
    fmpq_mat_clear(solution);
    fmpq_mat_clear(rhs);
    fmpq_mat_clear(square);
    fmpq_mat_clear(matrix);
    flint_cleanup_master();
}
