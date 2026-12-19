/* Solve and check an integer square system with one or more integer RHS. */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>

int main(int argc, char **argv)
{
    if (argc != 4 || sizeof(slong) != 8) return 2;
    const slong n = strtol(argv[1], NULL, 10);
    const slong k = strtol(argv[2], NULL, 10);
    const int threads = atoi(argv[3]);
    if (n < 1 || k < 1 || threads < 1) return 2;
    flint_set_num_threads(threads);
    fmpz_mat_t a, b, x, v;
    fmpz_t d;
    fmpz_mat_init(a, n, n);
    fmpz_mat_init(b, n, k);
    fmpz_mat_init(x, n, k);
    fmpz_mat_init(v, n, k);
    fmpz_init(d);
    for (slong j = 0; j < n; ++j) {
        for (slong i = 0; i < n; ++i) {
            int64_t z;
            if (scanf("%" SCNd64, &z) != 1) return 3;
            fmpz_set_si(fmpz_mat_entry(a, i, j), (slong) z);
        }
    }
    for (slong j = 0; j < k; ++j)
        for (slong i = 0; i < n; ++i)
            if (fmpz_fread(stdin, fmpz_mat_entry(b, i, j)) != 1) return 3;
    if (!fmpz_mat_solve_dixon_den(x, d, a, b) || fmpz_is_zero(d)) return 4;
    fmpz_mat_mul(v, a, x);
    fmpz_mat_scalar_mul_fmpz(b, b, d);
    if (!fmpz_mat_equal(v, b)) return 5;
    fmpz_fprint(stdout, d);
    putchar('\n');
    for (slong j = 0; j < k; ++j) {
        for (slong i = 0; i < n; ++i) {
            fmpz_fprint(stdout, fmpz_mat_entry(x, i, j));
            putchar('\n');
        }
    }
    fmpz_mat_clear(a);
    fmpz_mat_clear(b);
    fmpz_mat_clear(x);
    fmpz_mat_clear(v);
    fmpz_clear(d);
    flint_cleanup_master();
    return ferror(stdout) ? 6 : 0;
}
