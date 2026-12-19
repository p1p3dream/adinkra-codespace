/*
 * Exact rational RREF of an integer matrix through FLINT. Input and output
 * are contiguous signed 64-bit buffers. Caller sizes outputs for min(m,n)*n.
 * Every emitted rational coefficient is checked for signed 64-bit capacity.
 */
#include <stdint.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/fmpq_mat.h>

slong fk_integer_rref(slong m, slong n, const int64_t *input,
                      int64_t *numerators, int64_t *denominators)
{
    fmpq_mat_t a, reduced;
    fmpq_mat_init(a, m, n);
    fmpq_mat_init(reduced, m, n);
    for (slong i = 0; i < m; ++i) {
        for (slong j = 0; j < n; ++j) {
            int64_t x = input[i*n+j];
            if (x) {
                fmpq_set_si(fmpq_mat_entry(a, i, j), x, 1);
            }
        }
    }
    slong rank = fmpq_mat_rref(reduced, a);
    for (slong i = 0; i < rank; ++i) {
        for (slong j = 0; j < n; ++j) {
            const fmpq *x = fmpq_mat_entry(reduced, i, j);
            if (fmpq_is_zero(x)) {
                continue;
            }
            if (!fmpz_fits_si(fmpq_numref(x)) || !fmpz_fits_si(fmpq_denref(x))) {
                rank = -1;
                goto done;
            }
            numerators[i*n+j] = fmpz_get_si(fmpq_numref(x));
            denominators[i*n+j] = fmpz_get_si(fmpq_denref(x));
        }
    }
done:
    fmpq_mat_clear(reduced);
    fmpq_mat_clear(a);
    return rank;
}

#include <flint/nmod_mat.h>

slong fk_select_integer_rows(slong m, slong n, const int64_t *input,
                            ulong prime, slong *selected)
{
    nmod_mat_t a;
    nmod_mat_init(a, m, n, prime);
    for (slong i = 0; i < m; ++i) {
        for (slong j = 0; j < n; ++j) {
            int64_t x = input[i*n+j] % (int64_t)prime;
            if (x) {
                nmod_mat_entry(a, i, j) = x < 0 ? x + prime : x;
            }
        }
    }
    // The permutation's first rank entries point to independent original
    // rows. They select a subproblem; the subsequent solve is over Q.
    slong rank = nmod_mat_lu(selected, a, 0);
    nmod_mat_clear(a);
    return rank;
}

// Independent modular determinant replay of a selected square minor.
ulong fk_integer_det_mod(slong n, const int64_t *input, ulong prime)
{
    nmod_mat_t a;
    nmod_mat_init(a, n, n, prime);
    for (slong i = 0; i < n; ++i) {
        for (slong j = 0; j < n; ++j) {
            int64_t x = input[i*n+j] % (int64_t)prime;
            nmod_mat_entry(a, i, j) = x < 0 ? x + prime : x;
        }
    }
    ulong value = nmod_mat_det(a);
    nmod_mat_clear(a);
    return value;
}
