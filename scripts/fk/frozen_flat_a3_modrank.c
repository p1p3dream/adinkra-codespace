// Dense small signed-integer modular rank after exact grading decomposition.
#include <stdint.h>
#include <flint/nmod_mat.h>

long frozen_flat_a3_modrank(const int8_t *a, long r, long c, unsigned long p) {
    nmod_mat_t A;
    nmod_mat_init(A, r, c, p);
    for (long i = 0; i < r; ++i) {
        for (long j = 0; j < c; ++j) {
            const int v = a[i * c + j];
            nmod_mat_entry(A, i, j) = v < 0 ? p - (unsigned long)(-v) : (unsigned long)v;
        }
    }
    const long rank = nmod_mat_rank(A);
    nmod_mat_clear(A);
    return rank;
}

// Return the reduction's left nullspace, column major for independent
// rational reconstruction and literal verification by the caller.
long frozen_flat_a3_left_nullspace(const int8_t *a, long r, long c,
                                   unsigned long p, unsigned long *out, long capacity) {
    nmod_mat_t AT, N;
    nmod_mat_init(AT, c, r, p);
    nmod_mat_init(N, r, r, p);
    for (long i = 0; i < r; ++i) {
        for (long j = 0; j < c; ++j) {
            const int v = a[i * c + j];
            nmod_mat_entry(AT, j, i) = v < 0 ? p - (unsigned long)(-v) : (unsigned long)v;
        }
    }
    const long dim = nmod_mat_nullspace(N, AT);
    if (dim > capacity) {
        nmod_mat_clear(N);
        nmod_mat_clear(AT);
        return -dim;
    }
    for (long j = 0; j < dim; ++j)
        for (long i = 0; i < r; ++i)
            out[j*r+i] = nmod_mat_entry(N, i, j);
    nmod_mat_clear(N);
    nmod_mat_clear(AT);
    return dim;
}
