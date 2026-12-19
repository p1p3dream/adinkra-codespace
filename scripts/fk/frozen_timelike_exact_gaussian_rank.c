/* Exact rank over Q(i) via restriction of scalars to Q. */
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <stdint.h>
#include <limits.h>
_Static_assert(sizeof(slong) == sizeof(int64_t), "requires 64-bit FLINT integers");

long frozen_timelike_gaussian_rank(const int64_t *entries, long rows, long cols) {
    fmpz_mat_t M;
    fmpz_mat_init(M, 2*rows, 2*cols);
    for(long j=0;j<rows;j++) for(long k=0;k<cols;k++) {
        const int64_t x=entries[2*(j*cols+k)], y=entries[2*(j*cols+k)+1];
        if(y==INT64_MIN) { fmpz_mat_clear(M); return -2; }
        if(x) {
            fmpz_set_si(fmpz_mat_entry(M,j,k),x);
            fmpz_set_si(fmpz_mat_entry(M,rows+j,cols+k),x);
        }
        if(y) {
            fmpz_set_si(fmpz_mat_entry(M,rows+j,k),y);
            fmpz_set_si(fmpz_mat_entry(M,j,cols+k),-y);
        }
    }
    const slong r=fmpz_mat_rank(M);
    fmpz_mat_clear(M);
    return (r&1) ? -1 : r/2;
}

long frozen_timelike_integer_rank(const int64_t *entries, long rows, long cols) {
    fmpz_mat_t M;
    fmpz_mat_init(M,rows,cols);
    for(long j=0;j<rows;j++) for(long k=0;k<cols;k++) {
        int64_t x=entries[j*cols+k];
        if(x)fmpz_set_si(fmpz_mat_entry(M,j,k),x);
    }
    const slong r=fmpz_mat_rank(M);
    fmpz_mat_clear(M);
    return r;
}
