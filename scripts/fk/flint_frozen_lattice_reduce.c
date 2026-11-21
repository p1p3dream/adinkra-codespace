/* Decimal exact-basis protocol for the PBW30 reconstruction probes. */
#include <stdio.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_lll.h>

int main(void) {
    int n;
    if (scanf("%d", &n) != 1 || n < 2 || n > 48) return 2;
    fmpz_mat_t orig, reduced, transform, product;
    fmpz_mat_init(orig, n, n); fmpz_mat_init(reduced, n, n);
    fmpz_mat_init(transform, n, n); fmpz_mat_init(product, n, n);
    for (int i=0;i<n;++i)
        for (int j=0;j<n;++j)
            if (fmpz_fread(stdin, fmpz_mat_entry(orig,i,j)) != 1) return 3;
    fmpz_mat_set(reduced, orig); fmpz_mat_one(transform);
    fmpz_lll_t cfg; fmpz_lll_context_init(cfg, .75, .51, Z_BASIS, EXACT);
    fmpz_lll(reduced, transform, cfg);
    fmpz_mat_mul(product, transform, orig);
    fmpz_t det;fmpz_init(det);fmpz_mat_det(det,transform);
    if (!fmpz_mat_equal(product,reduced) || !fmpz_is_pm1(det)) return 4;
    for (int i=0;i<n;++i) {
        for (int j=0;j<n;++j) {
            if (j) putchar(' ');
            fmpz_print(fmpz_mat_entry(reduced,i,j));
        }
        putchar('\n');
    }
    fmpz_clear(det);fmpz_mat_clear(product);fmpz_mat_clear(transform);
    fmpz_mat_clear(reduced);fmpz_mat_clear(orig);
    return 0;
}
