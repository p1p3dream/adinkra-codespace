/* Independent FLINT determinant of the original signed i64 square minor. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/nmod_mat.h>

int main(int argc, char **argv)
{
    if ((argc != 4 && (argc != 5 || strcmp(argv[4],"sparse"))) || sizeof(slong) != 8) return 2;
    const slong n = strtol(argv[1], NULL, 10);
    const ulong p = strtoul(argv[2], NULL, 10);
    const int threads = atoi(argv[3]);
    if (n < 1 || p < 3 || p > INT64_MAX || threads < 1) return 2;
    flint_set_num_threads(threads);
    nmod_mat_t mat;
    nmod_mat_init(mat, n, n, p);
    if (argc == 5) {
        uint32_t count;
        for (slong j = 0; j < n; ++j) {
            if (fread(&count, sizeof(count), 1, stdin) != 1 || count > (uint64_t)n) return 3;
            int64_t previous = -1;
            for (uint32_t k = 0; k < count; ++k) {
                uint32_t i;
                int64_t x;
                if (fread(&i, sizeof(i), 1, stdin) != 1 || fread(&x, sizeof(x), 1, stdin) != 1 ||
                    i >= (uint64_t)n || (int64_t)i <= previous || !x) return 3;
                const int64_t z = x%(int64_t)p;
                nmod_mat_entry(mat, i, j) = z < 0 ? (ulong)(z+(int64_t)p) : (ulong)z;
                previous = i;
            }
        }
    } else {
        int64_t *col = flint_malloc((size_t)n*sizeof(*col));
        for (slong j = 0; j < n; ++j) {
            if (fread(col, sizeof(*col), (size_t)n, stdin) != (size_t)n) return 3;
            for (slong i = 0; i < n; ++i) {
                const int64_t z = col[i]%(int64_t)p;
                nmod_mat_entry(mat, i, j) = z < 0 ? (ulong)(z+(int64_t)p) : (ulong)z;
            }
        }
        flint_free(col);
    }
    if (fgetc(stdin) != EOF) return 3;
    const ulong det = nmod_mat_det(mat);
    printf("%lu\n", det);
    nmod_mat_clear(mat);
    flint_cleanup_master();
    return det == 0 ? 4 : 0;
}
