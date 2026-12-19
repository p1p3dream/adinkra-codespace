// Exact solve of the real Gram with real and imaginary RHS columns.
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <iostream>
#include <string>

int main() {
    long n, m;
    if (!(std::cin >> n >> m) || n <= 0 || n > 1024 || m <= 0 || m > 2048)
        return 2;
    fmpq_mat_t a, b, x, check;
    fmpq_mat_init(a,n,n);
    fmpq_mat_init(b,n,m);
    fmpq_mat_init(x,n,m);
    fmpq_mat_init(check,n,m);
    std::string token;
    for (long i=0;i<n;++i) for (long j=0;j<n+m;++j) {
        fmpq *entry = j<n ? fmpq_mat_entry(a,i,j) : fmpq_mat_entry(b,i,j-n);
        if (!(std::cin>>token) || fmpq_set_str(entry,token.c_str(),10)) return 2;
        fmpq_canonicalise(entry);
    }
    if (std::cin>>token) return 2;
    if (!fmpq_mat_solve_multi_mod(x,a,b)) return 3;
    fmpq_mat_mul(check,a,x);
    if (!fmpq_mat_equal(check,b)) return 4;
    for (long i=0;i<n;++i) for (long j=0;j<m;++j) {
        char *s=fmpq_get_str(nullptr,10,fmpq_mat_entry(x,i,j));
        std::cout << s << (j+1==m?'\n':' ');
        flint_free(s);
    }
    fmpq_mat_clear(a);
    fmpq_mat_clear(b);
    fmpq_mat_clear(x);
    fmpq_mat_clear(check);
    return 0;
}
