// Independent witness verifier for the packed active-Clifford rank blocks.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <flint/nmod_mat.h>

int main(int argc, char **argv) {
    if (argc != 5) return 2;
    long m = atol(argv[1]), n = atol(argv[2]);
    unsigned long p = strtoul(argv[3], NULL, 10);
    if (p < 3 || n < 1 || m < n) return 2;
    FILE *in = fopen(argv[4],"rb");
    char tag[8];
    uint64_t nnz = 0;
    if (!in || fread(tag,1,8,in)!=8 || memcmp(tag,"FKRCOO01",8)
        || fread(&nnz,8,1,in)!=1 || nnz>(uint64_t)m*n) return 2;
    nmod_mat_t A, T, V;
    nmod_mat_init(A,m,n,p);
    nmod_mat_init(T,n,m,p);
    nmod_mat_init(V,n,n,p);
    uint64_t previous = 0;
    for (uint64_t i=0; i<nnz; ++i) {
        uint64_t z;
        if (fread(&z,8,1,in)!=1) return 2;
        uint64_t pos=z>>16;
        unsigned long v=z&65535;
        if (!v || v>=p || pos>=(uint64_t)m*n || (i && previous>=pos)) return 2;
        previous=pos;
        nmod_mat_set_entry(A,pos%m,pos/m,v);
        nmod_mat_set_entry(T,pos/m,pos%m,v);
    }
    if (fgetc(in)!=EOF || fclose(in)) return 2;
    long rank=nmod_mat_rref(T);
    if (rank!=n) return 3;
    long *idx=malloc(n*sizeof(long));
    if (!idx) return 2;
    for (long i=0; i<n; ++i) {
        long j=(i?idx[i-1]+1:0);
        while (j<m && !nmod_mat_entry(T,i,j)) ++j;
        if (j>=m) return 3;
        idx[i]=j;
        for (long a=0; a<n; ++a)
            nmod_mat_set_entry(V,i,a,nmod_mat_entry(A,j,a));
    }
    unsigned long det=nmod_mat_det(V);
    if (!det) return 3;
    printf("{\"prime\":%lu,\"rank\":%ld,\"pivot_minor_value\":%lu,\"pivot_rows\":[",p,rank,det);
    for (long j=0; j<n; ++j) printf("%s%ld",j?",":"",idx[j]);
    printf("]}\n");
    free(idx);
    nmod_mat_clear(V);
    nmod_mat_clear(T);
    nmod_mat_clear(A);
    return 0;
}
