// Independent exact bases of the top metric and C' images of the H+1 columns.
#include <flint/nmod_mat.h>
#include <stdint.h>

long frozen_g27_metric_pivots(const uint16_t *src,long n,long m,unsigned long p,long *pivs) {
    nmod_mat_t a;
    nmod_mat_init(a,m,n,p);
    for(long j=0;j<n;++j)
        for(long i=0;i<m;++i)nmod_mat_entry(a,i,j)=src[j*m+i];
    const long r=nmod_mat_rref(a);
    long col=0;
    for(long i=0;i<r;++i) {
        while(col<n && !nmod_mat_entry(a,i,col))++col;
        if(col==n) { nmod_mat_clear(a); return -1; }
        pivs[i]=col++;
    }
    nmod_mat_clear(a);
    return r;
}
