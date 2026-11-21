/* Recover a canonical modular left nullspace from the exact echelon pivots. */
#include <stdint.h>
#include <flint/nmod_mat.h>

long fk_timelike_modular_left_null(const int64_t *R,long m,long n,unsigned long p,
                                  long *free_out,uint32_t *vectors,long max_rows) {
    nmod_mat_t A;
    nmod_mat_init(A,n,m,p);
    for(long j=0;j<n;j++)for(long i=0;i<m;i++) {
        int64_t x=R[i*n+j]%(int64_t)p;
        nmod_mat_entry(A,j,i)=x<0?x+p:x;
    }
    const long r=nmod_mat_rref(A), k=m-r;
    if(k>max_rows){nmod_mat_clear(A);return -1;}
    long *piv=flint_malloc(sizeof(long)*m);
    long at=0,div=0;
    for(long i=0;i<r;i++) {
        while(at<m && nmod_mat_entry(A,i,at)==0)free_out[div++]=at++;
        if(at==m || nmod_mat_entry(A,i,at)!=1) {flint_free(piv);nmod_mat_clear(A);return -2;}
        piv[i]=at++;
    }
    while(at<m)free_out[div++]=at++;
    if(div!=k) {flint_free(piv);nmod_mat_clear(A);return -3;}
    for(long i=0;i<k;i++) {
        long f=free_out[i];
        uint32_t *v=vectors+i*m;
        for(long j=0;j<m;j++)v[j]=0;
        v[f]=1;
        for(long j=0;j<r;j++) {
            unsigned long a=nmod_mat_entry(A,j,f);
            if(a)v[piv[j]]=p-a;
        }
    }
    flint_free(piv);
    nmod_mat_clear(A);
    return k;
}
