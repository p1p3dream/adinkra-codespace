#include <stdint.h>
#include <flint/nmod_mat.h>

static void load(nmod_mat_t A, const int32_t *a, long r, long c,
                 unsigned long p, int transpose) {
    nmod_mat_init(A,transpose?c:r,transpose?r:c,p);
    for(long i=0;i<r;i++) for(long j=0;j<c;j++){
        const int64_t v=a[i*c+j];
        const unsigned long w=v<0?(p-(unsigned long)(-v)%p)%p:(unsigned long)v%p;
        if(transpose) nmod_mat_entry(A,j,i)=w;
        else nmod_mat_entry(A,i,j)=w;
    }
}
long frozen_socle_rank(const int32_t *a,long r,long c,unsigned long p) {
    nmod_mat_t A;
    load(A,a,r,c,p,0);
    long d=nmod_mat_rank(A);
    nmod_mat_clear(A);
    return d;
}
long frozen_socle_left_nullspace(const int32_t *a,long r,long c,
                                unsigned long p,unsigned long *out,long capacity){
    nmod_mat_t A,N;
    load(A,a,r,c,p,1);
    nmod_mat_init(N,r,r,p);
    long d=nmod_mat_nullspace(N,A);
    if(d<=capacity){
        for(long j=0;j<d;j++) for(long i=0;i<r;i++) out[j*r+i]=nmod_mat_entry(N,i,j);
    }else d=-d;
    nmod_mat_clear(N);
    nmod_mat_clear(A);
    return d;
}
