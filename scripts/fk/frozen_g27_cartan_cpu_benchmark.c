// Native FLINT baseline for the same F_257 column-major u16 stream as CUDA.
// Linux x86-64, using FLINT's exported C ABI. Storage is allocated by FLINT
// through nmod_mat_init; opaque aligned storage holds only its small handle.
#define _POSIX_C_SOURCE 200809L
#include <dlfcn.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <stddef.h>

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec+t.tv_nsec*1e-9;
}
static void *must(void *lib,const char *name) {
    void *f=dlsym(lib,name);
    if(!f){fprintf(stderr,"%s\n",dlerror());exit(1);}
    return f;
}
int main(int argc,char **argv) {
    double t0=now();
    if(argc<6 || argc>7) {
        fprintf(stderr,"Usage: %s rows cols file.u16c libflint.so threads [repeats]\n",argv[0]);return 2;
    }
    long m=atol(argv[1]),n=atol(argv[2]);
    int threads=atoi(argv[5]),repeats=argc==7?atoi(argv[6]):1;
    if(m<1||n<1||threads<1||repeats<1)return 2;
    size_t N=(size_t)m*n;
    uint16_t *in=malloc(N*sizeof(*in));
    FILE *f=fopen(argv[3],"rb");
    if(!in || !f || fread(in,sizeof(*in),N,f)!=N || fgetc(f)!=EOF)return 2;
    fclose(f);
    int valid=1;
    #pragma omp parallel for num_threads(threads) reduction(&:valid)
    for(size_t i=0;i<N;++i)valid&=in[i]<257;
    if(!valid)return 2;
    double load=now()-t0;
    void *lib=dlopen(argv[4],RTLD_NOW|RTLD_LOCAL);
    if(!lib){fprintf(stderr,"%s\n",dlerror());return 1;}
    void (*init)(void *,long,long,unsigned long)=must(lib,"nmod_mat_init");
    void (*clear)(void *)=must(lib,"nmod_mat_clear");
    unsigned long *(*entry)(const void *,long,long)=must(lib,"nmod_mat_entry_ptr");
    long (*rank)(const void *)=must(lib,"nmod_mat_rank");
    void (*set_threads)(int)=must(lib,"flint_set_num_threads");
    set_threads(threads);
    double setup=now()-t0-load;
    for(int k=0;k<repeats;++k) {
        _Alignas(max_align_t) unsigned char A[512]={0};
        double t=now();
        init(A,m,n,257);
        unsigned long **rows=malloc((size_t)m*sizeof(*rows));
        if(!rows)return 1;
        for(long r=0;r<m;++r)rows[r]=entry(A,r,0);
        const long step=32;
        #pragma omp parallel for num_threads(threads) schedule(static)
        for(long ii=0;ii<m;ii+=step) {
            for(long jj=0;jj<n;jj+=step)
                for(long r=ii;r<ii+step && r<m;++r)
                    for(long j=jj;j<jj+step && j<n;++j)
                        rows[r][j]=in[(size_t)j*m+r];
        }
        free(rows);
        double pack=now()-t;
        long x=rank(A);
        double end=now()-t;
        printf("{\"rows\":%ld,\"columns\":%ld,\"prime\":257,\"rank\":%ld,\"threads\":%d,\"iteration\":%d,"
               "\"load_seconds\":%.6f,\"setup_seconds\":%.6f,\"pack_seconds\":%.6f,"
               "\"solve_seconds\":%.6f,\"pack_and_solve_wall_seconds\":%.6f}\n",m,n,x,threads,k,load,setup,pack,end-pack,end);
        fflush(stdout);
        clear(A);
    }
    dlclose(lib);free(in);
}
