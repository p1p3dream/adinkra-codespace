// Assemble formal derivative-labelled H1 responses into the H3 cokernel.
#include <stdint.h>
#include <stddef.h>
typedef struct { int32_t source, mask, active, coef; } term;
typedef struct { int32_t form, missing, coef; } ell;

int frozen_g25_matter_defect_scatter(
  uint32_t prime,uint32_t n,uint32_t m,uint32_t head,
  const uint32_t *lo,const ell *L,const uint8_t *active,
  const uint32_t *ao,const term *A,const int32_t *col,
  uint16_t *out) {
    for (uint32_t i=head;i<m;++i) {
        const int d=active[i-head];
        uint16_t *row=out+(size_t)i*n;
        for (uint32_t j=lo[i-head];j<lo[i-head+1];++j) {
            ell l=L[j];
            const int index=16*l.form+d;
            for(uint32_t a=ao[index];a<ao[index+1];++a) {
                term t=A[a];
                if(t.active!=d) return 1;
                if(t.mask&l.missing) continue;
                int s=0;
                for(uint32_t mask=t.mask;mask;mask&=mask-1) {
                    uint32_t v=__builtin_ctz(mask);
                    s^=(v-__builtin_popcount(l.missing&((1u<<v)-1)))&1;
                }
                int c=col[(size_t)t.source*65536+(uint32_t)(t.mask|l.missing)];
                if(c<0 || (uint32_t)c>=n) return 2;
                uint32_t x=(uint32_t)l.coef*(uint32_t)t.coef%prime;
                if (x && s) x=prime-x;
                uint32_t q=row[c]+x;
                row[c]=q>=prime?q-prime:q;
            }
        }
    }
    return 0;
}
