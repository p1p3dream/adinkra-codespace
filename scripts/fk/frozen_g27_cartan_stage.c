// Exact dense residue assembly from literal sparse PBW and Cartan operands.
// Layout is source-major during scatter, then callers transpose for rank.
#include <stdint.h>
#include <stddef.h>

typedef struct { int32_t geo, derivative, coefficient; } term;
typedef struct { int32_t row, coeff; } projection;
typedef struct { int32_t h, rad, coefficient; } input;

int frozen_g27_cartan_stage(
    uint32_t prime, uint32_t ncols, uint32_t nrows,
    const uint32_t *input_offsets, const input *inputs, const uint8_t *column_focks,
    const uint32_t *bank_offsets, const term *bank, const int16_t *triple_index,
    const uint32_t *proj_offsets, const projection *proj,
    const uint8_t *next_fock, const uint32_t *q_sign, uint32_t *out) {
    for (uint32_t c=0;c<ncols;++c) {
        uint32_t *dest = out+(size_t)c*nrows;
        const uint32_t f=column_focks[c];
        for (uint32_t k=input_offsets[c];k<input_offsets[c+1];++k) {
            const input x=inputs[k];
            const uint32_t mask=(uint32_t)x.rad;
            const uint32_t h=(uint32_t)x.h;
            const uint32_t val=(uint32_t)x.coefficient;
            if (mask>65535 || __builtin_popcount(mask)!=4 || h>=16 || val>=prime)
                return 1;
            int full_sign=0;
            for (uint32_t q=mask;q;q&=q-1) full_sign^=__builtin_ctz(q)&1;
            for (uint32_t q=mask;q;q&=q-1) {
                const uint32_t a=__builtin_ctz(q);
                const uint32_t rad=mask^((uint32_t)1<<a);
                const int32_t trunc=triple_index[rad];
                if (trunc<0 || trunc>=560) return 2;
                int sign=full_sign;
                for (uint32_t s=rad;s;s&=s-1) {
                    const uint32_t j=__builtin_ctz(s);
                    sign^=(j-(a<j))&1;
                }
                const uint32_t bin=h*560+(uint32_t)trunc;
                const uint32_t signed_val=sign&&val?prime-val:val;
                for (uint32_t z=bank_offsets[bin];z<bank_offsets[bin+1];++z) {
                    const term m=bank[z];
                    if (m.geo<0 || m.geo>=237 || m.derivative<-1 || m.derivative>=16 ||
                        m.coefficient<0 || (uint32_t)m.coefficient>=prime) return 3;
                    uint32_t f2=f, phase=1;
                    if (m.derivative>=0) {
                        const uint32_t qidx=(uint32_t)m.derivative*256+f;
                        f2=next_fock[qidx];
                        phase=q_sign[qidx];
                    }
                    const uint32_t row=((uint32_t)m.geo*16+a)*256+f2;
                    const uint32_t s0=proj_offsets[row], e0=proj_offsets[row+1];
                    if (s0==e0) continue;
                    const uint32_t s1=(uint64_t)signed_val*(uint32_t)m.coefficient%prime;
                    const uint32_t mul=(uint64_t)s1*phase%prime;
                    for (uint32_t j=s0;j<e0;++j) {
                        const projection y=proj[j];
                        if (y.row<0 || (uint32_t)y.row>=nrows) return 4;
                        const uint32_t v=(uint64_t)mul*(uint32_t)y.coeff%prime;
                        uint32_t sum=dest[y.row]+v;
                        dest[y.row]=sum>=prime?sum-prime:sum;
                    }
                }
            }
        }
    }
    return 0;
}
