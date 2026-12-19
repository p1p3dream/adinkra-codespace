// Compile and evaluate the literal Cartan operators without repeated Python Fock actions.
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <thread>
#include <vector>

namespace {
constexpr int rows_at_most=220, codes=32768;
struct Words {
    int index[4][codes];
    std::vector<uint32_t> tag;
    Words() {
        for (auto& ix:index) std::fill(ix,ix+codes,-1);
        add(0,0);
        for(int a=0;a<32;++a) {
            add(1,a);
            for(int b=a+1;b<32;++b) {
                add(2,a+32*b);
                for(int c=b+1;c<32;++c) add(3,a+32*b+1024*c);
            }
        }
    }
    void add(int d,int w) { index[d][w]=int(tag.size());tag.push_back((d<<15)|w); }
};
const Words& words() { static const Words W; return W; }
struct Builder {
    std::vector<int64_t> bank;
    std::vector<int> touched;
    explicit Builder():bank(rows_at_most*words().tag.size(),0) {}
    void put(int target,int d,int w,int64_t value) {
        const auto& W=words();
        int m=W.index[d][w];
        if(m<0 || !value) return;
        int k=target*int(W.tag.size())+m;
        if(!bank[k])touched.push_back(k);
        bank[k]+=value;
    }
    void cubic(int j,int a,int b,int f,int64_t v) {
        // The quadratic prefix is in increasing normal order. Move the
        // right factor leftward; the only nonzero contraction is O_(f+16) O_f.
        if(f>b) { put(j,3,a+32*b+1024*f,v);return; }
        if(f==b)return;
        if(b==f+16)put(j,1,a,v);
        if(f>a) {put(j,3,a+32*f+1024*b,-v);return;}
        if(f==a)return;
        if(a==f+16)put(j,1,b,-v);
        put(j,3,f+32*a+1024*b,v);
    }
};

int step(unsigned mode,unsigned& s) {
    unsigned b=1u<<(mode&15);
    if(bool(s&b)!=(mode>=16))return 0;
    int sign=__builtin_parity(s&(b-1))?-1:1;
    s^=b;
    return sign;
}
}

extern "C" int fk_compile_timelike_bank(
    int p,int nrec,const int32_t* records,const uint16_t* lin,
    const uint32_t* qstart,const int32_t* quadratics,int nseed,const int32_t* seed,
    uint32_t* tags,uint16_t* coefficients,int cap) {
    // Records: (linear group, projected output coordinate, quadratic group, kind, coefficient).
    // Kinds: 0 is quadratic times linear, 1 is linear, 2 is the scalar quadratic.
    // Quadratics: (arity, increasing word encoded in base 32, coefficient).
    Builder B;
    for(int i=0;i<nseed;++i)
        B.put(seed[4*i],seed[4*i+1],seed[4*i+2],seed[4*i+3]);
    for(int i=0;i<nrec;++i) {
        const int32_t* x=records+5*i;
        const int gid=x[0], j=x[1], q=x[2], kind=x[3], c=x[4];
        if(kind==2) {
            for(uint32_t t=qstart[q];t<qstart[q+1];++t) {
                const int32_t* y=quadratics+3*t;
                B.put(j,y[0],y[1],int64_t(c)*y[2]);
            }
            continue;
        }
        const uint16_t* L=lin+32*gid;
        for(int f=0;f<32;++f) if(L[f]) {
            int64_t u=int64_t(c)*L[f];
            if(kind==1){B.put(j,1,f,u);continue;}
            for(uint32_t t=qstart[q];t<qstart[q+1];++t) {
                const int32_t* y=quadratics+3*t;
                int64_t v=u*y[2];
                if(y[0]==0)B.put(j,1,f,v);
                else B.cubic(j,y[1]&31,y[1]>>5,f,v);
            }
        }
    }
    std::sort(B.touched.begin(),B.touched.end());
    int n=0,previous=-1;
    const int nw=int(words().tag.size());
    for(int i:B.touched) {
        if(i==previous)continue;
        previous=i;
        int c=int(B.bank[i]%p);
        if(c<0)c+=p;
        if(c) {
            if(n>=cap)return -1;
            tags[n]=(uint32_t(i/nw)<<17)|words().tag[i%nw];
            coefficients[n++]=uint16_t(c);
        }
    }
    return n;
}

extern "C" int fk_stage_timelike_bank(
    int p,int rows,int cols,int threads,const uint32_t* offsets,const uint32_t* tags,
    const uint16_t* coefficients,const uint32_t* columns,const uint32_t* row_base,
    const uint32_t* row_count,const uint16_t* in_weight_index,uint16_t* result) {
    std::atomic<int> next{0}, errors{0};
    std::vector<std::thread> pool;
    for(int t=0;t<threads;++t)pool.emplace_back([&] {
        std::vector<int64_t> acc(rows);
        for(int c=next.fetch_add(1);c<cols;c=next.fetch_add(1)) {
            std::fill(acc.begin(),acc.end(),0);
            uint32_t x=columns[c],j=x>>16, s0=x&65535;
            for(uint32_t k=offsets[j];k<offsets[j+1];++k) {
                uint32_t y=tags[k], h=y>>17, s=s0;
                int arity=(y>>15)&3, sign=1;
                for(int a=arity-1;a>=0 && sign;--a)sign*=step((y>>(5*a))&31,s);
                if(!sign)continue;
                uint32_t i=in_weight_index[s], r=row_base[h]+i;
                if(i>=row_count[h] || r>=unsigned(rows)) {errors.fetch_add(1);continue;}
                acc[r]+=int(sign)*coefficients[k];
            }
            for(int i=0;i<rows;++i) {
                int z=int(acc[i]%p);
                result[size_t(c)*rows+i]=uint16_t(z<0?z+p:z);
            }
        }
    });
    for(auto& t:pool)t.join();
    return errors.load();
}
