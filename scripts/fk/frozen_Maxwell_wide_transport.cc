// Checked exact signed-128 donor contractions, for arrays staged by NumPy.
// Caller proves every absolute intermediate is <2^126. Unsigned operations
// obviate signed-overflow UB. Pair layout is independent of CPU alignment.
#include <cstdint>
#include <cstddef>

using U=unsigned __int128;
struct Pair {uint64_t lo,hi;};
U unpack(Pair a){ return (U(a.hi)<<64)|a.lo; }
Pair pack(U a){ return {uint64_t(a),uint64_t(a>>64)}; }
bool neg(U x){return (x>>127)!=0;}
U absval(U x){return neg(x)?-x:x;}
U gcd128(U a,U b){while(b){U c=a%b;a=b;b=c;}return a;}

extern "C" {
int fk_wide_step(const Pair* a,size_t na,Pair* b,size_t nb,size_t width,
                 const int32_t* x,const int32_t* y,const int32_t* c,size_t edges) {
    for(size_t k=0;k<edges;++k){
        if(x[k]<0||y[k]<0||size_t(x[k])>=na||size_t(y[k])>=nb)return 2;
        const auto* s=a+size_t(x[k])*width;
        auto* t=b+size_t(y[k])*width;
        if(c[k]==1) {
            for(size_t j=0;j<width;++j)t[j]=pack(unpack(t[j])+unpack(s[j]));
        } else if(c[k]==-1) {
            for(size_t j=0;j<width;++j)t[j]=pack(unpack(t[j])-unpack(s[j]));
        } else {
            const U d=U(c[k]);
            for(size_t j=0;j<width;++j)t[j]=pack(unpack(t[j])+d*unpack(s[j]));
        }
    }
    return 0;
}
void fk_wide_acc(Pair* a,const Pair* b,size_t n,uint64_t lo,uint64_t hi) {
    const U q=unpack({lo,hi});
    for(size_t j=0;j<n;++j)a[j]=pack(unpack(a[j])+q*unpack(b[j]));
}
void fk_wide_max(const Pair* a,size_t n,Pair* out) {
    U v=0;
    for(size_t j=0;j<n;++j){
        const U t=absval(unpack(a[j]));
        if(t>v)v=t;
    }
    *out=pack(v);
}
int fk_wide_primitive(Pair* a,size_t n,size_t width,Pair* content) {
    for(size_t j=0;j<width;++j){
        U g=0;
        for(size_t i=j;i<n*width;i+=width) {
            g=gcd128(g,absval(unpack(a[i])));
            if(g==1)break;
        }
        if(!g)return 2;
        content[j]=pack(g);
        if(g==1)continue;
        for(size_t i=j;i<n*width;i+=width){
            U z=unpack(a[i]),w=absval(z)/g;
            a[i]=pack(neg(z)?-w:w);
        }
    }
    return 0;
}
}
