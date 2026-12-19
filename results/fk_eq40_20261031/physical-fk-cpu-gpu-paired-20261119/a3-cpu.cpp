// CPU exact PBW comparison harness generated from the certified CUDA sources.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
constexpr int V=11,S=32,COLS=5,D4=35960,D2=496,M=D4+V*D2+66,ROWS=V*M;
constexpr int TILE=4096,TILES=(ROWS+TILE-1)/TILE;
struct Lift{int8_t d,c;};
struct Term{int32_t lane,k,l,v,p,c;};
static_assert(sizeof(Lift)==2 && sizeof(Term)==24);
int8_t gamma_literal[12*S];
Lift lift[V*V*S];
int si(int x){return x>0?1:-1;}
int ix(int x){return abs(x)-1;}
int ga(int a,int s){return si(s)*gamma_literal[a*S+ix(s)];}
static void tables(int8_t* words,int8_t* lg){
    for(int j=0;j<2048*S;++j) { int m=j/S,z=ga(V,j%S+1);
    while(m){
        int a=31-__builtin_clz(unsigned(m)); m^=1<<a;
        z=(a?1:-1)*ga(a,z);
    }
    words[j]=z;
    if(j<V*S)lg[j]=ga(V,ga(j/S,j%S+1)); }
}
int comb(int a,int k){
    int v=1;
    for(int i=1;i<=k;++i)v=v*(a-i+1)/i;
    return v;
}
int mask_rank(unsigned m){
    int x=0,k=0;
    while(m){int d=__builtin_ffs(m)-1; m&=m-1; x+=comb(d,++k);}
    return x;
}
int push(int p,int a){return (p&15)==15?((p&0xf0)|a):((p&15)|(a<<4));}
void store(unsigned long long* out,unsigned m,int p,int64_t z){
    int a=p&15,b=(p>>4)&15;
    if(a==15){out[mask_rank(m)]+=static_cast<unsigned long long>(z);return;}
    if(b==15){out[D4+a*D2+mask_rank(m)]+=static_cast<unsigned long long>(z);return;}
    if(a>b){int q=a;a=b;b=q;}
    out[D4+V*D2+comb(b+1,2)+a]+=static_cast<unsigned long long>(z);
}
template<int L> void normal(const int8_t* lg,unsigned long long* out,unsigned m,int p,int64_t z,const int* ds){
    if constexpr(L==0)store(out,m,p,z);
    else{
        int a=ds[L-1], sg=1;
        for(unsigned x=m&(0xfffffffeu<<a);x;x^=1u<<(31-__builtin_clz(x))){
            int b=31-__builtin_clz(x);
            for(int j=0;j<V;++j){
                int v=lg[j*S+b];
                if(ix(v)==a) normal<L-1>(lg,out,m^(1u<<b),push(p,j),2*sg*si(v)*z,ds);
            }
            sg=-sg;
        }
        if(m&(1u<<a)){
            for(int j=0;j<V;++j){
                int v=lg[j*S+a];
                if(ix(v)==a)normal<L-1>(lg,out,m^(1u<<a),push(p,j),sg*si(v)*z,ds);
            }
        }else normal<L-1>(lg,out,m|(1u<<a),p,sg*z,ds);
    }
}
static std::string wide(__int128 x) {
    if(!x) return "0";
    bool minus=x<0;
    if(minus)x=-x;
    std::string s;
    while(x){s.push_back(char('0'+x%10));x/=10;}
    if(minus)s.push_back('-');
    std::reverse(s.begin(),s.end());
    return s;
}
template<int K> void apply(const std::vector<Term>& tt,int b,const int8_t* w,const int8_t* lg,unsigned long long* out,bool mutation) {
    for(const Term& t:tt) for(int s=0;s<S;++s) for(int k=0;k<(K==0?S:1);++k) {
    if constexpr(K==2){
        const int a=w[t.k*S+s],ds[2]={ix(a),s};
        normal<2>(lg,out,0,push(0xff,b),int64_t(mutation?-11:11)*t.c*si(a),ds);
    }else{
        const Lift in=lift[(b*V+t.v)*S+s];
        const int f=w[t.l*S+s];
        const int64_t val=int64_t(in.c)*t.c*si(f);
        if constexpr(K==1){
            const int ds[1]={ix(f)};
            normal<1>(lg,out,1u<<in.d,push(0xff,t.p),val,ds);
        }else{
            const int e=k,a=w[t.k*S+e],ds[3]={ix(a),e,ix(f)};
            normal<3>(lg,out,1u<<in.d,0xff,val*si(a),ds);
        }
    }
    }
}
constexpr int A3_ROWS=165;

static int ordinal(unsigned u) {
    int level=0, result=0;
    for(int a=0;a<11;++a) if(u&(1u<<a)) {
        ++level;
        int v=1;
        for(int j=1;j<=level;++j)v=v*(a-j+1)/j;
        result+=v;
    }
    if(level!=3 || result>=A3_ROWS)throw std::runtime_error("target form");
    return result;
}

int main(int argc,char** argv) try {
    const bool mut=argc==4 && std::string(argv[3])=="--scalar-sign-mutation";
    if(argc!=3 && !mut)throw std::runtime_error("usage FORMAL_PLAN PINNED_GAUGE [--scalar-sign-mutation]");
    std::ifstream src(argv[1],std::ios::binary), b(argv[2],std::ios::binary);
    auto read=[](std::istream& f,void* ptr,size_t n) {
        if(!f.read(reinterpret_cast<char*>(ptr),n))throw std::runtime_error("truncated input");
    };
    char tag[8];
    read(src,tag,8);
    if(std::string(tag,8)!="FKSTRA31")throw std::runtime_error("formal plan magic");
    uint32_t n;
    read(src,&n,4);
    if(n!=45705)throw std::runtime_error("formal plan count");
    read(b,tag,8);
    if(std::string(tag,8)!="FKDUA301")throw std::runtime_error("gauge fixture magic");
    uint32_t skip[3]; read(b,skip,sizeof(skip));
    std::array<int8_t,12*S> g;
    std::array<Lift,V*V*S> l;
    read(b,g.data(),sizeof(g)); read(b,l.data(),sizeof(l));
    for(int a=0;a<=V;++a) {
        unsigned seen=0;
        for(int s=0;s<S;++s) {
            int x=abs(g[a*S+s]);
            if(x<1||x>S||(seen&(1u<<(x-1))))throw std::runtime_error("gamma table");
            seen|=1u<<(x-1);
        }
    }
    for(const Lift& x:l)
        if(x.d<0||x.d>=S||!x.c||abs(x.c)>11)throw std::runtime_error("gauge lift table");
    std::array<std::vector<Term>,3> t;
    __int128 bound=0;
    for(uint32_t i=0;i<n;++i) {
        int32_t x[7]; read(src,x,sizeof(x));
        if(x[0]<0||x[0]>=2048||x[1]<0||x[1]>2||x[2]<0||x[2]>=2048||
           x[3]<0||x[3]>=2048||x[4]<0||x[4]>V||x[5]<0||x[5]>V||
           x[6]==0||llabs(int64_t(x[6]))>1000000)throw std::runtime_error("formal term");
        int kind=x[1];
        if((kind<=1&&x[4]>=V)||(kind==1&&x[5]>=V)||(kind==2&&(x[4]!=V||x[5]!=V)))
            throw std::runtime_error("formal term kind");
        t[kind].push_back({ordinal(x[0]),x[2],x[3],x[4],x[5],x[6]});
        bound+=__int128(llabs(int64_t(x[6])))*V*S*S*11*24*4;
    }
    if(src.peek()!=EOF || bound>std::numeric_limits<int64_t>::max())
        throw std::runtime_error("input length or signed integer capacity");
    std::copy(g.begin(),g.end(),gamma_literal);
    std::copy(l.begin(),l.end(),lift);
    std::array<std::array<std::vector<Term>,3>,A3_ROWS> terms;
    for(int k=0;k<3;k++) for(const auto& a:t[k])terms[a.lane][k].push_back(a);
    std::array<int8_t,2048*S> w;
    std::array<int8_t,V*S> lg;
    std::array<unsigned long long,A3_ROWS> peak{},nnz{};
    using clock=std::chrono::steady_clock;
    const auto start=clock::now();
    tables(w.data(),lg.data());
    #pragma omp parallel
    {
        std::vector<unsigned long long> row(M);
        #pragma omp for schedule(dynamic,2)
        for(int i=0;i<A3_ROWS*V;++i) {
            std::fill(row.begin(),row.end(),0);
            const auto& a=terms[i/V];
            apply<0>(a[0],i%V,w.data(),lg.data(),row.data(),false);
            apply<1>(a[1],i%V,w.data(),lg.data(),row.data(),false);
            apply<2>(a[2],i%V,w.data(),lg.data(),row.data(),mut);
            unsigned long long c=0,z=0;
            for(const auto u:row) if(u) { ++c; z=std::max(z,(u>>63)?0ull-u:u); }
            #pragma omp critical
            { nnz[i/V]+=c; peak[i/V]=std::max(peak[i/V],z); }
        }
    }
    std::cerr<<"cpu_ms "<<std::chrono::duration<double,std::milli>(clock::now()-start).count()<<"\n";
    std::cout<<"A3_rows "<<A3_ROWS<<" coefficients_per_row "<<ROWS<<" bound "<<wide(bound)<<"\n";
    for(int i=0;i<A3_ROWS;++i)std::cout<<i<<" "<<nnz[i]<<" "<<peak[i]<<"\n";
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<"\n"; return 1; }
