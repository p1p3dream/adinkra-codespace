// Exact q0 D^2 component tensor of two candidate A3(K) maps.
// Only one allowed contraction is needed in the four-spinor input band.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#define CU(x) do{auto e=(x);if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}while(0)

constexpr int V=11,S=32,F=165;
struct Input { int8_t d,k; };
struct Term { int32_t choice, form, deriv, spin, v, p, coefficient; };
static_assert(sizeof(Input)==2 && sizeof(Term)==28);
__constant__ int8_t gamma_literal[12*S];
__constant__ Input lift[V*V*S];
__constant__ uint32_t wanted[9];
__constant__ int count_masks;
__device__ int sign(int a){return a>0?1:-1;}
__device__ int index(int a){return abs(a)-1;}
__device__ int act(int a,int s){return sign(s)*gamma_literal[a*S+index(s)];}

__global__ void tables(int8_t* table,int8_t* lower){
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    int m=j/S,z=act(V,j%S+1);
    while(m){
        int a=31-__clz(unsigned(m));
        m^=1<<a;
        z=(a?1:-1)*act(a,z);
    }
    table[j]=z;
    if(j<S) lower[j]=act(V,act(0,j+1));
}

// The normal form uses q=i*p/2. pruned paths with nonzero other
// momenta or a second contraction cannot enter the required coefficient.
template<int K>
__device__ void filter(const int8_t* lower,unsigned long long* out,
                       unsigned spin,bool has_p,int64_t c,const int* d,int crossing) {
    if constexpr(K==0){
        if(!has_p) return;
        for(int j=0;j<count_masks;++j) if(spin==wanted[j]) {
            atomicAdd(out+j,static_cast<unsigned long long>(c)); return;
        }
    } else {
        int a=d[K-1], factor=1;
        for(unsigned m=spin&(0xfffffffeu<<a);m;m^=1u<<(31-__clz(m))){
            int b=31-__clz(m),z=lower[b];
            if(!has_p && index(z)==a)
                filter<K-1>(lower,out,spin^(1u<<b),true,
                           int64_t(crossing*factor*sign(z))*c,d,crossing);
            factor=-factor;
        }
        if(spin&(1u<<a)){
            int z=lower[a];
            if(!has_p && index(z)==a)
                filter<K-1>(lower,out,spin^(1u<<a),true,int64_t(factor*sign(z))*c,d,crossing);
        }else{
            filter<K-1>(lower,out,spin|(1u<<a),has_p,factor*c,d,crossing);
        }
    }
}

template<int Kind>
__global__ void apply(const int8_t* w,const int8_t* lower,const Term* terms,int n,
                      unsigned long long* out,int crossing){
    constexpr int chunk=Kind==0?V*S*S:V*S;
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=n*chunk)return;
    const Term t=terms[j/chunk];
    int b=j%V,s=(j/V)&31;
    auto* base=out+((t.choice*F+t.form)*V+b)*count_masks;
    if constexpr(Kind==2) {
        if(b!=0)return;
        const int a=w[t.deriv*S+s],d[2]={index(a),s};
        filter<2>(lower,base,0,true,(crossing<0?11:-11)*int64_t(t.coefficient)*sign(a),d,crossing);
    } else {
        const Input in=lift[(b*V+t.v)*S+s];
        const int f=w[t.spin*S+s];
        const int64_t value=int64_t(t.coefficient)*in.k*sign(f);
        const unsigned start=1u<<in.d;
        if constexpr(Kind==1){
            if(t.p==0) {
                const int d[1]={index(f)};
                filter<1>(lower,base,start,true,value,d,crossing);
            }
        } else {
            const int e=(j/(V*S))&31;  // e indexes the second bilinear digit.
            const int a=w[t.deriv*S+e],d[3]={index(a),e,index(f)};
            filter<3>(lower,base,start,false,value*sign(a),d,crossing);
        }
    }
}

int main(int argc,char**argv) try{
    const bool mutation=argc==4 && std::string(argv[3])=="--scalar-sign-mutation";
    if(argc!=3&&!mutation) throw std::runtime_error("usage: INPUT OUTPUT [--scalar-sign-mutation]");
    CU(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream in(argv[1],std::ios::binary);
    auto read=[&](auto* dst,size_t bytes){
        if(!in.read(reinterpret_cast<char*>(dst),bytes)) throw std::runtime_error("truncated input");
    };
    char magic[8]; uint32_t head[5];
    read(magic,8); read(head,sizeof(head));
    if(std::string(magic,8)!="FKPOT516"||head[0]!=F||head[1]<1||head[1]>9)
        throw std::runtime_error("header");
    uint64_t n=uint64_t(head[2])+head[3]+head[4];
    if(n<1||n>180000) throw std::runtime_error("records");
    std::array<int8_t,12*S> g;
    std::array<Input,V*V*S> l;
    read(g.data(),sizeof(g)); read(l.data(),sizeof(l));
    for(int a=0;a<=V;++a){
        unsigned seen=0;
        for(int c=0;c<S;++c) {
            int x=abs(g[a*S+c]);
            if(x<1||x>S||(seen&(1u<<(x-1))))throw std::runtime_error("gamma");
            seen|=1u<<(x-1);
        }
    }
    for(auto x:l) if(x.d<0||x.d>=S||!x.k||abs(x.k)>11)
        throw std::runtime_error("gauge lift entry");
    std::vector<uint32_t> masks(head[1]);
    std::vector<Term> terms(n);
    read(masks.data(),masks.size()*sizeof(uint32_t)); read(terms.data(),n*sizeof(Term));
    if(in.peek()!=EOF) throw std::runtime_error("trailing data");
    for(size_t j=0;j<masks.size();++j)
        if(__builtin_popcount(masks[j])!=2||(j&&masks[j]<=masks[j-1])) throw std::runtime_error("masks");
    uint64_t bound=0;
    for(size_t j=0;j<n;++j){
        const Term t=terms[j];
        int a=j<head[2]?0:j<head[2]+head[3]?1:2;
        if(t.choice<0||t.choice>1||t.form<0||t.form>=F||t.deriv<0||t.deriv>=2048||
           t.spin<0||t.spin>=2048||t.v<0||t.v>=(a==2?V+1:V)||t.p<0||t.p>V||
           !t.coefficient||abs(int64_t(t.coefficient))>20000)
            throw std::runtime_error("term");
        // Bound a signed coefficient even before cancellations. Four
        // ordered spinors have at most six single contractions.
        bound+=uint64_t(abs(t.coefficient))*S*S*11*12;
    }
    if(bound>uint64_t(std::numeric_limits<int64_t>::max()))
        throw std::runtime_error("accumulation bound");
    CU(cudaMemcpyToSymbol(gamma_literal,g.data(),sizeof(g)));
    CU(cudaMemcpyToSymbol(lift,l.data(),sizeof(l)));
    CU(cudaMemcpyToSymbol(wanted,masks.data(),masks.size()*sizeof(uint32_t)));
    const int c=head[1];
    CU(cudaMemcpyToSymbol(count_masks,&c,sizeof(c)));
    int8_t *w,*lower;
    Term* ts;
    unsigned long long* out;
    const size_t cells=2*F*V*c;
    CU(cudaMalloc(&w,2048*S)); CU(cudaMalloc(&lower,S));
    CU(cudaMalloc(&ts,n*sizeof(Term))); CU(cudaMemcpy(ts,terms.data(),n*sizeof(Term),cudaMemcpyHostToDevice));
    CU(cudaMalloc(&out,cells*sizeof(*out))); CU(cudaMemset(out,0,cells*sizeof(*out)));
    tables<<<2048*S/256,256>>>(w,lower);
    apply<0><<<(head[2]*V*S*S+255)/256,256>>>(w,lower,ts,head[2],out,2);
    apply<1><<<(head[3]*V*S+255)/256,256>>>(w,lower,ts+head[2],head[3],out,2);
    apply<2><<<(head[4]*V*S+255)/256,256>>>(w,lower,ts+head[2]+head[3],head[4],out,mutation?-2:2);
    CU(cudaGetLastError());
    std::vector<int64_t> picked(cells);
    CU(cudaMemcpy(picked.data(),out,cells*sizeof(int64_t),cudaMemcpyDeviceToHost));
    std::ofstream f(argv[2],std::ios::binary);
    f.write("FKPRES16",8);
    f.write(reinterpret_cast<char*>(head),2*sizeof(uint32_t));
    f.write(reinterpret_cast<char*>(picked.data()),cells*sizeof(int64_t));
    if(!f) throw std::runtime_error("output");
    std::cout<<"cells "<<cells<<" records "<<n<<" bound "<<bound<<" mutation "<<mutation
             <<" nonzero "<<std::count_if(picked.begin(),picked.end(),[](int64_t x){return x!=0;})<<'\n';
    CU(cudaFree(out)); CU(cudaFree(ts)); CU(cudaFree(lower)); CU(cudaFree(w));
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
