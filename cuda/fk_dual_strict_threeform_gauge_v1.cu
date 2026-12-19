// Exact A3(K) on one three-form coordinate with all ordered PBW monomials.
// The typed gamma identity then makes the strict zero result equivariant.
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

constexpr int V=11,S=32,COLS=5,D4=35960,D2=496,M=D4+V*D2+66,ROWS=V*M;
constexpr int TILE=4096,TILES=(ROWS+TILE-1)/TILE;
struct Lift{int8_t d,c;};
struct Term{int32_t lane,k,l,v,p,c;};
static_assert(sizeof(Lift)==2 && sizeof(Term)==24);
__constant__ int8_t gamma_literal[12*S];
__constant__ Lift lift[V*V*S];
__device__ int si(int x){return x>0?1:-1;}
__device__ int ix(int x){return abs(x)-1;}
__device__ int ga(int a,int s){return si(s)*gamma_literal[a*S+ix(s)];}
__global__ void tables(int8_t* words,int8_t* lg){
    int j=blockIdx.x*blockDim.x+threadIdx.x,m=j/S,z=ga(V,j%S+1);
    while(m){
        int a=31-__clz(unsigned(m)); m^=1<<a;
        z=(a?1:-1)*ga(a,z);
    }
    words[j]=z;
    if(j<V*S)lg[j]=ga(V,ga(j/S,j%S+1));
}
__device__ int comb(int a,int k){
    int v=1;
    for(int i=1;i<=k;++i)v=v*(a-i+1)/i;
    return v;
}
__device__ int mask_rank(unsigned m){
    int x=0,k=0;
    while(m){int d=__ffs(m)-1; m&=m-1; x+=comb(d,++k);}
    return x;
}
__device__ int push(int p,int a){return (p&15)==15?((p&0xf0)|a):((p&15)|(a<<4));}
__device__ void store(unsigned long long* out,unsigned m,int p,int64_t z){
    int a=p&15,b=(p>>4)&15;
    if(a==15){atomicAdd(out+mask_rank(m),static_cast<unsigned long long>(z));return;}
    if(b==15){atomicAdd(out+D4+a*D2+mask_rank(m),static_cast<unsigned long long>(z));return;}
    if(a>b){int q=a;a=b;b=q;}
    atomicAdd(out+D4+V*D2+comb(b+1,2)+a,static_cast<unsigned long long>(z));
}
template<int L> __device__ void normal(const int8_t* lg,unsigned long long* out,unsigned m,int p,int64_t z,const int* ds){
    if constexpr(L==0)store(out,m,p,z);
    else{
        int a=ds[L-1], sg=1;
        for(unsigned x=m&(0xfffffffeu<<a);x;x^=1u<<(31-__clz(x))){
            int b=31-__clz(x);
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
template<int K> __global__ void apply(const Term* terms,int n,const int8_t* w,const int8_t* lg,
                                        unsigned long long* m,bool mutation){
    constexpr int G=K==0?S*S*V:S*V;
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=n*G)return;
    const Term t=terms[x/G];
    int b=x%V,s=(x/V)%S;
    auto* out=m+(t.lane*V+b)*M;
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
            const int e=(x/(V*S))%S,a=w[t.k*S+e],ds[3]={ix(a),e,ix(f)};
            normal<3>(lg,out,1u<<in.d,0xff,val*si(a),ds);
        }
    }
}
__global__ void peaks(const long long* m,unsigned long long* peak,unsigned long long* cnt){
    int c=blockIdx.y;
    unsigned long long value=0,count=0;
    for(int r=blockIdx.x*blockDim.x+threadIdx.x;r<ROWS;r+=gridDim.x*blockDim.x){
        const long long z=m[c*ROWS+r];
        if(z){
            value=max(value,static_cast<unsigned long long>(z<0?-z:z));
            ++count;
        }
    }
    for(int n=16;n;n/=2){
        value=max(value,__shfl_down_sync(0xffffffff,value,n));
        count+=__shfl_down_sync(0xffffffff,count,n);
    }
    if(threadIdx.x%32==0){atomicMax(peak+c,value);atomicAdd(cnt+c,count);}
}
__global__ void gram(const long long* m,long long* out){
    int a=blockIdx.y,b=blockIdx.z;
    if(b<a)return;
    long long z=0;
    for(int r=threadIdx.x;r<TILE&&blockIdx.x*TILE+r<ROWS;r+=blockDim.x){
        const int i=blockIdx.x*TILE+r;
        z+=m[a*ROWS+i]*m[b*ROWS+i];
    }
    for(int n=16;n;n/=2)z+=__shfl_down_sync(0xffffffff,z,n);
    __shared__ long long local[8];
    if(threadIdx.x%32==0)local[threadIdx.x/32]=z;
    __syncthreads();
    if(threadIdx.x==0){
        for(int i=1;i<8;++i)z+=local[i];
        out[(a*COLS+b)*TILES+blockIdx.x]=z;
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
#ifndef FK_DUAL_STRICT_KERNELS_ONLY
int main(int argc,char**argv)try{
    const bool mut=argc==3&&std::string(argv[2])=="--scalar-sign-mutation";
    if(argc!=2&&argc!=3)throw std::runtime_error("usage INPUT [OUTPUT | --scalar-sign-mutation]");
    CU(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream in(argv[1],std::ios::binary);
    auto rd=[&](auto* dst,size_t len){if(!in.read(reinterpret_cast<char*>(dst),len))throw std::runtime_error("input");};
    char tag[8];uint32_t n[3];rd(tag,8);rd(n,sizeof(n));
    if(std::string(tag,8)!="FKDUA301"||n[0]<1||n[0]>100000||n[1]<1||n[1]>100000||n[2]<1||n[2]>100000)
        throw std::runtime_error("shape");
    std::array<int8_t,12*S> g;
    std::array<Lift,V*V*S> l;
    rd(g.data(),sizeof(g));rd(l.data(),sizeof(l));
    for(int a=0;a<=V;++a){
        unsigned seen=0;for(int s=0;s<S;++s){
            int x=abs(g[a*S+s]);
            if(x<1||x>S||(seen&(1u<<(x-1))))throw std::runtime_error("gamma");
            seen|=1u<<(x-1);
        }
    }
    for(Lift x:l)if(x.d<0||x.d>=S||!x.c||abs(x.c)>11)throw std::runtime_error("lift");
    std::vector<Term> t(n[0]+n[1]+n[2]);rd(t.data(),t.size()*sizeof(Term));
    if(in.peek()!=EOF)throw std::runtime_error("trailing data");
    uint64_t sum_bound=0;
    for(size_t i=0;i<t.size();++i){
        auto x=t[i];
        if(x.lane<0||x.lane>=COLS||x.k<0||x.k>=2048||x.l<0||x.l>=2048||
           x.v<0||x.v>=(i>=n[0]+n[1]?V+1:V)||x.p<0||x.p>V||
           (i>=n[0]&&i<n[0]+n[1]&&x.p==V)||!x.c||abs(int64_t(x.c))>50000)
            throw std::runtime_error("term");
        // Every path uses at most two contractions and at most 4*3*2*1
        // operator-order choices. This loose bound covers any atomic cell.
        sum_bound+=uint64_t(abs(x.c))*V*S*S*11*24*4;
    }
    if(sum_bound>uint64_t(std::numeric_limits<int64_t>::max()))throw std::runtime_error("integer bound");
    CU(cudaMemcpyToSymbol(gamma_literal,g.data(),sizeof(g)));CU(cudaMemcpyToSymbol(lift,l.data(),sizeof(l)));
    Term* terms;int8_t *w,*lg;unsigned long long *m,*b,*count;long long* gm;
    CU(cudaMalloc(&terms,t.size()*sizeof(Term)));CU(cudaMemcpy(terms,t.data(),t.size()*sizeof(Term),cudaMemcpyHostToDevice));
    CU(cudaMalloc(&w,2048*S));CU(cudaMalloc(&lg,V*S));
    CU(cudaMalloc(&m,COLS*ROWS*sizeof(*m)));CU(cudaMemset(m,0,COLS*ROWS*sizeof(*m)));
    CU(cudaMalloc(&b,COLS*sizeof(*b)));CU(cudaMemset(b,0,COLS*sizeof(*b)));
    CU(cudaMalloc(&count,COLS*sizeof(*count)));CU(cudaMemset(count,0,COLS*sizeof(*count)));
    tables<<<2048*S/256,256>>>(w,lg);
    apply<0><<<(n[0]*S*S*V+255)/256,256>>>(terms,n[0],w,lg,m,false);
    apply<1><<<(n[1]*S*V+255)/256,256>>>(terms+n[0],n[1],w,lg,m,false);
    apply<2><<<(n[2]*S*V+255)/256,256>>>(terms+n[0]+n[1],n[2],w,lg,m,mut);
    peaks<<<dim3(256,COLS),256>>>(reinterpret_cast<const long long*>(m),b,count);
    std::array<unsigned long long,COLS> bound,nnz;
    CU(cudaMemcpy(bound.data(),b,sizeof(bound),cudaMemcpyDeviceToHost));
    CU(cudaMemcpy(nnz.data(),count,sizeof(nnz),cudaMemcpyDeviceToHost));
    const auto max=*std::max_element(bound.begin(),bound.end());
    const auto safely=uint64_t(std::numeric_limits<long long>::max())/TILE;
    if(max&&max>safely/max)throw std::runtime_error("Gram guard peak="+std::to_string(max));
    CU(cudaMalloc(&gm,COLS*COLS*TILES*sizeof(long long)));
    gram<<<dim3(TILES,COLS,COLS),256>>>(reinterpret_cast<const long long*>(m),gm);
    std::vector<long long> blocks(COLS*COLS*TILES);
    CU(cudaMemcpy(blocks.data(),gm,blocks.size()*sizeof(long long),cudaMemcpyDeviceToHost));
    std::cout<<ROWS<<'\n';
    for(auto v:bound)std::cout<<v<<' ';std::cout<<'\n';
    for(auto v:nnz)std::cout<<v<<' ';std::cout<<'\n';
    for(int a=0;a<COLS;++a){
        for(int b=0;b<COLS;++b){
            __int128 v=0;
            int at=(std::min(a,b)*COLS+std::max(a,b))*TILES;
            for(int i=0;i<TILES;++i)v+=blocks[at+i];
            std::cout<<wide(v)<<(b+1==COLS?'\n':' ');
        }
    }
    if(argc==3&&!mut){
        std::vector<int64_t> values(COLS*ROWS);
        CU(cudaMemcpy(values.data(),m,values.size()*sizeof(int64_t),cudaMemcpyDeviceToHost));
        std::ofstream dumped(argv[2],std::ios::binary);
        dumped.write("FKDUROW1",8);
        uint32_t shape[2]={COLS,ROWS};
        dumped.write(reinterpret_cast<const char*>(shape),sizeof(shape));
        dumped.write(reinterpret_cast<const char*>(values.data()),values.size()*sizeof(int64_t));
        if(!dumped)throw std::runtime_error("dump failed");
    }
    CU(cudaFree(gm));CU(cudaFree(count));CU(cudaFree(b));CU(cudaFree(m));CU(cudaFree(lg));CU(cudaFree(w));CU(cudaFree(terms));
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
#endif
