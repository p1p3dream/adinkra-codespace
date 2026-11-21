// Complete integer verification of the eleven candidate gauge lifts.
// The contraction is factored through L[r,d,h] K[h,c,v] before the PBW sum.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

static void check(cudaError_t e) {
    if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));
}
struct Edge { int32_t h, coefficient; };
struct Word { int32_t d,c,coefficient; };
static_assert(sizeof(Edge)==8 && sizeof(Word)==12);
struct Result { unsigned long long count, nonzero, maxabs; unsigned first; };
template<class T> struct Buffer {
    T* ptr=nullptr;
    size_t n;
    explicit Buffer(size_t n):n(n) { check(cudaMalloc(&ptr,n*sizeof(T))); }
    ~Buffer(){cudaFree(ptr);}
    void upload(const T* src){check(cudaMemcpy(ptr,src,n*sizeof(T),cudaMemcpyHostToDevice));}
    void download(T* dst){check(cudaMemcpy(dst,ptr,n*sizeof(T),cudaMemcpyDeviceToHost));}
    Buffer(const Buffer&)=delete;
};
template<class T> static bool read(std::ifstream& in,T* dst,size_t n){
    return bool(in.read(reinterpret_cast<char*>(dst),n*sizeof(T)));
}
__host__ __device__ static uint64_t magnitude(int64_t x) {
    return x<0?uint64_t(-x):uint64_t(x);
}
constexpr int S=32, V=11, H=320, W=507;
__global__ static void reduced_tensor(const uint32_t* offset, const Edge* edge,
                                     const int32_t* k,int32_t* t,int n){
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n) return;
    const int outer=i/(S*V), cv=i%(S*V);
    int32_t z=0;
    for(uint32_t p=offset[outer]; p<offset[outer+1]; ++p) {
        const Edge e=edge[p];
        z+=e.coefficient*k[e.h*S*V+cv];
    }
    t[i]=z;
}
__global__ static void full_pbw(const uint32_t* offset,const Word* words,const int32_t* t,
                            int split,int n,Result* results){
    const unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    const unsigned active=__ballot_sync(0xffffffffu,i<unsigned(n));
    if (i>=unsigned(n)) return;
    const int hook=i/(W*V), word=(i/V)%W, v=i%V;
    int64_t z=0;
    for(uint32_t j=offset[word]; j<offset[word+1]; ++j){
        const Word w=words[j];
        z+=int64_t(w.coefficient)*t[((hook*S+w.d)*S+w.c)*V+v];
    }
    // The launch is warp-aligned. Tail and degree-boundary handling uses
    // active masks rather than assuming the warp lies in a single sector.
    const unsigned degree5=__ballot_sync(active,hook>=split);
    const unsigned mask=hook<split ? (active^degree5) : degree5;
    const unsigned nonzero=__ballot_sync(active,z!=0) & mask;
    const unsigned lane=threadIdx.x%32;
    Result* result=results+(hook>=split);
    if(lane==unsigned(__ffs(mask)-1)) {
        atomicAdd(&result->count,(unsigned long long)__popc(mask));
        if(nonzero) atomicAdd(&result->nonzero,(unsigned long long)__popc(nonzero));
    }
    if(z){
        atomicMax(&result->maxabs,(unsigned long long)magnitude(z));
        atomicMin(&result->first,i);
    }
}
int main(int argc, char** argv) try {
    const bool mutate=argc==3 && std::string(argv[2])=="--mutation";
    if(argc!=2 && !mutate) throw std::runtime_error("usage: INPUT [--mutation]");
    check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream in(argv[1],std::ios::binary);
    char tag[8]; uint32_t n[8];
    if(!read(in,tag,8)||std::string(tag,8)!="FKGRDV01"||!read(in,n,8))
        throw std::runtime_error("header");
    if(n[0]!=605 ||n[1]!=5082 ||n[2]!=V||n[3]!=S||n[4]!=H||n[5]!=W||n[6]>12000000||n[7]>4096)
        throw std::runtime_error("shape");
    const int rows=n[0]+n[1], nt=rows*S*S*V, no=rows*W*V;
    std::vector<uint32_t> step(rows*S+1), pbw(W+1);
    std::vector<Edge> edges(n[6]); std::vector<Word> words(n[7]);
    std::vector<int32_t> source(H*S*V);
    if(!read(in,step.data(),step.size())||!read(in,edges.data(),edges.size())||
       !read(in,pbw.data(),pbw.size())||!read(in,words.data(),words.size())||
       !read(in,source.data(),source.size())||in.peek()!=EOF) throw std::runtime_error("payload");
    if(step.front()!=0||step.back()!=edges.size()||pbw.front()!=0||pbw.back()!=words.size()||
       !std::is_sorted(step.begin(),step.end())||!std::is_sorted(pbw.begin(),pbw.end()))
        throw std::runtime_error("offsets");
    if(mutate){
        auto i=std::find_if(source.begin(),source.end(),[](int32_t e){return e!=0;});
        if(i==source.end()||*i==std::numeric_limits<int32_t>::max())
            throw std::runtime_error("missing mutation entry");
        ++*i;
    }
    uint64_t max_source=0,max_tensor=0,max_word=0;
    for(int32_t v:source) max_source=std::max(max_source,magnitude(v));
    if(!max_source) throw std::runtime_error("zero source");
    for(size_t r=0;r+1<step.size();++r){
        uint64_t l1=0; int prev=-1;
        for(uint32_t j=step[r];j<step[r+1];++j){
            const auto e=edges[j];
            if(e.h<=prev||e.h>=H||!e.coefficient) throw std::runtime_error("edge");
            prev=e.h;
            l1+=magnitude(e.coefficient);
        }
        if(l1>uint64_t(std::numeric_limits<int32_t>::max())/max_source)
            throw std::runtime_error("tensor overflow bound");
        max_tensor=std::max(max_tensor,l1*max_source);
    }
    for(size_t w=0;w+1<pbw.size();++w){
        uint64_t l1=0;
        if(w<496 && pbw[w+1]-pbw[w]!=2) throw std::runtime_error("wedge order");
        for(uint32_t j=pbw[w];j<pbw[w+1];++j){
            const auto e=words[j];
            if(e.d<0||e.d>=S||e.c<0||e.c>=S||!e.coefficient)
                throw std::runtime_error("word");
            l1+=magnitude(e.coefficient);
        }
        max_word=std::max(max_word,l1);
    }
    if(!max_tensor || max_word>uint64_t(std::numeric_limits<int64_t>::max())/max_tensor)
        throw std::runtime_error("composition overflow bound");
    Buffer<uint32_t> ds(step.size()), dp(pbw.size());
    Buffer<Edge> de(edges.size()); Buffer<Word> dw(words.size());
    Buffer<int32_t> dk(source.size()), dt(nt);
    Buffer<Result> results(2);
    ds.upload(step.data()); dp.upload(pbw.data()); de.upload(edges.data()); dw.upload(words.data());
    dk.upload(source.data());
    Result got[2]={{0,0,0,0xffffffffu},{0,0,0,0xffffffffu}};
    results.upload(got);
    reduced_tensor<<<(nt+255)/256,256>>>(ds.ptr,de.ptr,dk.ptr,dt.ptr,nt);
    check(cudaGetLastError());
    full_pbw<<<(no+255)/256,256>>>(dp.ptr,dw.ptr,dt.ptr,n[0],no,results.ptr);
    check(cudaGetLastError());
    results.download(got);
    std::cout<<"max_integer_bound "<<max_tensor*max_word
             <<" tensor_entries "<<nt<<" mutation "<<int(mutate)<<'\n';
    for(int i=0;i<2;++i){
        std::cout<<"degree "<<(i?5:2)<<" rows "<<n[i]<<" checked "<<got[i].count
                 <<" nonzero "<<got[i].nonzero<<" maxabs "<<got[i].maxabs
                 <<" first "<<got[i].first<<'\n';
        if(got[i].count!=uint64_t(n[i])*W*V) throw std::runtime_error("incomplete result");
    }
    if(!mutate && (got[0].nonzero||got[1].nonzero))
        throw std::runtime_error("nonzero hook residual");
    if(mutate && !got[0].nonzero && !got[1].nonzero) throw std::runtime_error("mutation undetected");
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
