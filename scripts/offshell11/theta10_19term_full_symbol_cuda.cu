// Exact sparse theta-ten projected-symbol reduction on CUDA.
#include <cuda_runtime.h>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

struct Action { uint8_t a, alpha; int8_t re, im; };
struct Physical { uint32_t form, mask; int32_t re, im; };
struct Pair { int64_t re, im; };
struct Entry { uint64_t key; int64_t re, im; };
static_assert(sizeof(Action)==4 && sizeof(Physical)==16 && sizeof(Pair)==16 && sizeof(Entry)==24);
constexpr uint64_t EMPTY=std::numeric_limits<uint64_t>::max();
constexpr size_t CAP=size_t(1)<<25;
constexpr size_t BATCH=size_t(1)<<20;

#define CUDA_OK(call) do { cudaError_t e=(call); if(e!=cudaSuccess) \
    throw std::runtime_error(std::string(#call)+": "+cudaGetErrorString(e)); } while(0)

template<class T> void read_exact(std::ifstream& f,T& x) {
    if(!f.read(reinterpret_cast<char*>(&x),sizeof(T))) throw std::runtime_error("short read");
}
template<class T> void write_exact(std::ofstream& f,T const& x) {
    if(!f.write(reinterpret_cast<char const*>(&x),sizeof(T))) throw std::runtime_error("write failed");
}

__device__ __forceinline__ uint64_t mix64(uint64_t x) {
    x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27;x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}

__global__ void reduce_batch(Physical const* source,size_t n,Action const* actions,
                             uint64_t* keys,uint64_t* real,uint64_t* imag,
                             int grade,int mutate,int* error) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(i>=n)return;
    Physical x=source[i];
    if(mutate && i==0)++x.re;
    int k=__popc(x.mask&65535u);
    if(x.form>=330 || __popc(x.mask)!=10 || (k!=grade && k!=grade+1)) {
        atomicExch(error,1);return;
    }
    uint32_t selected=(k==grade)?(x.mask&0xffff0000u):(x.mask&65535u);
    while(selected) {
        uint32_t bit=selected&-selected;selected^=bit;
        int beta=__ffs(bit)-1;
        uint32_t target=x.mask^bit;
        if(__popc(target&65535u)!=grade){atomicExch(error,2);return;}
        int orientation=(__popc(x.mask&(bit-1))&1)?-1:1;
        Action const* act=actions+(size_t(x.form)*32+beta)*11;
        for(int j=0;j<11;++j) {
            Action a=act[j];
            uint64_t key=(uint64_t(a.a)<<37)|(uint64_t(a.alpha)<<32)|target;
            size_t slot=mix64(key)&(CAP-1);
            bool found=false;
            for(int probe=0;probe<1024;++probe) {
                uint64_t prior=atomicCAS(reinterpret_cast<unsigned long long*>(keys+slot),
                                         EMPTY,key);
                if(prior==EMPTY || prior==key){found=true;break;}
                slot=(slot+1)&(CAP-1);
            }
            if(!found){atomicExch(error,3);return;}
            int64_t vr=orientation*(int64_t(x.re)*a.re-int64_t(x.im)*a.im);
            int64_t vi=orientation*(int64_t(x.re)*a.im+int64_t(x.im)*a.re);
            atomicAdd(reinterpret_cast<unsigned long long*>(real+slot),uint64_t(vr));
            atomicAdd(reinterpret_cast<unsigned long long*>(imag+slot),uint64_t(vi));
        }
    }
}

int main(int argc,char** argv) try {
    if(argc<9)throw std::runtime_error("usage: actions output grade block sync mutate limit source...");
    std::string action_path=argv[1],output_path=argv[2];
    int grade=std::stoi(argv[3]),block=std::stoi(argv[4]);
    bool sync=std::stoi(argv[5])!=0,mutate=std::stoi(argv[6])!=0;
    uint64_t limit=std::stoull(argv[7]);
    if(grade<0 || grade>2 || (block!=128 && block!=256 && block!=512))
        throw std::runtime_error("grade/block arguments");
    std::ifstream af(action_path,std::ios::binary);
    if(!af)throw std::runtime_error("open actions");
    char amag[8];af.read(amag,8);
    if(std::memcmp(amag,"TH8ACT01",8))throw std::runtime_error("actions magic");
    uint32_t forms,betas,width;
    read_exact(af,forms);read_exact(af,betas);read_exact(af,width);
    if(forms!=330 || betas!=32 || width!=11)throw std::runtime_error("actions shape");
    std::vector<Action> actions(size_t(forms)*betas*width);
    if(!af.read(reinterpret_cast<char*>(actions.data()),actions.size()*sizeof(Action)))
        throw std::runtime_error("actions short read");
    if(af.peek()!=EOF)throw std::runtime_error("actions trailing bytes");
    for(Action const& a:actions) {
        int re=a.re<0?-int(a.re):int(a.re);
        int im=a.im<0?-int(a.im):int(a.im);
        if(a.a>=11 || a.alpha>=32 || (re && im) || re+im<1 || re+im>7)
            throw std::runtime_error("action entry ABI");
    }
    Action *d_actions;Physical *d_source;uint64_t *d_keys,*d_real,*d_imag;int* d_error;
    CUDA_OK(cudaMalloc(&d_actions,actions.size()*sizeof(Action)));
    CUDA_OK(cudaMalloc(&d_source,BATCH*sizeof(Physical)));
    CUDA_OK(cudaMalloc(&d_keys,CAP*sizeof(uint64_t)));
    CUDA_OK(cudaMalloc(&d_real,CAP*sizeof(uint64_t)));
    CUDA_OK(cudaMalloc(&d_imag,CAP*sizeof(uint64_t)));
    CUDA_OK(cudaMalloc(&d_error,sizeof(int)));
    CUDA_OK(cudaMemcpy(d_actions,actions.data(),actions.size()*sizeof(Action),cudaMemcpyHostToDevice));
    CUDA_OK(cudaMemset(d_keys,0xff,CAP*sizeof(uint64_t)));
    CUDA_OK(cudaMemset(d_real,0,CAP*sizeof(uint64_t)));
    CUDA_OK(cudaMemset(d_imag,0,CAP*sizeof(uint64_t)));
    CUDA_OK(cudaMemset(d_error,0,sizeof(int)));
    std::vector<Physical> buffer(BATCH);
    uint64_t total=0,emissions=0,batches=0;
    for(int file_index=8;file_index<argc;++file_index) {
        std::ifstream sf(argv[file_index],std::ios::binary);
        if(!sf)throw std::runtime_error("open source");
        char smag[8];sf.read(smag,8);
        if(std::memcmp(smag,"TH10PHY1",8))throw std::runtime_error("source magic");
        uint64_t count;read_exact(sf,count);
        if(count>100000000)throw std::runtime_error("source count bound");
        uint64_t used=0;
        while(used<count && (!limit || total<limit)) {
            size_t n=size_t(std::min<uint64_t>(BATCH,count-used));
            if(limit)n=size_t(std::min<uint64_t>(n,limit-total));
            if(!sf.read(reinterpret_cast<char*>(buffer.data()),n*sizeof(Physical)))
                throw std::runtime_error("source short read");
            for(size_t i=0;i<n;++i) {
                Physical const& x=buffer[i];
                int k=std::popcount(x.mask&65535u);
                if(x.form>=330 || std::popcount(x.mask)!=10 || (k!=grade && k!=grade+1))
                    throw std::runtime_error("host source ABI");
                emissions+=uint64_t(k==grade?10-k:k)*11;
            }
            CUDA_OK(cudaMemcpy(d_source,buffer.data(),n*sizeof(Physical),cudaMemcpyHostToDevice));
            int mutate_batch=(mutate && total==0)?1:0;
            reduce_batch<<<(n+block-1)/block,block>>>(d_source,n,d_actions,d_keys,d_real,d_imag,
                                                     grade,mutate_batch,d_error);
            CUDA_OK(cudaGetLastError());
            CUDA_OK(cudaDeviceSynchronize());
            int error=0;CUDA_OK(cudaMemcpy(&error,d_error,sizeof(int),cudaMemcpyDeviceToHost));
            if(error)throw std::runtime_error("kernel error flag "+std::to_string(error));
            used+=n;total+=n;++batches;
            if(sync || batches%4==0)
                std::cerr<<"batch="<<batches<<" records="<<total
                         <<" emissions="<<emissions<<"\n";
        }
        if(!limit && sf.peek()!=EOF)throw std::runtime_error("source trailing bytes");
        if(limit && total>=limit)break;
    }
    std::vector<uint64_t> keys(CAP),real(CAP),imag(CAP);
    CUDA_OK(cudaMemcpy(keys.data(),d_keys,CAP*sizeof(uint64_t),cudaMemcpyDeviceToHost));
    CUDA_OK(cudaMemcpy(real.data(),d_real,CAP*sizeof(uint64_t),cudaMemcpyDeviceToHost));
    CUDA_OK(cudaMemcpy(imag.data(),d_imag,CAP*sizeof(uint64_t),cudaMemcpyDeviceToHost));
    std::vector<Entry> entries;entries.reserve(1<<20);
    for(size_t i=0;i<CAP;++i)if(keys[i]!=EMPTY)
        entries.push_back({keys[i],int64_t(real[i]),int64_t(imag[i])});
    std::sort(entries.begin(),entries.end(),[](Entry const& a,Entry const& b){return a.key<b.key;});
    if(std::adjacent_find(entries.begin(),entries.end(),[](Entry const& a,Entry const& b){return a.key==b.key;})!=entries.end())
        throw std::runtime_error("duplicate hash key");
    uint64_t nonzero=0,first_key=0;int64_t first_re=0,first_im=0;
    for(Entry const& x:entries)if(x.re || x.im) {
        if(!nonzero){first_key=x.key;first_re=x.re;first_im=x.im;}
        ++nonzero;
    }
    if(entries.size()>CAP*3/4)throw std::runtime_error("hash load too high");
    std::ofstream out(output_path,std::ios::binary|std::ios::trunc);
    if(!out)throw std::runtime_error("open output");
    out.write("TH10OUT1",8);
    uint64_t size=entries.size();write_exact(out,size);
    for(Entry const& x:entries){write_exact(out,x.key);write_exact(out,x.re);write_exact(out,x.im);}
    std::cout<<"grade="<<grade<<" records="<<total<<" emissions="<<emissions
             <<" batches="<<batches<<" target_keys="<<entries.size()
             <<" nonzero="<<nonzero<<" first_key="<<first_key
             <<" first_re="<<first_re<<" first_im="<<first_im
             <<" block="<<block<<" sync="<<sync<<" mutate="<<mutate
             <<" limit="<<limit<<"\n";
    CUDA_OK(cudaFree(d_actions));CUDA_OK(cudaFree(d_source));CUDA_OK(cudaFree(d_keys));
    CUDA_OK(cudaFree(d_real));CUDA_OK(cudaFree(d_imag));CUDA_OK(cudaFree(d_error));
    return 0;
} catch(std::exception const& e) {
    std::cerr<<"TH10_CUDA_FAIL "<<e.what()<<"\n";
    return 1;
}
