// Exact resident GPU application of a reusable F257 compact root factor.
// All free coordinates are fixed to zero, as in the normalized root solve.
#include <cuda_runtime.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int P=257, T=256, B=64;
using Pair=ushort2;
#define CUDA(a) do {auto e=(a); if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));} while(0)
__constant__ uint16_t inverse[P];

__device__ Pair subtract(Pair y, uint32_t a, uint32_t b) {
    return make_ushort2((y.x+P-a%P)%P,(y.y+P-b%P)%P);
}

__global__ void forward_head(Pair* y,const uint16_t* lower,const uint32_t* swaps,int m,int a,int e) {
    if(threadIdx.x!=0)return;
    for(int j=a;j<e;++j) {
        auto z=y[j]; y[j]=y[swaps[j]]; y[swaps[j]]=z;
    }
    for(int j=a;j<e;++j) {
        uint32_t s=0,t=0;
        for(int i=a;i<j;++i) {
            auto c=lower[size_t(i)*m+j]; auto z=y[i];s+=c*z.x;t+=c*z.y;
        }
        y[j]=subtract(y[j],s,t);
    }
}

__global__ void forward_rest(Pair* y,const uint16_t* lower,int m,int a,int e) {
    int j=e+blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=m)return;
    uint32_t s=0,t=0;
    for(int i=a;i<e;++i) {
        auto c=lower[size_t(i)*m+j]; auto z=y[i];s+=c*z.x;t+=c*z.y;
    }
    y[j]=subtract(y[j],s,t);
}

__global__ void backward_head(const Pair* y,Pair* x,const uint16_t* upper,const uint32_t* piv,int m,int a,int e) {
    if(threadIdx.x!=0)return;
    for(int j=e;j-->a;) {
        uint32_t s=0,t=0;
        for(int i=j+1;i<e;++i) {
            auto c=upper[size_t(piv[i])*m+j];auto z=x[piv[i]];s+=c*z.x;t+=c*z.y;
        }
        auto z=subtract(y[j],s,t);
        auto u=inverse[upper[size_t(piv[j])*m+j]];
        x[piv[j]]=make_ushort2((z.x*u)%P,(z.y*u)%P);
    }
}

__global__ void backward_rest(Pair* y,const Pair* x,const uint16_t* upper,const uint32_t* piv,int m,int a,int e) {
    int j=blockIdx.x*blockDim.x+threadIdx.x;
    if(j>=a)return;
    uint32_t s=0,t=0;
    for(int i=a;i<e;++i) {
        auto c=upper[size_t(piv[i])*m+j];auto z=x[piv[i]];s+=c*z.x;t+=c*z.y;
    }
    y[j]=subtract(y[j],s,t);
}

template<class A> void read(std::ifstream& f,A* a,size_t n) {
    if(!f.read(reinterpret_cast<char*>(a),sizeof(A)*n)) throw std::runtime_error("truncated packet");
}
template<class A> void write(std::ofstream& f,const A* a,size_t n) {
    if(!f.write(reinterpret_cast<const char*>(a),sizeof(A)*n)) throw std::runtime_error("output failed");
}
void magic(std::ifstream& f,const char* tag) {
    char a[8];read(f,a,8);
    if(std::memcmp(a,tag,8))throw std::runtime_error("wrong packet tag");
}
#include "fk_sparse_rhs_wavefront.cuh"

std::vector<Pair> load_rhs(const std::string& rhs,uint32_t rows) {
    std::ifstream f(rhs,std::ios::binary);magic(f,"FKRHSI01");
    uint32_t h[3];read(f,h,3);
    if(h[0]!=P||h[1]!=rows||h[2]!=2)throw std::runtime_error("incorrect RHS dimensions");
    std::vector<Pair> input(rows);
    read(f,input.data(),rows);
    if(f.peek()!=EOF||std::any_of(input.begin(),input.end(),[](auto z){return z.x>=P||z.y>=P;}))
        throw std::runtime_error("bad RHS residue or size");
    return input;
}

struct Solve {
    int m,n,r;
    uint16_t *l=nullptr,*u=nullptr;
    uint32_t *piv=nullptr,*swaps=nullptr;
    Pair *x=nullptr,*y=nullptr;
    std::vector<uint32_t> width;
    cudaEvent_t begin,end;
    explicit Solve(const char* path) {
        std::ifstream f(path,std::ios::binary);
        magic(f,"FKRANKF1");
        uint32_t h[5];read(f,h,5);
        if(h[0]!=P||h[1]>65536||h[2]>65536||!h[3]||
           h[3]>std::min(h[1],h[2])||!h[4]||h[4]>h[3])
            throw std::runtime_error("bad compact factor dimensions");
        m=h[1];n=h[2];r=h[3];
        size_t lb=size_t(m)*r*sizeof(uint16_t),ub=size_t(m)*n*sizeof(uint16_t);
        size_t available,total;
        CUDA(cudaMemGetInfo(&available,&total));
        if(available<lb+ub+(1ull<<30))throw std::runtime_error("resident factor capacity check failed");
        std::vector<uint32_t> pv(r),sw(r);
        width.resize(h[4]);
        read(f,pv.data(),r);read(f,sw.data(),r);read(f,width.data(),width.size());
        int size=0;
        for(auto w:width) {
            if(!w||w>1024)throw std::runtime_error("bad factor panel width");
            size+=int(w);
        }
        if(size!=r)throw std::runtime_error("panel widths do not span rank");
        for(int k=0;k<r;++k)
            if(pv[k]>=uint32_t(n)||(k&&pv[k]<=pv[k-1])||sw[k]<uint32_t(k)||sw[k]>=uint32_t(m))
                throw std::runtime_error("invalid pivot or exchange");
        std::vector<uint16_t> buf(size_t(m)*n);
        CUDA(cudaMalloc(&l,lb));CUDA(cudaMalloc(&u,ub));
        read(f,buf.data(),size_t(m)*r);
        if(*std::max_element(buf.begin(),buf.begin()+size_t(m)*r)>=P)
            throw std::runtime_error("bad lower residue");
        CUDA(cudaMemcpy(l,buf.data(),lb,cudaMemcpyHostToDevice));
        read(f,buf.data(),buf.size());
        if(f.peek()!=EOF||*std::max_element(buf.begin(),buf.end())>=P)
            throw std::runtime_error("bad upper residue or size");
        for(int k=0;k<r;++k)if(!buf[size_t(pv[k])*m+k])
            throw std::runtime_error("zero diagonal");
        CUDA(cudaMemcpy(u,buf.data(),ub,cudaMemcpyHostToDevice));
        CUDA(cudaMalloc(&piv,sizeof(uint32_t)*r));CUDA(cudaMalloc(&swaps,sizeof(uint32_t)*r));
        CUDA(cudaMemcpy(piv,pv.data(),sizeof(uint32_t)*r,cudaMemcpyHostToDevice));
        CUDA(cudaMemcpy(swaps,sw.data(),sizeof(uint32_t)*r,cudaMemcpyHostToDevice));
        CUDA(cudaMalloc(&x,sizeof(Pair)*n));CUDA(cudaMalloc(&y,sizeof(Pair)*m));
        std::vector<uint16_t> inv(P);inv[1]=1;
        for(int j=2;j<P;++j)inv[j]=P-(P/j)*inv[P%j]%P;
        CUDA(cudaMemcpyToSymbol(inverse,inv.data(),sizeof(uint16_t)*P));
        CUDA(cudaEventCreate(&begin));CUDA(cudaEventCreate(&end));
    }
    ~Solve() {
        cudaFree(l);cudaFree(u);cudaFree(piv);cudaFree(swaps);cudaFree(x);cudaFree(y);
        cudaEventDestroy(begin);cudaEventDestroy(end);
    }
    void apply() {
        CUDA(cudaMemset(x,0,sizeof(Pair)*n));
        int a=0;
        for(unsigned w:width) {
            int e=a+int(w);
            forward_head<<<1,1>>>(y,l,swaps,m,a,e);
            if(e<m)forward_rest<<<(m-e+T-1)/T,T>>>(y,l,m,a,e);
            a=e;
        }
        if(m>r) {
            std::vector<Pair> rest(m-r);
            CUDA(cudaMemcpy(rest.data(),y+r,sizeof(Pair)*(m-r),cudaMemcpyDeviceToHost));
            if(std::any_of(rest.begin(),rest.end(),[](auto z){return z.x||z.y;}))
                throw std::runtime_error("inconsistent trailing RHS");
        }
        for(int e=r;e;) {
            a=std::max(0,e-B);
            backward_head<<<1,1>>>(y,x,u,piv,m,a,e);
            if(a)backward_rest<<<(a+T-1)/T,T>>>(y,x,u,piv,m,a,e);
            e=a;
        }
        CUDA(cudaGetLastError());
    }
    void operator()(const std::string& rhs,const std::string& output,SparseWave* wave=nullptr) {
        const auto start=std::chrono::steady_clock::now();
        auto input=load_rhs(rhs,wave?wave->m:m);
        std::vector<Pair> result(wave?wave->n:n);
        CUDA(cudaEventRecord(begin));
        if(wave)wave->forwards(input.data(),y,m);
        else CUDA(cudaMemcpy(y,input.data(),sizeof(Pair)*m,cudaMemcpyHostToDevice));
        apply();
        if(wave)wave->backwards(x,n,result.data());
        else CUDA(cudaMemcpy(result.data(),x,sizeof(Pair)*n,cudaMemcpyDeviceToHost));
        CUDA(cudaEventRecord(end));CUDA(cudaEventSynchronize(end));
        float ms;CUDA(cudaEventElapsedTime(&ms,begin,end));
        std::ofstream g(output,std::ios::binary|std::ios::trunc);
        const uint32_t h[]={P,uint32_t(result.size()),2};
        write(g,"FKRHSI01",8);write(g,h,3);write(g,result.data(),result.size());
        g.close();if(!g)throw std::runtime_error("RHS output close failed");
        const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        std::cout<<"{\"device_interval_ms\":"<<ms<<",\"wall_seconds\":"<<elapsed<<",\"rank\":"<<r
                 <<",\"wavefront\":"<<(wave?"true":"false")<<"}"<<std::endl;
    }
};
}

int main(int argc,char** argv)try {
    static_assert(sizeof(Pair)==4);
    if(argc!=2&&argc!=4&&argc!=5)
        throw std::runtime_error("usage: factor [input output] or factor --wave packet seed");
    auto start=std::chrono::steady_clock::now();
    Solve op(argv[1]);
    std::unique_ptr<SparseWave> wave;
    if(argc==5) {
        if(std::strcmp(argv[2],"--wave"))throw std::runtime_error("expected --wave mode");
        auto seed=std::stoul(argv[4]);
        if(seed>UINT32_MAX-3)throw std::runtime_error("invalid sketch seed");
        wave.reset(new SparseWave(argv[3],op.m,op.n,seed));
    }
    const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    std::cout<<"{\"resident_ready\":true,\"wall_seconds\":"<<elapsed<<",\"prime\":"<<P<<"}"<<std::endl;
    if(argc==4)op(argv[2],argv[3]);
    else for(std::string x,y;std::cin>>x>>y;)op(x,y,wave.get());
    return 0;
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';return 2;
}
