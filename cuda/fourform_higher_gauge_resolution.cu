// Explicit exterior-algebra differentials for the complete four-form resolution.
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace gauge_resolution {
constexpr int N=11, SIZE=1<<N, LAST=10;
struct Step { int16_t mask; int8_t sign; int8_t reserved; };
struct Stats {
    unsigned bad, dimensions[LAST+1], constant_recoveries, periodic_checks;
    unsigned composition_coefficients, augmentation_coefficients, sign_controls;
};
void ck(cudaError_t e) { if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); }
template<class T> T* alloc(size_t count) {
    T* result=nullptr; ck(cudaMalloc(&result,count*sizeof(T)));
    ck(cudaMemset(result,0,count*sizeof(T))); return result;
}
__device__ int eta(int a) { return a ? 1 : -1; }
__device__ bool belongs(int level,int mask) {
    int r=__popc(unsigned(mask));
    return ((r+level)%2==0) && abs(r-4)<=level;
}
__device__ int exterior_sign(int mask,int a) {
    return (__popc(unsigned(mask & ((1<<a)-1)))%2) ? -1 : 1;
}
__device__ int gamma_sign(int mask,int a) {
    return exterior_sign(mask,a) * ((mask&(1<<a)) ? eta(a) : 1);
}
__device__ const Step& at(const Step* maps,int level,int mask,int a) {
    return maps[((level-1)*SIZE+mask)*N+a];
}
__global__ void build(Step* maps,int16_t* indices,Stats* stats) {
    int level=blockIdx.x;
    if(threadIdx.x==0) {
        int count=0;
        for(int mask=0;mask<SIZE;++mask)
            indices[level*SIZE+mask]=belongs(level,mask) ? count++ : -1;
        stats->dimensions[level]=count;
    }
    if(level==0) return;
    for(int x=threadIdx.x;x<SIZE*N;x+=blockDim.x) {
        int mask=x/N,a=x%N,target=mask^(1<<a);
        Step s{-1,0,0};
        if(belongs(level,mask)&&belongs(level-1,target))
            s={int16_t(target),int8_t(gamma_sign(mask,a)),0};
        maps[(level-1)*SIZE*N+x]=s;
    }
}
__global__ void recover(const Step* maps,Stats* stats) {
    int mask=blockIdx.x*blockDim.x+threadIdx.x, level=blockIdx.y+1;
    if(mask>=SIZE || !belongs(level,mask)) return;
    int r=__popc(unsigned(mask)),value=0;
    bool lower=r>0 && abs((r-1)-4)<=level-1;
    for(int a=0;a<N;++a) {
        auto s=at(maps,level,mask,a);
        if(!s.sign)continue;
        if(lower && (mask&(1<<a)))
            value+=eta(a)*exterior_sign(s.mask,a)*s.sign;
        if(!lower && !(mask&(1<<a)))
            value+=exterior_sign(s.mask,a)*s.sign;
    }
    if(value!=(lower?r:N-r) || value==0) atomicAdd(&stats->bad,1u);
    atomicAdd(&stats->constant_recoveries,1u);
    if(level>=9) {
        for(int a=0;a<N;++a) {
            auto x=at(maps,level,mask,a),y=at(maps,level-2,mask,a);
            if(x.mask!=y.mask || x.sign!=y.sign)atomicAdd(&stats->bad,1u);
        }
        atomicAdd(&stats->periodic_checks,unsigned(N));
    }
}
__device__ int product(const Step* maps,int level,int mask,int a,int b) {
    auto first=at(maps,level,mask,b);
    if(!first.sign)return 0;
    auto second=at(maps,level-1,first.mask,a);
    return first.sign*second.sign;
}
__global__ void compose(const Step* maps,Stats* stats) {
    int mask=blockIdx.x*blockDim.x+threadIdx.x,level=blockIdx.y+2;
    if(mask>=SIZE || !belongs(level,mask))return;
    for(int a=0;a<N;++a)for(int b=a;b<N;++b) {
        int value=product(maps,level,mask,a,b);
        if(a!=b)value+=product(maps,level,mask,b,a);
        int expected=a==b&&belongs(level-2,mask)?eta(a):0;
        if(value!=expected)atomicAdd(&stats->bad,1u);
        // Deliberately reverse the time-contraction sign in d_8.
        if(level==8&&a==0&&b==0&&(mask&1)) {
            if(-value==expected)atomicAdd(&stats->bad,1u);
            else atomicAdd(&stats->sign_controls,1u);
        }
    }
    atomicAdd(&stats->composition_coefficients,unsigned(N*(N+1)/2));
}
__device__ int augmentation_path(const Step* maps,int mask,int a,int b,int c) {
    auto first=at(maps,1,mask,c);
    if(!first.sign || !(first.mask&(1<<b)))return 0;
    int middle=first.mask^(1<<b);
    if(middle&(1<<a))return 0;
    return first.sign*eta(b)*exterior_sign(first.mask,b)*exterior_sign(middle,a);
}
__global__ void augment(const Step* maps,Stats* stats) {
    int mask=blockIdx.x*blockDim.x+threadIdx.x;
    if(mask>=SIZE || !belongs(1,mask))return;
    for(int a=0;a<N;++a)for(int b=a;b<N;++b)for(int c=b;c<N;++c) {
        int value=augmentation_path(maps,mask,a,b,c);
        if(b!=c)value+=augmentation_path(maps,mask,a,c,b);
        if(a!=b) {
            value+=augmentation_path(maps,mask,b,a,c);
            if(a!=c)value+=augmentation_path(maps,mask,b,c,a);
        }
        if(c!=a&&c!=b) {
            value+=augmentation_path(maps,mask,c,a,b);
            if(a!=b)value+=augmentation_path(maps,mask,c,b,a);
        }
        int expected=0;
        if(__popc(unsigned(mask))==3) {
            int repeated=a==b?a:(b==c?b:-1),single=a==b?c:a;
            if(repeated>=0 && !(mask&(1<<single)))
                expected=eta(repeated)*exterior_sign(mask,single);
        }
        if(value!=expected)atomicAdd(&stats->bad,1u);
    }
    atomicAdd(&stats->augmentation_coefficients,unsigned(N*(N+1)*(N+2)/6));
}
__global__ void dimension_gate(Stats* stats) {
    const unsigned expected[LAST+1]={330,627,847,968,1013,1023,1024,1024,1024,1024,1024};
    for(int i=0;i<=LAST;++i)if(stats->dimensions[i]!=expected[i])++stats->bad;
    unsigned recoveries=0,composition=0;
    for(int i=1;i<=LAST;++i) {
        recoveries+=expected[i];
        if(i>=2)composition+=expected[i]*(N*(N+1)/2);
    }
    if(stats->constant_recoveries!=recoveries || stats->periodic_checks!=2*1024*N ||
       stats->composition_coefficients!=composition ||
       stats->augmentation_coefficients!=expected[1]*(N*(N+1)*(N+2)/6) ||
       stats->sign_controls!=512)++stats->bad;
}
}

int main(int argc,char** argv) {
    using namespace gauge_resolution;
    try {
        ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
        if(argc!=2)throw std::runtime_error("usage: higher_gauge OUTPUT");
        auto* maps=alloc<Step>(LAST*SIZE*N);
        auto* indices=alloc<int16_t>((LAST+1)*SIZE);
        auto* stats=alloc<Stats>(1);
        auto no_shared=[](auto k){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,k));
            if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
        no_shared(build);no_shared(recover);no_shared(compose);no_shared(augment);no_shared(dimension_gate);
        build<<<LAST+1,128>>>(maps,indices,stats);
        recover<<<dim3(SIZE/128,LAST),128>>>(maps,stats);
        compose<<<dim3(SIZE/128,LAST-1),128>>>(maps,stats);
        augment<<<SIZE/128,128>>>(maps,stats);
        dimension_gate<<<1,1>>>(stats);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());
        Stats value{};ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));
        printf("bad=%u recoveries=%u periodic=%u composition=%u augmentation=%u controls=%u\n",
               value.bad,value.constant_recoveries,value.periodic_checks,value.composition_coefficients,
               value.augmentation_coefficients,value.sign_controls);
        std::ofstream out(argv[1]);
        out<<"{\"schema\":\"fourform-higher-gauge-resolution-v1\",\"passed\":"<<(value.bad?"false":"true")
           <<",\"bad\":"<<value.bad<<",\"constant_recoveries\":"<<value.constant_recoveries
           <<",\"periodic_checks\":"<<value.periodic_checks<<",\"composition_coefficients\":"<<value.composition_coefficients
           <<",\"augmentation_coefficients\":"<<value.augmentation_coefficients<<",\"sign_controls\":"<<value.sign_controls
           <<",\"shared_memory_kernels\":0,\"dimensions\":[";
        for(int i=0;i<=LAST;++i)out<<(i?",":"")<<value.dimensions[i];out<<"]}\n";out.close();
        std::vector<Step> host_maps(LAST*SIZE*N);
        std::vector<int16_t> host_indices((LAST+1)*SIZE);
        ck(cudaMemcpy(host_maps.data(),maps,host_maps.size()*sizeof(Step),cudaMemcpyDeviceToHost));
        ck(cudaMemcpy(host_indices.data(),indices,host_indices.size()*sizeof(int16_t),cudaMemcpyDeviceToHost));
        std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);
        bin.write("G4GAUGE1",8);bin.write((char*)&value,sizeof(value));
        bin.write((char*)host_indices.data(),host_indices.size()*sizeof(int16_t));
        bin.write((char*)host_maps.data(),host_maps.size()*sizeof(Step));bin.close();
        if(!out||!bin)throw std::runtime_error("write");
        ck(cudaDeviceReset());return value.bad?1:0;
    } catch(const std::exception& e) { fprintf(stderr,"%s\n",e.what());return 1; }
}
