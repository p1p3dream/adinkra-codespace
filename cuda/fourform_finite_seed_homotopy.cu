// Finite four-form polynomial seed and an explicit square-zero q-nullhomotopy.
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace seed_homotopy {
constexpr int SIZE=2048,N=11,LEVELS=8;
struct Step {int16_t mask;int8_t sign,reserved;};
struct IncomingStats {unsigned bad,dimensions[11],recovery,periodic,composition,augmentation,controls;};
static_assert(sizeof(IncomingStats)==68);
struct Stats {unsigned bad,dimensions[8],d_square,h_square,homotopy,join,wrong_q_sign;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* alloc(size_t count){T* p=nullptr;ck(cudaMalloc(&p,count*sizeof(T)));ck(cudaMemset(p,0,count*sizeof(T)));return p;}
__device__ int eta(int a){return a?1:-1;}
__device__ int sign(int mask,int a){return __popc(unsigned(mask&((1<<a)-1)))%2?-1:1;}
__device__ bool shell(int level,int mask){return level>=0&&level<LEVELS&&abs(int(__popc(unsigned(mask)))-4)==level;}
__device__ const Step& at(const Step* maps,int level,int mask,int a){return maps[(level*SIZE+mask)*N+a];}
__global__ void build(Step* d,Step* h,int16_t* indices,Stats* stats) {
    int level=blockIdx.x;
    if(!threadIdx.x){int count=0;for(int m=0;m<SIZE;++m)indices[level*SIZE+m]=shell(level,m)?count++:-1;stats->dimensions[level]=count;}
    for(int x=threadIdx.x;x<SIZE*N;x+=blockDim.x) {
        int mask=x/N,a=x%N,target=mask^(1<<a),value=sign(mask,a)*((mask&(1<<a))?eta(a):1);
        Step down{-1,0,0},up{-1,0,0};
        if(shell(level,mask)&&shell(level-1,target))down={int16_t(target),int8_t(value),0};
        if(shell(level,mask)&&shell(level+1,target))up={int16_t(target),int8_t(value),0};
        d[(level*SIZE*N)+x]=down;h[(level*SIZE*N)+x]=up;
    }
}
__device__ int product(const Step* left,int l,const Step* right,int r,int mask,int a,int b) {
    if(l<0||l>=LEVELS||r<0||r>=LEVELS)return 0;
    auto first=at(right,r,mask,b);if(!first.sign)return 0;
    return first.sign*at(left,l,first.mask,a).sign;
}
__global__ void identities(const Step* d,const Step* h,Stats* stats) {
    int mask=blockIdx.x*blockDim.x+threadIdx.x,level=blockIdx.y;
    if(mask>=SIZE||!shell(level,mask))return;
    for(int a=0;a<N;++a)for(int b=a;b<N;++b) {
        int dd=product(d,level-1,d,level,mask,a,b),hh=product(h,level+1,h,level,mask,a,b);
        int value=product(d,level+1,h,level,mask,a,b)+product(h,level-1,d,level,mask,a,b);
        if(a!=b) {
            dd+=product(d,level-1,d,level,mask,b,a);hh+=product(h,level+1,h,level,mask,b,a);
            value+=product(d,level+1,h,level,mask,b,a)+product(h,level-1,d,level,mask,b,a);
        }
        if(dd||hh||value!=(a==b?eta(a):0))atomicAdd(&stats->bad,1u);
        if(a==0&&b==0){if(value==1)atomicAdd(&stats->bad,1u);else atomicAdd(&stats->wrong_q_sign,1u);}
    }
    if(level>=2)atomicAdd(&stats->d_square,66u);
    atomicAdd(&stats->h_square,66u);atomicAdd(&stats->homotopy,66u);
}
__global__ void shamash_join(const Step* d,const Step* h,const Step* incoming,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=10*SIZE*N)return;
    int level=x/(SIZE*N)+1,mask=(x/N)%SIZE,a=x%N,r=__popc(unsigned(mask)),k=abs(r-4);
    Step value{-1,0,0};
    if(k<=level&&((level-k)%2)==0) {
        value=at(d,k,mask,a);
        if(level-k>=2) {
            auto term=at(h,k,mask,a);
            if(term.sign){if(value.sign)atomicAdd(&stats->bad,1u);value=term;}
        }
    }
    auto expected=incoming[x];
    if(value.mask!=expected.mask||value.sign!=expected.sign||expected.reserved)atomicAdd(&stats->bad,1u);
    unsigned active=__activemask();if(!(threadIdx.x&31))atomicAdd(&stats->join,unsigned(__popc(active)));
}
__global__ void gate(Stats* stats) {
    const unsigned expected[8]={330,627,517,341,166,55,11,1};unsigned total=0,tail=0;
    for(int i=0;i<8;++i){if(stats->dimensions[i]!=expected[i])++stats->bad;total+=expected[i];if(i>=2)tail+=expected[i];}
    if(stats->d_square!=tail*66||stats->h_square!=total*66||stats->homotopy!=total*66||
       stats->wrong_q_sign!=total||stats->join!=10*SIZE*N)++stats->bad;
}
}
int main(int argc,char** argv) {
    using namespace seed_homotopy;
    try {
        ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
        if(argc!=3)throw std::runtime_error("usage: finite_seed G4GAUGE OUTPUT");
        std::ifstream in(argv[1],std::ios::binary);char magic[8];in.read(magic,8);
        if(!in||std::string(magic,8)!="G4GAUGE1")throw std::runtime_error("header");
        IncomingStats original{};in.read((char*)&original,sizeof(original));if(!in||original.bad)throw std::runtime_error("incoming gate");
        in.seekg(8+sizeof(original)+11*SIZE*sizeof(int16_t));std::vector<Step> ih(10*SIZE*N);in.read((char*)ih.data(),ih.size()*sizeof(Step));if(!in)throw std::runtime_error("read");
        auto* incoming=alloc<Step>(ih.size());auto* d=alloc<Step>(LEVELS*SIZE*N);auto* h=alloc<Step>(LEVELS*SIZE*N);
        auto* indices=alloc<int16_t>(LEVELS*SIZE);auto* stats=alloc<Stats>(1);
        ck(cudaMemcpy(incoming,ih.data(),ih.size()*sizeof(Step),cudaMemcpyHostToDevice));
        auto no_shared=[](auto k){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,k));if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
        no_shared(build);no_shared(identities);no_shared(shamash_join);no_shared(gate);
        build<<<LEVELS,128>>>(d,h,indices,stats);identities<<<dim3(SIZE/128,LEVELS),128>>>(d,h,stats);
        shamash_join<<<(10*SIZE*N+127)/128,128>>>(d,h,incoming,stats);gate<<<1,1>>>(stats);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats value{};ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));
        printf("bad=%u d2=%u h2=%u dhhd=%u join=%u wrong_q=%u\n",value.bad,value.d_square,value.h_square,value.homotopy,value.join,value.wrong_q_sign);
        std::ofstream out(argv[2]);out<<"{\"schema\":\"fourform-finite-seed-homotopy-v1\",\"passed\":"<<(value.bad?"false":"true")<<",\"bad\":"<<value.bad
            <<",\"d_square_coefficients\":"<<value.d_square<<",\"h_square_coefficients\":"<<value.h_square<<",\"homotopy_coefficients\":"<<value.homotopy
            <<",\"shamash_join_coefficients\":"<<value.join<<",\"wrong_q_sign_controls\":"<<value.wrong_q_sign<<",\"shared_memory_kernels\":0,\"dimensions\":[";
        for(int i=0;i<LEVELS;++i)out<<(i?",":"")<<value.dimensions[i];out<<"]}\n";out.close();
        std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("G4SEEDH1",8);bin.write((char*)&value,sizeof(value));
        std::vector<int16_t> ids(LEVELS*SIZE);ck(cudaMemcpy(ids.data(),indices,ids.size()*sizeof(int16_t),cudaMemcpyDeviceToHost));bin.write((char*)ids.data(),ids.size()*sizeof(int16_t));
        std::vector<Step> maps(LEVELS*SIZE*N);
        ck(cudaMemcpy(maps.data(),d,maps.size()*sizeof(Step),cudaMemcpyDeviceToHost));bin.write((char*)maps.data(),maps.size()*sizeof(Step));
        ck(cudaMemcpy(maps.data(),h,maps.size()*sizeof(Step),cudaMemcpyDeviceToHost));bin.write((char*)maps.data(),maps.size()*sizeof(Step));bin.close();
        if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return value.bad?1:0;
    }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}
}
