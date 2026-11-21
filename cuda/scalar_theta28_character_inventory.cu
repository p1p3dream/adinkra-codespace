// Exact character inventory for the bounded theta-28 extension problem.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace character28 {
constexpr int QUADS=35960,WEIGHTS=59049;
struct Result {unsigned bad,copies,weyl_invariance_bad,histogram_totals[3];uint64_t dimension;int fourform_channels,weyl_channels;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* alloc(size_t n){T* p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ int choose(int n,int k){int z=1;for(int j=1;j<=k;++j)z=z*(n-j+1)/j;return z;}
__global__ void spin_weights(int8_t* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=QUADS)return;int index=x,v[4],start=0;
    for(int pos=0;pos<4;++pos)for(int i=start;i<32;++i){int c=choose(31-i,3-pos);if(index<c){v[pos]=i;start=i+1;break;}index-=c;}
    for(int a=0;a<5;++a){int w=0;for(int j=0;j<4;++j)w+=((v[j]>>a)&1)?1:-1;out[x*5+a]=w/2;}
}
__device__ int vector_weight(int vector,int axis){return vector==axis+1?1:vector==axis+6?-1:0;}
__global__ void histogram(const int8_t* spin,int* out,int degree){int copies=degree==0?1:degree==1?11:66,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=QUADS*copies)return;
    int input=x/copies,item=x%copies,u=0,v=0;if(degree==1)u=item;
    else if(degree==2){u=0;while(item>=11-u){item-=11-u;++u;}v=u+item;}
    int index=0,base=1;for(int a=0;a<5;++a){int w=spin[input*5+a];if(degree>=1)w+=vector_weight(u,a);if(degree==2)w+=vector_weight(v,a);index+=(w+4)*base;base*=9;}
    atomicAdd(out+degree*WEIGHTS+index,1);
}
__global__ void invariance(const int* hist,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3*WEIGHTS)return;
    int kind=x/WEIGHTS,key=x%WEIGHTS,v[5],t=key;for(int i=0;i<5;++i){v[i]=t%9;t/=9;}
    atomicAdd(r->histogram_totals+kind,unsigned(hist[x]));
    for(int generator=0;generator<5;++generator){int w[5];for(int i=0;i<5;++i)w[i]=v[i];if(generator==4)w[4]=8-w[4];else{int z=w[generator];w[generator]=w[generator+1];w[generator+1]=z;}
        int other=0,base=1;for(int i=0;i<5;++i){other+=w[i]*base;base*=9;}if(hist[x]!=hist[kind*WEIGHTS+other])atomicAdd(&r->weyl_invariance_bad,1u);}
}
__device__ bool highest(int code,int* lambda){for(int i=0;i<5;++i){lambda[i]=code%3;code/=3;}for(int i=0;i<4;++i)if(lambda[i]<lambda[i+1])return false;return true;}
__device__ int coefficient(const int* hist,const int* lambda,int index,bool unsigned_control=false){
    int perm=index/32,signs=index%32,avail[5]={0,1,2,3,4},fac[5]={24,6,2,1,1},parity=__popc(unsigned(signs))&1,key=0,base=1;
    for(int i=0;i<5;++i){int choice=perm/fac[i];perm%=fac[i];parity^=choice&1;int selected=avail[choice];for(int j=choice;j<4-i;++j)avail[j]=avail[j+1];
        int numerator=2*lambda[i]+9-2*i-((signs&(1<<i))?-1:1)*(9-2*selected);if(numerator%2)return 0;int w=numerator/2;if(w<-4||w>4)return 0;key+=(w+4)*base;base*=9;}
    return (unsigned_control||!parity?1:-1)*hist[key];
}
__global__ void multiplicities(const int* hist,int* out,int* mutation){int code=blockIdx.x,lambda[5],degree=0;
    if(code<243){if(!highest(code,lambda))return;}else{degree=code==243?1:2;highest(code==243?40:8,lambda);}
    int z=0,w=0;__shared__ int partial[8],changed[8];
    for(int j=threadIdx.x;j<3840;j+=256){z+=coefficient(hist+degree*WEIGHTS,lambda,j);w+=coefficient(hist+degree*WEIGHTS,lambda,j,true);}
    for(int d=16;d;d/=2){z+=__shfl_down_sync(0xffffffffu,z,d);w+=__shfl_down_sync(0xffffffffu,w,d);}
    if(!(threadIdx.x%32)){partial[threadIdx.x/32]=z;changed[threadIdx.x/32]=w;}__syncthreads();
    if(threadIdx.x<32){z=threadIdx.x<8?partial[threadIdx.x]:0;w=threadIdx.x<8?changed[threadIdx.x]:0;
        for(int d=16;d;d/=2){z+=__shfl_down_sync(0xffffffffu,z,d);w+=__shfl_down_sync(0xffffffffu,w,d);}
        if(!threadIdx.x){out[code]=z;mutation[code]=w;}}
}
__device__ unsigned gcd(unsigned a,unsigned b){while(b){unsigned t=a%b;a=b;b=t;}return a;}
__global__ void dimensions(uint64_t* dims,int* dynkin,Result* result){int code=blockIdx.x*blockDim.x+threadIdx.x;if(code>=243)return;int lambda[5];if(!highest(code,lambda))return;
    unsigned numerator[25],denominator[25],r[5],rho[5];int n=0;
    for(int i=0;i<5;++i){r[i]=2*lambda[i]+9-2*i;rho[i]=9-2*i;numerator[n]=r[i];denominator[n++]=rho[i];dynkin[code*5+i]=i==4?2*lambda[i]:lambda[i]-lambda[i+1];}
    for(int i=0;i<5;++i)for(int j=i+1;j<5;++j){numerator[n]=r[i]-r[j];denominator[n++]=rho[i]-rho[j];numerator[n]=r[i]+r[j];denominator[n++]=rho[i]+rho[j];}
    for(int i=0;i<25;++i)for(int j=0;j<25;++j){unsigned g=gcd(numerator[i],denominator[j]);numerator[i]/=g;denominator[j]/=g;}
    uint64_t value=1;for(int i=0;i<25;++i){if(denominator[i]!=1)atomicAdd(&result->bad,1u);if(value>UINT64_MAX/numerator[i])atomicAdd(&result->bad,1u);value*=numerator[i];}dims[code]=value;
}
__global__ void totals(const int* m,const int* mutation,const uint64_t* dims,Result* r){if(threadIdx.x||blockIdx.x)return;
    for(int i=0;i<243;++i){if(m[i]<0)++r->bad;if(m[i]>0){r->copies+=m[i];r->dimension+=uint64_t(m[i])*dims[i];}}
    r->fourform_channels=m[243];r->weyl_channels=m[244];if(mutation[243]==m[243]||mutation[244]==m[244])++r->bad;
}
}
int main(int argc,char** argv){using namespace character28;try{if(argc!=2)throw std::runtime_error("usage: character_inventory OUTPUT.json");
    auto* weights=alloc<int8_t>(QUADS*5);auto* hist=alloc<int>(3*WEIGHTS);auto* m=alloc<int>(245);auto* mutation=alloc<int>(245);auto* dims=alloc<uint64_t>(243);auto* dynkin=alloc<int>(243*5);auto* r=alloc<Result>(1);
    spin_weights<<<(QUADS+255)/256,256>>>(weights);histogram<<<(QUADS+255)/256,256>>>(weights,hist,0);histogram<<<(QUADS*11+255)/256,256>>>(weights,hist,1);histogram<<<(QUADS*66+255)/256,256>>>(weights,hist,2);
    invariance<<<(3*WEIGHTS+255)/256,256>>>(hist,r);
    multiplicities<<<245,256>>>(hist,m,mutation);dimensions<<<1,256>>>(dims,dynkin,r);totals<<<1,1>>>(m,mutation,dims,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
    Result h{};std::vector<int> hm(245),hd(243*5);std::vector<uint64_t> hz(243);ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(hm.data(),m,245*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hd.data(),dynkin,hd.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hz.data(),dims,hz.size()*8,cudaMemcpyDeviceToHost));
    printf("bad=%u irreps=%u dimension=%llu fourform_channels=%d Weyl_channels=%d\n",h.bad,h.copies,(unsigned long long)h.dimension,h.fourform_channels,h.weyl_channels);
    for(int i=0;i<243;++i)if(hm[i])printf("%d%d%d%d%d dimension=%llu multiplicity=%d\n",hd[i*5],hd[i*5+1],hd[i*5+2],hd[i*5+3],hd[i*5+4],(unsigned long long)hz[i],hm[i]);
    if(h.bad||h.weyl_invariance_bad||h.histogram_totals[0]!=35960||h.histogram_totals[1]!=395560||h.histogram_totals[2]!=2373360||h.copies!=8||h.dimension!=35960||h.fourform_channels!=1||h.weyl_channels!=3)throw std::runtime_error("character inventory gate");
    std::ofstream out(std::string(argv[1])+".tmp");out<<"{\"schema\":\"scalar-theta28-character-inventory-v1\",\"passed\":true,\"source_dimension\":35960,\"fourform_channels\":"<<h.fourform_channels<<",\"weyl_channels\":"<<h.weyl_channels<<",\"irreps\":[";
    bool first=true;for(int i=0;i<243;++i)if(hm[i]){if(!first)out<<",";first=false;out<<"{\"dynkin\":[";for(int j=0;j<5;++j){if(j)out<<",";out<<hd[i*5+j];}out<<"],\"dimension\":"<<hz[i]<<",\"multiplicity\":"<<hm[i]<<"}";}out<<"],\"weyl_invariance_residuals\":0,\"histogram_totals\":[35960,395560,2373360],\"scope\":\"Exact finite Lorentz character multiplicities for homogeneous theta-28 ambient curvature blocks, not a completeness theorem for unrestricted parent constructions.\"}\n";out.close();
    std::vector<int> hh(3*WEIGHTS),hc(245);ck(cudaMemcpy(hh.data(),hist,hh.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hc.data(),mutation,hc.size()*4,cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[1])+".bin",std::ios::binary);payload.write("TH28CHAR",8);payload.write((char*)hh.data(),hh.size()*4);payload.write((char*)hm.data(),hm.size()*4);payload.write((char*)hz.data(),hz.size()*8);payload.write((char*)hd.data(),hd.size()*4);payload.write((char*)hc.data(),hc.size()*4);payload.close();
    if(!out||!payload||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("output write");ck(cudaDeviceReset());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
