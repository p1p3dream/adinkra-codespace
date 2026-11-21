// Global polynomial chiral coordinates. No momentum sampling or inverse p.
// Variables t_ab=(i/2)p_ab match the older Rust derivative convention.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace chiral_poly {
constexpr int MON=81,CELLS=256,N=MON*CELLS;
struct Stats {unsigned bad,maximum;unsigned long long checks;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* alloc(size_t n){T*p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ int power3(int a){return a==0?1:a==1?3:a==2?9:27;}
__device__ int create(int b,int r,int c){if((c&(1<<b))||r!=(c|(1<<b)))return 0;return (__popc(unsigned(c&((1<<b)-1)))&1)?-1:1;}
__device__ int destroy(int b,int r,int c){if(!(c&(1<<b))||r!=(c^(1<<b)))return 0;return (__popc(unsigned(c&((1<<b)-1)))&1)?-1:1;}
__device__ int smatrix(int a,int r,int c){int j=a%2+2;int k=c|(1<<j);return create(a/2,r,k)*create(j,k,c);}
__device__ bool fits(int a,int m){for(int i=0;i<4;++i){if(a%3>m%3)return false;a/=3;m/=3;}return true;}
__device__ long long h(const long long* a,int kind,int m,int r,int c){return a[kind*N+m*CELLS+r*16+c];}
__device__ int d(int op,int m,int r,int c){
    if(!m)return destroy(op,r,c);
    int v=0;for(int a=0;a<4;++a)if(m==power3(a)){
        if(op<2&&a/2==op)v+=create(a%2+2,r,c);
        if(op>=2&&a%2==op-2)v+=create(a/2,r,c);
    }return v;
}
__global__ void construct(long long* a){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=2*N)return;
    int kind=x/N,m=(x%N)/CELLS,r=(x%CELLS)/16,c=x%16;
    long long z=(!m&&r==c)?2:0;
    for(int u=0;u<4;++u){if(m==power3(u))z+=(kind?-2:2)*smatrix(u,r,c);
        for(int v=0;v<4;++v)if(m==power3(u)+power3(v))for(int k=0;k<16;++k)z+=smatrix(u,r,k)*smatrix(v,k,c);}
    a[x]=z;
}
__global__ void verify(const long long* a,Stats* stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=6*N)return;
    int kind=x/N,m=(x%N)/CELLS,r=(x%CELLS)/16,c=x%16;long long z=0;
    if(kind<2){
        for(int u=0;u<MON;++u)if(fits(u,m))for(int k=0;k<16;++k)
            z+=h(a,kind,u,r,k)*h(a,1-kind,m-u,k,c);
        z-=(!m&&r==c)?4:0;
    }else{
        int ch=(kind-2)/2,op=ch?(kind-2)%2:2+(kind-2)%2;
        for(int k=0;k<16;++k){z+=destroy(op,r,k)*h(a,ch,m,k,c)-h(a,ch,m,r,k)*destroy(op,k,c);
            for(int v=0;v<4;++v)if((m/power3(v))%3)
                z+=d(op,power3(v),r,k)*h(a,ch,m-power3(v),k,c);}
    }
    if(z)atomicAdd(&stats->bad,1u);atomicAdd(&stats->checks,1ull);
    if(x<2*N){long long v=a[x];atomicMax(&stats->maximum,unsigned(v<0?-v:v));if(v>266||v< -266)atomicAdd(&stats->bad,1u);}
}
__global__ void fixed_columns(const long long* a,Stats* stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=2*MON*16*4)return;
    int col=x%4,r=(x/4)%16,m=(x/64)%MON,ch=x/(64*MON);
    int pure=ch?col*4:col,seed=pure|(ch?3:12),op0=ch?0:2,op1=op0+1;long long z=0;
    for(int u=0;u<MON;++u)if(fits(u,m))for(int k=0;k<16;++k)z+=2*d(op1,u,r,k)*d(op0,m-u,k,seed);
    z-=h(a,ch,m,r,pure);
    if(z)atomicAdd(&stats->bad,1u);atomicAdd(&stats->checks,1ull);
}
__global__ void mutate(long long* a){++a[0];}
}
int main(int argc,char**argv){using namespace chiral_poly;try{
    if(argc!=2)throw std::runtime_error("usage: chiral_polynomial_coordinates OUTPUT");
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));auto*a=alloc<long long>(2*N);auto*s=alloc<Stats>(1);auto*bad=alloc<Stats>(1);
    construct<<<(2*N+255)/256,256>>>(a);verify<<<(6*N+255)/256,256>>>(a,s);fixed_columns<<<(2*MON*64+255)/256,256>>>(a,s);ck(cudaGetLastError());
    Stats value{};ck(cudaMemcpy(&value,s,sizeof(value),cudaMemcpyDeviceToHost));
    std::vector<long long> coefficients(2*N);ck(cudaMemcpy(coefficients.data(),a,coefficients.size()*8,cudaMemcpyDeviceToHost));
    mutate<<<1,1>>>(a);verify<<<(6*N+255)/256,256>>>(a,bad);fixed_columns<<<(2*MON*64+255)/256,256>>>(a,bad);ck(cudaGetLastError());
    Stats negative{};ck(cudaMemcpy(&negative,bad,sizeof(negative),cudaMemcpyDeviceToHost));bool passed=!value.bad&&value.checks==134784&&negative.bad>0;
    std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);bin.write("CHRPOLY1",8);bin.write((char*)&value,sizeof(value));bin.write((char*)&negative,sizeof(negative));bin.write((char*)coefficients.data(),coefficients.size()*8);bin.close();
    std::ofstream out(argv[1]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"coefficient_checks\":"<<value.checks<<",\"bad\":"<<value.bad<<",\"maximum_coefficient\":"<<value.maximum<<",\"mutation_residuals\":"<<negative.bad<<",\"polynomial_variables\":4,\"exponent_box\":3,\"all_coefficient_arithmetic_on_gpu\":true,\"prototype_only\":true,\"full_old_minimal_equation_join\":false}\n";out.close();
    if(!out||!bin)throw std::runtime_error("write");printf("passed=%d checks=%llu bad=%u controls=%u max=%u\n",passed,value.checks,value.bad,negative.bad,value.maximum);ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
