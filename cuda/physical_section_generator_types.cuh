#pragma once
// Exact minimum-degree section weights and explicit polynomial map witnesses.
#include "scalar_theta29_operator_library.cuh"
namespace sections {
using theta29::Step;
constexpr int DEGREES=33, F_CELLS=55*55*32, W_CELLS=3025*3025;
struct Stats {
    unsigned bad,weight_rows,degree_mutations;
    unsigned long long f_entries,f_nonzero,w_entries,w_nonzero;
    unsigned max_f,max_w;
};
struct Weight { int degree,sector,dominant,dynkin[5];unsigned long long dimension; };
__device__ unsigned long long gcd(unsigned long long a,unsigned long long b){while(b){auto t=a%b;a=b;b=t;}return a;}
__device__ unsigned long long dimension(const int* weight,int rank,Stats* r){
    unsigned long long numerators[25],denominators[25];int count=0,rho[5],shifted[5];
    for(int i=0;i<rank;++i){rho[i]=2*(rank-i)-1;shifted[i]=rho[i]+weight[i];numerators[count]=shifted[i];denominators[count++]=rho[i];}
    for(int i=0;i<rank;++i)for(int j=i+1;j<rank;++j){
        numerators[count]=shifted[i]-shifted[j];denominators[count++]=rho[i]-rho[j];
        numerators[count]=shifted[i]+shifted[j];denominators[count++]=rho[i]+rho[j];
    }
    for(int j=0;j<count;++j)for(int i=0;i<count&&denominators[j]>1;++i){auto g=gcd(numerators[i],denominators[j]);numerators[i]/=g;denominators[j]/=g;}
    unsigned long long product=1;
    for(int i=0;i<count;++i){if(denominators[i]!=1||!numerators[i]||product>0x7fffffffffffffffULL/numerators[i]){atomicAdd(&r->bad,1u);return 0;}product*=numerators[i];}
    return product;
}
__device__ void pair(int index,int& a,int& b){a=0;while(index>=10-a){index-=10-a;++a;}b=a+1+index;}
__device__ int pair_index(int a,int b){return a*(21-a)/2+b-a-1;}
__device__ int eta(int a){return a==0?-1:1;}
__device__ int momentum(int a){return a<2;}
}
