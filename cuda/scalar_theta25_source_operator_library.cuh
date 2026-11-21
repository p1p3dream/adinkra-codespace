// Exact Clifford source operations on the seven-spinor scalar-source level.
#pragma once
#include "scalar_theta29_operator_library.cuh"
namespace source25 {
using theta29::Step;
constexpr int SOURCE=3365856,CELLS=55*SOURCE;
struct Result {unsigned bad;};
__device__ int index7(int* v,int& sign){sign=1;for(int i=0;i<7;++i)for(int j=i+1;j<7;++j){if(v[i]==v[j]){sign=0;return 0;}if(v[i]>v[j]){int t=v[i];v[i]=v[j];v[j]=t;sign=-sign;}}int value=0,start=0;for(int i=0;i<7;++i){for(int j=start;j<v[i];++j)value+=theta29::choose(31-j,6-i);start=v[i]+1;}return value;}
__device__ Step action(int e,int input,int part,const Step* g,const int* sept,const int* keys,Result* r){int i=part/7,j=part%7,v[7];for(int k=0;k<7;++k)v[k]=sept[input*7+k];auto a=g[v[j]],b=g[32+v[j]];if(a.to!=b.to){atomicAdd(&r->bad,1u);return {};}int coefficient=a.sign+b.sign;if(!coefficient)return {};v[j]=a.to;for(int k=0;k<7;++k)if(k!=j&&v[k]==v[j])return {};auto c=g[e*32+v[i]];coefficient*=c.sign*(e==0?-1:1);v[i]=c.to;int sign,index=index7(v,sign);if(!sign)return {};if((keys[index]^keys[input])!=(g[e*32].to^g[0].to))atomicAdd(&r->bad,1u);return {index,coefficient*sign};}

}
