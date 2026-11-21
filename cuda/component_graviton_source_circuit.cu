// Verify the three-step source circuit in a free exterior algebra on v and w.
#include <cuda_runtime.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
namespace graviton_circuit {
struct Stats {unsigned bad,nonzero,controls;unsigned long long checks;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
__device__ void pair(int n,int&a,int&b){a=0;while(n>=10-a){n-=10-a;++a;}b=a+1+n;}
__device__ void sym(int n,int&a,int&b){a=0;while(n>=11-a){n-=11-a;++a;}b=a+n;}
__device__ int eta(int a){return a==0?-1:1;}
__device__ int hc(int a,int b,int u,int v){return (a==u&&b==v)||(a==v&&b==u);}
__device__ int wc(int a,int b,int k,int l){return (a==k&&b==l)-(a==l&&b==k);}
__device__ int d2(int r,int c,int var){if(c<11){if(var<11)return 0;int k,l;pair(var-11,k,l);return eta(r)*wc(r,c,k,l);}if(var>=11)return 0;int a,b;pair(c-11,a,b);return (var==a&&r==b)-(var==b&&r==a);}
__device__ int twice_d3(int row,int u,int v,int var){if(row<11)return var<11?hc(row,var,u,v):0;if(var<11)return 0;int a,b,k,l;pair(row-11,a,b);pair(var-11,k,l);int z=0;for(int c=0;c<11;++c)z+=eta(a)*wc(a,c,k,l)*hc(c,b,u,v)-eta(b)*wc(b,c,k,l)*hc(c,a,u,v);return z;}
__global__ void check(Stats*s,int*payload){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=66*55*55)return;int col=id/(55*55),ij=(id/55)%55,kl=id%55,u,v,i,j,k,l;sym(col,u,v);pair(ij,i,j);pair(kl,k,l);int vars[3]={i,j,11+kl},actual=0;for(int a=0;a<3;++a)for(int b=0;b<3;++b)if(a!=b){int c=3-a-b;if(vars[a]>=11)continue;int inversions=(a>b)+(a>c)+(b>c),sign=inversions&1?-1:1;for(int mid=0;mid<66;++mid)actual+=sign*d2(vars[a],mid,vars[b])*twice_d3(mid,u,v,vars[c]);}int tensor=0;for(int c=0;c<11;++c)tensor+=eta(i)*wc(i,c,k,l)*hc(c,j,u,v)-eta(j)*wc(j,c,k,l)*hc(c,i,u,v);if(actual!=-3*tensor)atomicAdd(&s->bad,1u);if(actual)atomicAdd(&s->nonzero,1u);if(actual!=-2*tensor)atomicAdd(&s->controls,1u);payload[id]=actual;if(!threadIdx.x)atomicAdd(&s->checks,(unsigned long long)min(unsigned(blockDim.x),66*55*55-blockIdx.x*blockDim.x));}
}
int main(int argc,char**argv){using namespace graviton_circuit;try{if(argc!=2)throw std::runtime_error("OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));Stats*s;int*p;ck(cudaMalloc(&s,sizeof(Stats)));ck(cudaMemset(s,0,sizeof(Stats)));ck(cudaMalloc(&p,66*55*55*4));check<<<(66*55*55+255)/256,256>>>(s,p);ck(cudaGetLastError());Stats h{};ck(cudaMemcpy(&h,s,sizeof h,cudaMemcpyDeviceToHost));bool ok=!h.bad&&h.checks==66*55*55&&h.nonzero&&h.controls==h.nonzero;std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);bin.write("GRSCIRC1",8);bin.write((char*)&h,sizeof h);int*host=new int[66*55*55];ck(cudaMemcpy(host,p,66*55*55*4,cudaMemcpyDeviceToHost));bin.write((char*)host,66*55*55*4);delete[]host;bin.close();std::ofstream out(argv[1]);out<<"{\"passed\":"<<(ok?"true":"false")<<",\"scope\":\"Free exterior coefficient check of12Phi(h)=-3T(h) after exact descent-tensor identification\",\"bad\":"<<h.bad<<",\"checks\":"<<h.checks<<",\"nonzero_coefficients\":"<<h.nonzero<<",\"wrong_factor_controls\":"<<h.controls<<",\"published_source_normalization_join_complete\":false,\"source_cubic_interaction_verified\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");std::cout<<"passed="<<ok<<" coefficients="<<h.checks<<"\n";return ok?0:1;}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
