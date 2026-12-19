#pragma once
// Exact q-spectrum obstruction inside the complete primitive scalar kernel.
#include "scalar_constraint_weight_basis.cuh"
#include <fstream>
#include <vector>
#include <iostream>
namespace qsupport {
using namespace scalar_constraint_probe;
struct PBW {unsigned bad,clifford_bad,matrix_bad,max_block,blocks,rank,nonzero,controls;unsigned long long cells,contributions,max_entry;};
struct Kernel {unsigned bad,reconstruction_bad,residuals,rank,free_columns,nonzero_controls;unsigned long long max_vector,max_denominator,checks;};
struct Result{unsigned bad,anticommutator_bad,kernel_homogeneity_bad,annihilator_bad,polynomial_controls,kernel_dimensions[17],kernel_support[17];unsigned long long checks;};
__device__ int charge(unsigned state){int q=0;for(int a=0;a<16;++a)if((state>>a)&1)q-=(__popc(unsigned(a))&1)?-1:1;return q;}
__global__ void rows(const unsigned*states,const int*pivots,int*q,long long*P,Result*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=65536)return;int value=charge(states[i]);q[i]=value;if(value< -8||value>8){atomicAdd(&z->bad,1u);return;}long long p=value;for(int m=1;m<8;++m)p*=value*value-m*m;P[i]=p;if(p)atomicAdd(&z->polynomial_controls,1u);if(pivots[i]<0)atomicAdd(z->kernel_dimensions+value+8,1u);}
__global__ void verify(const long long*A,const long long*N,const int*q,const long long*P,const unsigned*start,const unsigned*size,const unsigned*offset,Result*z){unsigned row=blockIdx.x,first=start[row],n=size[row];for(unsigned col=threadIdx.x;col<n;col+=blockDim.x){unsigned j=first+col,at=offset[row]+col;if((q[row]+q[j])*A[at])atomicAdd(&z->anticommutator_bad,1u);if((q[row]-q[j])*N[at])atomicAdd(&z->kernel_homogeneity_bad,1u);if(N[at])atomicAdd(z->kernel_support+q[row]+8,1u);if((__int128)P[row]*N[at])atomicAdd(&z->annihilator_bad,1u);atomicAdd(&z->checks,1ull);}}
template<class T>T*read(std::ifstream&f,unsigned n){std::vector<T>x(n);f.read((char*)x.data(),size_t(n)*sizeof(T));if(!f)throw std::runtime_error("read");T*p=allocate<T>(n);check(cudaMemcpy(p,x.data(),size_t(n)*sizeof(T),cudaMemcpyHostToDevice),"upload");return p;}
}
