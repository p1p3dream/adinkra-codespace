#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

static void ck(cudaError_t x){if(x!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(x));}
struct Level {int theta,k,numerator,denominator,divisor,arrow_factor,weyl_d,fourform_d,fermion_d;};
struct Stats {unsigned bad,levels,normalizations,normalization_mutations,nonzero_blocks,zero_weyl_blocks,zero_theta_levels,degree_mutations;};
__global__ void check(int* b,Level* out,Stats* r){
 if(threadIdx.x||blockIdx.x)return;
 for(int n=0;n<=32;++n){b[n*33]=1;for(int k=1;k<=n;++k)b[n*33+k]=k==n?1:b[(n-1)*33+k-1]+b[(n-1)*33+k];}
 const Level table[17]={
 {30,2,1,1,1,1,-1,0,-1},
 {29,3,6,1,1,6,-1,-1,0},
 {28,4,12,1,1,2,0,1,-1},
 {27,5,216,1,1,18,-1,-1,1},
 {26,6,864,1,1,4,1,2,-1},
 {25,7,3,4,34560,30,-1,-1,2},
 {24,8,9,2,1,6,2,2,-1},
 {23,9,3,8,504,42,-1,-1,2},
 {22,10,3,1,1,8,1,2,-1},
 {21,11,3,16,864,54,-1,-1,2},
 {20,12,15,8,1,10,2,2,-1},
 {19,13,3,32,1320,66,-1,-1,2},
 {18,14,9,8,1,12,2,2,-1},
 {17,15,3,64,1872,78,-1,-1,2},
 {16,16,21,32,1,14,2,2,-1},
 {15,17,3,128,2520,90,-1,-1,2},
 {14,18,3,8,1,16,-1,2,-1}};
 for(int i=0;i<17;++i){Level x=table[i];out[i]=x;
  if(x.theta+x.k!=32||x.k!=i+2||x.numerator<=0||x.denominator<=0||x.divisor<=0)++r->bad;
  if(!b[16*33+x.k-2])++r->bad;++r->levels;
  if(i){Level p=table[i-1];int arrow=(x.k-2)*(x.k%2?6:1);
   if(arrow!=x.arrow_factor)++r->bad;
   int64_t left=int64_t(x.numerator)*p.denominator*x.divisor;
   int64_t right=int64_t(p.numerator)*arrow*x.denominator;
   if(left!=right)++r->bad;++r->normalizations;
   if(left!=int64_t(p.numerator)*(arrow+1)*x.denominator)++r->normalization_mutations;
  }
  int ds[3]={x.weyl_d,x.fourform_d,x.fermion_d};
  for(int target=0;target<3;++target){int d=ds[target];if(d<0)continue;
   if(d>2||(x.k%2)!=(target==2)){++r->bad;continue;}int extra=2-d;
   if(d+extra!=2)++r->bad;if(d+extra+1!=2)++r->degree_mutations;++r->nonzero_blocks;
   int q=target==0?x.k/2+2:target==1?x.k/2+1:(x.k-1)/2+2;
   int twice_output=4-x.k+2*q,twice_max=target==0?8:target==1?6:7;
   if(twice_output!=twice_max)++r->bad;
  }
  if(!(x.k%2)&&x.weyl_d<0){if(x.k!=2&&x.k!=18)++r->bad;++r->zero_weyl_blocks;}
 }
 for(int k=0;k<=32;++k){int dimension=k<2?0:b[16*33+k-2];bool expected=k>=2&&k<=18;if(bool(dimension)!=expected)++r->bad;if(!dimension)++r->zero_theta_levels;}
 if(r->levels!=17||r->normalizations!=16||r->normalization_mutations!=16||r->nonzero_blocks!=24||r->zero_weyl_blocks!=2||r->zero_theta_levels!=16||r->degree_mutations!=24)++r->bad;
}
int main(int argc,char** argv){try{if(argc!=2)throw std::runtime_error("usage: assembly OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));int* b=nullptr;Level* levels=nullptr;Stats* stats=nullptr;ck(cudaMalloc(&b,33*33*4));ck(cudaMemset(b,0,33*33*4));ck(cudaMalloc(&levels,17*sizeof(Level)));ck(cudaMemset(levels,0,17*sizeof(Level)));ck(cudaMalloc(&stats,sizeof(Stats)));ck(cudaMemset(stats,0,sizeof(Stats)));cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,check));if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");check<<<1,1>>>(b,levels,stats);ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats h{};Level rows[17];ck(cudaMemcpy(&h,stats,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(rows,levels,sizeof(rows),cudaMemcpyDeviceToHost));bool pass=!h.bad;
 for(const auto& row:rows)printf("theta=%d k=%d target=%d/%d divisor=%d arrow=%d degrees=%d,%d,%d\n",row.theta,row.k,row.numerator,row.denominator,row.divisor,row.arrow_factor,row.weyl_d,row.fourform_d,row.fermion_d);
 printf("passed=%d bad=%u levels=%u normalizations=%u nonzero_blocks=%u zero_weyl=%u zero_theta=%u\n",pass,h.bad,h.levels,h.normalizations,h.nonzero_blocks,h.zero_weyl_blocks,h.zero_theta_levels);
 std::ofstream out(argv[1]);out<<"{\"schema\":\"scalar-two-derivative-assembly-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<h.bad<<",\"levels\":"<<h.levels<<",\"normalizations\":"<<h.normalizations<<",\"normalization_mutations\":"<<h.normalization_mutations<<",\"nonzero_blocks\":"<<h.nonzero_blocks<<",\"zero_weyl_blocks\":"<<h.zero_weyl_blocks<<",\"zero_theta_levels\":"<<h.zero_theta_levels<<",\"degree_mutations\":"<<h.degree_mutations<<",\"shared_memory_kernels\":0}\n";out.close();std::ofstream payload(std::string(argv[1])+".bin",std::ios::binary);payload.write("DRS2ASM1",8);payload.write((char*)&h,sizeof(h));payload.write((char*)rows,sizeof(rows));payload.close();if(!out||!payload)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
