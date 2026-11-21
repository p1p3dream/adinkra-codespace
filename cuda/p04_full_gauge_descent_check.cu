// Exhaustive coefficient check of the sampled degree-one gauge-preserving basis.
#include <cuda_runtime.h>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <vector>
constexpr int CH=528,PAIRS=66,SPIN=32,V=11,CELLS=V*SPIN*SPIN,TOTAL=CH*PAIRS*CELLS;
struct Action{signed char to,sign;};
static_assert(sizeof(Action)==2);
struct Stats{unsigned long long covered,vector_checks,bad_cells,bad_vectors;int first,max_abs;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* send(const std::vector<T>& v){T* p;ck(cudaMalloc(&p,v.size()*sizeof(T)));
  ck(cudaMemcpy(p,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));return p;}
__device__ int map_value(int ch,int momentum,int out_vector,int in_vector,
                         int spin_in,int spin_out,const Action* gamma,const Action* form,
                         const unsigned char* order){
  int spin=spin_in,sign=1;
  for(int t=3;t>=0;--t){int factor=order[t];Action a;
    if(factor==0)a=form[ch*32+spin];
    else if(factor==1)a=gamma[momentum*32+spin];
    else if(factor==2)a=gamma[out_vector*32+spin];
    else a=gamma[in_vector*32+spin];
    spin=int(a.to);sign*=int(a.sign);
  }
  return spin==spin_out?sign:0;
}
__global__ void verify(const Action* gamma,const Action* form,
                       const unsigned char* basis_counts,const unsigned char* orders,
                       const unsigned char* kernel_counts,const signed char* kernels,
                       int mutation,Stats* stats){
  int ch=blockIdx.y,pair=blockIdx.z,x=blockIdx.x*blockDim.x+threadIdx.x;
  int rem=pair,i=0;while(rem>=V-i){rem-=V-i;++i;}int j=i+rem;
  int a=x/(SPIN*SPIN),spin_in=(x/SPIN)%SPIN,spin_out=x%SPIN;
  int grade=ch<11?0:ch<66?1:2;
  bool valid=!(i==j&&a==i);
  int bad_vectors=0,max_abs=0;
  if(valid){int values[14]={};int metric=(i==0?-1:1)*(j==0?-1:1);
    for(int map=0;map<basis_counts[grade];++map){
      const unsigned char* order=orders+(grade*14+map)*4;
      int z=map_value(ch,i,a,j,spin_in,spin_out,gamma,form,order);
      if(i!=j){z+=map_value(ch,j,a,i,spin_in,spin_out,gamma,form,order);
        if(a==i)z-=metric*map_value(ch,j,j,j,spin_in,spin_out,gamma,form,order);
        else if(a==j)z-=metric*map_value(ch,i,i,i,spin_in,spin_out,gamma,form,order);}
      values[map]=z;
    }
    for(int k=0;k<kernel_counts[grade];++k){int z=0;
      for(int map=0;map<basis_counts[grade];++map){
        int coefficient=int(kernels[(grade*10+k)*14+map]);
        if(mutation&&grade==0&&k==0&&map==0)++coefficient;
        z+=coefficient*values[map];}
      if(z){++bad_vectors;max_abs=max(max_abs,abs(z));}
    }
  }
  __shared__ unsigned long long covered[256],checks[256],bad_cell[256],bad_vector[256];
  __shared__ int first[256],maximum[256];int t=threadIdx.x;
  covered[t]=valid;checks[t]=valid?kernel_counts[grade]:0;
  bad_cell[t]=bad_vectors!=0;bad_vector[t]=bad_vectors;
  first[t]=bad_vectors?((ch*PAIRS+pair)*CELLS+x):TOTAL;
  maximum[t]=max_abs;
  __syncthreads();for(int step=128;step;step>>=1){if(t<step){
    covered[t]+=covered[t+step];checks[t]+=checks[t+step];
    bad_cell[t]+=bad_cell[t+step];bad_vector[t]+=bad_vector[t+step];
    first[t]=min(first[t],first[t+step]);maximum[t]=max(maximum[t],maximum[t+step]);}
    __syncthreads();}
  if(t==0){Stats* st=stats+grade;
    atomicAdd(&st->covered,covered[0]);atomicAdd(&st->vector_checks,checks[0]);
    atomicAdd(&st->bad_cells,bad_cell[0]);atomicAdd(&st->bad_vectors,bad_vector[0]);
    atomicMin(&st->first,first[0]);atomicMax(&st->max_abs,maximum[0]);}
}
int main(int argc,char**argv){try{
  if(argc!=3)throw std::runtime_error("usage: p04_full_gauge_descent_check ADAPTER_BINARY DESCENT_KERNELS_BINARY");
  std::ifstream adapter(argv[1],std::ios::binary),basis(argv[2],std::ios::binary);
  char magic[8];adapter.read(magic,8);if(!adapter||std::memcmp(magic,"P04ADP1\0",8))throw std::runtime_error("bad adapter magic");
  std::vector<Action> hg(V*SPIN),hf(CH*SPIN);
  std::vector<signed char> hsign(CH);std::vector<unsigned char> hc(3),ho(3*14*4);
  std::vector<int> hcoef(3*14);
  adapter.read((char*)hg.data(),hg.size()*sizeof(Action));
  adapter.read((char*)hf.data(),hf.size()*sizeof(Action));
  adapter.read((char*)hsign.data(),hsign.size());
  adapter.read((char*)hc.data(),hc.size());adapter.read((char*)ho.data(),ho.size());
  adapter.read((char*)hcoef.data(),hcoef.size()*4);
  if(!adapter||adapter.peek()!=EOF||hc[0]!=10||hc[1]!=13||hc[2]!=14)throw std::runtime_error("bad adapter layout");
  basis.read(magic,8);if(!basis||std::memcmp(magic,"P04DSC1\0",8))throw std::runtime_error("bad descent magic");
  std::vector<unsigned char> hkcounts(3);std::vector<signed char> hk(3*10*14);
  basis.read((char*)hkcounts.data(),hkcounts.size());basis.read((char*)hk.data(),hk.size());
  if(!basis||basis.peek()!=EOF||hkcounts[0]!=7||hkcounts[1]!=9||hkcounts[2]!=10)
    throw std::runtime_error("bad descent layout");
  Action* gamma=send(hg);Action* form=send(hf);unsigned char* counts=send(hc);
  unsigned char* orders=send(ho);unsigned char* kernel_counts=send(hkcounts);
  signed char* kernels=send(hk);Stats* stats;ck(cudaMalloc(&stats,3*sizeof(Stats)));
  const unsigned long long expected=386580480ull;
  printf("{\"schema\":\"offshell11-p04-full-gauge-descent-v1\",\"constraint_cells\":%llu,\"modes\":[",expected);
  for(int mode=0;mode<2;++mode){std::vector<Stats> init(3);
    for(auto& s:init)s.first=TOTAL;
    ck(cudaMemcpy(stats,init.data(),3*sizeof(Stats),cudaMemcpyHostToDevice));
    verify<<<dim3((CELLS+255)/256,CH,PAIRS),256>>>(gamma,form,counts,orders,kernel_counts,kernels,mode,stats);
    ck(cudaGetLastError());std::vector<Stats> out(3);
    ck(cudaMemcpy(out.data(),stats,3*sizeof(Stats),cudaMemcpyDeviceToHost));
    if(mode)printf(",");printf("{\"name\":\"%s\",\"grades\":[",mode?"mutated_first_kernel":"baseline");
    unsigned long long total_covered=0,total_bad=0;
    for(int g=0;g<3;++g){auto s=out[g];if(g)printf(",");
      printf("{\"covered\":%llu,\"vector_checks\":%llu,\"bad_cells\":%llu,\"bad_vectors\":%llu,\"first\":%d,\"max_abs\":%d}",
        s.covered,s.vector_checks,s.bad_cells,s.bad_vectors,s.first==TOTAL?-1:s.first,s.max_abs);
      total_covered+=s.covered;total_bad+=s.bad_cells;}
    printf("],\"covered\":%llu,\"bad_cells\":%llu}",total_covered,total_bad);
    if(total_covered!=expected||(mode==0&&total_bad)||(mode==1&&!total_bad))return 2;
  }
  printf("],\"passed\":true}\n");return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
