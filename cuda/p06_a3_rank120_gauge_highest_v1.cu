// Exact rank-120 image of the two saved three-form gauge-highest source states.
#include "primitive_scalar_pbw_rectangular_v1.cuh"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>

namespace p06a3 {
using namespace scalar_constraint_probe;
struct Stats {
  unsigned bad, first_nonzero;
  unsigned long long matrix_checks, image_checks, nonzero_h, nonzero_y;
  unsigned long long max_h, max_y;
};
template<class T> T* read(std::ifstream& file, size_t n) {
  std::vector<T> host(n);
  file.read(reinterpret_cast<char*>(host.data()), n * sizeof(T));
  if (!file) throw std::runtime_error("input read");
  auto* device = allocate<T>(n);
  check(cudaMemcpy(device, host.data(), n * sizeof(T), cudaMemcpyHostToDevice), "upload");
  return device;
}
__global__ void keys(const unsigned* states, uint64_t* out, unsigned* inverse, Stats* z) {
  unsigned i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= 65536) return;
  unsigned state = states[i]; int w[5]{};
  for (int a=0; a<16; ++a) if (state & (1u<<a))
    for (int b=0; b<5; ++b) w[b] += spin_weight(a,b);
  out[i] = weight_key(__popc(state), w);
  inverse[state] = i;
}
__global__ void targets(const unsigned* states, const uint64_t* keys, unsigned* start,
                        unsigned* size, int transverse, Stats* z) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=65536) return;
  if (i && keys[i]<keys[i-1]) atomicAdd(&z->bad,1u);
  unsigned state=states[i]; int degree=__popc(state);
  if (degree+2>16) { start[i]=0; size[i]=0; return; }
  int w[5]{};
  for (int a=0; a<16; ++a) if (state&(1u<<a))
    for (int b=0; b<5; ++b) w[b]+=spin_weight(a,b);
  w[0]+=2; w[1]+=2;if(transverse)w[2]+=2;
  uint64_t target=weight_key(degree+2,w);
  unsigned l=lower_bound_u64(keys,65536,target),r=upper_bound_u64(keys,65536,target);
  start[i]=l;size[i]=r-l;
}
__global__ void theta_map(unsigned* masks,long long* values,unsigned n) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
  int sign=1;
  for(int a=0;a<32;++a)if(masks[i]&(1u<<a))sign*=pbw16::metric(a<16?a:31-a);
  masks[i]=__brev(masks[i]);values[i]*=sign;
}
__global__ void normalize_omega(long long* A,unsigned n,Stats*z) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
  if(A[i]%256)atomicAdd(&z->bad,1u);
  A[i]/=256;
  if(llabs(A[i])>3960)atomicAdd(&z->bad,1u);
}
__global__ void compare(const long long* H,const long long* B,unsigned n,Stats*z) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
  if(H[i]!=B[i])atomicAdd(&z->bad,1u);
  if(H[i])atomicAdd(&z->nonzero_h,1ull);
  atomicMax(&z->max_h,(unsigned long long)llabs(H[i]));
  atomicAdd(&z->matrix_checks,1ull);
}
__device__ int charge(unsigned state) {
  int q=0;
  for(int a=0;a<16;++a)if(state&(1u<<a))q-=(__popc(unsigned(a))&1)?-1:1;
  return q;
}
__global__ void image(const long long* H,const long long* A,const unsigned* states,
                      const unsigned* target,const unsigned* size,const unsigned* offset,
                      const unsigned* ao,long long* Y,Stats*z) {
  unsigned row=blockIdx.x,n=size[row],first=target[row];
  for(unsigned j=threadIdx.x;j<n;j+=blockDim.x){
    unsigned col=first+j;long long value=0;
    if(abs(charge(states[col]))==6){
      for(unsigned k=0;k<n;++k){
        unsigned mid=first+k;
        value+=H[offset[row]+k]*(A[ao[mid]+j]+(mid==col?660:0));
      }
    }
    unsigned cell=offset[row]+j;Y[cell]=value;
    if(value){atomicAdd(&z->nonzero_y,1ull);atomicMin(&z->first_nonzero,cell);}
    atomicMax(&z->max_y,(unsigned long long)llabs(value));
    atomicAdd(&z->image_checks,1ull);
  }
}
std::string decimal(__int128 value){
  if(!value)return "0";bool neg=value<0;if(neg)value=-value;
  std::string s;while(value){s.push_back(char('0'+value%10));value/=10;}
  if(neg)s.push_back('-');std::reverse(s.begin(),s.end());return s;
}
}

int main(int argc,char**argv){
  using namespace scalar_constraint_probe;using namespace p06a3;
  try{
    if(argc!=5)throw std::runtime_error("usage PBW TWO_COPY_SOURCE gauge|transverse OUTPUT");
    const std::string mode=argv[3];
    if(mode!="gauge"&&mode!="transverse")throw std::runtime_error("mode");
    check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"sync");
    std::ifstream pf(argv[1],std::ios::binary);char magic[8];pbw16::Stats prior{};
    pf.read(magic,8);pf.read((char*)&prior,sizeof prior);
    if(!pf||std::string(magic,8)!="OMEGAPB1"||prior.bad||prior.clifford_bad||prior.matrix_bad||prior.cells!=3140062)
      throw std::runtime_error("PBW prerequisite");
    auto*states=read<unsigned>(pf,65536);
    auto*old_start=read<unsigned>(pf,65536);
    auto*old_size=read<unsigned>(pf,65536);
    auto*ao=read<unsigned>(pf,65536);
    pf.seekg(65536*4,std::ios::cur);
    auto*A=read<long long>(pf,prior.cells);
    auto*z=allocate<Stats>(1);check(cudaMemset(z,0,sizeof(Stats)),"stats zero");
    normalize_omega<<<(prior.cells+255)/256,256>>>(A,prior.cells,z);
    auto*key=allocate<uint64_t>(65536);auto*inverse=allocate<unsigned>(65536);
    keys<<<256,256>>>(states,key,inverse,z);
    auto*target=allocate<unsigned>(65536);auto*size=allocate<unsigned>(65536);
    auto*offset=allocate<unsigned>(65536);
    targets<<<256,256>>>(states,key,target,size,mode=="transverse",z);
    Stats input_preflight{};
    check(cudaMemcpy(&input_preflight,z,sizeof input_preflight,cudaMemcpyDeviceToHost),"input preflight");
    if(input_preflight.bad)throw std::runtime_error("PBW normalization or target order");
    size_t temp_bytes=0;
    check(cub::DeviceScan::ExclusiveSum(nullptr,temp_bytes,size,offset,65536),"scan query");
    void*temp;check(cudaMalloc(&temp,temp_bytes),"scan temp");
    check(cub::DeviceScan::ExclusiveSum(temp,temp_bytes,size,offset,65536),"scan");
    unsigned last_offset,last_size;
    check(cudaMemcpy(&last_offset,offset+65535,4,cudaMemcpyDeviceToHost),"last offset");
    check(cudaMemcpy(&last_size,size+65535,4,cudaMemcpyDeviceToHost),"last size");
    unsigned cells=last_offset+last_size;
    if(!cells||cells>10000000)throw std::runtime_error("matrix size guard");
    std::vector<unsigned> host_size(65536);
    check(cudaMemcpy(host_size.data(),size,65536*4,cudaMemcpyDeviceToHost),"size host");
    unsigned max_block=*std::max_element(host_size.begin(),host_size.end());
    auto*H=allocate<long long>(cells);auto*B=allocate<long long>(cells);
    auto*Y=allocate<long long>(cells);
    std::ifstream gf(argv[2],std::ios::binary);
    gf.read(magic,8);unsigned copies;gf.read((char*)&copies,4);
    if(!gf||std::string(magic,8)!="P06A3GH1"||copies!=2)throw std::runtime_error("gauge payload");
    std::vector<std::vector<long long>> images;
    std::vector<Stats> reports;
    for(int copy=0;copy<2;++copy){
      unsigned n;gf.read((char*)&n,4);
      if(!gf||n<1000||n>500000)throw std::runtime_error("gauge source count");
      std::vector<unsigned> hm(n);std::vector<long long> hx(n);
      for(unsigned i=0;i<n;++i){gf.read((char*)&hm[i],4);gf.read((char*)&hx[i],8);}
      if(!gf)throw std::runtime_error("gauge source read");
      for(unsigned i=0;i<n;++i){
        if(__builtin_popcount(hm[i])!=16||!hx[i]||(i&&hm[i]<=hm[i-1]))throw std::runtime_error("gauge source format");
      }
      auto*m=allocate<unsigned>(n);auto*x=allocate<long long>(n);
      check(cudaMemcpy(m,hm.data(),n*4ull,cudaMemcpyHostToDevice),"masks upload");
      check(cudaMemcpy(x,hx.data(),n*8ull,cudaMemcpyHostToDevice),"values upload");
      check(cudaMemset(H,0,cells*8ull),"H zero");check(cudaMemset(B,0,cells*8ull),"B zero");
      check(cudaMemset(z,0,sizeof(Stats)),"stage zero");
      auto*t=allocate<pbw16::Term>(n);auto*guard=allocate<pbw16::Stats>(1);
      check(cudaMemset(guard,0,sizeof(pbw16::Stats)),"assembly guard");
      theta_map<<<(n+255)/256,256>>>(m,x,n);
      pbw16::terms<<<(n+255)/256,256>>>(m,x,n,t,guard);
      pbw16::assemble<<<8192,256>>>(m,x,t,n,inverse,target,size,offset,H,B,guard);
      compare<<<(cells+255)/256,256>>>(H,B,cells,z);
      Stats pre{};pbw16::Stats assembled{};
      check(cudaMemcpy(&pre,z,sizeof pre,cudaMemcpyDeviceToHost),"preflight stats");
      check(cudaMemcpy(&assembled,guard,sizeof assembled,cudaMemcpyDeviceToHost),"assembly stats");
      if(pre.bad||assembled.bad||!pre.nonzero_h||pre.matrix_checks!=cells)
        throw std::runtime_error("assembly failed");
      unsigned __int128 bound=(unsigned __int128)pre.max_h*4620u*max_block;
      if(bound>=(unsigned __int128)(1ull<<63))throw std::runtime_error("i64 product bound");
      check(cudaMemset(&z->first_nonzero,255,4),"first witness init");
      image<<<65536,128>>>(H,A,states,target,size,offset,ao,Y,z);
      check(cudaGetLastError(),"kernels");check(cudaDeviceSynchronize(),"image sync");
      Stats result{};check(cudaMemcpy(&result,z,sizeof result,cudaMemcpyDeviceToHost),"result stats");
      if(result.bad||result.image_checks!=cells)throw std::runtime_error("image failed");
      reports.push_back(result);
      images.emplace_back(cells);
      check(cudaMemcpy(images.back().data(),Y,cells*8ull,cudaMemcpyDeviceToHost),"image receipt");
      cudaFree(m);cudaFree(x);cudaFree(t);cudaFree(guard);
    }
    long long first0=0,first1=0,other0=0,other1=0;
    unsigned first=~0u,other=~0u,rank=0;
    for(unsigned i=0;i<cells;++i){
      long long a=images[0][i],b=images[1][i];
      if(!a&&!b)continue;
      if(first==~0u){first=i;first0=a;first1=b;rank=1;continue;}
      if((__int128)first0*b-(__int128)first1*a){other=i;other0=a;other1=b;rank=2;break;}
    }
    std::ofstream out(argv[4]);
    out<<"{\"schema\":\"p06-a3-rank120-source-highest-v2\",\"passed\":true,\"mode\":\""<<mode<<"\",\"matrix_cells\":"<<cells
       <<",\"max_block\":"<<max_block<<",\"image_rank\":"<<rank<<",\"image_nonzero\":["
       <<reports[0].nonzero_y<<","<<reports[1].nonzero_y<<"],\"image_max_abs\":["
       <<reports[0].max_y<<","<<reports[1].max_y<<"],\"matrix_checks\":["
       <<reports[0].matrix_checks<<","<<reports[1].matrix_checks<<"],\"raw_nonzero\":["
       <<reports[0].nonzero_h<<","<<reports[1].nonzero_h<<"],\"raw_max_abs\":["
       <<reports[0].max_h<<","<<reports[1].max_h<<"],\"first_witness\":["
       <<first<<","<<first0<<","<<first1<<"],\"second_witness\":["
       <<other<<","<<other0<<","<<other1<<"],\"exact_minor\":\""
       <<decimal(rank==2?(__int128)first0*other1-(__int128)first1*other0:0)
       <<"\",\"scope\":\"Nonnull p=z Spin10 source-highest filter on two undressed theta16 A3 copies. Gauge mode probes the 45 gauge orbit; transverse mode probes a physical 120 source orbit. No source constraints or null physical comparison.\"}\n";
    if(!out)throw std::runtime_error("output write");
    check(cudaDeviceReset(),"reset");return 0;
  }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
