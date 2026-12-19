// Stream exact gauge-highest Fhat and source-constraint rows by source grade.
#ifndef P06_SOURCE_GRADE
#define P06_SOURCE_GRADE 2
#endif
#ifndef P06_LONGITUDINAL
#define P06_LONGITUDINAL 0
#endif
#ifndef P06_TARGET_W4
#define P06_TARGET_W4 1
#endif
#define PBW_EXPECTED_GRADE P06_SOURCE_GRADE
#define PBW_MAX_SOURCE_ABS 1000000
#include "primitive_scalar_pbw_rectangular_v1.cuh"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>

namespace p06psi {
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
                        unsigned* size, Stats* z) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if (i>=65536) return;
  if (i && keys[i]<keys[i-1]) atomicAdd(&z->bad,1u);
  unsigned state=states[i]; int degree=__popc(state);
  if (degree+2>16) { start[i]=0; size[i]=0; return; }
  int w[5]{};
  for (int a=0; a<16; ++a) if (state&(1u<<a))
    for (int b=0; b<5; ++b) w[b]+=spin_weight(a,b);
  for(int axis=0;axis<5;++axis)w[axis]+=(axis<(P06_LONGITUDINAL?3:4)?2:0);
  uint64_t target=weight_key(degree+2,w);
  unsigned l=lower_bound_u64(keys,65536,target),r=upper_bound_u64(keys,65536,target);
  start[i]=l;size[i]=r-l;
}
__global__ void theta_map(unsigned* masks,long long* values,unsigned n) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
  int sign=(((P06_SOURCE_GRADE*(P06_SOURCE_GRADE-1)/2)&1)?-1:1);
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

namespace p06psimember {
struct B8Stats {unsigned bad,charge_bad,eigen_bad,polynomial_bad,states[2],counts[2],nonzero;unsigned long long matrix_checks,polynomial_checks;long long maximum,trace[2],eigen[2],other[2];};
struct Stats {unsigned bad,first[3];unsigned long long checks[3],nonzero[3],maximum[3];};
__global__ void residuals(const long long*H,const long long*A,const long long*B,
                          const unsigned*states,const unsigned*target,const unsigned*size,
                          const unsigned*offset,const unsigned*ao,unsigned cells,long long*R,Stats*z){
  unsigned row=blockIdx.x,n=size[row],start=target[row];
  for(unsigned j=threadIdx.x;j<n;j+=blockDim.x){
    unsigned col=start+j,cell=offset[row]+j;
    int q=abs(p06psi::charge(states[col]));
    long long plus=0,minus=0,old=0;
    if(q==8||q==3)for(unsigned k=0;k<n;++k){
      unsigned mid=start+k;long long h=H[offset[row]+k];
      if(q==8){long long a=A[ao[mid]+j];plus+=h*(a+(mid==col?3960:0));minus+=h*(a-(mid==col?3960:0));}
      else old+=h*(B[ao[mid]+j]-(mid==col?960:0));
    }
    long long values[3]={plus,minus,old};
    for(int t=0;t<3;++t){
      R[t*(unsigned long long)cells+cell]=values[t];
      if(values[t]){atomicAdd(&z->nonzero[t],1ull);atomicMin(&z->first[t],cell);}
      atomicMax(&z->maximum[t],(unsigned long long)llabs(values[t]));
      atomicAdd(&z->checks[t],1ull);
    }
  }
}
}

int main(int argc,char**argv){
  using namespace scalar_constraint_probe;using namespace p06psi;
  try{
    if(argc!=6)throw std::runtime_error("usage PBW B8 PSI_SOURCE REPORT SPARSE_ROWS");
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
    std::ifstream bf(argv[2],std::ios::binary);p06psimember::B8Stats bstats{};
    bf.read(magic,8);bf.read((char*)&bstats,sizeof bstats);
    if(!bf||std::string(magic,8)!="SCALP4B1"||bstats.bad||bstats.charge_bad||bstats.eigen_bad||bstats.polynomial_bad||bstats.maximum>13440||bstats.eigen[0]!=-5280||bstats.eigen[1]!=-5280||bstats.other[0]!=960||bstats.other[1]!=960)
      throw std::runtime_error("B8 prerequisite");
    auto*B8=read<long long>(bf,prior.cells);
    auto*z=allocate<Stats>(1);check(cudaMemset(z,0,sizeof(Stats)),"stats zero");
    normalize_omega<<<(prior.cells+255)/256,256>>>(A,prior.cells,z);
    auto*key=allocate<uint64_t>(65536);auto*inverse=allocate<unsigned>(65536);
    keys<<<256,256>>>(states,key,inverse,z);
    auto*target=allocate<unsigned>(65536);auto*size=allocate<unsigned>(65536);
    auto*offset=allocate<unsigned>(65536);
    targets<<<256,256>>>(states,key,target,size,z);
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
    std::ifstream gf(argv[3],std::ios::binary);
    gf.read(magic,8);unsigned count;gf.read((char*)&count,4);
    if(!gf||std::string(magic,8)!="P06PSGH1"||count<1||count>500000)throw std::runtime_error("psi payload");
    {
      unsigned n=count;
      std::vector<unsigned> hm(n);std::vector<long long> hx(n);
      for(unsigned i=0;i<n;++i){gf.read((char*)&hm[i],4);gf.read((char*)&hx[i],8);}
      if(!gf)throw std::runtime_error("gauge source read");
      for(unsigned i=0;i<n;++i){
        if(__builtin_popcount(hm[i])!=P06_SOURCE_GRADE||!hx[i]||(i&&hm[i]<=hm[i-1]))throw std::runtime_error("gauge source format");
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
      if(pre.bad||assembled.bad||!pre.nonzero_h||pre.matrix_checks!=cells){ fprintf(stderr,"assembly stats pre.bad=%u assembled.bad=%u nonzero_h=%llu matrix_checks=%llu cells=%u max_h=%llu contributions=%llu\n",pre.bad,assembled.bad,pre.nonzero_h,pre.matrix_checks,cells,pre.max_h,assembled.contributions); throw std::runtime_error("assembly failed"); }
      unsigned __int128 bound=(unsigned __int128)pre.max_h*4620u*max_block;
      if(bound>=(unsigned __int128)(1ull<<63))throw std::runtime_error("i64 product bound");
      check(cudaMemset(&z->first_nonzero,255,4),"first witness init");
      image<<<65536,128>>>(H,A,states,target,size,offset,ao,Y,z);
      check(cudaGetLastError(),"kernels");check(cudaDeviceSynchronize(),"image sync");
      Stats result{};check(cudaMemcpy(&result,z,sizeof result,cudaMemcpyDeviceToHost),"result stats");
      if(result.bad||result.image_checks!=cells)throw std::runtime_error("image failed");
      unsigned __int128 member_bound=(unsigned __int128)pre.max_h*14400u*max_block;
      if(member_bound>=(unsigned __int128)(1ull<<63))throw std::runtime_error("membership i64 bound");
      auto*R=allocate<long long>(3ull*cells);auto*member=allocate<p06psimember::Stats>(1);
      check(cudaMemset(member,0,sizeof(p06psimember::Stats)),"member zero");
      check(cudaMemset(&member->first[0],255,3*sizeof(unsigned)),"member first zero");
      p06psimember::residuals<<<65536,128>>>(H,A,B8,states,target,size,offset,ao,cells,R,member);
      check(cudaGetLastError(),"member launch");check(cudaDeviceSynchronize(),"member sync");
      p06psimember::Stats membership{};
      check(cudaMemcpy(&membership,member,sizeof membership,cudaMemcpyDeviceToHost),"membership stats");
      if(membership.bad||membership.checks[0]!=cells||membership.checks[1]!=cells||membership.checks[2]!=cells)
        throw std::runtime_error("membership coverage");
      long long member_first_value[3]{};
      for(int op=0;op<3;++op)if(membership.first[op]!=~0u)
        check(cudaMemcpy(&member_first_value[op],R+op*(unsigned long long)cells+membership.first[op],8,cudaMemcpyDeviceToHost),"member witness");
      long long pivot_values[2]{};
      std::ofstream out(argv[4]);
      out<<"{\"schema\":\"p06-curvature-fourform-raw-membership-v1\",\"passed\":true,\"source_grade\":"<<P06_SOURCE_GRADE<<",\"target_weight\":[2,2,2,"<<(P06_LONGITUDINAL?0:2)<<",0],\"matrix_cells\":"<<cells
         <<",\"max_block\":"<<max_block<<",\"image_nonzero\":"<<result.nonzero_y
         <<",\"image_max_abs\":"<<result.max_y<<",\"raw_nonzero\":"<<result.nonzero_h
         <<",\"raw_max_abs\":"<<result.max_h<<",\"matrix_checks\":"<<result.matrix_checks
         <<",\"first_nonzero\":"<<result.first_nonzero
         <<",\"old_pivot_cell_values\":["<<pivot_values[0]<<","<<pivot_values[1]<<"]"
         <<",\"membership_nonzero\":["<<membership.nonzero[0]<<","<<membership.nonzero[1]<<","<<membership.nonzero[2]<<"]"
         <<",\"membership_maximum\":["<<membership.maximum[0]<<","<<membership.maximum[1]<<","<<membership.maximum[2]<<"]"
         <<",\"membership_first_cell\":["<<membership.first[0]<<","<<membership.first[1]<<","<<membership.first[2]<<"]"
         <<",\"membership_first_value\":["<<member_first_value[0]<<","<<member_first_value[1]<<","<<member_first_value[2]<<"]"
         <<",\"scope\":\"Exact raw typed A330 source Fhat120 and M_plus/M_minus/N_old rows at p=z. A nonzero source residual excludes global raw source membership; zero does not prove null-DVR membership.\"}\n";
      if(!out)throw std::runtime_error("output write");
      std::ofstream sparse(argv[5],std::ios::binary);
      sparse.write("P06GAV1",8);
      sparse.write(reinterpret_cast<const char*>(&cells),4);
      unsigned source_grade=P06_SOURCE_GRADE;
      sparse.write(reinterpret_cast<const char*>(&source_grade),4);
      std::vector<long long> host(cells);
      for(int channel=0;channel<4;++channel){
        const long long*src=(channel==0?Y:R+(unsigned long long)(channel-1)*cells);
        check(cudaMemcpy(host.data(),src,(size_t)cells*8,cudaMemcpyDeviceToHost),"sparse row download");
        unsigned count=0;
        for(long long value:host)count+=value!=0;
        sparse.write(reinterpret_cast<const char*>(&count),4);
        for(unsigned cell=0;cell<cells;++cell)if(host[cell]){
          sparse.write(reinterpret_cast<const char*>(&cell),4);
          sparse.write(reinterpret_cast<const char*>(&host[cell]),8);
        }
        unsigned long long expected=(channel==0?result.nonzero_y:membership.nonzero[channel-1]);
        if(count!=expected)throw std::runtime_error("sparse count mismatch");
      }
      if(!sparse)throw std::runtime_error("sparse write");
      cudaFree(m);cudaFree(x);cudaFree(t);cudaFree(guard);
      cudaFree(R);cudaFree(member);
    }
    check(cudaDeviceReset(),"reset");return 0;
  }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
