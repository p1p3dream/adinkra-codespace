// Exact top-three and top-four symbol tables for requested raw H slots.
// One CTA per exterior mask, no dense H26 operator. Scale is not included.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#define CU(x) do { auto e=(x); if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); } while(0)
constexpr int S=32,N=11,H=N*S;
struct Term { int form,k,l,v,c; };
struct Project { int area, spin, c; };
static_assert(sizeof(Term)==20 && sizeof(Project)==12);

__device__ int sx(int z) { return z<0 ? -1 : 1; }
__device__ int ix(int z) { return (z<0 ? -z : z)-1; }

__global__ void generate(
    const uint32_t *masks, const int *requests,
    const Term *plan, const int nt, const int *gam, const int *inv,
    const int *cinv, const int *gaxis, const int *projOff,
    const Project *proj, const int *formSlot, const int *formXor,
    unsigned long long *answer, unsigned *bad) {
  const uint32_t mask=masks[blockIdx.x];
  const int length=__popc(mask);
  if(length!=4 && !(formSlot && length==3)) {
    if(!threadIdx.x) atomicOr(bad,1);
    return;
  }
  int labels[4], left=0;
  for(uint32_t z=mask;z;z&=z-1) labels[left++]=__ffs(z)-1;
  const int xorm=labels[0]^labels[1]^labels[2]^(length==4?labels[3]:0);
  const int cshift=ix(cinv[0]);
  const int *req=requests+static_cast<size_t>(blockIdx.x)*H;
  if(length==3) {
    const uint32_t rest=~mask;
    for(int z=threadIdx.x;z<nt;z+=blockDim.x) {
      const auto t=plan[z];
      const int w=formSlot[t.form];
      if(w<0) continue;
      for(int i=0;i<3;++i) {
        const int e=labels[i], ge=gam[t.k*S+e], d=ix(ge);
        if(d==e || !(mask&(1U<<d))) continue;
        const int f=xorm^d^e, gf=inv[t.l*S+f], s=ix(gf);
        const int slot=req[t.v*S+s];
        if(slot<0) continue;
        if(formXor[t.form]!=(xorm^s^gaxis[t.v])) atomicOr(bad,4);
        const int parity=(d<e)+(d<f)+(e<f)+
          __popc(static_cast<uint64_t>(rest)>>(d+1))+
          __popc(static_cast<uint64_t>(rest)>>(e+1))+
          __popc(static_cast<uint64_t>(rest)>>(f+1));
        const long long scale=(parity&1?-2LL:2LL)*t.c*sx(ge)*sx(gf);
        atomicAdd(answer+static_cast<size_t>(slot)*N+w,static_cast<unsigned long long>(scale));
      }
    }
    return;
  }
  for(int z=threadIdx.x;z<nt;z+=blockDim.x) {
    const auto t=plan[z];
    for(int i=0;i<4;++i) {
      int e=labels[i];
      int ge=gam[t.k*S+e],d=ix(ge);
      if(d==e || !(mask&(1U<<d))) continue;
      for(int j=0;j<4;++j) {
        int f=labels[j];
        if(f==d||f==e) continue;
        int alpha=xorm^d^e^f;
        int gf=inv[t.l*S+f], s=ix(gf);
        int slot=req[t.v*S+s];
        if(slot<0) continue;
        int v=cinv[alpha];
        int parity=(alpha<d)+(alpha<e)+(alpha<f)+(d<e)+(d<f)+(e<f);
        const uint32_t rest=~mask;
        parity+=__popc((static_cast<uint64_t>(rest)>>(alpha+1)))+
                __popc((static_cast<uint64_t>(rest)>>(d+1)))+
                __popc((static_cast<uint64_t>(rest)>>(e+1)))+
                __popc((static_cast<uint64_t>(rest)>>(f+1)));
        const long long scale=(parity&1 ? -2LL:2LL)*t.c*sx(ge)*sx(gf)*sx(v);
        const int key=t.form*S+ix(v);
        for(int h=projOff[key];h<projOff[key+1];++h) {
          const auto w=proj[h];
          if(w.spin!=(xorm^s^cshift^gaxis[t.v]^gaxis[w.area])) atomicOr(bad,2);
          atomicAdd(answer+static_cast<size_t>(slot)*N+w.area,
                    static_cast<unsigned long long>(scale*w.c));
        }
      }
    }
  }
}

template<typename T> static std::vector<T> read(std::istream &in,size_t n) {
  std::vector<T> x(n);
  if(n&&!in.read(reinterpret_cast<char*>(x.data()),n*sizeof(T))) throw std::runtime_error("truncated input");
  return x;
}
template<typename T> static T *upload(const std::vector<T>& v) {
  T *d=nullptr;
  CU(cudaMalloc(&d,v.size()*sizeof(T)));
  CU(cudaMemcpy(d,v.data(),v.size()*sizeof(T),cudaMemcpyHostToDevice));
  return d;
}
int main(int argc,char** argv) {
  try {
    if(argc!=3) throw std::runtime_error("usage: h26 INPUT OUTPUT");
    std::ifstream f(argv[1],std::ios::binary);
    char magic[8]; f.read(magic,8);
    const bool mixed=std::string(magic,8)=="FKH26S02";
    if(!f||(!mixed && std::string(magic,8)!="FKH26S01")) throw std::runtime_error("bad magic");
    auto h=read<uint32_t>(f,5);
    auto ni=h[0],nr=h[1],nt=h[2],ng=h[3],np=h[4];
    if(!ni||ni>(mixed?40920:35960)||!nr||nr>14410000||nt!=44550||!ng||ng>2048||
       !np||np>70000) throw std::runtime_error("bad shape");
    auto masks=read<uint32_t>(f,ni);
    auto req=read<int>(f,size_t(ni)*H);
    auto terms=read<Term>(f,nt);
    auto gam=read<int>(f,size_t(ng)*S);
    auto inv=read<int>(f,size_t(ng)*S);
    auto cinv=read<int>(f,S);
    auto gaxis=read<int>(f,N);
    auto off=read<int>(f,165*S+1);
    auto proj=read<Project>(f,np);
    auto formSlot=read<int>(f,mixed?165:0);
    auto formXor=read<int>(f,mixed?165:0);
    if(f.peek()!=EOF||off.front()!=0||off.back()!=int(np)) throw std::runtime_error("bad extent");
    for(auto k:req) if(k< -1||k>=int(nr)) throw std::runtime_error("bad request");
    for(auto k:formSlot) if(k< -1||k>=N) throw std::runtime_error("bad form slot");
    for(auto k:formXor) if(k<0||k>=32) throw std::runtime_error("bad form xor");
    auto dm=upload(masks);
    auto dr=upload(req);
    auto dt=upload(terms);
    auto dg=upload(gam);
    auto di=upload(inv);
    auto dc=upload(cinv);
    auto da=upload(gaxis);
    auto df=upload(off);
    auto dp=upload(proj);
    auto ds=mixed?upload(formSlot):nullptr;
    auto dx=mixed?upload(formXor):nullptr;
    unsigned long long *answer=nullptr;
    unsigned *flag=nullptr,bad=0;
    const size_t count=size_t(nr)*N;
    CU(cudaMalloc(&answer,count*sizeof(unsigned long long)));
    CU(cudaMalloc(&flag,sizeof(unsigned)));
    CU(cudaMemset(answer,0,count*sizeof(unsigned long long)));
    CU(cudaMemset(flag,0,sizeof(unsigned)));
    cudaEvent_t from,to;
    CU(cudaEventCreate(&from));CU(cudaEventCreate(&to));
    CU(cudaEventRecord(from));
    generate<<<ni,128>>>(dm,dr,dt,int(nt),dg,di,dc,da,df,dp,ds,dx,answer,flag);
    CU(cudaGetLastError());CU(cudaEventRecord(to));CU(cudaEventSynchronize(to));
    float ms=0;
    CU(cudaEventElapsedTime(&ms,from,to));
    CU(cudaMemcpy(&bad,flag,sizeof(bad),cudaMemcpyDeviceToHost));
    if(bad) throw std::runtime_error("exterior or XOR invariant failed: "+std::to_string(bad));
    std::vector<int64_t> out(count);
    CU(cudaMemcpy(out.data(),answer,count*sizeof(int64_t),cudaMemcpyDeviceToHost));
    std::ofstream of(argv[2],std::ios::binary);
    of.write(reinterpret_cast<const char*>(out.data()),count*sizeof(int64_t));
    if(!of) throw std::runtime_error("write failed");
    std::printf("{\"masks\":%u,\"raw_requests\":%u,\"device_ms\":%.6f,\"xor_errors\":%u}\n",
                ni,nr,ms,bad);
    CU(cudaFree(dm));CU(cudaFree(dr));CU(cudaFree(dt));CU(cudaFree(dg));CU(cudaFree(di));
    CU(cudaFree(dc));CU(cudaFree(da));CU(cudaFree(df));CU(cudaFree(dp));CU(cudaFree(answer));
    CU(cudaFree(flag));CU(cudaEventDestroy(from));CU(cudaEventDestroy(to));
    if(mixed) { CU(cudaFree(ds)); CU(cudaFree(dx)); }
    return 0;
  } catch(const std::exception &e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
  }
}
