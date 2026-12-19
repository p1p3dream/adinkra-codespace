// Standalone exact coefficient pack canary. Does not alter production workers.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

static void ck(cudaError_t v) {
  if (v != cudaSuccess) throw std::runtime_error(cudaGetErrorString(v));
}
constexpr uint32_t pbase = 1u << 30;
struct Limbs { uint32_t w[4]; };
static_assert(sizeof(Limbs)==16);

template<uint32_t delta> __host__ __device__ constexpr uint32_t fold(uint64_t x) {
  // All callers have x <= (P-1)*4*delta + (2^32-1), hence x < 2^39.
  constexpr uint32_t P=pbase-delta;
  constexpr uint64_t low=pbase-1;
  x=(x&low)+(x>>30)*delta;
  // Now x < 2^31, so one more fold gives x < P + 2*delta < 2*P.
  x=(x&low)+(x>>30)*delta;
  return static_cast<uint32_t>(x>=P ? x-P : x);
}
template<uint32_t delta> __host__ __device__ constexpr uint32_t bias() {
  uint32_t v=1;
  for(int j=0;j<4;++j) v=fold<delta>(uint64_t(v)*(4*delta));
  return v;
}
template<uint32_t delta> __host__ __device__ uint32_t reduce(const Limbs &x) {
  constexpr uint32_t P=pbase-delta;
  uint32_t r=0;
  #pragma unroll
  for(int i=3;i>=0;--i) r=fold<delta>(uint64_t(r)*(4*delta)+x.w[i]);
  if(x.w[3]>>31) {
    r=r+P-bias<delta>();
    if(r>=P)r-=P;
  }
  return r;
}

template<int width> __global__ void pack(const Limbs *src, uint32_t *out, size_t n) {
  const size_t i=blockIdx.x*size_t(blockDim.x)+threadIdx.x;
  if(i>=n)return;
  const Limbs x=src[i];
  const size_t j=(i/width)*(3*width)+(i%width);
  out[j]=reduce<41>(x);
  out[j+width]=reduce<101>(x);
  out[j+2*width]=reduce<105>(x);
}

static Limbs limbs(unsigned __int128 a) {
  Limbs v{};
  for(int j=0;j<4;++j) v.w[j]=static_cast<uint32_t>(a>>(32*j));
  return v;
}
static uint32_t reference(const Limbs &x, uint32_t p) {
  __int128 s;
  std::memcpy(&s,&x,16);
  __int128 z=s%p;
  return static_cast<uint32_t>(z<0?z+p:z);
}
static void controls(std::vector<Limbs> &x) {
  constexpr uint32_t primes[]={1073741783,1073741723,1073741719};
  const unsigned __int128 one=1;
  for(int b=0;b<128;++b) {
    for(int off=-3;off<=3;++off) {
      const auto z=(one<<b)+off;
      x.push_back(limbs(z));x.push_back(limbs(-z));
    }
  }
  for(uint32_t p:primes)for(unsigned j:{0u,1u,2u,17u,32767u,1048576u,0xffffffffu})
    for(int a=-2;a<=2;++a) {
      const unsigned __int128 v=static_cast<unsigned __int128>(j)*p+a;
      x.push_back(limbs(v));x.push_back(limbs(-v));
    }
  uint64_t rng=0xa31bde903d125929ull;
  auto step=[&]() {
    rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;
  };
  for(int j=0;j<16384;++j) {
    auto high=step();auto low=step();
    x.push_back(limbs((static_cast<unsigned __int128>(high)<<64)|low));
  }
}

int main(int argc,char **argv) {
  try {
    if(argc!=4)throw std::runtime_error("usage: pack INPUT_CAPTURE MAX_RECORDS WIDTH");
    const size_t limit=std::stoull(argv[2]);const int width=std::stoi(argv[3]);
    if(width<1||width>3||!limit||limit>4194304)throw std::runtime_error("bad benchmark shape");
    std::ifstream in(argv[1],std::ios::binary);
    if(!in)throw std::runtime_error("missing capture");
    std::vector<Limbs> x;
    x.reserve(limit+20000);
    // Literal source archive layout: 3 bytes labels, u32 mask, signed i128.
    char rec[23];
    while(x.size()<limit && in.read(rec,23)) {
      Limbs z;
      std::memcpy(&z,rec+7,16);
      x.push_back(z);
    }
    if(in.gcount()!=0 && in.gcount()!=23)
      throw std::runtime_error("truncated raw record");
    const size_t actual=x.size();
    controls(x);
    const size_t control_count=x.size()-actual;
    while(x.size()%width)x.push_back(Limbs{});
    const size_t n=x.size();
    if(actual==0)throw std::runtime_error("empty capture");
    Limbs *host=nullptr,*dev=nullptr;
    uint32_t *gpu_out=nullptr,*host_out=nullptr;
    ck(cudaMallocHost(&host,n*sizeof(Limbs)));
    ck(cudaMallocHost(&host_out,n*3*sizeof(uint32_t)));
    std::memcpy(host,x.data(),n*sizeof(Limbs));
    ck(cudaMalloc(&dev,n*sizeof(Limbs)));
    ck(cudaMalloc(&gpu_out,n*3*sizeof(uint32_t)));
    cudaStream_t stream;
    ck(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
    cudaEvent_t b,k,e,d;
    ck(cudaEventCreate(&b));ck(cudaEventCreate(&k));ck(cudaEventCreate(&e));ck(cudaEventCreate(&d));
    const int num_blocks=static_cast<int>((n+255)/256);
    auto measure=[&]()->std::array<float,4>{
      const auto start=std::chrono::steady_clock::now();
      ck(cudaEventRecord(b,stream));
      ck(cudaMemcpyAsync(dev,host,n*sizeof(Limbs),cudaMemcpyHostToDevice,stream));
      ck(cudaEventRecord(k,stream));
      switch(width) {
        case 1:pack<1><<<num_blocks,256,0,stream>>>(dev,gpu_out,n);break;
        case 2:pack<2><<<num_blocks,256,0,stream>>>(dev,gpu_out,n);break;
        default:pack<3><<<num_blocks,256,0,stream>>>(dev,gpu_out,n);break;
      }
      ck(cudaGetLastError());
      ck(cudaEventRecord(e,stream));
      ck(cudaMemcpyAsync(host_out,gpu_out,n*3*sizeof(uint32_t),cudaMemcpyDeviceToHost,stream));
      ck(cudaEventRecord(d,stream));
      ck(cudaEventSynchronize(d));
      float upload=0,kernel=0,download=0;
      ck(cudaEventElapsedTime(&upload,b,k));ck(cudaEventElapsedTime(&kernel,k,e));
      ck(cudaEventElapsedTime(&download,e,d));
      const float wall=std::chrono::duration<float,std::milli>(std::chrono::steady_clock::now()-start).count();
      return {upload,kernel,download,wall};
    };
    std::vector<uint32_t> cpu(n*3);
    double cpu_ms[3]{};
    auto cpu_pack=[&](int t) {
      const auto start=std::chrono::steady_clock::now();
      for(size_t i=0;i<n;++i) {
        const size_t j=(i/width)*(3*width)+(i%width);
        cpu[j]=reference(host[i],1073741783);
        cpu[j+width]=reference(host[i],1073741723);
        cpu[j+2*width]=reference(host[i],1073741719);
      }
      cpu_ms[t]=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count();
    };
    measure();
    std::vector<std::array<float,4>> gpu;
    gpu.reserve(5);
    for(int t=0;t<5;++t) {
      if(t<3)cpu_pack(t);
      gpu.push_back(measure());
      if(std::memcmp(host_out,cpu.data(),n*3*sizeof(uint32_t)))
        throw std::runtime_error("exact CPU/GPU residue mismatch");
    }
    uint64_t checksum=1469598103934665603ull;
    for(size_t i=0;i<3*n;++i)checksum=(checksum^host_out[i])*1099511628211ull;
    std::printf("{\"actual_records\":%zu,\"control_records\":%zu,\"width\":%d,\"residue_count\":%zu,"
                "\"cpu_ms\":[%.6f,%.6f,%.6f],\"exact_checksum\":\"%016llx\",\"gpu_trials\":[",
                actual,control_count,width,3*n,cpu_ms[0],cpu_ms[1],cpu_ms[2],
                static_cast<unsigned long long>(checksum));
    bool first=true;
    for(auto t:gpu) {
      if(!first)std::printf(",");
      first=false;
      std::printf("{\"upload_ms\":%.6f,\"kernel_ms\":%.6f,\"download_ms\":%.6f,\"end_to_end_ms\":%.6f}",t[0],t[1],t[2],t[3]);
    }
    std::printf("]}\n");
    ck(cudaEventDestroy(b));ck(cudaEventDestroy(k));ck(cudaEventDestroy(e));ck(cudaEventDestroy(d));
    ck(cudaStreamDestroy(stream));ck(cudaFree(dev));ck(cudaFree(gpu_out));
    ck(cudaFreeHost(host));ck(cudaFreeHost(host_out));
    return 0;
  } catch(const std::exception &e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
  }
}
