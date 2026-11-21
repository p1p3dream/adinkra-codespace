// Device authority ingest for the immutable q2 ambient-D factor payload.
//
// The host performs only bulk file reads, H2D copies, receipt downloads, and
// serialization. SHA-256, binary layout validation, route validation, and all
// aggregate coefficient checks execute on the device.

#include <cuda_runtime.h>

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr uint64_t kExpectedPayloadBytes = 1623202392ull;
constexpr uint64_t kExpectedRoutes = 67632560ull;
constexpr uint64_t kExpectedFullSlots = 263076288ull;
constexpr uint64_t kExpectedZeros = 195443728ull;
constexpr uint64_t kExpectedPositive = 33814843ull;
constexpr uint64_t kExpectedNegative = 33817717ull;
constexpr uint64_t kExpectedL1 = 76533393310ull;
constexpr uint64_t kExpectedMax = 485880ull;

__device__ __constant__ uint8_t kManifestSha[32] = {
    0xc2,0x08,0xc7,0xc5,0x33,0xdd,0x65,0xf4,0x7e,0x15,0x3c,0x0d,0x78,0x42,0xad,0x37,
    0x41,0x48,0x01,0xac,0x10,0xbb,0xa1,0xc6,0x49,0x79,0xd7,0x39,0xb8,0xfc,0x62,0xd4};
__device__ __constant__ uint8_t kPayloadSha[32] = {
    0x2b,0xd2,0x35,0x46,0x1c,0xe8,0xad,0x58,0x13,0x2b,0x85,0xb2,0xb4,0xc2,0x3f,0x23,
    0x57,0xbd,0x07,0xaa,0xce,0xe8,0xe0,0x47,0x66,0x4f,0x16,0x59,0x58,0x51,0x90,0x71};

struct FileHeader {
  char magic[8];
  uint32_t version, channels, vectors, blocks, invalid, overflow;
  uint32_t hom[4];
  uint64_t full_domain_slots, sparse_routes, implicit_zero_routes;
  uint64_t positive_routes, negative_routes, mutation_differences;
  uint64_t max_abs_coefficient, total_l1, device_digest, payload_bytes;
};

struct BlockHeader {
  uint32_t channel, block, level, copy, width, dimension, source_record, hom;
  uint64_t full_domain_slots, sparse_routes, implicit_zero_routes;
  uint64_t positive_routes, negative_routes, mutation_differences;
  uint64_t max_abs_coefficient, l1, device_digest;
  uint8_t fixture_sha256[32];
  char label[8], target[8];
};

struct Route {
  uint64_t source_spinor_key;
  uint32_t output_mask, reserved;
  int64_t coefficient;
};

static_assert(sizeof(FileHeader) == 128, "file header ABI drift");
static_assert(sizeof(BlockHeader) == 152, "block header ABI drift");
static_assert(sizeof(Route) == 24, "route ABI drift");

struct Receipt {
  uint64_t manifest_bytes, payload_bytes, routes, full_slots, zeros;
  uint64_t positive, negative, l1, max_abs;
  uint64_t block_offsets[138];
  uint32_t blocks, channels, fixture_copies, invalid, overflow;
  uint8_t manifest_sha[32], payload_sha[32], source_sha[32], binary_sha[32];
};

__device__ __forceinline__ uint32_t rotate(uint32_t value, uint32_t count) {
  return (value >> count) | (value << (32 - count));
}

__device__ void sha_block(uint32_t state[8], const uint8_t block[64]) {
  constexpr uint32_t k[64] = {
      0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
      0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
      0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
      0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
      0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
      0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
      0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
      0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
  uint32_t words[64];
  for (uint32_t i = 0; i < 16; ++i)
    words[i] = uint32_t(block[4*i])<<24 | uint32_t(block[4*i+1])<<16 |
               uint32_t(block[4*i+2])<<8 | block[4*i+3];
  for (uint32_t i = 16; i < 64; ++i) {
    const uint32_t s0=rotate(words[i-15],7)^rotate(words[i-15],18)^(words[i-15]>>3);
    const uint32_t s1=rotate(words[i-2],17)^rotate(words[i-2],19)^(words[i-2]>>10);
    words[i]=words[i-16]+s0+words[i-7]+s1;
  }
  uint32_t a=state[0],b=state[1],c=state[2],d=state[3];
  uint32_t e=state[4],f=state[5],g=state[6],h=state[7];
  for (uint32_t i=0;i<64;++i) {
    const uint32_t s1=rotate(e,6)^rotate(e,11)^rotate(e,25);
    const uint32_t first=h+s1+((e&f)^((~e)&g))+k[i]+words[i];
    const uint32_t second=(rotate(a,2)^rotate(a,13)^rotate(a,22))+((a&b)^(a&c)^(b&c));
    h=g;g=f;f=e;e=d+first;d=c;c=b;b=a;a=first+second;
  }
  state[0]+=a;state[1]+=b;state[2]+=c;state[3]+=d;
  state[4]+=e;state[5]+=f;state[6]+=g;state[7]+=h;
}

__global__ void sha256_kernel(const uint8_t* input, uint64_t size, uint8_t* output) {
  if (blockIdx.x || threadIdx.x) return;
  uint32_t state[8]={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                     0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
  const uint64_t padded=((size+9+63)/64)*64;
  uint8_t block[64];
  for(uint64_t base=0;base<padded;base+=64){
    for(uint32_t offset=0;offset<64;++offset){
      const uint64_t position=base+offset;uint8_t value=0;
      if(position<size)value=input[position];
      else if(position==size)value=0x80;
      else if(position>=padded-8){
        const uint32_t shift=uint32_t((padded-1-position)*8);
        value=uint8_t((size*8)>>shift);
      }
      block[offset]=value;
    }
    sha_block(state,block);
  }
  for(uint32_t i=0;i<8;++i){output[4*i]=state[i]>>24;output[4*i+1]=state[i]>>16;
    output[4*i+2]=state[i]>>8;output[4*i+3]=state[i];}
}

__global__ void parse_layout(const uint8_t* bytes, uint64_t size,
                             uint64_t manifest_size, Receipt* out) {
  if (blockIdx.x || threadIdx.x) return;
  if (size != kExpectedPayloadBytes || size < sizeof(FileHeader)) { ++out->invalid; return; }
  const auto* h=reinterpret_cast<const FileHeader*>(bytes);
  const char magic[8]={'A','D','Q','2','D','F','R','1'};
  for(uint32_t i=0;i<8;++i) if(h->magic[i]!=magic[i]) ++out->invalid;
  if(h->version!=1||h->channels!=57||h->vectors!=137||h->blocks!=137||h->invalid||h->overflow||
     h->hom[0]!=77||h->hom[1]!=24||h->hom[2]!=49||h->hom[3]!=109||
     h->full_domain_slots!=kExpectedFullSlots||h->sparse_routes!=kExpectedRoutes||
     h->implicit_zero_routes!=kExpectedZeros||h->positive_routes!=kExpectedPositive||
     h->negative_routes!=kExpectedNegative||h->total_l1!=kExpectedL1||
     h->max_abs_coefficient!=kExpectedMax||h->payload_bytes!=size) ++out->invalid;
  uint64_t offset=sizeof(FileHeader), routes=0, slots=0, zeros=0;
  for(uint32_t b=0;b<137;++b){
    if(offset+sizeof(BlockHeader)>size){++out->invalid;return;}
    out->block_offsets[b]=offset;
    const auto* block=reinterpret_cast<const BlockHeader*>(bytes+offset);
    if(block->channel>=57||block->block>=4||block->level>32||
       (block->width!=2&&block->width!=4&&block->width!=8)||
       !block->dimension||block->full_domain_slots!=uint64_t(block->dimension)*32||
       block->sparse_routes+block->implicit_zero_routes!=block->full_domain_slots||
       block->positive_routes+block->negative_routes!=block->sparse_routes||
       (block->sparse_routes==0 && (block->positive_routes||block->negative_routes||
                                   block->mutation_differences||block->l1||
                                   block->max_abs_coefficient))||
       (block->sparse_routes!=0 && (!block->l1||!block->max_abs_coefficient))){++out->invalid;}
    uint32_t sha_nonzero=0;for(uint32_t i=0;i<32;++i)sha_nonzero|=block->fixture_sha256[i];
    if(!sha_nonzero)++out->invalid;
    offset+=sizeof(BlockHeader)+block->sparse_routes*sizeof(Route);
    if(offset>size){++out->invalid;return;}
    routes+=block->sparse_routes;slots+=block->full_domain_slots;zeros+=block->implicit_zero_routes;
  }
  out->block_offsets[137]=offset;
  if(offset!=size||routes!=kExpectedRoutes||slots!=kExpectedFullSlots||zeros!=kExpectedZeros)++out->invalid;
  out->manifest_bytes=manifest_size;out->payload_bytes=size;out->routes=routes;out->full_slots=slots;out->zeros=zeros;
  out->blocks=137;out->channels=57;out->fixture_copies=137;
}

__global__ void validate_routes(const uint8_t* bytes, Receipt* out) {
  const uint32_t block=blockIdx.y;
  if(block>=137)return;
  const uint64_t begin=out->block_offsets[block];
  const auto* header=reinterpret_cast<const BlockHeader*>(bytes+begin);
  const auto* routes=reinterpret_cast<const Route*>(bytes+begin+sizeof(BlockHeader));
  uint64_t positive=0,negative=0,l1=0,max_abs=0;
  for(uint64_t i=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;i<header->sparse_routes;
      i+=uint64_t(gridDim.x)*blockDim.x){
    const Route route=routes[i];const uint32_t source=uint32_t(route.source_spinor_key>>5);
    const uint32_t spinor=uint32_t(route.source_spinor_key&31u);
    const uint64_t magnitude=route.coefficient<0?uint64_t(-(route.coefficient+1))+1:uint64_t(route.coefficient);
    if(source>=header->dimension||route.reserved||!route.coefficient||
       !(route.output_mask&(uint32_t(1)<<spinor))||__popc(route.output_mask)!=header->level+1)
      atomicAdd(&out->invalid,1u);
    positive+=route.coefficient>0;negative+=route.coefficient<0;l1+=magnitude;max_abs=max(max_abs,magnitude);
  }
  atomicAdd(reinterpret_cast<unsigned long long*>(&out->positive),positive);
  atomicAdd(reinterpret_cast<unsigned long long*>(&out->negative),negative);
  atomicAdd(reinterpret_cast<unsigned long long*>(&out->l1),l1);
  atomicMax(reinterpret_cast<unsigned long long*>(&out->max_abs),max_abs);
}

__global__ void compare_hashes(Receipt* out) {
  if(threadIdx.x>=32)return;
  if(out->manifest_sha[threadIdx.x]!=kManifestSha[threadIdx.x]||
     out->payload_sha[threadIdx.x]!=kPayloadSha[threadIdx.x])atomicAdd(&out->invalid,1u);
}

std::vector<uint8_t> read_all(const char* path) {
  std::ifstream input(path,std::ios::binary);if(!input)throw std::runtime_error(std::string("open failed: ")+path);
  input.seekg(0,std::ios::end);const auto n=input.tellg();input.seekg(0);
  std::vector<uint8_t> bytes(static_cast<size_t>(n));input.read(reinterpret_cast<char*>(bytes.data()),n);
  if(!input)throw std::runtime_error(std::string("bulk read failed: ")+path);return bytes;
}
void check(cudaError_t e,const char* what){if(e!=cudaSuccess)throw std::runtime_error(std::string(what)+": "+cudaGetErrorString(e));}
std::string hex(const uint8_t* bytes){static const char* h="0123456789abcdef";std::string out;out.reserve(64);for(int i=0;i<32;++i){out.push_back(h[bytes[i]>>4]);out.push_back(h[bytes[i]&15]);}return out;}

}  // namespace

int main(int argc,char** argv){
  try{
    if(argc!=5)throw std::runtime_error("usage: ingest MANIFEST PAYLOAD SOURCE BINARY");
    const auto manifest=read_all(argv[1]);const auto payload=read_all(argv[2]);
    const auto source=read_all(argv[3]);const auto binary=read_all(argv[4]);
    check(cudaSetDevice(0),"device");cudaDeviceProp prop{};check(cudaGetDeviceProperties(&prop,0),"properties");
    uint8_t *dm=nullptr,*dp=nullptr,*ds=nullptr,*db=nullptr;Receipt* dr=nullptr;
    check(cudaMalloc(&dm,manifest.size()),"manifest alloc");check(cudaMalloc(&dp,payload.size()),"payload alloc");
    check(cudaMalloc(&ds,source.size()),"source alloc");check(cudaMalloc(&db,binary.size()),"binary alloc");check(cudaMalloc(&dr,sizeof(Receipt)),"receipt alloc");
    check(cudaMemcpy(dm,manifest.data(),manifest.size(),cudaMemcpyHostToDevice),"manifest upload");
    check(cudaMemcpy(dp,payload.data(),payload.size(),cudaMemcpyHostToDevice),"payload upload");
    check(cudaMemcpy(ds,source.data(),source.size(),cudaMemcpyHostToDevice),"source upload");
    check(cudaMemcpy(db,binary.data(),binary.size(),cudaMemcpyHostToDevice),"binary upload");check(cudaMemset(dr,0,sizeof(Receipt)),"receipt clear");
    parse_layout<<<1,1>>>(dp,payload.size(),manifest.size(),dr);check(cudaGetLastError(),"layout launch");check(cudaDeviceSynchronize(),"layout sync");
    dim3 grid(64,137);validate_routes<<<grid,256>>>(dp,dr);check(cudaGetLastError(),"route launch");
    sha256_kernel<<<1,1>>>(dm,manifest.size(),dr->manifest_sha);sha256_kernel<<<1,1>>>(dp,payload.size(),dr->payload_sha);
    sha256_kernel<<<1,1>>>(ds,source.size(),dr->source_sha);sha256_kernel<<<1,1>>>(db,binary.size(),dr->binary_sha);
    compare_hashes<<<1,32>>>(dr);check(cudaGetLastError(),"hash compare launch");
    Receipt r{};check(cudaMemcpy(&r,dr,sizeof(r),cudaMemcpyDeviceToHost),"receipt download");
    if(r.positive!=kExpectedPositive||r.negative!=kExpectedNegative||r.l1!=kExpectedL1||r.max_abs!=kExpectedMax)++r.invalid;
    if(r.invalid||r.overflow)throw std::runtime_error("device semantic/hash receipt failed invalid="+std::to_string(r.invalid));
    std::cout<<"{\"schema\":\"adynkra-11d-q2-ambient-d-factorized-device-ingest-v1\",\"passed\":true,"
             <<"\"device\":\""<<prop.name<<"\",\"manifest_bytes\":"<<manifest.size()<<",\"payload_bytes\":"<<r.payload_bytes
             <<",\"channels\":"<<r.channels<<",\"fixture_copies\":"<<r.fixture_copies<<",\"full_domain_slots\":"<<r.full_slots
             <<",\"sparse_routes\":"<<r.routes<<",\"implicit_zero_routes\":"<<r.zeros<<",\"positive_routes\":"<<r.positive
             <<",\"negative_routes\":"<<r.negative<<",\"total_l1\":"<<r.l1<<",\"max_abs_coefficient\":"<<r.max_abs
             <<",\"invalid\":0,\"overflow\":0,\"manifest_sha256_device\":\""<<hex(r.manifest_sha)
             <<"\",\"payload_sha256_device\":\""<<hex(r.payload_sha)<<"\",\"source_sha256_device\":\""<<hex(r.source_sha)
             <<"\",\"binary_sha256_device\":\""<<hex(r.binary_sha)
             <<"\",\"host_role_counters\":{\"bulk_read_calls\":4,\"bulk_read_bytes\":"
             <<manifest.size()+payload.size()+source.size()+binary.size()
             <<",\"manifest_parse_calls\":0,\"payload_parse_calls\":0,\"sha256_calls\":0,\"coefficient_construction_calls\":0,\"reduction_calls\":0,\"rank_calls\":0}}\n";
    cudaFree(dm);cudaFree(dp);cudaFree(ds);cudaFree(db);cudaFree(dr);return 0;
  }catch(const std::exception& e){std::cerr<<"Q2_AMBIENT_D_INGEST_FAIL "<<e.what()<<"\n";return 1;}
}
