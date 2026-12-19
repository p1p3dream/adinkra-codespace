// Device-verified fail-closed readiness inventory for the q2 physical screen.
//
// The host only bulk-reads immutable authority reports, uploads their bytes,
// downloads compact receipts, and serializes the report.  All SHA-256 work
// and authority comparisons execute on the device.

#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace q2_readiness {

constexpr uint32_t kFiles = 11;

struct Binding {
  const char *role;
  const char *path;
  const char *expected;
  bool ready;
};

static const Binding kBindings[kFiles] = {
    {"source_descendants_169", "results/adynkra_11d_common_parent_q2_source_descendant_device_ingest_gpu_v1.json", "f2f8448dd0554db36636dd6cb22be42449df27a2ceb82decc886ed67e362f38d", true},
    {"source_pair_kernels_71", "results/adynkra_11d_common_parent_q2_source_pair_device_ingest_gpu_v1.json", "405995574b06a7c26e4018e1e329f7a7c3efcb7da6ec183f3a954904096e0192", true},
    {"ambient_d_factorized", "results/adynkra_11d_common_parent_q2_ambient_d_factorized_device_ingest_gpu_v1.json", "ade5c3379048f478583bc0a40bd9ce4cb260b10a9abcc29d08f9601450d4bcbb", true},
    {"sym3_recouplers_20", "results/adynkra_11d_common_parent_q2_recoupler_frobenius_complete20_gpu_v1.json", "a7a5af9f89a3b8d586ebfbd6c272e1077855423333fe7f19a8bf1cc0a0f6fcbf", true},
    {"physical_component_kf", "results/adynkra_11d_physical_component_k.json", "4b58938dd9861fc27844caf0c68d04617c80abd43d8c7ee4997f59932792c881", true},
    {"q0_q1_coefficient_archives", "results/adynkra_11d_common_parent_q0_q1_lossless_replay_manifest_v1.json", "d616217083de30d65e258b7bbad6266a166d36a6f9200d5b1364ca61bc176805", true},
    {"q1_joint_rank_authority", "results/adynkra_11d_common_parent_q1_pa30_ppsi57_joint_authority.json", "1e22376089d4b91118e705dd028bf201c7cf77ac204c18f7e8d071876ae45a99", true},
    {"bounded_ppsi_qf_witness", "results/adynkra_11d_common_parent_q2_ppsi_qf_join_gpu_v1.json", "4efc2c1be62edf0eb78bd6d34f51fcd32d3430cbecdea977d82d2e66cc9c330a", true},
    {"bounded_ph_f_witness", "results/adynkra_11d_common_parent_q2_ph77_ph24_physical_f_join_audit_gpu_v1.json", "eb4c5424955c969cdc99b923cbffa3291a146b6707fde3dc0f89276bbe95166a", true},
    {"complete_ph24_target_f", "results/adynkra_11d_common_parent_q2_ph24_target_f_gpu_v1.json", "c66846a5303aef1485b6cba3001462e0032098d17ac63944d59216e3b731d1e7", true},
    {"ph77_typed_exclusion", "results/adynkra_11d_common_parent_q2_ph77_typed_bridge_audit_v1.json", "e7a78513985ec38540f15942aa31a91b062649fd61fab7836f2ae920be489e4f", true},
};

struct Descriptor { uint64_t offset, bytes; uint8_t expected[32]; };
struct Receipt { uint8_t sha[32]; uint32_t matches; };

__device__ __forceinline__ uint32_t rotr(uint32_t x, uint32_t n) {
  return (x >> n) | (x << (32 - n));
}

__device__ void sha_block(uint32_t s[8], const uint8_t b[64]) {
  constexpr uint32_t k[64] = {
    0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
    0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
    0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
    0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
    0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
    0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
    0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
    0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
  uint32_t w[64];
  for (uint32_t i=0;i<16;++i) w[i]=uint32_t(b[4*i])<<24|uint32_t(b[4*i+1])<<16|uint32_t(b[4*i+2])<<8|b[4*i+3];
  for (uint32_t i=16;i<64;++i) {
    uint32_t x=rotr(w[i-15],7)^rotr(w[i-15],18)^(w[i-15]>>3);
    uint32_t y=rotr(w[i-2],17)^rotr(w[i-2],19)^(w[i-2]>>10);
    w[i]=w[i-16]+x+w[i-7]+y;
  }
  uint32_t a=s[0],c=s[2],d=s[3],e=s[4],f=s[5],g=s[6],h=s[7],bb=s[1];
  for(uint32_t i=0;i<64;++i){
    uint32_t s1=rotr(e,6)^rotr(e,11)^rotr(e,25);
    uint32_t t1=h+s1+((e&f)^((~e)&g))+k[i]+w[i];
    uint32_t s0=rotr(a,2)^rotr(a,13)^rotr(a,22);
    uint32_t t2=s0+((a&bb)^(a&c)^(bb&c));
    h=g;g=f;f=e;e=d+t1;d=c;c=bb;bb=a;a=t1+t2;
  }
  s[0]+=a;s[1]+=bb;s[2]+=c;s[3]+=d;s[4]+=e;s[5]+=f;s[6]+=g;s[7]+=h;
}

__device__ void sha256(const uint8_t *p, uint64_t n, uint8_t out[32]) {
  uint32_t s[8]={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
  uint64_t padded=((n+9+63)/64)*64; uint8_t b[64];
  for(uint64_t base=0;base<padded;base+=64){
    for(uint32_t j=0;j<64;++j){uint64_t at=base+j;uint8_t v=0;if(at<n)v=p[at];else if(at==n)v=0x80;else if(at>=padded-8)v=uint8_t((n*8)>>((padded-1-at)*8));b[j]=v;}
    sha_block(s,b);
  }
  for(uint32_t i=0;i<8;++i){out[4*i]=s[i]>>24;out[4*i+1]=s[i]>>16;out[4*i+2]=s[i]>>8;out[4*i+3]=s[i];}
}

__global__ void hash_files(const uint8_t *arena, const Descriptor *desc, Receipt *receipts) {
  uint32_t i=blockIdx.x;
  if(i>=kFiles||threadIdx.x)return;
  sha256(arena+desc[i].offset,desc[i].bytes,receipts[i].sha);
  uint32_t ok=1;for(uint32_t j=0;j<32;++j)ok&=receipts[i].sha[j]==desc[i].expected[j];
  receipts[i].matches=ok;
}

__global__ void hash_one(const uint8_t *bytes, uint64_t count, uint8_t *sha) {
  if (blockIdx.x || threadIdx.x) return;
  sha256(bytes, count, sha);
}

std::vector<uint8_t> read_all(const char *path) {
  std::ifstream f(path,std::ios::binary|std::ios::ate);if(!f)throw std::runtime_error(std::string("missing ")+path);
  auto n=f.tellg();if(n<0)throw std::runtime_error("tellg");std::vector<uint8_t>b(static_cast<size_t>(n));f.seekg(0);f.read((char*)b.data(),n);if(!f)throw std::runtime_error("read");return b;
}
uint8_t nibble(char c){if(c>='0'&&c<='9')return c-'0';if(c>='a'&&c<='f')return c-'a'+10;throw std::runtime_error("hex");}
void decode(const char *s,uint8_t out[32]){for(int i=0;i<32;++i)out[i]=(nibble(s[2*i])<<4)|nibble(s[2*i+1]);}
std::string hex(const uint8_t p[32]){static const char*d="0123456789abcdef";std::string s(64,'0');for(int i=0;i<32;++i){s[2*i]=d[p[i]>>4];s[2*i+1]=d[p[i]&15];}return s;}
void ck(cudaError_t e,const char*w){if(e!=cudaSuccess)throw std::runtime_error(std::string(w)+": "+cudaGetErrorString(e));}

} // namespace q2_readiness

#ifndef ADYNKRA_Q2_READINESS_NO_MAIN
int main(int argc,char **argv){
  using namespace q2_readiness;
  try{
    if(argc!=4)throw std::runtime_error("usage: q2_readiness REPORT.json SOURCE BINARY");
    ck(cudaSetDevice(0),"device");cudaDeviceProp prop{};ck(cudaGetDeviceProperties(&prop,0),"properties");
    std::vector<std::vector<uint8_t>> files;std::vector<Descriptor> desc(kFiles);uint64_t total=0;
    for(uint32_t i=0;i<kFiles;++i){files.push_back(read_all(kBindings[i].path));desc[i].offset=total;desc[i].bytes=files.back().size();decode(kBindings[i].expected,desc[i].expected);total+=desc[i].bytes;}
    auto source=read_all(argv[2]);auto binary=read_all(argv[3]);
    uint8_t *arena=nullptr,*ds=nullptr,*db=nullptr,*dsha=nullptr;Descriptor *dd=nullptr;Receipt *dr=nullptr;
    ck(cudaMalloc(&arena,total),"arena");ck(cudaMalloc(&dd,sizeof(Descriptor)*kFiles),"descriptors");ck(cudaMalloc(&dr,sizeof(Receipt)*kFiles),"receipts");
    ck(cudaMalloc(&ds,source.size()),"source arena");ck(cudaMalloc(&db,binary.size()),"binary arena");ck(cudaMalloc(&dsha,64),"provenance hashes");
    for(uint32_t i=0;i<kFiles;++i)ck(cudaMemcpy(arena+desc[i].offset,files[i].data(),files[i].size(),cudaMemcpyHostToDevice),"upload");
    ck(cudaMemcpy(dd,desc.data(),sizeof(Descriptor)*kFiles,cudaMemcpyHostToDevice),"descriptor upload");ck(cudaMemset(dr,0,sizeof(Receipt)*kFiles),"receipt clear");
    ck(cudaMemcpy(ds,source.data(),source.size(),cudaMemcpyHostToDevice),"source upload");ck(cudaMemcpy(db,binary.data(),binary.size(),cudaMemcpyHostToDevice),"binary upload");
    hash_files<<<kFiles,1>>>(arena,dd,dr);ck(cudaGetLastError(),"hash launch");
    hash_one<<<1,1>>>(ds,source.size(),dsha);hash_one<<<1,1>>>(db,binary.size(),dsha+32);ck(cudaGetLastError(),"provenance hash launch");
    std::vector<Receipt> r(kFiles);ck(cudaMemcpy(r.data(),dr,sizeof(Receipt)*kFiles,cudaMemcpyDeviceToHost),"receipt download");
    uint8_t provenance[64];ck(cudaMemcpy(provenance,dsha,64,cudaMemcpyDeviceToHost),"provenance download");
    uint32_t matched=0;for(auto &x:r)matched+=x.matches;if(matched!=kFiles)throw std::runtime_error("authority hash mismatch");
    std::string tmp=std::string(argv[1])+".tmp";std::ofstream o(tmp,std::ios::trunc);if(!o)throw std::runtime_error("open report");
    o<<"{\n  \"schema\": \"adynkra-11d-common-parent-q2-coefficient-readiness-gpu-v1\",\n  \"passed\": true,\n  \"scientific_coefficient_launch_ready\": false,\n  \"device\": \""<<prop.name<<"\",\n  \"candidate_blocks\": {\"PH\": 77, \"Ph\": 24, \"PA\": 49, \"Ppsi\": 109, \"valid_partial_width\": 182},\n  \"ready\": {\"source_descendant_streams\": 169, \"source_pair_kernels\": 71, \"sym3_recouplers\": 20, \"ambient_d_channels\": 57, \"physical_component_kf\": true, \"ph24_target_f_table\": true, \"q0_q1_rank_authority\": true},\n  \"missing_immutable_operators\": [\n    \"q1 pre-F component coefficient streams in a basis accepted by target Q\",\n    \"complete target-Q action from q1 component potentials into each q2 equation basis\",\n    \"column and copy routing from every q1 coefficient to all Ph24+PA49+Ppsi109 q2 equations\"\n  ],\n  \"blocked_PH77\": \"No typed Hhat plus section data to physical (h,A3,psi) bridge; same-label Ppsi relabel is forbidden.\",\n  \"atomic_interval_canary\": {\"width\": 182, \"emitted\": false, \"reason\": \"Fail closed: a complete all-column interval cannot certify absent QP1 factors as zero.\"},\n  \"authority_files\": [\n";
    for(uint32_t i=0;i<kFiles;++i)o<<"    {\"role\":\""<<kBindings[i].role<<"\",\"path\":\""<<kBindings[i].path<<"\",\"bytes\":"<<desc[i].bytes<<",\"sha256_device\":\""<<hex(r[i].sha)<<"\",\"matched\":true}"<<(i+1==kFiles?"\n":",\n");
    o<<"  ],\n  \"implementation\": {\"cuda_source\":\""<<argv[2]<<"\",\"cuda_source_sha256_device\":\""<<hex(provenance)<<"\",\"binary\":\""<<argv[3]<<"\",\"binary_sha256_device\":\""<<hex(provenance+32)<<"\"},\n  \"host_role_counters\": {\"bulk_read_calls\": 13, \"bulk_read_bytes\": "<<(total+source.size()+binary.size())<<", \"coefficient_construction_calls\": 0, \"matrix_construction_calls\": 0, \"hash_calls\": 0, \"rank_calls\": 0, \"reduction_calls\": 0},\n  \"boundary\": \"This device receipt closes dependency accounting only. It does not emit q2 coefficients, infer QP1 routing, include PH77, or report an obstruction rank.\"\n}\n";
    o.flush();if(!o)throw std::runtime_error("write report");o.close();if(std::rename(tmp.c_str(),argv[1]))throw std::runtime_error("rename report");
    std::printf("passed=true matched=%u/%u launch_ready=false bytes=%llu\n",matched,kFiles,(unsigned long long)total);return 0;
  }catch(const std::exception&e){std::fprintf(stderr,"Q2_COEFFICIENT_READINESS_FAIL %s\n",e.what());return 1;}
}
#endif
