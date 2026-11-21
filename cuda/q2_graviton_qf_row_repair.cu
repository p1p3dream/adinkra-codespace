// Rebuild the q1 gravitino contribution to derivative-Riemann rows.
// This is one operand, not a complete coupled q2 residual or rank certificate.
#include <cuda_runtime.h>
#include <cub/cub.cuh>
#include <thrust/device_ptr.h>
#include <thrust/sort.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr unsigned COLS=57, CURL=1760, ROWS=96800, TERMS=64528;
struct Entry { uint64_t key; uint32_t column,reserved,lane[6]; };
struct Descriptor {
  uint32_t column,candidate,system,input_rows,curl_rows,dr_rows;
  uint64_t curl_offset,dr_offset; uint8_t curl_sha[32],dr_sha[32];
};
struct Header {
  char magic[8]; uint32_t version,columns,nonzero_columns,reserved;
  uint64_t curl_rows,dr_rows; uint8_t hashes[6][32];
};
#pragma pack(push,1)
struct QfTerm { uint64_t key; int8_t coefficient; uint8_t pad[7]; uint32_t lane[6]; };
#pragma pack(pop)
struct Receipt {
  uint32_t invalid,output_rows,legacy_duplicates,legacy_key_order_descents;
  uint32_t legacy_value_mismatches,reference_mismatches,nonunit_terms;
  uint32_t sign_mutation_detected,row_mutation_detected;
  uint32_t corrected_residue_coordinates,corrected_support_coordinates;
};
struct NewHeader {
  char magic[8]; uint32_t version,columns; uint64_t rows;
  uint32_t output_coordinate_bits,free_spinor_shift,mask_shift,reserved;
};
static_assert(sizeof(Header)==232 && sizeof(Descriptor)==104);
static_assert(sizeof(Entry)==40 && sizeof(QfTerm)==40 && sizeof(NewHeader)==40);
void ck(cudaError_t e,const char* s) { if(e!=cudaSuccess) throw std::runtime_error(std::string(s)+": "+cudaGetErrorString(e)); }
std::vector<uint8_t> read(const std::string& p) {
  std::ifstream f(p,std::ios::binary|std::ios::ate);
  if(!f) throw std::runtime_error("open "+p);
  auto n=f.tellg(); if(n<0) throw std::runtime_error("size "+p);
  std::vector<uint8_t> b(static_cast<size_t>(n)); f.seekg(0);
  f.read(reinterpret_cast<char*>(b.data()),b.size()); if(!f) throw std::runtime_error("read "+p); return b;
}
template<class T> T* alloc(size_t n) { T* p=nullptr; ck(cudaMalloc(&p,n*sizeof(T)),"allocate"); return p; }
__host__ __device__ uint32_t prime(unsigned lane) {
  return lane/2==0?1073741783u:lane/2==1?1073741723u:1073741719u;
}
__device__ uint64_t old_key(uint32_t mask,uint32_t free,uint32_t row) {
  return (0xEull<<60)|(uint64_t(mask)<<16)|(uint64_t(free)<<11)|row;
}
__host__ __device__ uint64_t new_key(uint32_t mask,uint32_t free,uint32_t row) {
  return (0xEull<<60)|(uint64_t(mask)<<22)|(uint64_t(free)<<17)|row;
}
struct ByOutput {
  __host__ __device__ bool operator()(const QfTerm&a,const QfTerm&b)const {
    uint32_t x=a.key,y=b.key; return x<y || (x==y && a.key<b.key);
  }
};
__global__ void validate_qf(const QfTerm*t,Receipt*r) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=TERMS)return;
  auto a=t[i]; unsigned input=a.key>>32,output=uint32_t(a.key);
  if(input>=CURL||output>=ROWS||!a.coefficient) atomicAdd(&r->invalid,1u);
  if(i&&t[i-1].key>=a.key)atomicAdd(&r->invalid,1u);
  for(auto v:a.pad)if(v)atomicAdd(&r->invalid,1u);
  if(a.coefficient!=1&&a.coefficient!=-1)atomicAdd(&r->nonunit_terms,1u);
  for(unsigned k=0;k<6;k++){
    uint32_t p=prime(k);int z=(k%2)?a.coefficient:0;
    uint32_t expected=z<0?p-uint32_t(-z):uint32_t(z);
    if(a.lane[k]!=expected)atomicAdd(&r->invalid,1u);
  }
}
__global__ void index_qf(const QfTerm*t,uint32_t*begin,uint32_t*end) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=TERMS)return;
  unsigned row=uint32_t(t[i].key);
  if(i==0||uint32_t(t[i-1].key)!=row)begin[row]=i;
  if(i+1==TERMS||uint32_t(t[i+1].key)!=row)end[row]=i+1;
}
__global__ void row_flags(const uint32_t*end,uint32_t*indices,uint8_t*flags) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i<ROWS){indices[i]=i;flags[i]=end[i]!=0;}
}
__global__ void validate_descriptors(const Header*h,const Descriptor*d,Receipt*r) {
  unsigned c=threadIdx.x;if(c>=COLS)return;
  auto a=d[c];uint64_t ce=a.curl_offset+a.curl_rows,de=a.dr_offset+a.dr_rows;
  if(a.column!=30+c||a.candidate!=794+c||a.system!=(c<8?0:c<28?1:c<40?2:3)||
     ce>h->curl_rows||de>h->dr_rows||a.curl_rows>CURL||a.dr_rows>ROWS||
     (c==0&&(a.curl_offset||a.dr_offset))||
     (c+1<COLS&&(ce!=d[c+1].curl_offset||de!=d[c+1].dr_offset))||
     (c+1==COLS&&(ce!=h->curl_rows||de!=h->dr_rows)))atomicAdd(&r->invalid,1u);
}
__global__ void scatter_curl(const Entry*t,uint64_t n,const Descriptor*d,uint32_t*x,
                            uint32_t mask,uint32_t free,Receipt*r) {
  uint64_t i=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;
  auto a=t[i];unsigned row=a.key&2047u;
  if(a.column<30||a.column>=87||a.reserved||row>=CURL||
     a.key!=((0xDull<<60)|(uint64_t(mask)<<16)|(uint64_t(free)<<11)|row)){
    atomicAdd(&r->invalid,1u);return;
  }
  unsigned col=a.column-30;
  if(i<d[col].curl_offset||i>=d[col].curl_offset+d[col].curl_rows||
     (i>d[col].curl_offset&&t[i-1].key>=a.key)) {atomicAdd(&r->invalid,1u);return;}
  for(unsigned k=0;k<6;k++){
    if(a.lane[k]>=prime(k))atomicAdd(&r->invalid,1u);
    x[(col*CURL+row)*6+k]=a.lane[k];
  }
}
// All 57 columns and six residue lanes share one operator and one launch.
// One output per thread avoids scatter atomics and repeated modulo operations.
template<bool SignOnly=false>
__global__ void gather(const QfTerm*t,const uint32_t*begin,const uint32_t*end,
                       const uint32_t*active,unsigned nr,const uint32_t*x,uint32_t*y) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=COLS*nr*6)return;
  unsigned lane=i%6,z=i/6,a=z%nr,col=z/nr,row=active[a];uint32_t p=prime(lane);
  uint64_t sum=0;
  for(unsigned j=begin[row];j<end[row];j++){
    unsigned input=t[j].key>>32;int coef=t[j].coefficient;
    if(SignOnly)coef=coef<0?-1:1;
    uint32_t v=x[(col*CURL+input)*6+(lane^1u)];
    if((coef<0)^(lane%2==0))v=v?p-v:0;
    sum+=uint64_t(coef<0?-coef:coef)*v;
  }
  // <= TERMS*128*(max prime-1) < 2^54, without signed overflow.
  y[i]=sum%p;
}
__global__ void compare_correction(const uint32_t*good,const uint32_t*legacy,unsigned cells,Receipt*r) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=cells)return;
  bool a=false,b=false;
  for(unsigned k=0;k<6;k++){
    if(good[6*i+k]!=legacy[6*i+k])atomicAdd(&r->corrected_residue_coordinates,1u);
    a|=good[6*i+k]!=0;b|=legacy[6*i+k]!=0;
  }
  if(a!=b)atomicAdd(&r->corrected_support_coordinates,1u);
}
// Independent scatter reference, not used in production row assembly.
__global__ void reference(const QfTerm*t,const uint32_t*x,unsigned long long*y) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=COLS*TERMS)return;
  unsigned col=i/TERMS;auto a=t[i%TERMS];unsigned input=a.key>>32,row=uint32_t(a.key);
  for(unsigned lane=0;lane<6;lane++){
    uint32_t p=prime(lane),v=x[(col*CURL+input)*6+(lane^1u)];
    int coef=a.coefficient;if((coef<0)^(lane%2==0))v=v?p-v:0;
    atomicAdd(y+(uint64_t(col)*ROWS+row)*6+lane,uint64_t(coef<0?-coef:coef)*v);
  }
}
__global__ void compare_reference(const uint32_t*y,const unsigned long long*ref,
                                 const uint32_t*active,unsigned nr,Receipt*r) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=COLS*nr*6)return;
  unsigned lane=i%6,z=i/6,col=z/nr,row=active[z%nr];
  if(y[i]!=ref[(uint64_t(col)*ROWS+row)*6+lane]%prime(lane))atomicAdd(&r->reference_mismatches,1u);
}
__global__ void pack(const uint32_t*y,const uint32_t*active,unsigned nr,uint32_t mask,uint32_t free,
                    Entry*out,uint8_t*flags) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=COLS*nr)return;
  Entry a{};a.key=new_key(mask,free,active[i%nr]);a.column=88+i/nr;bool nz=false;
  for(unsigned lane=0;lane<6;lane++){a.lane[lane]=y[i*6+lane];nz|=a.lane[lane]!=0;}
  out[i]=a;flags[i]=nz;
}
__global__ void check_legacy(const Entry*good,unsigned n,const Entry*old,unsigned oldn,
                             uint32_t mask,uint32_t free,Receipt*r) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
  auto a=good[i];unsigned row=a.key&131071u;
  if(row>=ROWS||((a.key>>17)&31u)!=free||uint32_t(a.key>>22)!=mask||a.column<88||a.column>=145)
    atomicAdd(&r->invalid,1u);
  if(i && (good[i-1].column>a.column||(good[i-1].column==a.column&&good[i-1].key>=a.key)))atomicAdd(&r->invalid,1u);
  if(i>=oldn){atomicAdd(&r->legacy_value_mismatches,1u);return;}
  auto b=old[i];if(b.column+58!=a.column||b.key!=old_key(mask,free,row)||b.reserved)
    atomicAdd(&r->legacy_value_mismatches,1u);
  bool changed=false;for(unsigned k=0;k<6;k++){
    if(a.lane[k]!=b.lane[k])atomicAdd(&r->legacy_value_mismatches,1u);
    changed|=a.lane[k]!=0;
  }
  if(changed)atomicAdd(&r->sign_mutation_detected,1u);
  if(new_key(mask,free,row^1u)!=a.key)atomicAdd(&r->row_mutation_detected,1u);
}
__global__ void legacy_keys(const Entry*t,unsigned n,uint64_t*keys,Receipt*r) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
  keys[i]=(uint64_t(t[i].column-30)<<48)|(t[i].key&0x0000ffffffffffffull);
  if(i&&t[i-1].column==t[i].column&&t[i-1].key>t[i].key)atomicAdd(&r->legacy_key_order_descents,1u);
}
__global__ void duplicates(const uint64_t*k,unsigned n,Receipt*r) {
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>0&&i<n&&k[i-1]==k[i])atomicAdd(&r->legacy_duplicates,1u);
}
float elapsed(cudaEvent_t a,cudaEvent_t b){ck(cudaEventRecord(b),"event end");ck(cudaEventSynchronize(b),"event wait");float ms;ck(cudaEventElapsedTime(&ms,a,b),"event time");return ms;}

int main(int ac,char**av) {try {
  if(ac!=6)throw std::runtime_error("usage: row_repair QF BATCH MANIFEST_MASK FREE OUTPUT_PREFIX");
  auto wall=std::chrono::steady_clock::now();
  uint32_t mask=std::stoul(av[3],nullptr,0),free=std::stoul(av[4]);
  if(free>=32||__builtin_popcount(mask)!=16)throw std::runtime_error("interval type");
  auto qb=read(av[1]),bb=read(av[2]);
  if(qb.size()!=216+TERMS*sizeof(QfTerm)||bb.size()<sizeof(Header)+COLS*sizeof(Descriptor))throw std::runtime_error("input length");
  Header h{};memcpy(&h,bb.data(),sizeof(h));
  if(memcmp(h.magic,"Q1PCRB1\0",8)||h.version!=1||h.columns!=COLS||h.reserved||
     h.curl_rows>COLS*CURL||h.dr_rows>COLS*ROWS||
     bb.size()!=sizeof(Header)+COLS*sizeof(Descriptor)+(h.curl_rows+h.dr_rows)*sizeof(Entry))throw std::runtime_error("batch layout");
  ck(cudaSetDevice(0),"device");cudaEvent_t a,b;ck(cudaEventCreate(&a),"event");ck(cudaEventCreate(&b),"event");
  auto*r=alloc<Receipt>(1);ck(cudaMemset(r,0,sizeof(Receipt)),"receipt clear");
  auto*qt=alloc<QfTerm>(TERMS);auto*blob=alloc<uint8_t>(bb.size());
  ck(cudaMemcpy(qt,qb.data()+216,TERMS*sizeof(QfTerm),cudaMemcpyHostToDevice),"operator upload");
  ck(cudaMemcpy(blob,bb.data(),bb.size(),cudaMemcpyHostToDevice),"batch upload");
  validate_qf<<<(TERMS+255)/256,256>>>(qt,r);
  const auto*dh=reinterpret_cast<const Header*>(blob);
  const auto*dd=reinterpret_cast<const Descriptor*>(blob+sizeof(Header));
  const auto*curl=reinterpret_cast<const Entry*>(blob+sizeof(Header)+COLS*sizeof(Descriptor));const auto*old=curl+h.curl_rows;
  validate_descriptors<<<1,64>>>(dh,dd,r);
  auto*x=alloc<uint32_t>(COLS*CURL*6);ck(cudaMemset(x,0,COLS*CURL*6*4),"curl clear");
  if(h.curl_rows)scatter_curl<<<(h.curl_rows+255)/256,256>>>(curl,h.curl_rows,dd,x,mask,free,r);
  Receipt hr{};ck(cudaMemcpy(&hr,r,sizeof(hr),cudaMemcpyDeviceToHost),"input gates");if(hr.invalid)throw std::runtime_error("input validation");
  ck(cudaEventRecord(a),"index start");
  thrust::sort(thrust::device_pointer_cast(qt),thrust::device_pointer_cast(qt+TERMS),ByOutput{});
  auto*begin=alloc<uint32_t>(ROWS);auto*end=alloc<uint32_t>(ROWS);ck(cudaMemset(end,0,ROWS*4),"index clear");
  index_qf<<<(TERMS+255)/256,256>>>(qt,begin,end);
  auto*indices=alloc<uint32_t>(ROWS);auto*active=alloc<uint32_t>(ROWS);auto*rf=alloc<uint8_t>(ROWS);auto*nrdev=alloc<uint32_t>(1);
  row_flags<<<(ROWS+255)/256,256>>>(end,indices,rf);size_t tempbytes=0;
  ck(cub::DeviceSelect::Flagged(nullptr,tempbytes,indices,rf,active,nrdev,ROWS),"index sizing");
  auto*temp=alloc<uint8_t>(tempbytes);ck(cub::DeviceSelect::Flagged(temp,tempbytes,indices,rf,active,nrdev,ROWS),"index select");
  unsigned nr;ck(cudaMemcpy(&nr,nrdev,4,cudaMemcpyDeviceToHost),"row count");if(!nr)throw std::runtime_error("empty QF operator");
  float indexms=elapsed(a,b);auto*y=alloc<uint32_t>(COLS*nr*6);
  unsigned bestblock=0;float bestms=1e30f;std::vector<float> trial;
  for(unsigned block:{128u,256u,512u}) {
    gather<><<<(COLS*nr*6+block-1)/block,block>>>(qt,begin,end,active,nr,x,y);
    ck(cudaEventRecord(a),"benchmark start");
    for(unsigned j=0;j<20;j++)gather<><<<(COLS*nr*6+block-1)/block,block>>>(qt,begin,end,active,nr,x,y);
    float ms=elapsed(a,b)/20;trial.push_back(ms);if(ms<bestms){bestms=ms;bestblock=block;}
  }
  gather<><<<(COLS*nr*6+bestblock-1)/bestblock,bestblock>>>(qt,begin,end,active,nr,x,y);
  auto*ref=alloc<unsigned long long>(uint64_t(COLS)*ROWS*6);ck(cudaMemset(ref,0,uint64_t(COLS)*ROWS*6*8),"reference clear");
  ck(cudaEventRecord(a),"reference start");reference<<<(COLS*TERMS+255)/256,256>>>(qt,x,ref);float refms=elapsed(a,b);
  compare_reference<<<(COLS*nr*6+255)/256,256>>>(y,ref,active,nr,r);ck(cudaFree(ref),"reference free");
  auto*raw=alloc<Entry>(COLS*nr);auto*out=alloc<Entry>(COLS*nr);auto*flags=alloc<uint8_t>(COLS*nr);auto*count=alloc<uint32_t>(1);
  ck(cudaEventRecord(a),"packing start");pack<<<(COLS*nr+255)/256,256>>>(y,active,nr,mask,free,raw,flags);
  size_t packbytes=0;ck(cub::DeviceSelect::Flagged(nullptr,packbytes,raw,flags,out,count,COLS*nr),"packing sizing");
  auto*pt=alloc<uint8_t>(packbytes);ck(cub::DeviceSelect::Flagged(pt,packbytes,raw,flags,out,count,COLS*nr),"packing");
  unsigned n;ck(cudaMemcpy(&n,count,4,cudaMemcpyDeviceToHost),"output count");float packms=elapsed(a,b);
  // Replay the known legacy sign-only arithmetic separately. Never require
  // corrected coefficients to agree with an implementation that drops |c|.
  auto*ly=alloc<uint32_t>(COLS*nr*6);auto*lo=alloc<Entry>(COLS*nr);
  gather<true><<<(COLS*nr*6+bestblock-1)/bestblock,bestblock>>>(qt,begin,end,active,nr,x,ly);
  compare_correction<<<(COLS*nr+255)/256,256>>>(y,ly,COLS*nr,r);
  pack<<<(COLS*nr+255)/256,256>>>(ly,active,nr,mask,free,raw,flags);
  ck(cub::DeviceSelect::Flagged(pt,packbytes,raw,flags,lo,count,COLS*nr),"legacy packing");
  unsigned ln;ck(cudaMemcpy(&ln,count,4,cudaMemcpyDeviceToHost),"legacy count");
  if(ln)check_legacy<<<(ln+255)/256,256>>>(lo,ln,old,h.dr_rows,mask,free,r);
  if(h.dr_rows){auto*k=alloc<uint64_t>(h.dr_rows);legacy_keys<<<(h.dr_rows+255)/256,256>>>(old,h.dr_rows,k,r);
    thrust::sort(thrust::device_pointer_cast(k),thrust::device_pointer_cast(k+h.dr_rows));duplicates<<<(h.dr_rows+255)/256,256>>>(k,h.dr_rows,r);ck(cudaFree(k),"keys free");}
  ck(cudaMemcpy(&hr,r,sizeof(hr),cudaMemcpyDeviceToHost),"result gates");
  if(hr.invalid||hr.reference_mismatches||hr.legacy_value_mismatches||ln!=h.dr_rows||
     (n&&(!hr.sign_mutation_detected||!hr.row_mutation_detected)))throw std::runtime_error("output gates invalid="+std::to_string(hr.invalid)+" reference="+std::to_string(hr.reference_mismatches)+" legacy="+std::to_string(hr.legacy_value_mismatches)+" oldrows="+std::to_string(h.dr_rows)+" newrows="+std::to_string(n)+" nonunit="+std::to_string(hr.nonunit_terms)+" duplicates="+std::to_string(hr.legacy_duplicates));
  std::vector<Entry> host(n);if(n)ck(cudaMemcpy(host.data(),out,uint64_t(n)*sizeof(Entry),cudaMemcpyDeviceToHost),"output download");
  NewHeader nh{};memcpy(nh.magic,"Q2GRB2\0\0",8);nh.version=2;nh.columns=COLS;nh.rows=n;nh.output_coordinate_bits=17;nh.free_spinor_shift=17;nh.mask_shift=22;
  std::string prefix=av[5];std::ofstream f(prefix+".bin",std::ios::binary);f.write(reinterpret_cast<char*>(&nh),sizeof(nh));f.write(reinterpret_cast<char*>(host.data()),host.size()*sizeof(Entry));f.close();if(!f)throw std::runtime_error("payload write");
  double secs=std::chrono::duration<double>(std::chrono::steady_clock::now()-wall).count();
  std::ofstream j(prefix+".json");
  j<<"{\n\"schema\":\"q2-graviton-qf-row-repair-v1\",\n\"passed\":true,\n\"complete_coupled_residual\":false,\n"
   <<"\"mask\":"<<mask<<",\"free_spinor\":"<<free<<",\"columns\":57,\"output_rows\":"<<n<<",\n"
   <<"\"active_operator_rows\":"<<nr<<",\"legacy_duplicate_keys\":"<<hr.legacy_duplicates<<",\"legacy_key_order_descents\":"<<hr.legacy_key_order_descents<<",\n"
   <<"\"legacy_sign_only_replay_mismatches\":"<<hr.legacy_value_mismatches<<",\"independent_reference_mismatches\":"<<hr.reference_mismatches<<",\"nonunit_operator_terms\":"<<hr.nonunit_terms<<",\n"
   <<"\"corrected_residue_coordinates\":"<<hr.corrected_residue_coordinates<<",\"corrected_support_coordinates\":"<<hr.corrected_support_coordinates<<",\n"
   <<"\"nonzero_rows_sign_mutation_sensitive\":"<<hr.sign_mutation_detected<<",\"row_key_mutation_sensitive\":"<<hr.row_mutation_detected<<",\n"
   <<"\"gpu_ms\":{\"index\":"<<indexms<<",\"gather_block128\":"<<trial[0]<<",\"gather_block256\":"<<trial[1]<<",\"gather_block512\":"<<trial[2]<<",\"scatter_reference\":"<<refms<<",\"pack\":"<<packms<<"},\n"
   <<"\"selected_block\":"<<bestblock<<",\"wall_seconds\":"<<secs<<",\n"
   <<"\"boundary\":\"One frozen interval at null momentum. Repaired derivative-Riemann row encoding, full signed operator magnitudes, and q1 global columns 88..144. Corrected coefficients match independent GPU scatter. Separate sign-only replay reproduces the saved sequence. Not a q2 rank, global identity, or rational reconstruction.\"\n}\n";
  j.close();if(!j)throw std::runtime_error("report write");
  std::cout<<"passed=true rows="<<n<<" legacy_duplicate_keys="<<hr.legacy_duplicates<<" gather_ms="<<bestms<<" wall="<<secs<<"\n";
  return 0;
}catch(const std::exception&e){std::cerr<<"ROW_REPAIR_FAIL "<<e.what()<<"\n";return 1;}}
