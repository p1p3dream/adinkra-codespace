#include "scalar_theta14_reduced_source_library.cuh"
namespace zero14 {
using namespace source14;
constexpr int CAP=32,NROWS=128,DATA=CAP*NROWS,CH=113;
struct Stats {unsigned bad,eligible;unsigned long long checked,mutation,expected;};
__global__ void catalog(const int* keys,const int* active,const int* slots,const int* buckets,const int* rowkeys,Stats* r){
 int input=blockIdx.x*blockDim.x+threadIdx.x;if(input>=SOURCE)return;
 int key=keys[input],slot=slots[input];if(!active[input]||unsigned(key)>=32||unsigned(slot)>=CAP){atomicAdd(&r->bad,1u);return;}
 if(buckets[key*CAP+slot]!=input)atomicAdd(&r->bad,1u);atomicAdd(&r->eligible,1u);
 for(int q=84;q<NROWS;++q)if(key==rowkeys[q])atomicAdd(&r->expected,1ULL);
}
__global__ void verify(const int* keys,const int* buckets,const int* rowkeys,const int64_t* data,Stats* r){
 int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=44*CAP)return;int q=84+x/CAP,key=rowkeys[q];
 if(unsigned(key)>=32){atomicAdd(&r->bad,1u);return;}int input=buckets[key*CAP+x%CAP];if(unsigned(input)>=SOURCE)return;
 if(keys[input]!=key)atomicAdd(&r->bad,1u);int64_t value=data[112*DATA+q*CAP+x%CAP];
 if(value>=(1LL<<40)||value<=-(1LL<<40)){atomicAdd(&r->bad,1u);return;}
 atomicAdd(&r->checked,1ULL);if(value)atomicAdd(&r->bad,1u);if(value+1)atomicAdd(&r->mutation,1ULL);
}
}
int main(int argc,char** argv){using namespace zero14;try{
 ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=4)throw std::runtime_error("usage: zero_weyl BASIS TOP OUTPUT");
 auto load=[](const char* path,const char* magic,size_t off,void* dst,size_t bytes){std::ifstream f(path,std::ios::binary);char h[8];f.read(h,8);if(!f||std::string(h,8)!=magic)throw std::runtime_error("header");std::vector<char> v(bytes);f.seekg(off);f.read(v.data(),bytes);if(!f)throw std::runtime_error("read");ck(cudaMemcpy(dst,v.data(),bytes,cudaMemcpyHostToDevice));};
 auto* raw=alloc<int8_t>(12288);load(argv[1],"H1760MJ1",16392,raw,12288);
 auto* tuples=alloc<int>(18*SOURCE);auto* ids=alloc<int>(SOURCE);auto* lut=alloc<uint32_t>(1024);auto* keys=alloc<int>(SOURCE);auto* active=alloc<int>(SOURCE);auto* slots=alloc<int>(SOURCE);auto* buckets=alloc<int>(32*CAP);auto* rowkeys=alloc<int>(NROWS);auto* data=alloc<int64_t>(CH*DATA);
 size_t off=1816;load(argv[2],"TH14TOP2",off,tuples,18ULL*SOURCE*4);off+=18ULL*SOURCE*4;load(argv[2],"TH14TOP2",off,ids,SOURCE*4);off+=SOURCE*4;load(argv[2],"TH14TOP2",off,lut,4096);off+=4096;load(argv[2],"TH14TOP2",off,keys,SOURCE*4);off+=SOURCE*4;load(argv[2],"TH14TOP2",off,active,SOURCE*4);off+=SOURCE*4;load(argv[2],"TH14TOP2",off,slots,SOURCE*4);off+=SOURCE*4;load(argv[2],"TH14TOP2",off,buckets,32*CAP*4);off+=32*CAP*4+NROWS*4;load(argv[2],"TH14TOP2",off,rowkeys,NROWS*4);off+=NROWS*4;load(argv[2],"TH14TOP2",off,data,CH*DATA*8ULL);
 auto* g=alloc<Step>(352);auto* basis=alloc<full_susy::Stats>(1);auto* b=alloc<int>(33*33);auto* masks=alloc<uint32_t>(SOURCE);auto* source=alloc<source14::Result>(1);auto* stats=alloc<Stats>(1);
 auto no_shared=[](auto k){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,k));if(a.sharedSizeBytes)throw std::runtime_error("shared memory requires additional validation");};
 no_shared(full_susy::steps);no_shared(source14::binomial);no_shared(source14::masks);no_shared(catalog);no_shared(verify);
 full_susy::steps<<<4,256>>>(raw,raw+11264,g,basis);source14::binomial<<<1,1>>>(b);source14::masks<<<1,256>>>(tuples,ids,lut,keys,b,masks,source);catalog<<<1,256>>>(keys,active,slots,buckets,rowkeys,stats);verify<<<(44*CAP+255)/256,256>>>(keys,buckets,rowkeys,data,stats);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
 Stats h{};source14::Result hs{};full_susy::Stats hb{};ck(cudaMemcpy(&h,stats,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&hs,source,sizeof(hs),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&hb,basis,sizeof(hb),cudaMemcpyDeviceToHost));
 bool pass=!h.bad&&!hs.bad&&!hb.bad&&h.eligible==SOURCE&&h.checked&&h.checked==h.expected&&h.mutation==h.checked;
 printf("passed=%d bad=%u source=%u basis=%u eligible=%u checked=%llu expected=%llu mutation=%llu\n",pass,h.bad,hs.bad,hb.bad,h.eligible,h.checked,h.expected,h.mutation);
 std::ofstream out(argv[3]);out<<"{\"schema\":\"theta14-zero-weyl-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<h.bad<<",\"eligible\":"<<h.eligible<<",\"checked\":"<<h.checked<<",\"expected\":"<<h.expected<<",\"mutation\":"<<h.mutation<<",\"shared_memory_kernels\":0}\n";out.close();std::ofstream payload(std::string(argv[3])+".bin",std::ios::binary);payload.write("TH14ZW01",8);payload.write((char*)&h,sizeof(h));payload.write((char*)&hs,sizeof(hs));payload.write((char*)&hb,sizeof(hb));payload.close();if(!out||!payload)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;
 }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
