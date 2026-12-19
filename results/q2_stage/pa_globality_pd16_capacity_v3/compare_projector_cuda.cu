// Compare a one-dimensional certified kernel after descriptor reordering.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
#pragma pack(push,1)
struct Header { char magic[8]; uint32_t u[19]; uint64_t q[5]; char source[8],target[8]; uint8_t sha[32]; };
struct Record { uint8_t momentum,spinor,length,coordinate[5]; uint32_t basis,offset; };
#pragma pack(pop)
void check(cudaError_t e) { if(e!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(e)); }
struct Data { Header h; std::vector<Record> records; std::vector<char> words; std::vector<int64_t> coefficients; };
Data read(const char* p) {
 Data d; std::ifstream f(p,std::ios::binary); f.read((char*)&d.h,sizeof(d.h));
 if(!f || d.h.u[9]!=1 || d.h.u[16]!=0 || !d.h.u[17] || d.h.u[18]!=0) throw std::runtime_error("uncertified or non-unit kernel");
 uint32_t n=d.h.u[7],w=0; f.read((char*)&w,4); d.records.resize(n); d.words.resize(w); d.coefficients.resize(n);
 f.read((char*)d.records.data(),n*sizeof(Record)); f.read(d.words.data(),w); f.read((char*)d.coefficients.data(),n*8ull);
 if(!f || f.peek()!=EOF) throw std::runtime_error("invalid payload size"); return d;
}
std::string key(const Data& d,uint32_t i) {
 auto r=d.records[i]; if(uint64_t(r.offset)+r.length>d.words.size()) throw std::runtime_error("word out of range");
 std::string k((const char*)&r,12); k.append(d.words.data()+r.offset,r.length); return k;
}
__global__ void compare(const int64_t* a,const int64_t* b,const uint32_t* permutation,uint32_t n,uint32_t* bad,bool mutation) {
 uint32_t i=blockIdx.x*blockDim.x+threadIdx.x; if(i>=n)return;
 uint64_t x=uint64_t(a[i]), y=uint64_t(b[permutation[i]]); if(mutation && i==0)y^=0x12345678ull;
 if(x!=y)atomicAdd(bad,1u); if(x!=uint64_t(0)-y)atomicAdd(bad+1,1u);
}
int main(int argc,char** argv) { try {
 if(argc!=3)throw std::runtime_error("usage: compare OLD NEW"); auto a=read(argv[1]), b=read(argv[2]);
 if(a.h.u[7]!=b.h.u[7] || std::memcmp(a.h.source,b.h.source,48)!=0)throw std::runtime_error("incompatible descriptors");
 for(int i=1;i<=16;++i)if(i!=11 && i!=12 && a.h.u[i]!=b.h.u[i])throw std::runtime_error("incompatible mathematical header");
 uint32_t n=a.h.u[7]; std::map<std::string,uint32_t> index; for(uint32_t i=0;i<n;++i)if(!index.emplace(key(b,i),i).second)throw std::runtime_error("duplicate descriptor");
 std::vector<uint32_t> permutation(n); for(uint32_t i=0;i<n;++i) { auto it=index.find(key(a,i)); if(it==index.end())throw std::runtime_error("descriptor mismatch"); permutation[i]=it->second; index.erase(it); }
 int64_t *da,*db; uint32_t *dp,*bad; check(cudaMalloc(&da,n*8ull));check(cudaMalloc(&db,n*8ull));check(cudaMalloc(&dp,n*4ull));check(cudaMalloc(&bad,8));
 check(cudaMemcpy(da,a.coefficients.data(),n*8ull,cudaMemcpyHostToDevice));check(cudaMemcpy(db,b.coefficients.data(),n*8ull,cudaMemcpyHostToDevice));check(cudaMemcpy(dp,permutation.data(),n*4ull,cudaMemcpyHostToDevice));
 uint32_t r[2];check(cudaMemset(bad,0,8));compare<<<(n+255)/256,256>>>(da,db,dp,n,bad,false);check(cudaMemcpy(r,bad,8,cudaMemcpyDeviceToHost));bool equal=!r[0]||!r[1];
 check(cudaMemset(bad,0,8));compare<<<(n+255)/256,256>>>(da,db,dp,n,bad,true);check(cudaMemcpy(r,bad,8,cudaMemcpyDeviceToHost));bool detected=r[0]&&r[1];
 std::cout<<"{\"domain\":"<<n<<",\"same_kernel_up_to_sign\":"<<(equal?"true":"false")<<",\"mutation_detected\":"<<(detected?"true":"false")<<"}\n";return equal&&detected?0:1;
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;} }
