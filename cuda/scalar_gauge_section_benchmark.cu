// Small exact Clifford/exterior benchmark for the scalar gauge construction.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace gauge_benchmark {
struct Step {int to,sign;};
struct Result {unsigned closure_bad,constraint_bad,intertwining_bad,gauge_bad,
    section_bad,active_section_bad,radical_section_nonzeros,section_mutation,
    socle_image_bad,ranks[4][3];};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* alloc(size_t n){T* p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ Step left(int i,Step v){int sign=1-2*(__popc(unsigned(v.to)&((1u<<i)-1))&1);
    if(v.to&(1<<i))sign*=i==0?1:i==1?-1:0;return {v.to^(1<<i),v.sign*sign};}
__device__ Step product(int a,int b){Step v{b,1};for(int i=4;i>=0;--i)if(a&(1<<i))v=left(i,v);return v;}
__device__ Step physical(int a,int spin){Step v{spin,1};for(int i=1;i>=0;--i)if(a&(1<<i)){
    if(i==1&&!v.to)v.sign=-v.sign;v.to=1-v.to;}return v;}
__device__ int f(int row,int col){if((col>>2)!=3)return 0;auto v=physical(col&3,0);return v.to==row?v.sign:0;}
__device__ int l2(int row,int col){if((row>>2)!=3)return 0;int word=row&3;auto v=physical(word,col);
    return v.to==0?v.sign*(word==2?-1:1):0;}
__device__ int pq(int a,int row,int col){if(a>=2)return 0;auto v=physical(1<<a,col);return v.to==row?v.sign:0;}
__global__ void build(int* q,int* fm,int* lm,int* km){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<5120){int a=x/1024,row=(x/32)%32,col=x%32;auto v=left(a,{col,1});q[x]=v.to==row?v.sign:0;}
    if(x<64){fm[x]=f(x/32,x%32);lm[x]=l2(x/2,x%2);}
    if(x<4096){int row=x/128,col=x%128,a=col/4,gen=col%4,z=0;
        if(gen==0){auto v=product(a,12);if(v.to==row)z+=v.sign;v=product(a,15);if(v.to==row)z+=v.sign;}
        else {int term=gen==1?20:gen==2?24:28;auto v=product(a,term);if(v.to==row)z=(gen==3?1:2)*v.sign;}
        km[x]=z;}
}
__global__ void checks(const int* q,const int* fm,const int* lm,const int* km,Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<25*1024){int a=x/(5*1024),b=(x/1024)%5,row=(x/32)%32,col=x%32,z=0;
        for(int k=0;k<32;++k)z+=q[(a*32+row)*32+k]*q[(b*32+k)*32+col]+q[(b*32+row)*32+k]*q[(a*32+k)*32+col];
        int metric=a==0?1:a==1?-1:0;if(z!=2*metric*int(a==b&&row==col))atomicAdd(&r->closure_bad,1u);}
    if(x<5*2*32){int a=x/64,row=(x/32)%2,col=x%32,z=0;
        for(int k=0;k<32;++k)z+=fm[row*32+k]*q[(a*32+k)*32+col];
        for(int k=0;k<2;++k)z-=pq(a,row,k)*fm[k*32+col];
        if(__popc(unsigned(col>>2))>=2&&z)atomicAdd(&r->intertwining_bad,1u);}
    if(x<2*128){int row=x/128,col=x%128,z=0;for(int k=0;k<32;++k)z+=fm[row*32+k]*km[k*128+col];
        if(z)atomicAdd(&r->gauge_bad,1u);}
    if(x<4096&&__popc(unsigned((x/128)>>2))<2&&km[x])atomicAdd(&r->constraint_bad,1u);
    if(x<4){int row=x/2,col=x%2,z=0,mutation=0;
        for(int k=0;k<32;++k){z+=fm[row*32+k]*lm[k*2+col];int value=lm[k*2+col];if(k==15&&col==0)value=-value;mutation+=fm[row*32+k]*value;}
        if(z!=2*int(row==col))atomicAdd(&r->section_bad,1u);
        if(mutation!=2*int(row==col))atomicAdd(&r->section_mutation,1u);}
    if(x<5*32*2){int a=x/64,row=(x/2)%32,col=x%2,z=0;
        for(int k=0;k<32;++k)z+=q[(a*32+row)*32+k]*lm[k*2+col];
        for(int k=0;k<2;++k)z-=lm[row*2+k]*pq(a,k,col);
        if(a<2&&z)atomicAdd(&r->active_section_bad,1u);
        if(a>=2&&z)atomicAdd(&r->radical_section_nonzeros,1u);}
    if(x<64&&(x%32)>>2==7&&fm[x])atomicAdd(&r->socle_image_bad,1u);
}
__global__ void grams(const int* q,const int* km,int64_t* gram){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=4096)return;
    int kind=x/1024,row=(x/32)%32,col=x%32;int64_t z=0;
    if(kind<2){for(int k=0;k<128;++k)if(kind==0||k%4!=0)z+=int64_t(km[row*128+k])*km[col*128+k];}
    else if(kind==2){for(int a=2;a<5;++a)for(int k=0;k<32;++k)z+=q[(a*32+k)*32+row]*q[(a*32+k)*32+col];}
    else {for(int a=2;a<5;++a)for(int b=a+1;b<5;++b){auto u=product((1<<a)|(1<<b),row),v=product((1<<a)|(1<<b),col);if(u.to==v.to)z+=u.sign*v.sign;}}
    gram[x]=z;
}
__device__ unsigned power(unsigned a,unsigned b,unsigned p){unsigned z=1;while(b){if(b&1)z=uint64_t(z)*a%p;a=uint64_t(a)*a%p;b>>=1;}return z;}
__global__ void rank(const int64_t* grams,unsigned* work,Result* r){
    int kind=blockIdx.x/3,prime=blockIdx.x%3,lane=threadIdx.x;
    unsigned p=prime==0?1073741783u:prime==1?1073741723u:1073741719u;auto* a=work+blockIdx.x*1024;
    __shared__ unsigned count,pivot,inv,factors[32];
    for(int x=lane;x<1024;x+=128){int64_t v=grams[kind*1024+x]%int64_t(p);a[x]=v<0?v+p:v;}
    if(!lane)count=0;__syncthreads();
    for(int j=0;j<32;++j){if(!lane){pivot=count;while(pivot<32&&!a[pivot*32+j])++pivot;}__syncthreads();if(pivot==32){__syncthreads();continue;}
        if(lane<32){unsigned v=a[count*32+lane];a[count*32+lane]=a[pivot*32+lane];a[pivot*32+lane]=v;}__syncthreads();
        if(!lane)inv=power(a[count*32+j],p-2,p);__syncthreads();
        if(lane<32)factors[lane]=uint64_t(a[lane*32+j])*inv%p;__syncthreads();
        for(int x=lane;x<1024;x+=128){int row=x/32,col=x%32;if(row>int(count)&&col>=j)a[x]=(uint64_t(a[x])+p-uint64_t(factors[row])*a[count*32+col]%p)%p;}
        __syncthreads();if(!lane)++count;__syncthreads();}
    if(!lane)r->ranks[kind][prime]=count;
}
}
int main(int argc,char** argv){using namespace gauge_benchmark;try{
    if(argc!=2)throw std::runtime_error("usage: gauge_benchmark OUTPUT.json");
    auto* q=alloc<int>(5120);auto* f=alloc<int>(64);auto* l=alloc<int>(64);auto* k=alloc<int>(4096);
    auto* gram=alloc<int64_t>(4096);auto* work=alloc<unsigned>(12*1024);auto* r=alloc<Result>(1);
    build<<<20,256>>>(q,f,l,k);checks<<<100,256>>>(q,f,l,k,r);grams<<<16,256>>>(q,k,gram);rank<<<12,128>>>(gram,work,r);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("closure=%u constraint=%u intertwining=%u gauge=%u section=%u active_section=%u radical_section=%u mutation=%u socle_image=%u\n",
      h.closure_bad,h.constraint_bad,h.intertwining_bad,h.gauge_bad,h.section_bad,h.active_section_bad,h.radical_section_nonzeros,h.section_mutation,h.socle_image_bad);
    for(int i=0;i<4;++i)printf("rank[%d]=%u,%u,%u\n",i,h.ranks[i][0],h.ranks[i][1],h.ranks[i][2]);
    if(h.closure_bad||h.constraint_bad||h.intertwining_bad||h.gauge_bad||h.section_bad||h.active_section_bad||h.radical_section_nonzeros!=4||h.section_mutation!=1||h.socle_image_bad)throw std::runtime_error("benchmark identity gate");
    for(int p=0;p<3;++p)if(h.ranks[0][p]!=14||h.ranks[1][p]!=12||h.ranks[2][p]!=28||h.ranks[3][p]!=16)throw std::runtime_error("benchmark rank gate");
    std::ofstream payload(std::string(argv[1])+".bin",std::ios::binary);payload.write("GAUGBM01",8);
    for(auto entry:std::vector<std::pair<int*,size_t>>{{q,5120},{f,64},{l,64},{k,4096}}){std::vector<int> data(entry.second);ck(cudaMemcpy(data.data(),entry.first,data.size()*4,cudaMemcpyDeviceToHost));payload.write((char*)data.data(),data.size()*4);}payload.close();
    std::ofstream report(std::string(argv[1])+".tmp");report<<"{\"schema\":\"scalar-gauge-section-benchmark-v1\",\"passed\":true,\"ambient_dimension\":32,\"constrained_dimension\":16,\"physical_dimension\":2,\"gauge_ranks\":[14,14,14],\"missing_generator_ranks\":[12,12,12],\"radical_constraint_ranks\":[28,28,28],\"pair_constraint_ranks\":[16,16,16],\"identity_residuals\":0,\"active_section_residuals\":0,\"radical_section_nonzeros\":4,\"section_mutation_residuals\":1,\"scope\":\"Exact Cl(1,1) tensor exterior-three benchmark: complete gauge image, active-only section, and non-splitting. Not an 11D component-matrix replay.\"}\n";
    report.close();if(!payload||!report||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("output write");ck(cudaDeviceReset());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
