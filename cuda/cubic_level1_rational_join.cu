// Exact equality across the original 64-column and validated 32-column layouts.
#include "physical_section_generator_types.cuh"
#include <climits>
namespace cubic_join {
constexpr int O=187,ROWS=462,COLS=9075;
constexpr size_t COUNT=size_t(O)*ROWS*COLS;
struct Stats {unsigned bad,max_scale;unsigned long long checked,controls,first_bad;};
__global__ void initialize(Stats* stats){stats->first_bad=ULLONG_MAX;}
__global__ void scatter(int first,int batch,const int32_t* input,const long long* denominator,
                        int32_t* output,long long* denominators){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(x<size_t(O)*ROWS*batch){int row=x/batch,j=x%batch;output[size_t(row)*COLS+first+j]=input[x];}
    if(x<batch)denominators[first+x]=*denominator;
}
__global__ void scales(const long long* a,const long long* b,long long* sa,long long* sb,Stats* stats){
    int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=COLS)return;
    if(a[j]<=0||b[j]<=0){atomicAdd(&stats->bad,1u);return;}
    long long x=a[j],y=b[j];while(y){long long r=x%y;x=y;y=r;}
    long long left=b[j]/x,right=a[j]/x;
    if(left>INT_MAX||right>INT_MAX){atomicAdd(&stats->bad,1u);return;}
    sa[j]=left;sb[j]=right;atomicMax(&stats->max_scale,unsigned(left));atomicMax(&stats->max_scale,unsigned(right));
}
__global__ void compare(const int32_t* a,const int32_t* b,const long long* sa,const long long* sb,Stats* stats){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=COUNT)return;int j=x%COLS;
    // int32 numerators times a checked positive <=INT_MAX factor fit int64.
    long long left=static_cast<long long>(a[x])*sa[j],right=static_cast<long long>(b[x])*sb[j];
    if(left!=right){atomicAdd(&stats->bad,1u);atomicMin(&stats->first_bad,(unsigned long long)x);}
    unsigned mask=__activemask(),control=__ballot_sync(mask,(static_cast<long long>(a[x])+1)*sa[j]!=right);
    if((threadIdx.x&31)==__ffs(mask)-1){atomicAdd(&stats->checked,(unsigned long long)__popc(mask));atomicAdd(&stats->controls,(unsigned long long)__popc(control));}
}
}
int main(int argc,char** argv){using namespace cubic_join;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=4)throw std::runtime_error("usage: cubic_join ORIGINAL VALIDATED OUTPUT");
    auto* a=alloc<int32_t>(COUNT);auto* b=alloc<int32_t>(COUNT);auto* da=alloc<long long>(COLS);auto* db=alloc<long long>(COLS);auto* sa=alloc<long long>(COLS);auto* sb=alloc<long long>(COLS);auto* stats=alloc<Stats>(1);
    initialize<<<1,1>>>(stats);
    auto load=[&](const char* file,int32_t* data,long long* denominators){
        std::ifstream stream(file,std::ios::binary);char magic[8];int header[4];stream.read(magic,8);stream.read((char*)header,16);bool mixed=std::string(magic,8)=="WFCUBG02";
        if(!stream||(!mixed&&std::string(magic,8)!="WFCUBG01")||header[0]!=1||header[1]!=O||header[2]!=0||header[3]!=COLS)throw std::runtime_error("layout");
        for(int first=0;first<COLS;){int rec[3]={0,0,4};long long denominator;stream.read((char*)rec,mixed?12:8);stream.read((char*)&denominator,8);if(!stream||rec[0]!=first||rec[1]<1||first+rec[1]>COLS||rec[2]!=4||denominator<=0)throw std::runtime_error("chunk");
            size_t n=size_t(O)*ROWS*rec[1];std::vector<int32_t> host(n);stream.read((char*)host.data(),n*4);if(!stream)throw std::runtime_error("truncated");auto* block=alloc<int32_t>(n);auto* den=alloc<long long>(1);ck(cudaMemcpy(block,host.data(),n*4,cudaMemcpyHostToDevice));ck(cudaMemcpy(den,&denominator,8,cudaMemcpyHostToDevice));scatter<<<(n+127)/128,128>>>(first,rec[1],block,den,data,denominators);ck(cudaFree(block));ck(cudaFree(den));first+=rec[1];
        }
    };
    auto no_shared=[](auto kernel){cudaFuncAttributes attributes{};ck(cudaFuncGetAttributes(&attributes,kernel));if(attributes.sharedSizeBytes)throw std::runtime_error("shared memory");};
    no_shared(initialize);no_shared(scatter);no_shared(scales);no_shared(compare);
    load(argv[1],a,da);load(argv[2],b,db);scales<<<(COLS+127)/128,128>>>(da,db,sa,sb,stats);ck(cudaGetLastError());Stats value{};ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));if(value.bad)throw std::runtime_error("denominator scale bound");
    compare<<<(COUNT+127)/128,128>>>(a,b,sa,sb,stats);ck(cudaGetLastError());ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));bool passed=!value.bad&&value.checked==COUNT&&value.controls==COUNT;
    printf("passed=%d bad=%u coefficients=%llu controls=%llu max_scale=%u first_bad=%llu\n",passed,value.bad,value.checked,value.controls,value.max_scale,value.first_bad);
    std::ofstream bin(std::string(argv[3])+".bin",std::ios::binary);bin.write("CUBJOIN1",8);bin.write((char*)&value,sizeof(value));std::vector<long long> host(COLS);for(auto* ptr:{sa,sb}){ck(cudaMemcpy(host.data(),ptr,COLS*8,cudaMemcpyDeviceToHost));bin.write((char*)host.data(),COLS*8);}bin.close();
    std::ofstream out(argv[3]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"coefficient_comparisons\":"<<value.checked<<",\"wrong_numerator_controls\":"<<value.controls<<",\"max_denominator_scale\":"<<value.max_scale<<",\"shared_memory_kernels\":0,\"coefficient_arithmetic_on_gpu\":true}\n";out.close();if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
