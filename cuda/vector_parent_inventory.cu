// B5 scalar/vector/spinor tensor preflight via signed shifted Weyl orbits.
// This counts Lorentz channels. It does not construct a prepotential.
#include <cuda_runtime.h>
#include <climits>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace vecinv {
constexpr int TARGETS=9;
struct Row {int level,a[5],multiplicity;};
struct Stats {unsigned bad,rows,controls;unsigned long long dimension_checks;};
struct Term {int a[5],multiplicity;};
__device__ int targets[TARGETS][5]={{0,0,0,0,0},{1,0,0,0,0},{0,1,0,0,0},{2,0,0,0,0},{0,0,1,0,0},{0,0,0,0,1},{1,0,0,0,1},{1,1,0,0,0},{1,0,0,0,2}};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T*alloc(size_t n){T*p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ long long gcd(long long a,long long b){while(b){long long r=a%b;a=b;b=r;}return a;}
__device__ long long dimension(const int* a,Stats* stats){
    long long y[5],rho[5]={9,7,5,3,1},num[25],den[25];int n=0;
    for(int i=0;i<5;++i){y[i]=a[4]+rho[i];for(int j=i;j<4;++j)y[i]+=2*a[j];num[n]=y[i];den[n++]=rho[i];}
    for(int i=0;i<5;++i)for(int j=i+1;j<5;++j){num[n]=y[i]-y[j];den[n++]=rho[i]-rho[j];num[n]=y[i]+y[j];den[n++]=rho[i]+rho[j];}
    for(int i=0;i<25;++i)for(int j=0;j<25;++j){long long g=gcd(num[i],den[j]);num[i]/=g;den[j]/=g;}
    long long d=1;for(int i=0;i<25;++i){if(den[i]!=1||num[i]<=0||d>LLONG_MAX/num[i]){atomicAdd(&stats->bad,1u);return 0;}d*=num[i];}return d;
}
__device__ bool equal(const int*a,const int*b){for(int i=0;i<5;++i)if(a[i]!=b[i])return false;return true;}
__device__ int shifted(const int* a,int family,int weight,int* result){
    int y[5],sign=1;for(int i=0;i<5;++i){y[i]=a[4]+9-2*i;for(int j=i;j<4;++j)y[i]+=2*a[j];
        if(family==1&&weight<10&&weight/2==i)y[i]+=(weight%2)?-2:2;
        if(family==2)y[i]+=(weight&(1<<i))?1:-1;
        if(y[i]==0)return 0;if(y[i]<0){y[i]=-y[i];sign=-sign;}}
    for(int i=0;i<5;++i)for(int j=i+1;j<5;++j){if(y[i]==y[j])return 0;if(y[i]<y[j]){int t=y[i];y[i]=y[j];y[j]=t;sign=-sign;}}
    for(int i=0;i<4;++i)result[i]=(y[i]-y[i+1]-2)/2;result[4]=y[4]-1;return sign;
}
__global__ void inventory(const Row* rows,int n,Term* output,unsigned long long* dimensions,int* counts,Stats* stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3*n)return;int family=x/n,r=x%n;Row row=rows[r];
    int weights=family==0?1:family==1?11:32;Term terms[32]{};
    for(int w=0;w<weights;++w)terms[w].multiplicity=shifted(row.a,family,w,terms[w].a);
    // Combine coincident Weyl images before requiring nonnegative multiplicity.
    for(int w=0;w<weights;++w)if(terms[w].multiplicity)for(int j=w+1;j<weights;++j)
        if(terms[j].multiplicity&&equal(terms[w].a,terms[j].a)){terms[w].multiplicity+=terms[j].multiplicity;terms[j].multiplicity=0;}
    long long sum=0;
    for(int w=0;w<weights;++w){Term t=terms[w];if(t.multiplicity<0){atomicAdd(&stats->bad,1u);continue;}
        if(t.multiplicity){for(int i=0;i<5;++i)if(t.a[i]<0)atomicAdd(&stats->bad,1u);
            long long d=dimension(t.a,stats);sum+=d*t.multiplicity;
            for(int i=0;i<TARGETS;++i)if(equal(t.a,targets[i]))atomicAdd(&counts[(family*33+row.level)*TARGETS+i],row.multiplicity*t.multiplicity);}
        output[(x*32)+w]=t;
    }
    long long source=dimension(row.a,stats),factor=family==0?1:family==1?11:32;
    if(sum!=factor*source)atomicAdd(&stats->bad,1u);if(sum!=factor*source+1)atomicAdd(&stats->controls,1u);
    atomicAdd(&dimensions[family*33+row.level],(unsigned long long)(sum*row.multiplicity));atomicAdd(&stats->rows,1u);atomicAdd(&stats->dimension_checks,1ull);
}
__global__ void validate(const unsigned long long* dimensions,const unsigned long long* expected,const int* counts,Stats*stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<99){int family=x/33;unsigned long long f=family==0?1:family==1?11:32;if(dimensions[x]!=f*expected[x%33])atomicAdd(&stats->bad,1u);atomicAdd(&stats->dimension_checks,1ull);}
    if(x==0){
        int checks[][4]={{0,16,3,1},{0,17,6,1},{0,16,4,2},{0,16,7,0},{0,16,8,3},
                        {1,16,3,2},{1,17,6,6},{1,16,4,3},
                        {2,17,0,2},{2,17,2,5},{2,17,3,2},{2,17,4,8},{2,18,5,5},{2,18,6,8}};
        for(auto& c:checks)if(counts[(c[0]*33+c[1])*TARGETS+c[2]]!=c[3])atomicAdd(&stats->bad,1u);
        int a[5]={1,1,0,0,0},b[5]={1,0,0,0,2};if(dimension(a,stats)!=429||dimension(b,stats)!=4290)atomicAdd(&stats->bad,1u);
    }
}
}
int main(int argc,char**argv){using namespace vecinv;try{
    if(argc!=3)throw std::runtime_error("usage: vector_inventory INPUT OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream in(argv[1],std::ios::binary);char magic[8];int n;in.read(magic,8);in.read((char*)&n,4);if(!in||std::string(magic,8)!="VECINV01"||n<=0||n>10000)throw std::runtime_error("input header");
    std::vector<Row> rows(n);unsigned long long expected[33];in.read((char*)rows.data(),n*sizeof(Row));in.read((char*)expected,sizeof(expected));if(!in)throw std::runtime_error("input truncated");
    auto*r=alloc<Row>(n);auto*e=alloc<unsigned long long>(33);auto*o=alloc<Term>(3*n*32);auto*d=alloc<unsigned long long>(99);auto*c=alloc<int>(99*TARGETS);auto*s=alloc<Stats>(1);
    ck(cudaMemcpy(r,rows.data(),n*sizeof(Row),cudaMemcpyHostToDevice));ck(cudaMemcpy(e,expected,sizeof(expected),cudaMemcpyHostToDevice));
    inventory<<<(3*n+127)/128,128>>>(r,n,o,d,c,s);validate<<<1,128>>>(d,e,c,s);ck(cudaGetLastError());
    Stats value{};int counts[99*TARGETS];unsigned long long dims[99];ck(cudaMemcpy(&value,s,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(counts,c,sizeof(counts),cudaMemcpyDeviceToHost));ck(cudaMemcpy(dims,d,sizeof(dims),cudaMemcpyDeviceToHost));
    bool passed=!value.bad&&value.rows==unsigned(3*n)&&value.controls==unsigned(3*n);
    std::vector<Term> terms(3*n*32);ck(cudaMemcpy(terms.data(),o,terms.size()*sizeof(Term),cudaMemcpyDeviceToHost));
    std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("VECPAR01",8);bin.write((char*)&n,4);bin.write((char*)&value,sizeof(value));bin.write((char*)counts,sizeof(counts));bin.write((char*)dims,sizeof(dims));bin.write((char*)terms.data(),terms.size()*sizeof(Term));bin.close();
    std::ofstream out(argv[2]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"input_rows\":"<<n<<",\"dimension_checks\":"<<value.dimension_checks<<",\"mutation_controls\":"<<value.controls<<",\"bad\":"<<value.bad<<",\"level16_torsion_counts\":[";
    for(int f=0;f<3;++f)out<<(f?",":"")<<"{\"family\":"<<f<<",\"429\":"<<counts[(f*33+16)*TARGETS+7]<<",\"4290\":"<<counts[(f*33+16)*TARGETS+8]<<"}";
    out<<"],\"counts_family_level_target\":[";for(int i=0;i<99*TARGETS;++i)out<<(i?",":"")<<counts[i];
    out<<"],\"prototype_only\":true,\"coefficient_arithmetic_on_gpu\":true,\"prepotential_constructed\":false,\"supersymmetry_maps_constructed\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");
    printf("passed=%d bad=%u dimension_checks=%llu vector429=%d vector4290=%d\n",passed,value.bad,value.dimension_checks,counts[(33+16)*TARGETS+7],counts[(33+16)*TARGETS+8]);ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
