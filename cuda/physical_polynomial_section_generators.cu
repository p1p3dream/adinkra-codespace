// Exact minimum-degree section weights and explicit polynomial map witnesses.
#include "scalar_theta29_operator_library.cuh"
namespace sections {
using theta29::Step;
constexpr int DEGREES=33, F_CELLS=55*55*32, W_CELLS=3025*3025;
struct Stats {
    unsigned bad,weight_rows,degree_mutations;
    unsigned long long f_entries,f_nonzero,w_entries,w_nonzero;
    unsigned max_f,max_w;
};
struct Weight { int degree,sector,dominant,dynkin[5];unsigned long long dimension; };
__device__ unsigned long long gcd(unsigned long long a,unsigned long long b){while(b){auto t=a%b;a=b;b=t;}return a;}
__device__ unsigned long long dimension(const int* weight,int rank,Stats* r){
    unsigned long long numerators[25],denominators[25];int count=0,rho[5],shifted[5];
    for(int i=0;i<rank;++i){rho[i]=2*(rank-i)-1;shifted[i]=rho[i]+weight[i];numerators[count]=shifted[i];denominators[count++]=rho[i];}
    for(int i=0;i<rank;++i)for(int j=i+1;j<rank;++j){
        numerators[count]=shifted[i]-shifted[j];denominators[count++]=rho[i]-rho[j];
        numerators[count]=shifted[i]+shifted[j];denominators[count++]=rho[i]+rho[j];
    }
    for(int j=0;j<count;++j)for(int i=0;i<count&&denominators[j]>1;++i){auto g=gcd(numerators[i],denominators[j]);numerators[i]/=g;denominators[j]/=g;}
    unsigned long long product=1;
    for(int i=0;i<count;++i){if(denominators[i]!=1||!numerators[i]||product>0x7fffffffffffffffULL/numerators[i]){atomicAdd(&r->bad,1u);return 0;}product*=numerators[i];}
    return product;
}
__global__ void weights(Weight* out,Stats* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3*DEGREES)return;
    int sector=x/DEGREES,d=x%DEGREES;
    const int screen[3][4]={{2,2,2,0},{3,1,1,1},{4,0,0,0}};
    const int boost[3]={2,3,4},minimum[3]={2,3,4},expected[3]={330,1408,1144},fibre[3]={84,128,44};
    int w[5]={2*d-boost[sector],0,0,0,0};for(int i=0;i<4;++i)w[i+1]=screen[sector][i];
    bool dominant=w[4]>=0;for(int i=0;i<4;++i)dominant=dominant&&w[i]>=w[i+1];
    Weight row{};row.degree=d;row.sector=sector;row.dominant=dominant;
    for(int i=0;i<4;++i){if((w[i]-w[i+1])%2)atomicAdd(&r->bad,1u);row.dynkin[i]=(w[i]-w[i+1])/2;}row.dynkin[4]=w[4];
    if(dominant)row.dimension=dimension(w,5,r);
    if(dominant!=(d>=minimum[sector]))atomicAdd(&r->bad,1u);
    if(d==minimum[sector]){
        if(row.dimension!=expected[sector]||dimension(screen[sector],4,r)!=fibre[sector])atomicAdd(&r->bad,1u);
        // Wrong central twist predicts that the preceding degree already has sections.
        int wrong[5];for(int i=0;i<5;++i)wrong[i]=w[i];wrong[0]-=2;
        if(wrong[0]<wrong[1])atomicAdd(&r->degree_mutations,1u);
    }
    out[x]=row;atomicAdd(&r->weight_rows,1u);
}
__device__ void pair(int index,int& a,int& b){a=0;while(index>=10-a){index-=10-a;++a;}b=a+1+index;}
__device__ int pair_index(int a,int b){return a*(21-a)/2+b-a-1;}
__device__ int eta(int a){return a==0?-1:1;}
__device__ int momentum(int a){return a<2;}
__device__ Step projected(const Step* p,int a,int b,int input,int alpha){
    if(a==b)return {alpha,0};int sign=1;if(a>b){int t=a;a=b;b=t;sign=-1;}
    auto v=p[(pair_index(a,b)*55+input)*32+alpha];v.sign*=sign;return v;
}
__device__ void add(Step& a,Step b,Stats* r){if(!b.sign)return;if(!a.sign){a=b;return;}if(a.to!=b.to){atomicAdd(&r->bad,1u);return;}a.sign+=b.sign;}
__global__ void fermion_map(const Step* gamma,const Step* p,Step* out,Stats* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=F_CELLS)return;
    int input=(x/32)%55,alpha=x%32,a,b;pair(x/(55*32),a,b);Step sum{alpha,0};
    // epsilon slash(p) iota (90 Pi), at p=(1,1,0,...,0).
    for(int c=0;c<2;++c)for(int n=0;n<2;++n){
        auto va=projected(p,c,b,input,alpha),vb=projected(p,c,a,input,alpha);
        auto ga=gamma[n*32+va.to],gb=gamma[n*32+vb.to];
        add(sum,{ga.to,momentum(a)*eta(c)*va.sign*ga.sign},r);
        add(sum,{gb.to,-momentum(b)*eta(c)*vb.sign*gb.sign},r);
    }
    if(abs(sum.sign)>720)atomicAdd(&r->bad,1u);
    out[x]=sum;
    unsigned active=__activemask(),nonzero=__ballot_sync(active,sum.sign!=0),maximum=__reduce_max_sync(active,unsigned(abs(sum.sign)));
    if((threadIdx.x&31)==0){atomicAdd(&r->f_entries,(unsigned long long)__popc(active));atomicAdd(&r->f_nonzero,(unsigned long long)__popc(nonzero));atomicMax(&r->max_f,maximum);}
}
__device__ int weyl(const int16_t* p,int a,int b,int c,int d,int input){
    if(a==b||c==d)return 0;int sign=1;if(a>b){int t=a;a=b;b=t;sign=-sign;}if(c>d){int t=c;c=d;d=t;sign=-sign;}
    return sign*int(p[(pair_index(a,b)*55+pair_index(c,d))*3025+input]);
}
__device__ int metric(const int16_t* p,int a,int b,int input){
    int sum=0;for(int c=0;c<2;++c)for(int d=0;d<2;++d)sum+=eta(c)*eta(d)*weyl(p,a,c,b,d,input);return sum;
}
__global__ void weyl_map(const int16_t* p,int16_t* out,Stats* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=W_CELLS)return;
    int input=x%3025,row=x/3025,a,b,c,d;pair(row/55,a,b);pair(row%55,c,d);
    int value=0;
    if((momentum(a)||momentum(b))&&(momentum(c)||momentum(d)))
        value=momentum(a)*momentum(c)*metric(p,b,d,input)-momentum(a)*momentum(d)*metric(p,b,c,input)
            -momentum(b)*momentum(c)*metric(p,a,d,input)+momentum(b)*momentum(d)*metric(p,a,c,input);
    if(abs(value)>6912)atomicAdd(&r->bad,1u);
    out[x]=value;
    unsigned active=__activemask(),nonzero=__ballot_sync(active,value!=0),maximum=__reduce_max_sync(active,unsigned(abs(value)));
    if((threadIdx.x&31)==0){atomicAdd(&r->w_entries,(unsigned long long)__popc(active));atomicAdd(&r->w_nonzero,(unsigned long long)__popc(nonzero));atomicMax(&r->max_w,maximum);}
}
}
int main(int argc,char** argv){using namespace sections;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    if(argc!=5)throw std::runtime_error("usage: section_generators BASIS GRAVPOL GRAVW OUTPUT");
    auto read=[](const char* path,const char* expected,size_t offset,void* buffer,size_t bytes){std::ifstream f(path,std::ios::binary);char header[8];f.read(header,8);if(!f||std::string(header,8)!=expected)throw std::runtime_error("input header");f.seekg(offset);f.read((char*)buffer,bytes);if(!f)throw std::runtime_error("input data");};
    std::vector<int8_t> raw_host(12288);read(argv[1],"H1760MJ1",16392,raw_host.data(),raw_host.size());
    std::vector<Step> p_host(F_CELLS);read(argv[2],"GRAVPOL1",8,p_host.data(),p_host.size()*sizeof(Step));
    std::vector<int16_t> w_host(W_CELLS);read(argv[3],"GRAVW114",8,w_host.data(),w_host.size()*2);
    auto* raw=alloc<int8_t>(12288);auto* gamma=alloc<Step>(352);auto* basis=alloc<full_susy::Stats>(1);auto* r=alloc<Stats>(1);
    auto* p=alloc<Step>(F_CELLS);auto* w=alloc<int16_t>(W_CELLS);auto* fo=alloc<Step>(F_CELLS);auto* wo=alloc<int16_t>(W_CELLS);auto* table=alloc<Weight>(3*DEGREES);
    ck(cudaMemcpy(raw,raw_host.data(),12288,cudaMemcpyHostToDevice));ck(cudaMemcpy(p,p_host.data(),p_host.size()*sizeof(Step),cudaMemcpyHostToDevice));ck(cudaMemcpy(w,w_host.data(),w_host.size()*2,cudaMemcpyHostToDevice));
    auto zero_shared=[](auto kernel){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,kernel));if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
    zero_shared(full_susy::steps);zero_shared(weights);zero_shared(fermion_map);zero_shared(weyl_map);
    full_susy::steps<<<4,256>>>(raw,raw+11264,gamma,basis);weights<<<1,128>>>(table,r);
    fermion_map<<<(F_CELLS+255)/256,256>>>(gamma,p,fo,r);weyl_map<<<(W_CELLS+255)/256,256>>>(w,wo,r);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats value{};full_susy::Stats hb{};
    ck(cudaMemcpy(&value,r,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&hb,basis,sizeof(hb),cudaMemcpyDeviceToHost));
    bool pass=!value.bad&&!hb.bad&&value.weight_rows==3*DEGREES&&value.degree_mutations==3&&value.f_entries==F_CELLS&&value.w_entries==W_CELLS&&value.f_nonzero&&value.w_nonzero;
    printf("passed=%d bad=%u basis=%u weights=%u mutations=%u fermion=%llu/%llu max=%u weyl=%llu/%llu max=%u\n",pass,value.bad,hb.bad,value.weight_rows,value.degree_mutations,value.f_nonzero,value.f_entries,value.max_f,value.w_nonzero,value.w_entries,value.max_w);
    std::ofstream report(argv[4]);report<<"{\"schema\":\"physical-polynomial-section-generators-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<value.bad<<",\"weight_rows\":"<<value.weight_rows<<",\"degree_mutations\":"<<value.degree_mutations<<",\"fermion_entries\":"<<value.f_entries<<",\"fermion_nonzero\":"<<value.f_nonzero<<",\"weyl_entries\":"<<value.w_entries<<",\"weyl_nonzero\":"<<value.w_nonzero<<",\"max_fermion\":"<<value.max_f<<",\"max_weyl\":"<<value.max_w<<",\"shared_memory_kernels\":0}\n";report.close();
    std::ofstream payload(std::string(argv[4])+".bin",std::ios::binary);payload.write("PHYSGEN1",8);payload.write((char*)&value,sizeof(value));payload.write((char*)&hb,sizeof(hb));
    auto dump=[&](auto* ptr,size_t bytes){std::vector<char> buffer(bytes);ck(cudaMemcpy(buffer.data(),ptr,bytes,cudaMemcpyDeviceToHost));payload.write(buffer.data(),bytes);};dump(table,3*DEGREES*sizeof(Weight));dump(fo,F_CELLS*sizeof(Step));dump(wo,W_CELLS*2);payload.close();
    if(!report||!payload)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
