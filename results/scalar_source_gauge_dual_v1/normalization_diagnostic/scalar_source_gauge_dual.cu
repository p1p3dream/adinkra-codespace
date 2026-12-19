// Polynomial trace normalization for the covariant scalar gauge section.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace gauge_dual {
struct Step {int to,sign;};
struct Result {unsigned basis_bad,symmetric_bad,normalization_bad,normalization_mutation;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* alloc(size_t n){T* p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ int eta(int a){return a==0?-1:1;}
__device__ void triple(int x,int& a,int& b,int& c){a=0;
    while(x>=(10-a)*(9-a)/2){x-=(10-a)*(9-a)/2;++a;}
    b=a+1;while(x>=10-b){x-=10-b;++b;}c=b+1+x;
}
__device__ void symmetric(int x,int& a,int& b){a=0;while(x>=11-a){x-=11-a;++a;}b=a+x;}
__device__ int n(int chart,int axis){return axis==0?1:axis==(chart<2?1:chart)?(chart==1?-1:1):0;}
__device__ Step apply(const Step* g,int a,Step v){auto w=g[a*32+v.to];return {w.to,w.sign*v.sign};}
__device__ Step hpart(const Step* g,int chart,int part,int a,int b,int c,Step v){
    int axis=part==0?0:chart<2?1:chart;
    if(axis==a||axis==b||axis==c)return {0,0};
    v=apply(g,c,v);v=apply(g,b,v);v=apply(g,a,v);v=apply(g,axis,v);
    v.sign*=eta(a)*eta(b)*eta(c)*(part==1&&chart==1?-1:1);return v;
}
__global__ void decode(const int8_t* input,Step* g,Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=384)return;
    int matrix=x/32,col=x%32,count=0;Step z{};
    for(int row=0;row<32;++row){int v=input[matrix*1024+row*32+col];if(v){z={row,v};++count;if(abs(v)!=1)atomicAdd(&r->basis_bad,1u);}}
    if(count!=1)atomicAdd(&r->basis_bad,1u);g[x]=z;
}
__global__ void charge_checks(const int8_t* input,Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*1024)return;
    int a=x/1024,row=(x/32)%32,col=x%32,left=0,right=0,left_t=0,right_t=0;
    // C is an orthogonal signed permutation, hence C inverse = transpose C.
    for(int k=0;k<32;++k){left+=input[11264+row*32+k]*input[a*1024+k*32+col];
        left_t+=input[11264+col*32+k]*input[a*1024+k*32+row];
        right+=input[a*1024+row*32+k]*input[11264+col*32+k];
        right_t+=input[a*1024+col*32+k]*input[11264+row*32+k];}
    if(left!=left_t||right!=right_t)atomicAdd(&r->symmetric_bad,1u);
    if(a==0){int square=0;for(int k=0;k<32;++k)square+=input[11264+row*32+k]*input[11264+col*32+k];
        if(square!=int(row==col))atomicAdd(&r->basis_bad,1u);}
}
__global__ void normalization(const Step* g,int64_t* out,Result* r){
    int chart=blockIdx.x/66,monomial=blockIdx.x%66,u,v;symmetric(monomial,u,v);
    int64_t z=0;__shared__ int64_t partial[8];
    for(int x=threadIdx.x;x<165*32;x+=256){int a,b,c;triple(x/32,a,b,c);int spin=x%32;
        for(int i=0;i<2;++i)for(int j=0;j<2;++j){Step w{spin,1};
            w=apply(g,v,w);w=hpart(g,chart,j,a,b,c,w);if(!w.sign)continue;
            w=apply(g,u,w);w=hpart(g,chart,i,a,b,c,w);
            if(w.to==spin)z-=int64_t(eta(a)*eta(b)*eta(c))*w.sign;
            if(u!=v){w={spin,1};w=apply(g,u,w);w=hpart(g,chart,j,a,b,c,w);if(!w.sign)continue;
                w=apply(g,v,w);w=hpart(g,chart,i,a,b,c,w);
                if(w.to==spin)z-=int64_t(eta(a)*eta(b)*eta(c))*w.sign;}}
    }
    for(int offset=16;offset;offset/=2)z+=__shfl_down_sync(0xffffffffu,z,offset);
    if(!(threadIdx.x%32))partial[threadIdx.x/32]=z;__syncthreads();
    if(threadIdx.x<32){z=threadIdx.x<8?partial[threadIdx.x]:0;
        for(int offset=16;offset;offset/=2)z+=__shfl_down_sync(0xffffffffu,z,offset);
        if(!threadIdx.x){int coeff=eta(u)*n(chart,u)*eta(v)*n(chart,v)*(u==v?1:2);
            out[blockIdx.x]=z;
            if(chart==0&&(monomial==0||monomial==1||monomial==11))printf("coefficient[%d]=%lld expected=%lld\n",monomial,(long long)z,1344ll*coeff);
            if(z!=1344ll*coeff)atomicAdd(&r->normalization_bad,1u);
            if(z!=1342ll*coeff)atomicAdd(&r->normalization_mutation,1u);}}
}
}
int main(int argc,char** argv){using namespace gauge_dual;try{
    if(argc!=3)throw std::runtime_error("usage: gauge_dual BASIS.bin OUTPUT.json");
    std::ifstream in(argv[1],std::ios::binary|std::ios::ate);if(!in||in.tellg()!=28680)throw std::runtime_error("basis size");
    char magic[8];in.seekg(0);in.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");
    std::vector<int8_t> hg(12288);in.seekg(16392);in.read((char*)hg.data(),hg.size());if(!in)throw std::runtime_error("basis read");
    auto* input=alloc<int8_t>(hg.size());ck(cudaMemcpy(input,hg.data(),hg.size(),cudaMemcpyHostToDevice));
    auto* g=alloc<Step>(384);auto* r=alloc<Result>(1);auto* values=alloc<int64_t>(726);
    decode<<<2,256>>>(input,g,r);charge_checks<<<44,256>>>(input,r);normalization<<<726,256>>>(g,values,r);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("basis=%u symmetric=%u normalization=%u mutation=%u\n",h.basis_bad,h.symmetric_bad,h.normalization_bad,h.normalization_mutation);
    if(h.basis_bad||h.symmetric_bad||h.normalization_bad||h.normalization_mutation!=33)throw std::runtime_error("gauge dual gate");
    std::vector<int64_t> hv(726);ck(cudaMemcpy(hv.data(),values,hv.size()*8,cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("GAUGDU01",8);payload.write((char*)hv.data(),hv.size()*8);payload.close();
    std::ofstream report(std::string(argv[2])+".tmp");
    report<<"{\"schema\":\"scalar-source-gauge-dual-v1\",\"passed\":true,\"null_charts\":11,\"quadratic_coefficients\":726,"
      "\"symmetric_inverse_metric_residuals\":0,\"trace_normalization\":672,\"normalization_residuals\":0,"
      "\"wrong_normalization_residuals\":"<<h.normalization_mutation
      <<",\"scope\":\"Complete quadratic trace normalization on eleven null charts, supporting an analytic Clifford-trace gauge-section formula. Not a materialized full scalar gauge matrix or off-shell theorem.\"}\n";
    report.close();if(!payload||!report||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("output write");
    ck(cudaDeviceReset());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
