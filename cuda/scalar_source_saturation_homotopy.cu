// Exact finite exterior homotopy and null-chart denominator certificate.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace saturation {
constexpr int64_t DEN=10461394944000LL; // 16!/2.
struct Result {unsigned interpolation_bad, exterior_bad, retraction_bad, sign_mutation,
    denominator_mutation, clifford_bad, chart_square_bad, chart_pair_bad,
    chart_trace_bad, chart_inverse_bad, chart_mutation;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* alloc(size_t n){T* p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ int choose(int n,int k){int z=1;for(int j=1;j<=k;++j)z=z*(n-j+1)/j;return z;}
__global__ void interpolation(int64_t* values,Result* r){
    int t=threadIdx.x;if(t>16)return;int64_t z=0;
    // Sum of absolute term bounds is at most 2^16 * (16!/2), below 2^63.
    for(int k=0;k<=14;++k){int64_t product=1;
        for(int j=0;j<=14;++j)if(j!=k)product*=t-j;
        z+=int64_t(((14-k)&1)?-1:1)*choose(16,k)*product;}
    values[t]=z;
    if(t<=14&&int64_t((16-t)*(15-t)/2)*z!=DEN)atomicAdd(&r->interpolation_bad,1u);
}
__device__ int create(unsigned& mask,int i){if(mask&(1u<<i))return 0;
    int sign=1-2*(__popc(mask&((1u<<i)-1))&1);mask|=1u<<i;return sign;}
__device__ int destroy(unsigned& mask,int i){if(!(mask&(1u<<i)))return 0;
    int sign=1-2*(__popc(mask&((1u<<i)-1))&1);mask&=~(1u<<i);return sign;}
__global__ void exterior(const int64_t* f,uint8_t* values,Result* r){
    unsigned mask=blockIdx.x*blockDim.x+threadIdx.x;if(mask>=65536)return;
    int z=0,wrong=0;
    for(int i=0;i<16;++i)for(int j=i+1;j<16;++j){unsigned state=mask;
        int sign=create(state,i);if(sign)sign*=create(state,j);
        if(sign)sign*=destroy(state,j);if(sign)sign*=destroy(state,i);
        if(sign&&state!=mask)atomicAdd(&r->exterior_bad,1u);z+=sign;
        // Independent wrong-order control: C_i C_j in place of C_j C_i.
        state=mask;int mutation=create(state,j);if(mutation)mutation*=create(state,i);
        if(mutation)mutation*=destroy(state,j);if(mutation)mutation*=destroy(state,i);wrong+=mutation;}
    int degree=__popc(mask),expected=(16-degree)*(15-degree)/2;
    values[mask]=z;if(z!=expected)atomicAdd(&r->exterior_bad,1u);
    int64_t target=degree<=14?DEN:0;
    if(int64_t(z)*f[degree]!=target)atomicAdd(&r->retraction_bad,1u);
    if(int64_t(wrong)*f[degree]!=target)atomicAdd(&r->sign_mutation,1u);
    if(degree<=14&&int64_t(z)*f[degree]!=DEN+1)atomicAdd(&r->denominator_mutation,1u);
}
__device__ int eta(int a){return a==0?-1:1;}
__device__ int n(int chart,int axis){return axis==0?1:axis==(chart<2?1:chart)?(chart==1?-1:1):0;}
__device__ int inverse2(int axis,int chart){
    if(axis==0)return chart<2?-1:0;
    if(axis==1)return chart==0?1:chart==1?-1:0;
    return chart<2?-1:chart==axis?2:0;
}
__device__ int slash(const int8_t* g,int chart,int row,int col){
    int axis=chart<2?1:chart,sign=chart==1?-1:1;
    return g[row*32+col]+sign*g[(axis*32+row)*32+col];
}
__global__ void clifford(const int8_t* g,Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=121*1024)return;
    int a=x/(11*1024),b=(x/1024)%11,row=(x/32)%32,col=x%32,z=0;
    for(int k=0;k<32;++k)z+=g[(a*32+row)*32+k]*g[(b*32+k)*32+col]
        +g[(b*32+row)*32+k]*g[(a*32+k)*32+col];
    if(z!=2*eta(a)*int(a==b&&row==col))atomicAdd(&r->clifford_bad,1u);
}
__global__ void charts(const int8_t* g,int8_t* forms,Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*11*1024)return;
    int chart=x/(11*1024),axis=(x/1024)%11,row=(x/32)%32,col=x%32,z=0;
    for(int k=0;k<32;++k)z+=g[(axis*32+row)*32+k]*slash(g,chart,k,col)
        +slash(g,chart,row,k)*g[(axis*32+k)*32+col];
    int ell=eta(axis)*n(chart,axis);
    if(z!=2*ell*int(row==col))atomicAdd(&r->chart_pair_bad,1u);
    if(z!=2*(ell+int(axis==0))*int(row==col))atomicAdd(&r->chart_mutation,1u);
    if(axis==0){int square=0;for(int k=0;k<32;++k)square+=slash(g,chart,row,k)*slash(g,chart,k,col);
        if(square)atomicAdd(&r->chart_square_bad,1u);}
    if(row==0&&col==0){forms[chart*11+axis]=ell;int tr=0;
        for(int a=0;a<32;++a)for(int k=0;k<32;++k)tr+=g[(axis*32+a)*32+k]*slash(g,chart,k,a);
        if(tr!=32*ell)atomicAdd(&r->chart_trace_bad,1u);
        int entry=0;for(int j=0;j<11;++j)entry+=inverse2(chart,j)*eta(axis)*n(j,axis);
        if(entry!=2*int(chart==axis))atomicAdd(&r->chart_inverse_bad,1u);}
}
}
int main(int argc,char** argv){using namespace saturation;try{
    if(argc!=3)throw std::runtime_error("usage: saturation_homotopy BASIS.bin OUTPUT.json");
    std::ifstream in(argv[1],std::ios::binary|std::ios::ate);if(!in||in.tellg()!=28680)throw std::runtime_error("basis size");
    char magic[8];in.seekg(0);in.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");
    std::vector<int8_t> hg(11264);in.seekg(16392);in.read((char*)hg.data(),hg.size());if(!in)throw std::runtime_error("basis read");
    auto* g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));
    auto* f=alloc<int64_t>(17);auto* masks=alloc<uint8_t>(65536);auto* forms=alloc<int8_t>(121);auto* r=alloc<Result>(1);
    interpolation<<<1,32>>>(f,r);exterior<<<256,256>>>(f,masks,r);
    clifford<<<(121*1024+255)/256,256>>>(g,r);charts<<<(121*1024+255)/256,256>>>(g,forms,r);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("interpolation=%u exterior=%u retraction=%u Clifford=%u chart_square=%u chart_pair=%u chart_trace=%u chart_inverse=%u mutations=%u,%u,%u\n",
        h.interpolation_bad,h.exterior_bad,h.retraction_bad,h.clifford_bad,h.chart_square_bad,h.chart_pair_bad,h.chart_trace_bad,h.chart_inverse_bad,
        h.sign_mutation,h.denominator_mutation,h.chart_mutation);
    if(h.interpolation_bad||h.exterior_bad||h.retraction_bad||h.clifford_bad||h.chart_square_bad||h.chart_pair_bad||h.chart_trace_bad||h.chart_inverse_bad
        ||h.sign_mutation!=65519||h.denominator_mutation!=65519||h.chart_mutation!=352)throw std::runtime_error("homotopy gate");
    std::vector<int64_t> hf(17);std::vector<uint8_t> hm(65536);std::vector<int8_t> hc(121);
    ck(cudaMemcpy(hf.data(),f,136,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hm.data(),masks,65536,cudaMemcpyDeviceToHost));
    ck(cudaMemcpy(hc.data(),forms,121,cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("SATHOM01",8);
    payload.write((char*)hf.data(),136);payload.write((char*)hm.data(),65536);payload.write((char*)hc.data(),121);payload.close();
    std::ofstream report(std::string(argv[2])+".tmp");
    report<<"{\"schema\":\"scalar-source-saturation-homotopy-v1\",\"passed\":true,\"radical_dimension\":16,"
      "\"exterior_masks\":65536,\"mask_pair_checks\":7864320,\"interpolation_degree\":14,\"interpolation_denominator\":10461394944000,"
      "\"interpolation_residuals\":0,\"exterior_residuals\":0,\"retraction_residuals\":0,\"Clifford_residuals\":0,"
      "\"chart_square_residuals\":0,\"chart_pair_residuals\":0,\"chart_trace_residuals\":0,\"chart_inverse_residuals\":0,"
      "\"wrong_creation_order_residuals\":"<<h.sign_mutation<<",\"wrong_denominator_residuals\":"<<h.denominator_mutation
      <<",\"wrong_chart_residuals\":"<<h.chart_mutation
      <<",\"null_charts\":11,\"scope\":\"Exact exterior homotopy and polynomial null-chart identities supporting the analytic saturation bound. Not a full scalar gauge presentation or off-shell irreducibility theorem.\"}\n";
    report.close();if(!payload||!report||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("output write");
    ck(cudaDeviceReset());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
