// Full polynomial fermionic closure with gauge and Euler homotopies.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
#include <cuda_fp16.h>
#include <cublas_v2.h>
// Frozen input conversion helpers, with no completed producer main included.
namespace boson_homotopy {
constexpr int B=232,R=231,F=352,PAIRS=528,NBF=32*R*F,NFB=11*NBF;
constexpr int NC=11*PAIRS*R*R,NH=PAIRS*66*R;
struct InputStats {unsigned bad,controls,max_bf,max_fb;unsigned long long checks;};
struct Stats {unsigned bad,controls,max_closure,max_lift;unsigned long long checks;};
void bc(cublasStatus_t x){if(x!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS status "+std::to_string(int(x)));}
__device__ void charges(int pair,int&a,int&b){a=0;while(pair>=32-a){pair-=32-a;++a;}b=a+pair;}
__global__ void convert(const int*bi,const int*fi,__half*bf,__half*fb,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<32*B*F){int q=x/(B*F),r=(x/F)%B,c=x%F,z=r<R?bi[(q*R+r)*F+c]:0;if(abs(z)>2)atomicAdd(&s->bad,1u);bf[x]=__int2half_rn(z);}
    if(x<11*32*F*B){int p=x/(32*F*B),y=x%(32*F*B),q=y/(F*B),r=(y/B)%F,c=y%B,z=c<R?fi[((p*32+q)*F+r)*R+c]:0;if(abs(z)>3)atomicAdd(&s->bad,1u);fb[x]=__int2half_rn(z);}
}
}
namespace fermion_homotopy {
using boson_homotopy::bc;
constexpr int B=232,R=231,F=352,P=528,NJ=P*F*F,NH=P*32*F,NC=11*NJ;
struct EulerInputStats {unsigned bad,max_kb,max_kf,pivot[2],controls;unsigned long long checks;int x[2],y[2];};
struct Stats {unsigned bad,controls,max_closure,max_j,max_h,coverage_bad;unsigned long long checks,inverse_checks;};
__device__ int eta(int i){return i?1:-1;}
__global__ void inverse(const full_susy::Step*g,const int8_t*c,const short*input,__half*e,__half*r,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*F*F)return;int p=x/(F*F),row=(x/F)%F,col=x%F,u=row/32,v=col/32,z=0;
    if(abs(int(input[x]))>1)atomicAdd(&s->bad,1u);e[x]=__int2half_rn(input[x]);
    if(u!=p&&v!=p)for(int k=0;k<32;++k)if(c[(col%32)*32+k]){
        int sign=c[(col%32)*32+k],axes[3]={u,v,p};auto a=full_susy::word(g,axes,3,k);if(a.to==row%32)z-=eta(p)*eta(u)*eta(v)*sign*a.sign;
        if(u==v){auto b=full_susy::word(g,&p,1,k);if(b.to==row%32)z+=9*eta(p)*eta(u)*sign*b.sign;}}
    if(abs(z)>8)atomicAdd(&s->bad,1u);r[x]=__int2half_rn(z);
}
__global__ void check_inverse(const float*x,Stats*s){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=11*F*F)return;int p=i/(F*F),row=(i/F)%F,col=i%F;if(x[i]!=9*int(row==col&&row/32!=p))atomicAdd(&s->bad,1u);atomicAdd(&s->inverse_checks,1ull);}
__global__ void closure(int p,const float*products,const full_susy::Step*g,const int8_t*c,__half*out,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=NJ)return;int pair=x/(F*F),row=(x/F)%F,col=x%F,a,b;boson_homotopy::charges(pair,a,b);
    float u=products[((a*32+b)*F+row)*F+col],v=products[((b*32+a)*F+row)*F+col];
    if(!isfinite(u)||!isfinite(v)||u!=truncf(u)||v!=truncf(v)||fabsf(u)>1392||fabsf(v)>1392){atomicAdd(&s->bad,1u);return;}
    int tr=defect::bilinear(g,c,&p,1,a,b,false),z=int(u)+int(v)-12*tr*int(row==col);__half h=__int2half_rn(z);
    if(abs(z)>4096||__half2int_rn(h)!=z)atomicAdd(&s->bad,1u);out[p*NJ+x]=h;atomicMax(&s->max_closure,unsigned(abs(z)));
}
__global__ void recover_j(int p,const float*x,__half*j,unsigned char*coverage,Stats*s){
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=NJ)return;int v=((i/F)%F)/32,b=(i%F)/32,p0=(v+1)%11,p1=(v+2)%11;
    if(!((p==p0&&b!=p0)||(p==p1&&b==p0)))return;
    float z=x[i];if(!isfinite(z)||z!=truncf(z)||fabsf(z)>4096){atomicAdd(&s->bad,1u);return;}__half h=__int2half_rn(int(z));if(__half2int_rn(h)!=int(z))atomicAdd(&s->bad,1u);j[i]=h;coverage[i]++;atomicMax(&s->max_j,unsigned(abs(int(z))));
}
__global__ void check_coverage(const unsigned char*x,Stats*s){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i<NJ&&x[i]!=1)atomicAdd(&s->coverage_bad,1u);}
__global__ void recover_h(const __half*c,const float*x,int*h,Stats*s){
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=NH)return;int pair=i/(32*F),spin=(i/F)%32,col=i%F,index=(pair*F+spin)*F+col;
    float z=x[index];if(!isfinite(z)||z!=truncf(z)||fabsf(z)>1441792){atomicAdd(&s->bad,1u);return;}int value=9*__half2int_rn(c[index])-int(z);h[i]=value;atomicMax(&s->max_h,unsigned(abs(value)));
}
__global__ void verify(int p,const __half*c,const float*x,const int*h,Stats*s){
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=NJ)return;int pair=i/(F*F),row=(i/F)%F,col=i%F;float z=x[i];
    if(!isfinite(z)||z!=truncf(z)||fabsf(z)>1441792){atomicAdd(&s->bad,1u);return;}
    long long lhs=9*__half2int_rn(c[p*NJ+i]),gauge=row/32==p?h[(pair*32+row%32)*F+col]:0;
    if(lhs!=int(z)+gauge)atomicAdd(&s->bad,1u);if(lhs!=-int(z)+gauge)atomicAdd(&s->controls,1u);atomicAdd(&s->checks,1ull);
}
__global__ void integers(const __half*x,short*y,int n){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i<n)y[i]=__half2int_rn(x[i]);}
}
int main(int argc,char**argv){using namespace fermion_homotopy;try{
    if(argc!=5)throw std::runtime_error("usage: fermion_closure BASIS Q_PAYLOAD E_PAYLOAD OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    char magic[8];std::ifstream basis(argv[1],std::ios::binary);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    std::ifstream in(argv[2],std::ios::binary);in.read(magic,8);boson_homotopy::InputStats prior{};in.read((char*)&prior,sizeof(prior));if(std::string(magic,8)!="QGAUGEP1"||prior.bad||prior.checks!=51667968)throw std::runtime_error("Q input");
    std::vector<int>hi(boson_homotopy::NFB);auto*bi=alloc<int>(boson_homotopy::NBF);auto*fi=alloc<int>(boson_homotopy::NFB);in.read((char*)hi.data(),boson_homotopy::NBF*4);ck(cudaMemcpy(bi,hi.data(),boson_homotopy::NBF*4,cudaMemcpyHostToDevice));in.read((char*)hi.data(),boson_homotopy::NFB*4);if(!in)throw std::runtime_error("Q arrays");ck(cudaMemcpy(fi,hi.data(),boson_homotopy::NFB*4,cudaMemcpyHostToDevice));
    std::ifstream ein(argv[3],std::ios::binary);ein.read(magic,8);EulerInputStats ep{};ein.read((char*)&ep,sizeof(ep));if(std::string(magic,8)!="EQSUSYP1"||ep.bad||ep.checks!=171730944)throw std::runtime_error("Euler input");ein.seekg(66*B*B*2,std::ios::cur);std::vector<short>he(11*F*F);ein.read((char*)he.data(),he.size()*2);if(!ein)throw std::runtime_error("Euler coefficients");auto*ei=alloc<short>(he.size());ck(cudaMemcpy(ei,he.data(),he.size()*2,cudaMemcpyHostToDevice));
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*steps=alloc<full_susy::Step>(352);auto*guard=alloc<full_susy::Stats>(1);full_susy::steps<<<4,256>>>(g,g+11264,steps,guard);
    auto*s=alloc<Stats>(1);auto*conversion=alloc<boson_homotopy::Stats>(1);auto*bf=alloc<__half>(32*B*F);auto*fb=alloc<__half>(11*32*F*B);boson_homotopy::convert<<<(11*32*F*B+255)/256,256>>>(bi,fi,bf,fb,conversion);
    auto*e=alloc<__half>(11*F*F);auto*r=alloc<__half>(11*F*F);inverse<<<(11*F*F+255)/256,256>>>(steps,g+11264,ei,e,r,s);
    auto*products=alloc<float>(32*32*F*F);auto*c=alloc<__half>(NC);auto*j=alloc<__half>(NJ);auto*h=alloc<int>(NH);auto*coverage=alloc<unsigned char>(NJ);auto*x=alloc<float>(NJ);
    cublasHandle_t handle;bc(cublasCreate(&handle));bc(cublasSetMathMode(handle,cublasMath_t(CUBLAS_TENSOR_OP_MATH|CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION)));float one=1,zero=0;
    for(int order=0;order<2;++order){bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,F,F,F,&one,order?e:r,CUDA_R_16F,F,F*F,order?r:e,CUDA_R_16F,F,F*F,&zero,x,CUDA_R_32F,F,F*F,11,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));check_inverse<<<(11*F*F+255)/256,256>>>(x,s);}
    for(int p=0;p<11;++p){for(int a=0;a<32;++a){
        bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,F,F,B,&one,bf,CUDA_R_16F,F,B*F,fb+(p*32+a)*F*B,CUDA_R_16F,B,0,&zero,products+a*32*F*F,CUDA_R_32F,F,F*F,32,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));}
        closure<<<(NJ+255)/256,256>>>(p,products,steps,g+11264,c,s);
        bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,F,F,F,&one,r+p*F*F,CUDA_R_16F,F,0,c+p*NJ,CUDA_R_16F,F,F*F,&zero,x,CUDA_R_32F,F,F*F,P,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));recover_j<<<(NJ+255)/256,256>>>(p,x,j,coverage,s);
    }
    check_coverage<<<(NJ+255)/256,256>>>(coverage,s);
    for(int p=0;p<11;++p){bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,F,F,F,&one,e+p*F*F,CUDA_R_16F,F,0,j,CUDA_R_16F,F,F*F,&zero,x,CUDA_R_32F,F,F*F,P,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));if(p==0)recover_h<<<(NH+255)/256,256>>>(c,x,h,s);verify<<<(NJ+255)/256,256>>>(p,c,x,h,s);}
    ck(cudaGetLastError());Stats result{};full_susy::Stats gs{};boson_homotopy::Stats cs{};ck(cudaMemcpy(&result,s,sizeof(result),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&gs,guard,sizeof(gs),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&cs,conversion,sizeof(cs),cudaMemcpyDeviceToHost));
    bool passed=!result.bad&&!result.coverage_bad&&!gs.bad&&!cs.bad&&result.controls&&result.checks==NC&&result.inverse_checks==2ull*11*F*F;
    std::ofstream bin(std::string(argv[4])+".bin",std::ios::binary);bin.write("FERMEUH1",8);bin.write((char*)&result,sizeof(result));auto*shorts=alloc<short>(NJ);std::vector<short>host(NJ);integers<<<(11*F*F+255)/256,256>>>(r,shorts,11*F*F);ck(cudaMemcpy(host.data(),shorts,11*F*F*2,cudaMemcpyDeviceToHost));bin.write((char*)host.data(),11*F*F*2);integers<<<(NJ+255)/256,256>>>(j,shorts,NJ);ck(cudaMemcpy(host.data(),shorts,NJ*2,cudaMemcpyDeviceToHost));bin.write((char*)host.data(),NJ*2);std::vector<int>hh(NH);ck(cudaMemcpy(hh.data(),h,NH*4,cudaMemcpyDeviceToHost));bin.write((char*)hh.data(),NH*4);bin.close();
    std::ofstream out(argv[4]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<result.bad<<",\"gamma_guard_bad\":"<<gs.bad<<",\"input_guard_bad\":"<<cs.bad<<",\"coverage_bad\":"<<result.coverage_bad<<",\"coefficient_checks\":"<<result.checks<<",\"inverse_checks\":"<<result.inverse_checks<<",\"wrong_Euler_sign_controls\":"<<result.controls<<",\"max_scaled_closure\":"<<result.max_closure<<",\"max_J_numerator\":"<<result.max_j<<",\"max_H_numerator\":"<<result.max_h<<",\"charge_pairs\":528,\"fermion_fields\":352,\"homotopy_denominator\":54,\"full_ghost_complex_closure_verified\":false,\"off_shell_closure_verified\":false,\"prototype_only\":true}\n";out.close();if(!out||!bin)throw std::runtime_error("output write");bc(cublasDestroy(handle));ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
