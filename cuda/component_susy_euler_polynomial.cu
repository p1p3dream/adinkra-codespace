// Polynomial kinetic-operator compatibility, before imposing Euler equations.
// Solve two constant sector normalizations and test every quadratic coefficient.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
#include <cuda_fp16.h>
#include <cublas_v2.h>
// Frozen QGAUGEP1 wire layout. The maps are imported, not regenerated here.
namespace gauge_poly {
constexpr int NBF=32*231*352,NFB=11*NBF;
constexpr unsigned long long CHECKS=51667968;
struct Stats {unsigned bad,controls,max_bf,max_fb;unsigned long long checks;};
__device__ int h(int col,int a,int b){int i,j;null_arrow::sympair(col,i,j);return (a==i&&b==j)||(a==j&&b==i);}
}
namespace euler_poly {
constexpr int B=232,REALB=231,F=352,S=32*B*F;
struct Stats {unsigned bad,max_kb,max_kf,pivot[2],controls;unsigned long long checks;int x[2],y[2];};
void bc(cublasStatus_t e){if(e!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS failure "+std::to_string(int(e)));}
__device__ int eta(int a){return a?1:-1;}
__device__ int mon(int u,int v,int a,int b){return (u==a&&v==b)||(u==b&&v==a);}
__device__ int form(int i,int j,int k,int a,int b,int c){
    if(a==b||a==c||b==c)return 0;int z=1,t[3]={a,b,c};for(int x=0;x<3;++x)for(int y=x+1;y<3;++y)if(t[x]>t[y]){int w=t[x];t[x]=t[y];t[y]=w;z=-z;}
    return t[0]==i&&t[1]==j&&t[2]==k?z:0;
}
__global__ void kinetic(const full_susy::Step*g,const int8_t*c,__half*kb,__half*kf,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<66*B*B){int m=x/(B*B),r=(x/B)%B,k=x%B,u,v,z=0;null_arrow::sympair(m,u,v);int p2=u==v?eta(u):0;
        if(r<66&&k<66){int a,b,i,j;null_arrow::sympair(r,a,b);null_arrow::sympair(k,i,j);int tr=i==j?eta(i):0;
            z=p2*gauge_poly::h(k,a,b)+mon(u,v,a,b)*tr;
            for(int d=0;d<11;++d)z-=eta(d)*(mon(u,v,a,d)*gauge_poly::h(k,d,b)+mon(u,v,b,d)*gauge_poly::h(k,d,a));
            if(a==b)z-=eta(a)*(p2*tr-(i==j?1:2)*eta(i)*eta(j)*mon(u,v,i,j));
            z*=eta(a)*eta(b)*(a==b?1:2);
        }else if(r>=66&&r<REALB&&k>=66&&k<REALB){int a,b,d,i,j,l;null_arrow::triple(r-66,a,b,d,0);null_arrow::triple(k-66,i,j,l,0);
            z=p2*(r==k);for(int t=0;t<11;++t)z-=eta(t)*(mon(u,v,a,t)*form(i,j,l,t,b,d)-mon(u,v,b,t)*form(i,j,l,t,a,d)+mon(u,v,d,t)*form(i,j,l,t,a,b));
            z*=eta(a)*eta(b)*eta(d);
        }kb[x]=__int2half_rn(z);atomicMax(&s->max_kb,unsigned(abs(z)));}
    if(x<11*F*F){int p=x/(F*F),r=(x/F)%F,k=x%F,a=r/32,b=k/32,z=0;
        if(a!=p&&b!=p&&a!=b){int axes[3]={a,p,b};auto v=full_susy::word(g,axes,3,k%32);z=v.sign*c[(r%32)*32+v.to];}
        kf[x]=__int2half_rn(z);atomicMax(&s->max_kf,unsigned(abs(z)));}
}
__global__ void convert(const int*bf,const int*fb,__half*b,__half*f,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<S){int q=x/(B*F),r=(x/F)%B,c=x%F,z=r<REALB?bf[(q*REALB+r)*F+c]:0;if(abs(z)>2)atomicAdd(&s->bad,1u);b[x]=__int2half_rn(z);}
    if(x<11*S){int p=x/S,y=x%S,q=y/(F*B),r=(y/B)%F,c=y%B,z=c<REALB?fb[((p*32+q)*F+r)*REALB+c]:0;if(abs(z)>3)atomicAdd(&s->bad,1u);f[x]=__int2half_rn(z);}
}
__global__ void adjoints(const __half*kb,const __half*kf,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<66*B*B){int m=x/(B*B),r=(x/B)%B,c=x%B;if(__half2int_rn(kb[x])!=__half2int_rn(kb[(m*B+c)*B+r]))atomicAdd(&s->bad,1u);}
    if(x<11*F*F){int m=x/(F*F),r=(x/F)%F,c=x%F;if(__half2int_rn(kf[x])!=__half2int_rn(kf[(m*F+c)*F+r]))atomicAdd(&s->bad,1u);}
}
__global__ void pivots(const float*x,Stats*s){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=S)return;int r=(i/F)%B;if(r<REALB&&x[i]!=0)atomicMin(s->pivot+(r<66?0:1),unsigned(i));}
__global__ void witness(const float*x,const float*y,Stats*s){int j=threadIdx.x;if(j>=2)return;unsigned p=s->pivot[j];if(p>=S){atomicAdd(&s->bad,1u);return;}s->x[j]=int(x[p]);s->y[j]=int(y[p]);if(!s->x[j]||!s->y[j])atomicAdd(&s->bad,1u);}
__global__ void verify(const float*x,const float*y,Stats*s){
    int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=S)return;int r=(i/F)%B;if(r>=REALB)return;int j=r<66?0:1;
    float a=x[i],b=y[i];if(!isfinite(a)||!isfinite(b)||a!=truncf(a)||b!=truncf(b)||fabsf(a)>4096||fabsf(b)>4096){atomicAdd(&s->bad,1u);return;}
    long long z=(long long)int(a)*s->y[j]-(long long)int(b)*s->x[j];if(z)atomicAdd(&s->bad,1u);
    if(z+int(a))atomicAdd(&s->controls,1u);atomicAdd(&s->checks,1ull);
}
__global__ void export_int(const __half*x,short*y,int n){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i<n)y[i]=__half2int_rn(x[i]);}
}
int main(int argc,char**argv){using namespace euler_poly;try{
    if(argc!=4)throw std::runtime_error("usage: component_euler BASIS GAUGE_PAYLOAD OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream basis(argv[1],std::ios::binary);char magic[8];basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    std::ifstream in(argv[2],std::ios::binary);in.read(magic,8);gauge_poly::Stats prior{};in.read((char*)&prior,sizeof(prior));if(std::string(magic,8)!="QGAUGEP1"||prior.bad||prior.checks!=gauge_poly::CHECKS)throw std::runtime_error("gauge input");
    std::vector<int>hi(gauge_poly::NFB);auto*bi=alloc<int>(gauge_poly::NBF);auto*fi=alloc<int>(gauge_poly::NFB);in.read((char*)hi.data(),gauge_poly::NBF*4);ck(cudaMemcpy(bi,hi.data(),gauge_poly::NBF*4,cudaMemcpyHostToDevice));in.read((char*)hi.data(),gauge_poly::NFB*4);if(!in)throw std::runtime_error("gauge maps read");ck(cudaMemcpy(fi,hi.data(),gauge_poly::NFB*4,cudaMemcpyHostToDevice));
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*st=alloc<full_susy::Step>(352);auto*gs=alloc<full_susy::Stats>(1);full_susy::steps<<<4,256>>>(g,g+11264,st,gs);
    auto*s=alloc<Stats>(1);ck(cudaMemset(&s->pivot[0],255,8));auto*kb=alloc<__half>(66*B*B);auto*kf=alloc<__half>(11*F*F);auto*bf=alloc<__half>(S);auto*fb=alloc<__half>(11*S);
    kinetic<<<(66*B*B+255)/256,256>>>(st,g+11264,kb,kf,s);convert<<<(11*S+255)/256,256>>>(bi,fi,bf,fb,s);adjoints<<<(66*B*B+255)/256,256>>>(kb,kf,s);
    auto*x=alloc<float>(S);auto*y=alloc<float>(S);cublasHandle_t handle;bc(cublasCreate(&handle));bc(cublasSetMathMode(handle,cublasMath_t(CUBLAS_TENSOR_OP_MATH|CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION)));
    float one=1,zero=0;int m=0;
    for(int a=0;a<11;++a)for(int b=a;b<11;++b,++m){
        bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,F,B,B,&one,bf,CUDA_R_16F,F,B*F,kb+m*B*B,CUDA_R_16F,B,0,&zero,x,CUDA_R_32F,F,B*F,32,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));
        bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_T,F,B,F,&one,kf+b*F*F,CUDA_R_16F,F,0,fb+a*S,CUDA_R_16F,B,F*B,&zero,y,CUDA_R_32F,F,B*F,32,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));
        if(a!=b)bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_T,F,B,F,&one,kf+a*F*F,CUDA_R_16F,F,0,fb+b*S,CUDA_R_16F,B,F*B,&one,y,CUDA_R_32F,F,B*F,32,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));
        if(!m){pivots<<<(S+255)/256,256>>>(x,s);witness<<<1,2>>>(x,y,s);}verify<<<(S+255)/256,256>>>(x,y,s);
    }ck(cudaGetLastError());Stats value{};full_susy::Stats gv{};ck(cudaMemcpy(&value,s,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&gv,gs,sizeof(gv),cudaMemcpyDeviceToHost));
    bool passed=!gv.bad&&!value.bad&&value.max_kb<=4&&value.max_kf<=1&&value.controls>0&&value.checks==66ull*32*REALB*F;
    auto*packed=alloc<short>(66*B*B);std::vector<short>host(66*B*B);std::ofstream bin(std::string(argv[3])+".bin",std::ios::binary);bin.write("EQSUSYP1",8);bin.write((char*)&value,sizeof(value));
    export_int<<<(66*B*B+255)/256,256>>>(kb,packed,66*B*B);ck(cudaMemcpy(host.data(),packed,66*B*B*2,cudaMemcpyDeviceToHost));bin.write((char*)host.data(),66*B*B*2);
    export_int<<<(11*F*F+255)/256,256>>>(kf,packed,11*F*F);ck(cudaMemcpy(host.data(),packed,11*F*F*2,cudaMemcpyDeviceToHost));bin.write((char*)host.data(),11*F*F*2);bin.close();
    std::ofstream out(argv[3]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<value.bad<<",\"gamma_guard_bad\":"<<gv.bad<<",\"coefficient_checks\":"<<value.checks<<",\"mutation_residuals\":"<<value.controls<<",\"max_KB\":"<<value.max_kb<<",\"max_KF\":"<<value.max_kf<<",\"boson_kinetic_numerators\":["<<value.y[0]<<","<<value.y[1]<<"],\"boson_kinetic_denominators\":["<<6*value.x[0]<<","<<6*value.x[1]<<"],\"prototype_only\":true,\"historical_Euler_join_verified\":false,\"off_shell_closure_verified\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");
    printf("passed=%d bad=%u gamma=%u checks=%llu controls=%u max=%u,%u weights=%d/%d,%d/%d\n",passed,value.bad,gv.bad,value.checks,value.controls,value.max_kb,value.max_kf,value.y[0],6*value.x[0],value.y[1],6*value.x[1]);bc(cublasDestroy(handle));ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
