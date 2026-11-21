// Full polynomial bosonic closure modulo an explicitly exported gauge lift.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
#include <cuda_fp16.h>
#include <cublas_v2.h>
namespace boson_homotopy {
constexpr int B=232,R=231,F=352,PAIRS=528,NBF=32*R*F,NFB=11*NBF;
constexpr int NC=11*PAIRS*R*R,NH=PAIRS*66*R;
struct InputStats {unsigned bad,controls,max_bf,max_fb;unsigned long long checks;};
struct Stats {unsigned bad,controls,max_closure,max_lift;unsigned long long checks;};
void bc(cublasStatus_t x){if(x!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS status "+std::to_string(int(x)));}
__device__ void charges(int pair,int&a,int&b){a=0;while(pair>=32-a){pair-=32-a;++a;}b=a+pair;}
__device__ void formpair(int i,int&a,int&b){a=0;while(i>=10-a){i-=10-a;++a;}b=a+1+i;}
__device__ int pairindex(int a,int b){return a*(21-a)/2+b-a-1;}
__device__ int triple(int a,int b,int c,int&sign){
    sign=1;if(a==b||a==c||b==c){sign=0;return 0;}int v[3]={a,b,c};
    for(int i=0;i<3;++i)for(int j=i+1;j<3;++j)if(v[i]>v[j]){int t=v[i];v[i]=v[j];v[j]=t;sign=-sign;}
    int n=0;for(int i=0;i<11;++i)for(int j=i+1;j<11;++j)for(int k=j+1;k<11;++k){if(v[0]==i&&v[1]==j&&v[2]==k)return n;++n;}return -1;
}
__global__ void convert(const int*bi,const int*fi,__half*bf,__half*fb,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<32*B*F){int q=x/(B*F),r=(x/F)%B,c=x%F,z=r<R?bi[(q*R+r)*F+c]:0;if(abs(z)>2)atomicAdd(&s->bad,1u);bf[x]=__int2half_rn(z);}
    if(x<11*32*F*B){int p=x/(32*F*B),y=x%(32*F*B),q=y/(F*B),r=(y/B)%F,c=y%B,z=c<R?fi[((p*32+q)*F+r)*R+c]:0;if(abs(z)>3)atomicAdd(&s->bad,1u);fb[x]=__int2half_rn(z);}
}
__global__ void closure(int p,const float*products,const full_susy::Step*g,const int8_t*c,int*out,int*translation,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=PAIRS*R*R)return;int pair=x/(R*R),r=(x/R)%R,k=x%R,a,b;charges(pair,a,b);
    float u=products[((a*32+b)*B+r)*B+k],v=products[((b*32+a)*B+r)*B+k];
    if(!isfinite(u)||!isfinite(v)||u!=truncf(u)||v!=truncf(v)||fabsf(u)>2112||fabsf(v)>2112){atomicAdd(&s->bad,1u);return;}
    int tr=defect::bilinear(g,c,&p,1,a,b,false);if(r==0&&k==0)translation[p*PAIRS+pair]=tr;
    int z=int(u)+int(v)-12*tr*int(r==k);out[p*PAIRS*R*R+x]=z;atomicMax(&s->max_closure,unsigned(abs(z)));
}
__global__ void lift(const int*c,long long*h,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=NH)return;int pair=x/(66*R),param=(x/R)%66,col=x%R;long long z=0;
    if(param<11){for(int p=0;p<11;++p)z+=c[((p*PAIRS+pair)*R+null_arrow::symidx(p,param))*R+col];}
    else{int a,b;formpair(param-11,a,b);for(int p=0;p<11;++p){int sign=0,row=triple(p,a,b,sign);if(sign)z+=sign*c[((p*PAIRS+pair)*R+66+row)*R+col];}}
    h[x]=z;atomicMax(&s->max_lift,unsigned(llabs(z)));
}
__global__ void verify(const int*c,const long long*h,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=NC)return;int p=x/(PAIRS*R*R),pair=(x/(R*R))%PAIRS,row=(x/R)%R,col=x%R;long long rhs=0;int den;
    if(row<66){int a,b;null_arrow::sympair(row,a,b);den=12;if(p==a)rhs+=h[(pair*66+b)*R+col];if(p==b)rhs+=h[(pair*66+a)*R+col];}
    else{int a,b,d;null_arrow::triple(row-66,a,b,d,0);den=9;
        if(p==a)rhs+=h[(pair*66+11+pairindex(b,d))*R+col];
        if(p==b)rhs-=h[(pair*66+11+pairindex(a,d))*R+col];
        if(p==d)rhs+=h[(pair*66+11+pairindex(a,b))*R+col];}
    long long lhs=(long long)den*c[x];if(lhs!=rhs)atomicAdd(&s->bad,1u);if(lhs!=-rhs)atomicAdd(&s->controls,1u);atomicAdd(&s->checks,1ull);
}
}
int main(int argc,char**argv){using namespace boson_homotopy;try{
    if(argc!=4)throw std::runtime_error("usage: boson_closure BASIS Q_PAYLOAD OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    char magic[8];std::ifstream basis(argv[1],std::ios::binary);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    std::ifstream in(argv[2],std::ios::binary);in.read(magic,8);InputStats prior{};in.read((char*)&prior,sizeof(prior));if(std::string(magic,8)!="QGAUGEP1"||prior.bad||prior.checks!=51667968)throw std::runtime_error("Q input");
    std::vector<int>hi(NFB);auto*bi=alloc<int>(NBF);auto*fi=alloc<int>(NFB);in.read((char*)hi.data(),NBF*4);ck(cudaMemcpy(bi,hi.data(),NBF*4,cudaMemcpyHostToDevice));in.read((char*)hi.data(),NFB*4);if(!in)throw std::runtime_error("Q arrays");ck(cudaMemcpy(fi,hi.data(),NFB*4,cudaMemcpyHostToDevice));
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*steps=alloc<full_susy::Step>(352);auto*guard=alloc<full_susy::Stats>(1);full_susy::steps<<<4,256>>>(g,g+11264,steps,guard);
    auto*s=alloc<Stats>(1);auto*bf=alloc<__half>(32*B*F);auto*fb=alloc<__half>(11*32*F*B);convert<<<(11*32*F*B+255)/256,256>>>(bi,fi,bf,fb,s);
    auto*products=alloc<float>(32*32*B*B);auto*c=alloc<int>(NC);auto*h=alloc<long long>(NH);auto*tr=alloc<int>(11*PAIRS);
    cublasHandle_t handle;bc(cublasCreate(&handle));bc(cublasSetMathMode(handle,cublasMath_t(CUBLAS_TENSOR_OP_MATH|CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION)));float one=1,zero=0;
    for(int p=0;p<11;++p){for(int a=0;a<32;++a){
        bc(cublasGemmStridedBatchedEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,B,B,F,&one,fb+p*32*F*B,CUDA_R_16F,B,F*B,bf+a*B*F,CUDA_R_16F,F,0,&zero,products+a*32*B*B,CUDA_R_32F,B,B*B,32,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));}
        closure<<<(PAIRS*R*R+255)/256,256>>>(p,products,steps,g+11264,c,tr,s);
    }
    lift<<<(NH+255)/256,256>>>(c,h,s);verify<<<(NC+255)/256,256>>>(c,h,s);ck(cudaGetLastError());Stats result{};full_susy::Stats gs{};ck(cudaMemcpy(&result,s,sizeof(result),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&gs,guard,sizeof(gs),cudaMemcpyDeviceToHost));
    bool passed=!result.bad&&!gs.bad&&result.controls&&result.checks==NC;
    std::ofstream bin(std::string(argv[3])+".bin",std::ios::binary);bin.write("BOSGAUH1",8);bin.write((char*)&result,sizeof(result));std::vector<long long>hh(NH);ck(cudaMemcpy(hh.data(),h,NH*8,cudaMemcpyDeviceToHost));bin.write((char*)hh.data(),NH*8);std::vector<int>ht(11*PAIRS);ck(cudaMemcpy(ht.data(),tr,ht.size()*4,cudaMemcpyDeviceToHost));bin.write((char*)ht.data(),ht.size()*4);bin.close();
    std::ofstream out(argv[3]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<result.bad<<",\"gamma_guard_bad\":"<<gs.bad<<",\"coefficient_checks\":"<<result.checks<<",\"wrong_gauge_sign_controls\":"<<result.controls<<",\"max_scaled_closure\":"<<result.max_closure<<",\"max_lift_numerator\":"<<result.max_lift<<",\"charge_pairs\":528,\"boson_fields\":231,\"boson_gauge_parameters\":66,\"lift_denominators\":[72,54],\"full_fermionic_closure_verified\":false,\"prototype_only\":true}\n";out.close();if(!out||!bin)throw std::runtime_error("output write");bc(cublasDestroy(handle));ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
