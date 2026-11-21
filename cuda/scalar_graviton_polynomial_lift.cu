// Exact Weyl projector and the polynomial graviton descendant.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
#include <cublas_v2.h>

namespace graviton_lift {
constexpr int N=3025,PAD=3040,CELLS=PAD*PAD,POLY=66*55*55*66;
struct Result {unsigned bad,max_projector,max_low,max_high,max_sum,trace,
    pair_bad,bianchi_bad,ricci_bad,square_bad,dot_bad,mutation,
    gamma_trace_bad,polynomial_bad,polynomial_mutation,omega_ricci_bad;};
void bc(cublasStatus_t s){if(s!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS status "+std::to_string(int(s)));}
__device__ int eta(int a){return a==0?-1:1;}
__device__ void pair(int x,int&a,int&b){a=0;while(x>=10-a){x-=10-a;++a;}b=a+1+x;}
__device__ void symmetric(int x,int&a,int&b){a=0;while(x>=11-a){x-=11-a;++a;}b=a+x;}
__device__ int delta2(int a,int b,int c,int d){return int(a==c&&b==d)-int(a==d&&b==c);}
__device__ int sym(int a,int b,int c,int d,int i,int j,int k,int l){
    return delta2(a,b,i,j)*delta2(c,d,k,l)+delta2(c,d,i,j)*delta2(a,b,k,l);
}
__device__ int r6(int a,int b,int c,int d,int i,int j,int k,int l){
    return 2*sym(a,b,c,d,i,j,k,l)+sym(a,c,b,d,i,j,k,l)-sym(a,d,b,c,i,j,k,l);
}
__device__ int row(int a,int b,int c,int d,int& sign){
    sign=1;if(a==b||c==d){sign=0;return 0;}
    if(a>b){int t=a;a=b;b=t;sign=-sign;}if(c>d){int t=c;c=d;d=t;sign=-sign;}
    return (a*(21-a)/2+b-a-1)*55+c*(21-c)/2+d-c-1;
}
__device__ int get(const int* p,int a,int b,int c,int d,int input){int sign;int r=row(a,b,c,d,sign);return sign*p[r*PAD+input];}

__global__ void ricci6(int* ricci){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=121*N)return;
    int output=x/N,input=x%N,b=output/11,d=output%11,i,j,k,l,z=0;
    pair(input/55,i,j);pair(input%55,k,l);
    for(int a=0;a<11;++a)z+=eta(a)*r6(a,b,a,d,i,j,k,l);ricci[x]=z;
}
__global__ void scalar6(const int* ricci,int* scalar){
    int input=blockIdx.x*blockDim.x+threadIdx.x;if(input>=N)return;
    int z=0;for(int a=0;a<11;++a)z+=eta(a)*ricci[(a*11+a)*N+input];scalar[input]=z;
}
__global__ void projector(const int* ricci,const int* scalar,int* out,Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CELLS)return;
    int output=x/PAD,input=x%PAD;if(output>=N||input>=N)return;
    int a,b,c,d,i,j,k,l;pair(output/55,a,b);pair(output%55,c,d);pair(input/55,i,j);pair(input%55,k,l);
    int z=90*r6(a,b,c,d,i,j,k,l);
    z-=10*(int(a==c)*eta(a)*ricci[(b*11+d)*N+input]-int(a==d)*eta(a)*ricci[(b*11+c)*N+input]
          -int(b==c)*eta(b)*ricci[(a*11+d)*N+input]+int(b==d)*eta(b)*ricci[(a*11+c)*N+input]);
    z+=scalar[input]*eta(a)*eta(b)*(int(a==c&&b==d)-int(a==d&&b==c));
    out[x]=z;atomicMax(&result->max_projector,unsigned(abs(z)));
    if(output==input)atomicAdd(&result->trace,unsigned(z));
}
__global__ void symmetries(const int* p,Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=N*N)return;
    int output=x/N,input=x%N,a,b,c,d;pair(output/55,a,b);pair(output%55,c,d);
    int z=get(p,a,b,c,d,input);
    if(z!=get(p,c,d,a,b,input))atomicAdd(&result->pair_bad,1u);
    if(z-get(p,a,c,b,d,input)+get(p,a,d,b,c,input))atomicAdd(&result->bianchi_bad,1u);
    if(output<121){int i=output/11,j=output%11,tr=0;for(int k=0;k<11;++k)tr+=eta(k)*get(p,k,i,k,j,input);
        if(tr)atomicAdd(&result->ricci_bad,1u);}
}
__global__ void split(const int* p,int8_t* low,int8_t* high,int8_t* sum,
                      int8_t* low_t,int8_t* high_t,int8_t* sum_t,Result* result){
    __shared__ int8_t tl[32][33],th[32][33],ts[32][33];
    int x=blockIdx.x*32+threadIdx.x,y=blockIdx.y*32+threadIdx.y;
    unsigned ml=0,mh=0,ms=0;
    for(int j=0;j<32;j+=8){int index=(y+j)*PAD+x,h=p[index]/16,l=p[index]-16*h;
        low[index]=l;high[index]=h;sum[index]=l+h;
        tl[threadIdx.y+j][threadIdx.x]=l;th[threadIdx.y+j][threadIdx.x]=h;ts[threadIdx.y+j][threadIdx.x]=l+h;
        ml=max(ml,unsigned(abs(l)));mh=max(mh,unsigned(abs(h)));ms=max(ms,unsigned(abs(l+h)));}
    __syncthreads();
    x=blockIdx.y*32+threadIdx.x;y=blockIdx.x*32+threadIdx.y;
    for(int j=0;j<32;j+=8){int index=(y+j)*PAD+x;
        low_t[index]=tl[threadIdx.x][threadIdx.y+j];high_t[index]=th[threadIdx.x][threadIdx.y+j];sum_t[index]=ts[threadIdx.x][threadIdx.y+j];}
    for(int offset=16;offset;offset/=2){ml=max(ml,__shfl_down_sync(0xffffffffu,ml,offset));
        mh=max(mh,__shfl_down_sync(0xffffffffu,mh,offset));ms=max(ms,__shfl_down_sync(0xffffffffu,ms,offset));}
    if(!threadIdx.x){atomicMax(&result->max_low,ml);atomicMax(&result->max_high,mh);atomicMax(&result->max_sum,ms);}
}
__global__ void combine(const int* ll,const int* hh,const int* mixed,const int* p,int64_t* squared,Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CELLS)return;
    int64_t z=-15ll*ll[x]+240ll*hh[x]+16ll*mixed[x];squared[x]=z;
    int64_t residual=z-540ll*p[x];if(residual)atomicAdd(&result->square_bad,1u);
    int row=x/PAD,col=x%PAD;
    if(row<N&&col<N&&residual+2ll*p[x]-539ll*int(row==col))atomicAdd(&result->mutation,1u);
}
__global__ void exact_dots(const int* p,const int64_t* squared,Result* result){
    int x=blockIdx.x;__shared__ int64_t partial[8];
    unsigned h=unsigned(x+19)*2654435761u;int row=h%N,col=(h/17u+unsigned(x)*104729u)%N;
    int64_t z=0;for(int k=threadIdx.x;k<N;k+=256)z+=int64_t(p[row*PAD+k])*p[k*PAD+col];
    for(int offset=16;offset;offset/=2)z+=__shfl_down_sync(0xffffffffu,z,offset);
    if(!(threadIdx.x%32))partial[threadIdx.x/32]=z;
    __syncthreads();
    if(threadIdx.x<32){z=threadIdx.x<8?partial[threadIdx.x]:0;
        for(int offset=16;offset;offset/=2)z+=__shfl_down_sync(0xffffffffu,z,offset);
        if(!threadIdx.x&&z!=squared[row*PAD+col])atomicAdd(&result->dot_bad,1u);}
}
__global__ void gamma_trace(const full_susy::Step* gamma,Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*55)return;
    int a,b,c,d;pair(x/55,a,b);pair(x%55,c,d);int tr=0;
    for(int alpha=0;alpha<32;++alpha){int axes[4]={a,b,c,d};auto v=full_susy::word(gamma,axes,4,alpha);
        if(v.to==alpha)tr+=eta(a)*eta(b)*v.sign;}
    if(tr!=-32*int(x/55==x%55))atomicAdd(&result->gamma_trace_bad,1u);
}
__device__ full_susy::Step y_block(const full_susy::Step* pi,int a,int b,int input,int spin){
    if(a==b)return {spin,0};int sign=1;if(a>b){int t=a;a=b;b=t;sign=-1;}
    auto v=pi[((a*(21-a)/2+b-a-1)*55+input)*32+spin];v.sign*=sign;return v;
}
__device__ int bilinear(const full_susy::Step* gamma,const int8_t* charge,int a,int b,int alpha,full_susy::Step value){
    if(a==b||!value.sign)return 0;int axes[2]={a,b};auto v=full_susy::word(gamma,axes,2,value.to);
    return eta(a)*eta(b)*v.sign*value.sign*charge[alpha*32+v.to];
}
__global__ void omega_ricci(const full_susy::Step* gamma,const int8_t* charge,const full_susy::Step* pi,Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=121*55*1024)return;
    int spin=x%32,alpha=(x/32)%32,input=(x/1024)%55,output=x/(55*1024),b=output/11,d=output%11,z=0;
    for(int a=0;a<11;++a)z+=eta(a)*(bilinear(gamma,charge,a,b,alpha,y_block(pi,a,d,input,spin))
                                   +bilinear(gamma,charge,a,d,alpha,y_block(pi,a,b,input,spin)));
    if(z)atomicAdd(&result->omega_ricci_bad,1u);
}
__device__ int t_symbol(int a,int b,int c,int d,int i,int j,int k,int l){
    return delta2(a,b,i,j)*delta2(c,d,k,l)+delta2(c,d,i,j)*delta2(a,b,k,l);
}
__device__ int omega(int a,int b,int c,int d,int i,int j,int k,int l){
    return 2*t_symbol(a,b,c,d,i,j,k,l)+t_symbol(a,c,b,d,i,j,k,l)-t_symbol(a,d,b,c,i,j,k,l);
}
__global__ void polynomial(Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=POLY)return;
    int monomial=x%66,input=(x/66)%55,gamma=(x/(66*55))%55,output=x/(66*55*55);
    int a,b,u,v,i,j,k,l;symmetric(output,a,b);symmetric(monomial,u,v);pair(gamma,i,j);pair(input,k,l);
    int lhs=delta2(b,v,i,j)*delta2(u,a,k,l)+delta2(a,v,i,j)*delta2(u,b,k,l);
    if(u!=v)lhs+=delta2(b,u,i,j)*delta2(v,a,k,l)+delta2(a,u,i,j)*delta2(v,b,k,l);
    int curvature=omega(a,u,b,v,i,j,k,l);
    if(u!=v)curvature+=omega(a,v,b,u,i,j,k,l);
    // Common eta(u)eta(v) is nonzero and has been canceled from both sides.
    if(3*lhs+curvature)atomicAdd(&result->polynomial_bad,1u);
    if(3*lhs-curvature)atomicAdd(&result->polynomial_mutation,1u);
}
__global__ void pack(const int* p,int16_t* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<N*N)out[x]=p[(x/N)*PAD+x%N];}
}

int main(int argc,char** argv){using namespace graviton_lift;try{
    if(argc!=4)throw std::runtime_error("usage: graviton_lift BASIS.bin GAMMA_PROJECTOR.bin OUTPUT.json");
    std::ifstream in(argv[1],std::ios::binary|std::ios::ate);if(!in||in.tellg()!=28680)throw std::runtime_error("basis size");
    char magic[8];in.seekg(0);in.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");
    std::vector<int8_t> hg(12288);in.seekg(16392);in.read((char*)hg.data(),hg.size());if(!in)throw std::runtime_error("basis read");
    std::ifstream pi_file(argv[2],std::ios::binary|std::ios::ate);
    if(!pi_file||pi_file.tellg()!=8+(55*55*32+55*330*32)*8)throw std::runtime_error("gamma projector size");
    pi_file.seekg(0);pi_file.read(magic,8);if(std::string(magic,8)!="GRAVPOL1")throw std::runtime_error("gamma projector header");
    std::vector<full_susy::Step> hpi(55*55*32);pi_file.read((char*)hpi.data(),hpi.size()*8);if(!pi_file)throw std::runtime_error("gamma projector read");
    for(auto v:hpi)if(v.to<0||v.to>=32||v.sign<-90||v.sign>90)throw std::runtime_error("gamma projector bound");
    auto* gamma=alloc<int8_t>(12288);ck(cudaMemcpy(gamma,hg.data(),12288,cudaMemcpyHostToDevice));
    auto* steps=alloc<full_susy::Step>(352);auto* basis=alloc<full_susy::Stats>(1);auto* result=alloc<Result>(1);
    auto* pi=alloc<full_susy::Step>(hpi.size());ck(cudaMemcpy(pi,hpi.data(),hpi.size()*8,cudaMemcpyHostToDevice));
    auto* ricci=alloc<int>(121*N);auto* scalar=alloc<int>(N);auto* p=alloc<int>(CELLS);
    auto* low=alloc<int8_t>(CELLS);auto* high=alloc<int8_t>(CELLS);auto* sum=alloc<int8_t>(CELLS);
    auto* low_t=alloc<int8_t>(CELLS);auto* high_t=alloc<int8_t>(CELLS);auto* sum_t=alloc<int8_t>(CELLS);
    auto* ll=alloc<int>(CELLS);auto* hh=alloc<int>(CELLS);auto* mixed=alloc<int>(CELLS);auto* squared=alloc<int64_t>(CELLS);
    full_susy::steps<<<4,256>>>(gamma,gamma+11264,steps,basis);
    ricci6<<<(121*N+255)/256,256>>>(ricci);scalar6<<<(N+255)/256,256>>>(ricci,scalar);
    projector<<<(CELLS+255)/256,256>>>(ricci,scalar,p,result);
    Result bounds{};ck(cudaMemcpy(&bounds,result,sizeof(bounds),cudaMemcpyDeviceToHost));
    if(bounds.max_projector>1024)throw std::runtime_error("projector coefficient bound");
    split<<<dim3(PAD/32,PAD/32),dim3(32,8)>>>(p,low,high,sum,low_t,high_t,sum_t,result);
    ck(cudaMemcpy(&bounds,result,sizeof(bounds),cudaMemcpyDeviceToHost));
    if(bounds.max_low>15||bounds.max_high>64||bounds.max_sum>79)throw std::runtime_error("int8 split bound");
    // All int32 accumulations are bounded by 3040*79^2 < 2^31.
    cublasHandle_t handle;bc(cublasCreate(&handle));
    auto square=[&](const int8_t* a,const int8_t* at,int* c){int one=1,zero=0;
        bc(cublasGemmEx(handle,CUBLAS_OP_T,CUBLAS_OP_N,PAD,PAD,PAD,&one,at,CUDA_R_8I,PAD,
                       a,CUDA_R_8I,PAD,&zero,c,CUDA_R_32I,PAD,CUBLAS_COMPUTE_32I,CUBLAS_GEMM_DEFAULT_TENSOR_OP));};
    square(low,low_t,ll);square(high,high_t,hh);square(sum,sum_t,mixed);
    combine<<<(CELLS+255)/256,256>>>(ll,hh,mixed,p,squared,result);
    exact_dots<<<4096,256>>>(p,squared,result);
    symmetries<<<(N*N+255)/256,256>>>(p,result);
    gamma_trace<<<(55*55+255)/256,256>>>(steps,result);
    omega_ricci<<<(121*55*1024+255)/256,256>>>(steps,gamma+11264,pi,result);
    polynomial<<<(POLY+255)/256,256>>>(result);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};full_susy::Stats b{};
    ck(cudaMemcpy(&h,result,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&b,basis,sizeof(b),cudaMemcpyDeviceToHost));
    printf("Weyl trace=%u max=%u pair=%u Bianchi=%u Ricci=%u square=%u dots=%u mutation=%u gamma_trace=%u polynomial=%u mutation=%u\n",
           h.trace,h.max_projector,h.pair_bad,h.bianchi_bad,h.ricci_bad,h.square_bad,h.dot_bad,h.mutation,h.gamma_trace_bad,h.polynomial_bad,h.polynomial_mutation);
    printf("Omega Ricci on gamma-traceless inputs=%u\n",h.omega_ricci_bad);
    if(b.bad||h.bad||h.trace!=540*1144||h.pair_bad||h.bianchi_bad||h.ricci_bad||h.square_bad||h.dot_bad||!h.mutation||h.gamma_trace_bad||h.polynomial_bad||!h.polynomial_mutation||h.omega_ricci_bad)
        throw std::runtime_error("polynomial graviton lift gate");
    auto* packed=alloc<int16_t>(N*N);pack<<<(N*N+255)/256,256>>>(p,packed);std::vector<int16_t> hp(N*N);
    ck(cudaMemcpy(hp.data(),packed,hp.size()*2,cudaMemcpyDeviceToHost));std::ofstream payload(std::string(argv[3])+".bin",std::ios::binary);
    payload.write("GRAVW114",8);payload.write((char*)hp.data(),hp.size()*2);payload.close();
    std::ofstream report(std::string(argv[3])+".tmp");report<<"{\"schema\":\"scalar-graviton-polynomial-lift-v1\",\"passed\":true,"
      "\"ambient_pair_dimension\":3025,\"Weyl_projector_rank\":1144,\"projector_denominator\":540,\"projector_trace\":"<<h.trace
      <<",\"projector_max_coefficient\":"<<h.max_projector<<",\"projector_residuals\":0,\"Bianchi_residuals\":0,\"Ricci_residuals\":0,"
        "\"independent_int64_dots\":4096,\"dot_mismatches\":0,\"identity_shift_mutation_residuals\":"<<h.mutation
      <<",\"gamma_two_form_trace_residuals\":0,\"Omega_Ricci_input_checks\":6814720,\"Omega_Ricci_residuals\":0,\"quadratic_formal_coefficients\":"<<POLY
      <<",\"quadratic_residuals\":0,\"wrong_curvature_sign_residuals\":"<<h.polynomial_mutation
      <<",\"scope\":\"Exact Weyl projector and complete formal polynomial graviton field/gauge identity. Trace identity supports the accompanying analytic right-inverse proof; full scalar source gauge resolution remains open.\"}\n";
    report.close();if(!payload||!report||std::rename((std::string(argv[3])+".tmp").c_str(),argv[3]))throw std::runtime_error("output write");
    bc(cublasDestroy(handle));ck(cudaDeviceReset());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
