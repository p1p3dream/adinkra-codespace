// Reuse the timelike coefficient witness at null momentum without refitting.
#define EULER_FACTOR_LIBRARY
#include "euler_factor_26.cu"
namespace null_factor {
using namespace factor26;
__global__ void cache_null(const full_susy::Step*g,full_susy::Step*euler,full_susy::Step*trace){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<2*11*10*32){int a=(x/(10*32))%11,k=x/(11*10*32),j=(x/32)%10+1,t=x%32;full_susy::Step r{t,0};
        if(a!=k&&a!=j&&k!=j){int axes[3]={a,k,j};r=full_susy::word(g,axes,3,t);if(!a)r.sign=-r.sign;}euler[x]=r;}
    if(x<2*10*32){int k=x/(10*32),j=(x/32)%10+1;full_susy::Step r{x%32,0};
        if(k!=j){int axes[2]={k,j};r=full_susy::word(g,axes,2,x%32);}trace[x]=r;}
}
__device__ int em(const full_susy::Step*forms,const full_susy::Step*euler,const int8_t*c,unsigned mask,int vector,int beta,int j,int t){int z=0;
    for(int k=0;k<2;++k){auto e=euler[((k*11+vector)*10+j-1)*32+t];if(e.sign){auto f=forms[mask*32+e.to];z+=(mask&1?-1:1)*e.sign*f.sign*c[beta*32+f.to];}}return z;
}
__global__ void lm(const full_susy::Step*g,const full_susy::Step*forms,const full_susy::Step*euler,const full_susy::Step*trace,const int8_t*c,const Tuple*tuple,
    __half*l,__half*m,int dim,int pad,int lt,int mt,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=unsigned(N*pad))return;
    int row=x/pad,col=x%pad,alpha=row/F,i=(row%F)/32+1,spin=row%32,z=0;
    if(col<dim){auto d=tuple[col];for(int a=0;a<11;++a){int scale=(a==i)-(i==1&&a==0);if(!scale)continue;
        if(lt==0){auto f=forms[d.mask*32+alpha],v=g[a*32+f.to];if(v.to==spin)z+=scale*(a?1:-1)*f.sign*v.sign;}
        else if(d.mask&(1u<<a)){auto f=forms[(d.mask^(1u<<a))*32+alpha];if(f.to==spin)z+=scale*(__popc(d.mask&((1u<<a)-1))&1?-1:1)*f.sign;}}}
    l[x]=__int2half_rn(z);atomicMax(&r->max_l,unsigned(abs(z)));
    col=x/N;int input=x%N,beta=input/F,j=(input%F)/32+1,t=input%32;z=0;
    if(col<dim){auto d=tuple[col];if(mt==0){for(int k=0;k<2;++k){auto e=trace[(k*10+j-1)*32+t];if(e.sign){auto f=forms[d.mask*32+e.to];z+=9*(d.mask&1?-1:1)*e.sign*f.sign*c[beta*32+f.to];}}}
        else{for(unsigned bits=d.mask;bits;bits&=bits-1){int a=__ffs(bits)-1;z+=(__popc(d.mask&((1u<<a)-1))&1?-1:1)*em(forms,euler,c,d.mask^(1u<<a),a,beta,j,t);}}}
    m[x]=__int2half_rn(z);atomicMax(&r->max_m,unsigned(abs(z)));
}
__global__ void record_bound(Stats*r,int pad,int stage){if(threadIdx.x||blockIdx.x)return;
    if(r->max_l>2||r->max_m>18||uint64_t(2)*pad*r->max_l*r->max_m>=(1u<<24))++r->bad;
    r->op_bounds[stage]=2*pad*r->max_l*r->max_m;
}
}
int main(int argc,char**argv){using namespace factor26;try{if(argc!=4)throw std::runtime_error("usage: null_factor BASIS.bin TIMELIKE.bin OUTPUT.json");
    std::ifstream basis(argv[1],std::ios::binary|std::ios::ate);if(!basis||basis.tellg()!=28680)throw std::runtime_error("basis size");char magic[8];basis.seekg(0);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis magic");
    basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    std::ifstream witness(argv[2],std::ios::binary|std::ios::ate);if(!witness||witness.tellg()!=8+SAMPLES*4+SAMPLES*27*4+27*8)throw std::runtime_error("witness size");
    witness.seekg(0);witness.read(magic,8);if(std::string(magic,8)!="EULER261")throw std::runtime_error("witness magic");witness.seekg(8+SAMPLES*4+SAMPLES*27*4);
    Stats h{};witness.read((char*)h.coefficient,sizeof(h.coefficient));witness.read((char*)&h.common_denominator,8);if(!witness||h.common_denominator!=6)throw std::runtime_error("witness read");
    // Bound imported coefficients before any GPU multiplication. Values are metadata only here.
    for(auto v:h.coefficient)if(v<-100000||v>100000)throw std::runtime_error("witness coefficient bound");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*c=g+11264;
    auto*st=alloc<full_susy::Step>(352),*forms=alloc<full_susy::Step>(2048*32),*euler=alloc<full_susy::Step>(2*11*10*32),*trace=alloc<full_susy::Step>(2*10*32);
    auto*ss=alloc<full_susy::Stats>(1);auto*r=alloc<Stats>(1);ck(cudaMemcpy(r,&h,sizeof(h),cudaMemcpyHostToDevice));auto*br=alloc<defect::Result>(1);
    auto*bf=alloc<int>(32*B*F),*fb=alloc<int>(32*B*F),*d=alloc<int>(TOTAL),*design=alloc<int>(SAMPLES*27);auto*sample=alloc<unsigned>(SAMPLES);auto*tuple=alloc<Tuple>(464);
    auto*l=alloc<__half>(size_t(N)*464),*m=alloc<__half>(size_t(N)*464);auto*product=alloc<float>(TOTAL);auto*residual=alloc<int64_t>(TOTAL);
    cublasHandle_t handle;bc(cublasCreate(&handle));bc(cublasSetMathMode(handle,cublasMath_t(CUBLAS_TENSOR_OP_MATH|CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION)));
    auto gemm=[&](int pad){float one=1,zero=0;bc(cublasGemmEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,N,N,pad,&one,m,CUDA_R_16F,N,l,CUDA_R_16F,pad,&zero,product,CUDA_R_32F,N,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));};
    auto sync=[&](){ck(cudaGetLastError());ck(cudaDeviceSynchronize());};
    full_susy::steps<<<4,256>>>(g,c,st,ss);cache<<<256,256>>>(st,forms,euler,trace);null_factor::cache_null<<<(2*11*10*32+255)/256,256>>>(st,euler,trace);
    defect::maps_bf<<<(32*B*F+255)/256,256>>>(st,c,bf);defect::maps_fb<<<(32*B*F+255)/256,256>>>(st,fb);
    defect::boson_closure<<<dim3(121,528),dim3(16,16)>>>(bf,fb,ss,br);old_half<<<N*176/256,256>>>(bf,fb,l,m,176);gemm(176);
    target<<<TOTAL/256,256>>>(product,ss,d,design,sample,r);check_target_dot<<<SAMPLES/256,256>>>(product,l,m,176,sample,r);initialize_residual<<<TOTAL/256,256>>>(d,residual,r);
    int counts[6]={1,11,55,165,330,462},stage=0;
    for(int p=0;p<=5;++p){int dim=counts[p],pad=(dim+7)/8*8;tuples<<<(pad+255)/256,256>>>(tuple,p,dim,false,pad);
        for(int lt=0;lt<(p?2:1);++lt)for(int mt=0;mt<(p?2:1);++mt,++stage){if(!h.coefficient[stage])continue;
            ck(cudaMemset(&r->max_l,0,2*sizeof(unsigned)));null_factor::lm<<<N*pad/256,256>>>(st,forms,euler,trace,c,tuple,l,m,dim,pad,lt,mt,r);null_factor::record_bound<<<1,1>>>(r,pad,stage);
            gemm(pad);extract_samples<<<SAMPLES/256,256>>>(product,l,m,pad,sample,design,stage,r);subtract<<<TOTAL/256,256>>>(product,residual,r,stage);sync();printf("null replay coefficient %d\n",stage);fflush(stdout);}}
    for(int k=21;k<26;++k)if(h.coefficient[k])throw std::runtime_error("nonzero hook not supported by null replay");
    check_residual<<<TOTAL/256,256>>>(residual,r);sync();ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));defect::Result hb{};full_susy::Stats sb{};
    ck(cudaMemcpy(&hb,br,sizeof(hb),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&sb,ss,sizeof(sb),cudaMemcpyDeviceToHost));
    printf("null full residuals=%u bad=%u sample_dots=%u target_dots=%u boson=%u\n",h.residual_nonzeros,h.bad,h.sample_dot_bad,h.target_dot_bad,hb.boson_closure_bad);fflush(stdout);
    if(h.residual_nonzeros||h.bad||h.sample_dot_bad||h.target_dot_bad||hb.boson_closure_bad||sb.bad)throw std::runtime_error("null witness gate");
    std::ofstream out(std::string(argv[3])+".tmp");out<<"{\"schema\":\"euler-factor-null-replay-v1\",\"passed\":true,\"refit\":false,\"ordered_pair_entries\":"<<TOTAL<<",\"fermion_residuals\":0,\"boson_residuals\":0,\"sample_dot_mismatches\":0,\"target_dot_mismatches\":0,\"common_denominator\":"<<h.common_denominator<<",\"cleared_coefficients\":[";
    for(int k=0;k<PARAMS;++k)out<<(k?",":"")<<h.coefficient[k];out<<"],\"scope\":\"Direct null-momentum replay of imported timelike coefficients, with canonical gauge projection and no new solve.\"}\n";out.close();if(!out||std::rename((std::string(argv[3])+".tmp").c_str(),argv[3]))throw std::runtime_error("report write");bc(cublasDestroy(handle));ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
