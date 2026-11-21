// Canonical symmetric-charge Clifford basis for the Euler factor.
#define EULER_FACTOR_LIBRARY
#include "euler_factor_26.cu"
namespace canonical14 {
using namespace factor26;
constexpr int PAIRS=1024,CELLS=F*F;
__device__ unsigned canonical_index(unsigned index){unsigned row=index/N,col=index%N;return ((row/F)*32+col/F)*CELLS+(row%F)*F+col%F;}
__global__ void left(const full_susy::Step*forms,const int8_t*c,const Tuple*tuple,__half*l,int dim,int pad,Stats*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=PAIRS*pad)return;
    int pair=x/pad,col=x%pad,z=0;if(col<dim){auto mask=tuple[col].mask;auto v=forms[mask*32+pair%32];z=(mask&1?-1:1)*v.sign*c[(pair/32)*32+v.to];
        auto w=forms[mask*32+pair/32];if(z!=(mask&1?-1:1)*w.sign*c[(pair%32)*32+w.to])atomicAdd(&r->bad,1u);}
    l[x]=__int2half_rn(z);atomicMax(&r->max_l,unsigned(abs(z)));
}
__device__ int eval(const full_susy::Step*g,const full_susy::Step*forms,const full_susy::Step*euler,const full_susy::Step*trace,unsigned mask,int i,int spin,int j,int t,int kind){int z=0;
    if(kind==0){auto a=trace[(j-1)*32+t],b=forms[mask*32+a.to],v=g[i*32+b.to];if(v.to==spin)z=9*a.sign*b.sign*v.sign;}
    if(kind==1){for(unsigned bits=mask;bits;bits&=bits-1){int a=__ffs(bits)-1;auto e=euler[(a*10+j-1)*32+t];if(!e.sign)continue;
        auto b=forms[(mask^(1u<<a))*32+e.to],v=g[i*32+b.to];if(v.to==spin)z+=(a?1:-1)*(__popc(mask&((1u<<a)-1))&1?-1:1)*e.sign*b.sign*v.sign;}}
    if(kind==2){auto e=euler[(i*10+j-1)*32+t];if(e.sign){auto v=forms[mask*32+e.to];if(v.to==spin)z=e.sign*v.sign;}}
    if(kind==3&&(mask&(1u<<i))){auto e=trace[(j-1)*32+t],v=forms[(mask^(1u<<i))*32+e.to];if(v.to==spin)z=9*(__popc(mask&((1u<<i)-1))&1?-1:1)*e.sign*v.sign;}
    if(kind==4&&(mask&(1u<<i))){unsigned tail=mask^(1u<<i);int sign=__popc(mask&((1u<<i)-1))&1?-1:1;
        for(unsigned bits=tail;bits;bits&=bits-1){int a=__ffs(bits)-1;auto e=euler[(a*10+j-1)*32+t];if(!e.sign)continue;auto v=forms[(tail^(1u<<a))*32+e.to];
            if(v.to==spin)z+=sign*(a?1:-1)*(__popc(tail&((1u<<a)-1))&1?-1:1)*e.sign*v.sign;}}
    return z;
}
__global__ void right(const full_susy::Step*g,const full_susy::Step*forms,const full_susy::Step*euler,const full_susy::Step*trace,const Tuple*tuple,__half*m,int dim,int pad,int kind,Stats*r){
    unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=unsigned(pad*CELLS))return;int col=x/CELLS,entry=x%CELLS,row=entry/F,input=entry%F,z=0;
    if(col<dim)z=eval(g,forms,euler,trace,tuple[col].mask,row/32+1,row%32,input/32+1,input%32,kind);m[x]=__int2half_rn(z);atomicMax(&r->max_m,unsigned(abs(z)));
}
__global__ void samples(const float*p,const __half*l,const __half*m,int pad,const unsigned*sample,int*design,int stage,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=SAMPLES)return;
    unsigned index=canonical_index(sample[x]);float v=p[index];if(v!=truncf(v))atomicAdd(&r->bad,1u);design[x*27+stage]=int(v);int64_t exact=0;
    for(int k=0;k<pad;++k)exact+=int64_t(__half2int_rn(l[(index/CELLS)*pad+k]))*__half2int_rn(m[k*CELLS+index%CELLS]);if(exact!=int64_t(v))atomicAdd(&r->sample_dot_bad,1u);
}
__global__ void subtract(const float*p,int64_t*out,Stats*r,int stage){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x<TOTAL){float v=p[canonical_index(x)];if(v!=truncf(v)||fabsf(v)>r->op_bounds[stage]){atomicAdd(&r->bad,1u);return;}out[x]-=r->coefficient[stage]*int64_t(v);}}
__global__ void mutation(const float*p,const int64_t*out,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x<TOTAL&&out[x]-r->common_denominator*int64_t(p[canonical_index(x)]))atomicAdd(&r->mutation_nonzeros,1u);}
}
int main(int argc,char**argv){using namespace factor26;try{if(argc!=3)throw std::runtime_error("usage: canonical14 BASIS.bin OUTPUT.json");
    std::ifstream basis(argv[1],std::ios::binary|std::ios::ate);if(!basis||basis.tellg()!=28680)throw std::runtime_error("basis size");char magic[8];basis.seekg(0);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis magic");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*c=g+11264;
    auto*st=alloc<full_susy::Step>(352),*forms=alloc<full_susy::Step>(2048*32),*euler=alloc<full_susy::Step>(11*10*32),*trace=alloc<full_susy::Step>(10*32);
    auto*ss=alloc<full_susy::Stats>(1);auto*r=alloc<Stats>(1);auto*bf=alloc<int>(32*B*F),*fb=alloc<int>(32*B*F),*d=alloc<int>(TOTAL),*design=alloc<int>(SAMPLES*27);
    auto*sample=alloc<unsigned>(SAMPLES),*work=alloc<unsigned>(3*SAMPLES*28);auto*tuple=alloc<Tuple>(464);
    auto*l=alloc<__half>(size_t(N)*464),*m=alloc<__half>(size_t(464)*canonical14::CELLS);auto*product=alloc<float>(TOTAL);auto*residual=alloc<int64_t>(TOTAL);
    cublasHandle_t handle;bc(cublasCreate(&handle));bc(cublasSetMathMode(handle,cublasMath_t(CUBLAS_TENSOR_OP_MATH|CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION)));
    auto gemm=[&](int rows,int cols,int pad){float one=1,zero=0;bc(cublasGemmEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,cols,rows,pad,&one,m,CUDA_R_16F,cols,l,CUDA_R_16F,pad,&zero,product,CUDA_R_32F,cols,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));};
    auto sync=[&](){ck(cudaGetLastError());ck(cudaDeviceSynchronize());};
    full_susy::steps<<<4,256>>>(g,c,st,ss);cache<<<256,256>>>(st,forms,euler,trace);old_maps<<<(32*B*F+255)/256,256>>>(st,c,bf,fb,ss);old_half<<<N*176/256,256>>>(bf,fb,l,m,176);gemm(N,N,176);
    target<<<TOTAL/256,256>>>(product,ss,d,design,sample,r);target_samples<<<SAMPLES/256,256>>>(d,sample,design);check_target_dot<<<SAMPLES/256,256>>>(product,l,m,176,sample,r);
    auto pass=[&](bool verify){int degrees[3]={1,2,5},dims[3]={11,55,462},stage=0;for(int pi=0;pi<3;++pi){int p=degrees[pi],dim=dims[pi],pad=(dim+7)/8*8;tuples<<<(pad+255)/256,256>>>(tuple,p,dim,false,pad);
        for(int kind=0;kind<(p==1?4:5);++kind,++stage){ck(cudaMemset(&r->max_l,0,2*sizeof(unsigned)));canonical14::left<<<canonical14::PAIRS*pad/256,256>>>(forms,c,tuple,l,dim,pad,r);
            canonical14::right<<<pad*canonical14::CELLS/256,256>>>(st,forms,euler,trace,tuple,m,dim,pad,kind,r);bounds<<<1,1>>>(r,pad,stage);gemm(canonical14::PAIRS,canonical14::CELLS,pad);
            if(verify)canonical14::subtract<<<TOTAL/256,256>>>(product,residual,r,stage);else canonical14::samples<<<SAMPLES/256,256>>>(product,l,m,pad,sample,design,stage,r);sync();printf("canonical %s %d/14\n",verify?"verify":"fit",stage+1);fflush(stdout);}}};
    pass(false);solve<<<3,256>>>(design,work,r);reconstruct<<<1,1>>>(r);sync();Stats h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("canonical ranks=%u,%u,%u inconsistent=%u,%u,%u bad=%u dots=%u target=%u\n",h.rank[0],h.rank[1],h.rank[2],h.inconsistent[0],h.inconsistent[1],h.inconsistent[2],h.bad,h.sample_dot_bad,h.target_dot_bad);fflush(stdout);
    for(int j=0;j<3;++j)if(h.rank[j]!=14||h.inconsistent[j])throw std::runtime_error("canonical rank/consistency gate");if(h.bad||h.sample_dot_bad||h.target_dot_bad||!h.common_denominator)throw std::runtime_error("canonical arithmetic gate");
    for(int k=0;k<14;++k)printf("canonical coefficient %d=%lld/%lld\n",k,(long long)h.numerator[k],(long long)h.denominator[k]);fflush(stdout);
    initialize_residual<<<TOTAL/256,256>>>(d,residual,r);pass(true);check_residual<<<TOTAL/256,256>>>(residual,r);sync();ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("canonical full residuals=%u bad=%u\n",h.residual_nonzeros,h.bad);if(h.residual_nonzeros||h.bad)throw std::runtime_error("canonical full identity gate");
    canonical14::mutation<<<TOTAL/256,256>>>(product,residual,r);sync();ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));if(!h.mutation_nonzeros)throw std::runtime_error("canonical mutation gate");
    std::vector<int>hd(SAMPLES*27);std::vector<unsigned>hs(SAMPLES);ck(cudaMemcpy(hd.data(),design,hd.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hs.data(),sample,hs.size()*4,cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("EULERC14",8);payload.write((char*)hs.data(),hs.size()*4);payload.write((char*)hd.data(),hd.size()*4);payload.write((char*)h.coefficient,sizeof(h.coefficient));payload.write((char*)&h.common_denominator,8);payload.close();
    std::ofstream out(std::string(argv[2])+".tmp");out<<"{\"schema\":\"euler-factor-canonical14-v1\",\"passed\":true,\"parameters\":14,\"rank_three_primes\":[14,14,14],\"full_residual_nonzeros\":0,\"full_entries\":"<<TOTAL<<",\"sample_dot_mismatches\":0,\"target_dot_mismatches\":0,\"common_denominator\":"<<h.common_denominator<<",\"coefficients\":[";
    for(int k=0;k<14;++k)out<<(k?",":"")<<"["<<h.numerator[k]<<","<<h.denominator[k]<<"]";out<<"],\"wrong_last_coefficient_nonzeros\":"<<h.mutation_nonzeros<<",\"scope\":\"Unique factor in the stated 14-dimensional symmetric-charge covariant basis; no auxiliary completion.\"}\n";out.close();if(!payload||!out||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("report write");bc(cublasDestroy(handle));ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
