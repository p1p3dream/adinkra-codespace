// Complete constant Lorentz-equivariant Euler-factor ansatz, tested off shell.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
#include <cuda_fp16.h>
#include <cublas_v2.h>
#include <climits>
namespace factor26 {
constexpr int F=320,B=175,N=32*F,SAMPLES=32768,PARAMS=26;
constexpr uint32_t TOTAL=N*N;
struct Tuple {unsigned mask;int vector;};
struct Stats {unsigned bad,max_l,max_m,sample_dot_bad,rank[3],inconsistent[3],residual_nonzeros,boson_bad;
    unsigned solutions[3][PARAMS];int64_t numerator[PARAMS],denominator[PARAMS],coefficient[PARAMS],common_denominator;
    unsigned op_bounds[PARAMS],target_dot_bad,mutation_nonzeros;};
void bc(cublasStatus_t s){if(s!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS status "+std::to_string(int(s)));}
__device__ int choose(int n,int k){int v=1;for(int j=1;j<=k;++j)v=v*(n-j+1)/j;return v;}
__device__ unsigned mask_at(int index,int p){unsigned mask=0;int next=0;
    for(int j=0;j<p;++j){while(index>=choose(10-next,p-j-1)){index-=choose(10-next,p-j-1);++next;}mask|=1u<<next++;}return mask;}
__global__ void cache(const full_susy::Step*g,full_susy::Step*forms,full_susy::Step*euler,full_susy::Step*trace){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<2048*32){unsigned mask=x/32;full_susy::Step r{x%32,1};for(int a=10;a>=0;--a)if(mask&(1u<<a)){auto v=g[a*32+r.to];r.to=v.to;r.sign*=v.sign;}forms[x]=r;}
    if(x<11*10*32){int a=x/(10*32),j=(x/32)%10+1,t=x%32;full_susy::Step r{t,0};if(a&&a!=j){int axes[3]={a,0,j};r=full_susy::word(g,axes,3,t);}euler[x]=r;}
    if(x<10*32){int axes[2]={0,x/32+1};trace[x]=full_susy::word(g,axes,2,x%32);}
}
__global__ void tuples(Tuple*out,int p,int dimension,bool hook,int padded){int col=blockIdx.x*blockDim.x+threadIdx.x;if(col>=padded)return;
    if(col>=dimension){out[col]={0,-1};return;}int count=choose(11,p);out[col]={mask_at(hook?col%count:col,p),hook?col/count:-1};
}
__device__ int raw_m(const full_susy::Step*forms,const full_susy::Step*euler,const int8_t*c,unsigned mask,int vector,int beta,int j,int t){
    auto e=euler[(vector*10+j-1)*32+t];if(!e.sign)return 0;auto f=forms[mask*32+e.to];return (mask&1?-1:1)*e.sign*f.sign*c[beta*32+f.to];
}
__global__ void build_l(const full_susy::Step*g,const full_susy::Step*forms,const Tuple*tuple,__half*out,int dimension,int padded,int type,Stats*s){
    unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=unsigned(N*padded))return;int row=x/padded,col=x%padded,alpha=row/F,i=(row%F)/32+1,spin=row%32,z=0;
    if(col<dimension){auto d=tuple[col];auto f=forms[d.mask*32+alpha];
        if(type==0){auto v=g[i*32+f.to];if(v.to==spin)z=f.sign*v.sign;}
        else if(type==1){if(d.mask&(1u<<i)){auto v=forms[(d.mask^(1u<<i))*32+alpha];if(v.to==spin)z=(__popc(d.mask&((1u<<i)-1))&1?-1:1)*v.sign;}}
        else if(i==d.vector&&f.to==spin)z=f.sign;
    }out[x]=__int2half_rn(z);atomicMax(&s->max_l,unsigned(abs(z)));
}
__global__ void build_m(const full_susy::Step*forms,const full_susy::Step*euler,const full_susy::Step*trace,const int8_t*c,const Tuple*tuple,__half*out,int p,int dimension,int padded,int type,Stats*s){
    unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=unsigned(padded*N))return;int col=x/N,input=x%N,beta=input/F,j=(input%F)/32+1,t=input%32,z=0;
    if(col<dimension){auto d=tuple[col];unsigned mask=d.mask;
        if(type==0){auto e=trace[(j-1)*32+t],f=forms[mask*32+e.to];z=9*(mask&1?-1:1)*e.sign*f.sign*c[beta*32+f.to];}
        else if(type==1){for(unsigned bits=mask;bits;bits&=bits-1){int a=__ffs(bits)-1,pos=__popc(mask&((1u<<a)-1));
            z+=(pos&1?-1:1)*raw_m(forms,euler,c,mask^(1u<<a),a,beta,j,t);}}
        else{int u=d.vector,den=(p+1)*(12-p);z=den*raw_m(forms,euler,c,mask,u,beta,j,t);
            if(!(mask&(1u<<u))){unsigned all=mask|(1u<<u);int upos=__popc(all&((1u<<u)-1));
                for(unsigned bits=all;bits;bits&=bits-1){int a=__ffs(bits)-1,apos=__popc(all&((1u<<a)-1));
                    z-=(12-p)*((upos+apos)&1?-1:1)*raw_m(forms,euler,c,all^(1u<<a),a,beta,j,t);}}
            else{unsigned tail=mask^(1u<<u);int upos=__popc(mask&((1u<<u)-1));
                for(int a=0;a<11;++a)if(!(tail&(1u<<a))){int apos=__popc(tail&((1u<<a)-1));
                    z-=(p+1)*(u?1:-1)*(a?1:-1)*((upos+apos)&1?-1:1)*raw_m(forms,euler,c,tail|(1u<<a),a,beta,j,t);}}}
    }out[x]=__int2half_rn(z);atomicMax(&s->max_m,unsigned(abs(z)));
}
__global__ void old_maps(const full_susy::Step*g,const int8_t*c,int*bf,int*fb,full_susy::Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<32*B*F){int alpha=x/(B*F),row=(x/F)%B,col=x%F,v=col/32+1,t=col%32,z=0;
        if(row<55){int a,b;defect::qp(row,a,b);z=defect::bh(g,c,a,b,alpha,v,t);}else{int a,b,d;null_arrow::triple(row-55,a,b,d,1);z=defect::ba(g,c,a,b,d,alpha,v,t);}bf[x]=z;
        int fr=(x/B)%F,bc=x%B,axis=fr/32+1,spin=fr%32;z=0;
        if(bc<55){for(int j=1;j<11;++j){int h=defect::hvalue(bc,axis,j);if(h){int axes[2]={0,j};auto e=full_susy::word(g,axes,2,alpha);if(e.to==spin)z-=3*h*e.sign;}}}
        else{int a,b,d;null_arrow::triple(bc-55,a,b,d,1);int axes[5]={axis,0,a,b,d};auto e=full_susy::word(g,axes,5,alpha);if(e.to==spin)z+=e.sign;
            int quad[4]={0,a,b,d},position=-1;for(int k=1;k<4;++k)if(quad[k]==axis)position=k;
            if(position>=0){int rest[3],n=0;for(int k=0;k<4;++k)if(k!=position)rest[n++]=quad[k];auto v=full_susy::word(g,rest,3,alpha);if(v.to==spin)z+=(position&1?3:-3)*v.sign;}}
        fb[x]=z;
    }
    if(x<1024){int alpha=x/32,beta=x%32;auto t=g[beta];s->translation[x]=c[alpha*32+t.to]*t.sign;}
}
__global__ void old_half(const int*bf,const int*fb,__half*l,__half*m,int padded){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=unsigned(N*padded))return;
    int row=x/padded,k=x%padded; l[x]=__int2half_rn(k<B?fb[row*B+k]:0);
    m[k*N+row]=__int2half_rn(k<B?bf[((row/F)*B+k)*F+row%F]:0);
}
__device__ unsigned hash(unsigned x){x^=x>>16;x*=0x7feb352d;x^=x>>15;x*=0x846ca68b;x^=x>>16;return x;}
__device__ uint32_t swap_charge(uint32_t x){unsigned row=x/N,col=x%N;return ((col/F)*F+row%F)*N+(row/F)*F+col%F;}
__global__ void target(const float*p,const full_susy::Stats*s,int*d,int*design,unsigned*sample,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<TOTAL){int row=x/N,col=x%N;float v=p[x]+p[swap_charge(x)];if(v!=truncf(v))atomicAdd(&r->bad,1u);
        d[x]=int(v)-12*s->translation[(row/F)*32+col/F]*int(row%F==col%F);}
    if(x<SAMPLES)sample[x]=hash(x+117u)%TOTAL;
}
__global__ void target_samples(const int*d,const unsigned*sample,int*design){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<SAMPLES)design[x*27+26]=d[sample[x]];}
__global__ void extract_samples(const float*p,const __half*l,const __half*m,int padded,const unsigned*sample,int*design,int stage,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=SAMPLES)return;
    unsigned index=sample[x],swapped=swap_charge(index);float v=p[index]+p[swapped];if(v!=truncf(v))atomicAdd(&r->bad,1u);design[x*27+stage]=int(v);
    int64_t exact=0;int row=index/N,col=index%N,srow=swapped/N,scol=swapped%N;
    for(int k=0;k<padded;++k)exact+=int64_t(__half2int_rn(l[row*padded+k]))*__half2int_rn(m[k*N+col])+int64_t(__half2int_rn(l[srow*padded+k]))*__half2int_rn(m[k*N+scol]);
    if(exact!=int64_t(v))atomicAdd(&r->sample_dot_bad,1u);
}
__global__ void check_target_dot(const float*p,const __half*l,const __half*m,int padded,const unsigned*sample,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=SAMPLES)return;
    unsigned index=sample[x],swapped=swap_charge(index);int64_t exact=0;
    for(int k=0;k<padded;++k)exact+=int64_t(__half2int_rn(l[(index/N)*padded+k]))*__half2int_rn(m[k*N+index%N])+int64_t(__half2int_rn(l[(swapped/N)*padded+k]))*__half2int_rn(m[k*N+swapped%N]);
    if(exact!=int64_t(p[index]+p[swapped]))atomicAdd(&r->target_dot_bad,1u);
}
__global__ void mutation(const float*p,const int64_t*residual,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<TOTAL&&residual[x]-r->common_denominator*int64_t(p[x]+p[swap_charge(x)]))atomicAdd(&r->mutation_nonzeros,1u);
}
__global__ void bounds(Stats*r,int padded,int stage){if(threadIdx.x||blockIdx.x)return;
    if(r->max_l>1||r->max_m>84||uint64_t(2)*padded*r->max_l*r->max_m>=(1u<<24))++r->bad;
    r->op_bounds[stage]=2*padded*r->max_l*r->max_m;
}
__global__ void solve(const int*design,unsigned*work,Stats*r){unsigned lane=threadIdx.x,pi=blockIdx.x,p=pi==0?1073741783u:pi==1?1073741723u:1073741719u;
    auto*a=work+pi*SAMPLES*28,*factor=a+SAMPLES*27;__shared__ unsigned count,pivot,inv,pivots[27];
    for(int x=lane;x<SAMPLES*27;x+=blockDim.x){int v=design[x];a[x]=v<0?int64_t(v)+p:v;}if(!lane)count=0;__syncthreads();
    for(unsigned j=0;j<27;++j){if(!lane){pivot=count;while(pivot<SAMPLES&&!a[pivot*27+j])++pivot;}__syncthreads();
        if(pivot==SAMPLES){__syncthreads();continue;}
        if(j==26){if(!lane)r->inconsistent[pi]=1;break;}
        if(lane<27){unsigned v=a[count*27+lane];a[count*27+lane]=a[pivot*27+lane];a[pivot*27+lane]=v;}__syncthreads();
        if(!lane){inv=full_susy::powmod(a[count*27+j],p-2,p);pivots[count]=j;}__syncthreads();
        if(lane<27)a[count*27+lane]=uint64_t(a[count*27+lane])*inv%p;__syncthreads();
        for(int row=lane;row<SAMPLES;row+=blockDim.x)factor[row]=a[row*27+j];__syncthreads();
        for(int x=lane;x<SAMPLES*27;x+=blockDim.x){int row=x/27,col=x%27;if(row!=int(count)&&col>=int(j)&&factor[row])a[x]=(uint64_t(a[x])+p-uint64_t(factor[row])*a[count*27+col]%p)%p;}
        __syncthreads();if(!lane)++count;__syncthreads();}
    if(!lane){r->rank[pi]=count;for(unsigned k=0;k<count;++k)r->solutions[pi][pivots[k]]=a[k*27+26];}
}
__device__ int64_t gcd64(int64_t a,int64_t b){a=a<0?-a:a;b=b<0?-b:b;while(b){auto t=a%b;a=b;b=t;}return a;}
__global__ void reconstruct(Stats*r){if(threadIdx.x||blockIdx.x)return;const int64_t p=1073741783;int64_t common=1;
    for(int k=0;k<PARAMS;++k){int64_t a=p,b=r->solutions[0][k],u=0,v=1;
        if(!b){r->numerator[k]=0;r->denominator[k]=1;continue;}
        while(b>23170){int64_t q=a/b,t=a-q*b;a=b;b=t;t=u-q*v;u=v;v=t;}
        if(v<0){v=-v;b=-b;}if(!v||v>23170||gcd64(b,v)!=1){++r->bad;return;}
        for(int j=0;j<3;++j){unsigned prime=j==0?1073741783u:j==1?1073741723u:1073741719u;int64_t n=b%prime;if(n<0)n+=prime;
            if(uint64_t(n)*full_susy::powmod(v,prime-2,prime)%prime!=r->solutions[j][k]){++r->bad;return;}}
        r->numerator[k]=b;r->denominator[k]=v;int64_t q=v/gcd64(common,v);if(common>INT64_MAX/q){++r->bad;return;}common*=q;
    }r->common_denominator=common;if(common>INT64_MAX/100000){++r->bad;return;}uint64_t budget=uint64_t(common)*100000;
    for(int k=0;k<PARAMS;++k){int64_t n=r->numerator[k],scale=common/r->denominator[k];if(n&&uint64_t(n<0?-n:n)>uint64_t(INT64_MAX)/scale){++r->bad;return;}
        r->coefficient[k]=n*scale;uint64_t c=r->coefficient[k]<0?-r->coefficient[k]:r->coefficient[k];if(c&&c>uint64_t(INT64_MAX)/(r->op_bounds[k]+1)){++r->bad;return;}
        uint64_t next=c*r->op_bounds[k];if(budget>uint64_t(INT64_MAX)-next){++r->bad;return;}budget+=next;}
}
__global__ void initialize_residual(const int*d,int64_t*out,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x<TOTAL){if(abs(d[x])>100000){atomicAdd(&r->bad,1u);out[x]=0;return;}out[x]=r->common_denominator*d[x];}}
__global__ void subtract(const float*p,int64_t*out,Stats*r,int stage){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x<TOTAL){float v=p[x]+p[swap_charge(x)];if(v!=truncf(v)||fabsf(v)>r->op_bounds[stage]){atomicAdd(&r->bad,1u);return;}out[x]-=r->coefficient[stage]*int64_t(v);}}
__global__ void check_residual(const int64_t*out,Stats*r){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;if(x<TOTAL&&out[x])atomicAdd(&r->residual_nonzeros,1u);}
}
#ifndef EULER_FACTOR_LIBRARY
int main(int argc,char**argv){using namespace factor26;try{
    if(argc!=3)throw std::runtime_error("usage: euler_factor BASIS.bin OUTPUT.json");
    std::ifstream basis(argv[1],std::ios::binary|std::ios::ate);if(!basis||basis.tellg()!=28680)throw std::runtime_error("basis size");
    char magic[8];basis.seekg(0);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");
    basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*c=g+11264;
    auto*st=alloc<full_susy::Step>(352),*forms=alloc<full_susy::Step>(2048*32),*euler=alloc<full_susy::Step>(11*10*32),*trace=alloc<full_susy::Step>(10*32);
    auto*ss=alloc<full_susy::Stats>(1);auto*r=alloc<Stats>(1);auto*br=alloc<defect::Result>(1);
    auto*bf=alloc<int>(32*B*F),*fb=alloc<int>(32*B*F),*d=alloc<int>(TOTAL),*design=alloc<int>(SAMPLES*27);
    auto*sample=alloc<unsigned>(SAMPLES),*work=alloc<unsigned>(3*SAMPLES*28);auto*tuple=alloc<Tuple>(5088);
    auto*l1=alloc<__half>(size_t(N)*5088),*l2=alloc<__half>(size_t(N)*5088),*m1=alloc<__half>(size_t(N)*5088),*m2=alloc<__half>(size_t(N)*5088);
    auto*product=alloc<float>(TOTAL);auto*residual=alloc<int64_t>(TOTAL);
    cublasHandle_t handle;bc(cublasCreate(&handle));bc(cublasSetMathMode(handle,cublasMath_t(CUBLAS_TENSOR_OP_MATH|CUBLAS_MATH_DISALLOW_REDUCED_PRECISION_REDUCTION)));
    auto gemm=[&](__half*l,__half*m,int padded){float one=1,zero=0;bc(cublasGemmEx(handle,CUBLAS_OP_N,CUBLAS_OP_N,N,N,padded,&one,m,CUDA_R_16F,N,l,CUDA_R_16F,padded,&zero,product,CUDA_R_32F,N,CUBLAS_COMPUTE_32F,CUBLAS_GEMM_DEFAULT_TENSOR_OP));};
    auto sync=[&](){ck(cudaGetLastError());ck(cudaDeviceSynchronize());};
    full_susy::steps<<<4,256>>>(g,c,st,ss);cache<<<256,256>>>(st,forms,euler,trace);
    old_maps<<<(32*B*F+255)/256,256>>>(st,c,bf,fb,ss);
    defect::boson_closure<<<dim3(121,528),dim3(16,16)>>>(bf,fb,ss,br);
    old_half<<<(N*176+255)/256,256>>>(bf,fb,l1,m1,176);gemm(l1,m1,176);
    target<<<(TOTAL+255)/256,256>>>(product,ss,d,design,sample,r);target_samples<<<SAMPLES/256,256>>>(d,sample,design);check_target_dot<<<SAMPLES/256,256>>>(product,l1,m1,176,sample,r);sync();
    defect::Result bh{};full_susy::Stats sh{};ck(cudaMemcpy(&bh,br,sizeof(bh),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&sh,ss,sizeof(sh),cudaMemcpyDeviceToHost));
    printf("timelike boson closure residuals=%u basis_bad=%u\n",bh.boson_closure_bad,sh.bad);fflush(stdout);
    if(bh.boson_closure_bad||sh.bad)throw std::runtime_error("timelike component gate");
    auto stage_run=[&](__half*l,__half*m,int padded,int stage,bool verify){gemm(l,m,padded);
        if(verify)subtract<<<(TOTAL+255)/256,256>>>(product,residual,r,stage);
        else{bounds<<<1,1>>>(r,padded,stage);extract_samples<<<SAMPLES/256,256>>>(product,l,m,padded,sample,design,stage,r);}
        sync();printf("%s stage %d/26\n",verify?"verify":"fit",stage+1);fflush(stdout);};
    auto pass=[&](bool verify){int counts[6]={1,11,55,165,330,462},stage=0;
        for(int p=0;p<=5;++p){int dimension=counts[p],pad=(dimension+7)/8*8;tuples<<<(pad+255)/256,256>>>(tuple,p,dimension,false,pad);
            ck(cudaMemset(&r->max_l,0,sizeof(unsigned)*2));
            build_l<<<(N*pad+255)/256,256>>>(st,forms,tuple,l1,dimension,pad,0,r);
            build_m<<<(N*pad+255)/256,256>>>(forms,euler,trace,c,tuple,m1,p,dimension,pad,0,r);
            if(p){build_l<<<(N*pad+255)/256,256>>>(st,forms,tuple,l2,dimension,pad,1,r);build_m<<<(N*pad+255)/256,256>>>(forms,euler,trace,c,tuple,m2,p,dimension,pad,1,r);}
            stage_run(l1,m1,pad,stage++,verify);if(p){stage_run(l1,m2,pad,stage++,verify);stage_run(l2,m1,pad,stage++,verify);stage_run(l2,m2,pad,stage++,verify);}}
        for(int p=1;p<=5;++p){int dimension=11*counts[p],pad=(dimension+7)/8*8;tuples<<<(pad+255)/256,256>>>(tuple,p,dimension,true,pad);ck(cudaMemset(&r->max_l,0,sizeof(unsigned)*2));
            build_l<<<(N*pad+255)/256,256>>>(st,forms,tuple,l1,dimension,pad,2,r);build_m<<<(N*pad+255)/256,256>>>(forms,euler,trace,c,tuple,m1,p,dimension,pad,2,r);stage_run(l1,m1,pad,stage++,verify);}
    };
    pass(false);solve<<<3,256>>>(design,work,r);sync();Stats h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("sample rank=%u,%u,%u inconsistent=%u,%u,%u bad=%u dots=%u\n",h.rank[0],h.rank[1],h.rank[2],h.inconsistent[0],h.inconsistent[1],h.inconsistent[2],h.bad,h.sample_dot_bad);fflush(stdout);
    if(h.bad||h.sample_dot_bad||h.target_dot_bad||h.inconsistent[0]||h.inconsistent[1]||h.inconsistent[2])throw std::runtime_error("sample solve gate");
    reconstruct<<<1,1>>>(r);sync();ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));if(h.bad||!h.common_denominator)throw std::runtime_error("rational reconstruction gate");
    for(int k=0;k<PARAMS;++k)printf("coefficient[%d]=%lld/%lld\n",k,(long long)h.numerator[k],(long long)h.denominator[k]);fflush(stdout);
    initialize_residual<<<(TOTAL+255)/256,256>>>(d,residual,r);sync();ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));if(h.bad)throw std::runtime_error("integer budget gate");
    pass(true);check_residual<<<(TOTAL+255)/256,256>>>(residual,r);sync();ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("full residual nonzeros=%u bad=%u\n",h.residual_nonzeros,h.bad);fflush(stdout);if(h.bad||h.residual_nonzeros)throw std::runtime_error("full identity gate");
    tuples<<<1,256>>>(tuple,0,1,false,8);build_l<<<N*8/256,256>>>(st,forms,tuple,l1,1,8,0,r);build_m<<<N*8/256,256>>>(forms,euler,trace,c,tuple,m1,0,1,8,0,r);
    gemm(l1,m1,8);mutation<<<(TOTAL+255)/256,256>>>(product,residual,r);sync();ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    if(!h.mutation_nonzeros)throw std::runtime_error("mutation sensitivity gate");printf("wrong scalar coefficient nonzeros=%u\n",h.mutation_nonzeros);
    std::vector<int>hd(SAMPLES*27);std::vector<unsigned>hs(SAMPLES);ck(cudaMemcpy(hd.data(),design,hd.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hs.data(),sample,hs.size()*4,cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("EULER261",8);payload.write((char*)hs.data(),hs.size()*4);payload.write((char*)hd.data(),hd.size()*4);payload.write((char*)h.coefficient,sizeof(h.coefficient));payload.write((char*)&h.common_denominator,8);payload.close();
    std::ofstream out(std::string(argv[2])+".tmp");out<<"{\"schema\":\"euler-factor-26-v1\",\"passed\":true,\"parameters\":26,\"samples\":"<<SAMPLES<<",\"sample_rank\":["<<h.rank[0]<<","<<h.rank[1]<<","<<h.rank[2]<<"],\"full_ordered_pair_entries\":"<<TOTAL<<",\"residual_nonzeros\":0,\"sample_dot_mismatches\":0,\"boson_closure_residuals\":0,\"common_denominator\":"<<h.common_denominator<<",\"coefficients\":[";
    for(int k=0;k<PARAMS;++k)out<<(k?",":"")<<"["<<h.numerator[k]<<","<<h.denominator[k]<<"]";
    out<<"],\"wrong_scalar_coefficient_nonzeros\":"<<h.mutation_nonzeros<<",\"target_dot_mismatches\":0,\"operator_bounds\":[";for(int k=0;k<PARAMS;++k)out<<(k?",":"")<<h.op_bounds[k];out<<"],\"scope\":\"Constant covariant Euler-factor ansatz, exhaustive quotient check at p=(1,0,...,0). No auxiliary completion or off-shell irreducibility claim.\"}\n";
    out.close();if(!payload||!out||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("report write");bc(cublasDestroy(handle));ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}

#endif
