// Exact bounded degree-two lifting inverses using integer-limb FP64 products.
#include "physical_section_generator_types.cuh"
#include <cublas_v2.h>
#include <climits>
#include <cmath>
namespace quadratic_inverse {
struct Stats{unsigned bad,overflow,gram_checks[2],polynomial_checks[2],controls[2],integer_checks,nullities[2];unsigned long long max_k,max_limb_dot,max_coefficient;};
void cb(cublasStatus_t status){if(status!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS failure");}
__device__ long long mul(long long a,long long b,Stats* st){unsigned long long aa=a<0?-(unsigned long long)a:a,bb=b<0?-(unsigned long long)b:b;if(bb&&aa>LLONG_MAX/bb){atomicAdd(&st->overflow,1u);return 0;}return a*b;}
__device__ long long add(long long a,long long b,Stats* st){if((b>0&&a>LLONG_MAX-b)||(b<0&&a<LLONG_MIN-b)){atomicAdd(&st->overflow,1u);return 0;}return a+b;}
__device__ void count(unsigned* value,bool condition=true){unsigned mask=__activemask(),votes=__ballot_sync(mask,condition);if((threadIdx.x&31)==__ffs(mask)-1)atomicAdd(value,unsigned(__popc(votes)));}
__device__ void maximum(unsigned long long* target,unsigned long long value){unsigned mask=__activemask();int lane=threadIdx.x&31,lanes=__popc(mask);for(int step=16;step;step>>=1){auto other=__shfl_down_sync(mask,value,step);if(lane+step<lanes&&other>value)value=other;}if(!lane)atomicMax(target,value);}
__global__ void indices(const int* masks,int n,int* index){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<2048)index[x]=-1;}
__global__ void fill_index(const int* masks,int n,int* index){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<n)index[masks[x]]=x;}
__global__ void build_projector(int scale,int rows,const int16_t* p,long long* projection){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=rows*rows)return;projection[x]=scale==90?p[x]:165*(x/rows==x%rows)-1;}
__global__ void build_k(int rows,const int* masks,const int* index,const long long* p,int lower,const int64_t* constant,long long* k,double* kd,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x,n=rows*11;if(x>=n*n)return;int ri=x/n,ci=x%n,J=masks[ri/11],I=masks[ci/11],d=ri%11,c=ci%11;long long v=constant[(ri/11)*rows+ci/11]*(d==c);
    if((J&(1<<c))&&(I&(1<<d)))v+=((d==c)?1:-1)*p[index[J^(1<<c)]*lower+index[I^(1<<d)]];
    k[x]=v;kd[x]=double(v);maximum(&st->max_k,v<0?-(unsigned long long)v:(unsigned long long)v);
}
__device__ void pair(int q,int& a,int& b){for(a=0;a<11;++a){if(q<11-a){b=a+q;return;}q-=11-a;}}
__global__ void build_d(int scale,int rows,int lower,const int* masks,const int* index,const long long* p,double* d,double* weighted,Stats* st){long long x=(long long)blockIdx.x*blockDim.x+threadIdx.x;int n=rows*11,out=lower*66;if(x>=(long long)n*out)return;int ri=x/n,ci=x%n,target=ri/66,a,b;pair(ri%66,a,b);int c=ci%11,I=masks[ci/11],axis=c==a?b:c==b?a:-1;long long v=0;
    if(axis>=0&&(I&(1<<axis))){int coefficient=axis==c?(axis?1:-1):axis<c?1:-1;coefficient*=scale==90?1:-1;v=coefficient*p[target*lower+index[I^(1<<axis)]];}
    d[x]=double(v);weighted[x]=double(v*(a==b?2:1));
}
__global__ void gram_check(int which,int n,int scale,const long long* k,const double* gram,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;double v=gram[x];if(!isfinite(v)||v!=double(scale*k[x]))atomicAdd(&st->bad,1u);count(&st->gram_checks[which]);}
__global__ void split_limb(const long long* value,double* limb,int n,int bit,int bits,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;long long v=value[x];unsigned long long a=v<0?-(unsigned long long)v:v;if(a>=(1ULL<<bits))atomicAdd(&st->overflow,1u);limb[x]=double((long long)((a>>bit)&32767ULL)*(v<0?-1:1));}
__global__ void combine_limb(const double* partial,long long* result,int n,int bit,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;double v=partial[x];if(!isfinite(v)||fabs(v)>9007199254740991.0||trunc(v)!=v){atomicAdd(&st->bad,1u);return;}long long a=(long long)v;unsigned long long abs=a<0?-(unsigned long long)a:a;maximum(&st->max_limb_dot,abs);result[x]=add(result[x],mul(a,1LL<<bit,st),st);count(&st->integer_checks);}
__global__ void polynomial_step(long long* h,const long long* kh,int n,int root,long long* constant,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;long long v=add(mul(root,h[x],st),-kh[x],st);if(x/n==x%n)v=add(v,*constant,st);h[x]=v;maximum(&st->max_coefficient,v<0?-(unsigned long long)v:(unsigned long long)v);}
__global__ void update_constant(long long* c,int root,Stats* st){*c=mul(*c,root,st);}
__global__ void init_constant(long long* c){*c=1;}
__global__ void inverse_remainder(const long long* kh,long long* r,int n,const long long* constant,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;r[x]=add((x/n==x%n)?*constant:0,-kh[x],st);}
__global__ void final_check(int which,const long long* kr,const long long* k,int n,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;if(kr[x])atomicAdd(&st->bad,1u);count(&st->polynomial_checks[which]);count(&st->controls[which],k[x]!=0);}
__global__ void trace_kernel(int which,const long long* r,int n,const long long* c,Stats* st){long long value=0;for(int i=0;i<n;++i)value=add(value,r[i*n+i],st);int expected=which?462:341;if(value!=mul(expected,*c,st))++st->bad;st->nullities[which]=unsigned(value/(*c));}
__global__ void gate(Stats* st){const unsigned n[2]={1815,3630};for(int i=0;i<2;++i)if(st->gram_checks[i]!=n[i]*n[i]||st->polynomial_checks[i]!=n[i]*n[i]||!st->controls[i])++st->bad;
    // Conservative absolute dot-product bound for all integer-limb GEMMs.
    if(st->max_k>2000||st->max_limb_dot>3630ULL*2000*32767||3630ULL*2000*32767>9007199254740991ULL)++st->bad;
}
}
int main(int argc,char** argv){using namespace quadratic_inverse;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=3)throw std::runtime_error("usage: quadratic_inverse FERMRES OUTPUT");
    auto load=[&](auto* ptr,size_t off,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::ifstream f(argv[1],std::ios::binary);char magic[8];f.read(magic,8);if(!f||std::string(magic,8)!="FERMRES1")throw std::runtime_error("header");std::vector<T> v(n);f.seekg(off);f.read((char*)v.data(),n*sizeof(T));if(!f)throw std::runtime_error("read");ck(cudaMemcpy(ptr,v.data(),n*sizeof(T),cudaMemcpyHostToDevice));};
    auto* st=alloc<Stats>(1);auto* pairs=alloc<int>(55);auto* triples=alloc<int>(165);auto* quads=alloc<int>(330);auto* p90=alloc<int16_t>(55*55);auto* a90=alloc<int64_t>(165*165);auto* b165=alloc<int64_t>(330*330);
    size_t off=8+32+sizeof(full_susy::Stats)+(352+2048*32)*sizeof(sections::Step);load(pairs,off,55);off+=55*4;load(triples,off,165);off+=165*4;load(quads,off,330);off+=330*4;load(p90,off,55*55);off+=55*55*2;load(a90,off,165*165);off+=165*165*8;load(b165,off,330*330);
    cublasHandle_t handle;cb(cublasCreate(&handle));cb(cublasSetMathMode(handle,CUBLAS_DEFAULT_MATH));double one=1,zero=0;
    auto no_shared=[](auto kernel){cudaFuncAttributes attr{};ck(cudaFuncGetAttributes(&attr,kernel));if(attr.sharedSizeBytes)throw std::runtime_error("unexpected custom shared memory");};
    no_shared(indices);no_shared(fill_index);no_shared(build_projector);no_shared(build_k);no_shared(build_d);no_shared(gram_check);no_shared(split_limb);no_shared(combine_limb);no_shared(polynomial_step);no_shared(update_constant);no_shared(init_constant);no_shared(inverse_remainder);no_shared(final_check);no_shared(trace_kernel);no_shared(gate);
    std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("FQUADIV1",8);long long constants[2]{};
    for(int which=0;which<2;++which){int rows=which?330:165,lower=which?165:55,scale=which?165:90,n=rows*11,out=lower*66;size_t nn=size_t(n)*n;
        auto* index=alloc<int>(2048);auto* projection=alloc<long long>(lower*lower);auto* k=alloc<long long>(nn);auto* kd=alloc<double>(nn);auto* h=alloc<long long>(nn);auto* product=alloc<long long>(nn);auto* r=alloc<long long>(nn);auto* digit=alloc<double>(nn);auto* partial=alloc<double>(nn);auto* constant=alloc<long long>(1);auto* d=alloc<double>(size_t(n)*out);auto* weighted=alloc<double>(size_t(n)*out);
        indices<<<16,128>>>(which?triples:pairs,lower,index);fill_index<<<(lower+127)/128,128>>>(which?triples:pairs,lower,index);build_projector<<<(lower*lower+127)/128,128>>>(scale,lower,p90,projection);
        build_k<<<(nn+127)/128,128>>>(rows,which?quads:triples,index,projection,lower,which?b165:a90,k,kd,st);
        build_d<<<(size_t(n)*out+127)/128,128>>>(scale,rows,lower,which?quads:triples,index,projection,d,weighted,st);
        cb(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_T,n,n,out,&one,weighted,n,d,n,&zero,partial,n));gram_check<<<(nn+127)/128,128>>>(which,n,scale,k,partial,st);
        ck(cudaFree(d));ck(cudaFree(weighted));
        auto multiply=[&](const long long* input,long long* output,int bits){ck(cudaMemset(output,0,nn*sizeof(long long)));for(int bit=0;bit<bits;bit+=15){split_limb<<<(nn+127)/128,128>>>(input,digit,n,bit,bits,st);cb(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,n,n,&one,digit,n,kd,n,&zero,partial,n));combine_limb<<<(nn+127)/128,128>>>(partial,output,n,bit,st);}};
        const int roots0[5]={20,24,128,150,360},roots1[4]={189,585,657,825};init_constant<<<1,1>>>(constant);
        for(int i=0;i<(which?4:5);++i){if(i)multiply(h,product,30);polynomial_step<<<(nn+127)/128,128>>>(h,product,n,which?roots1[i]:roots0[i],constant,st);update_constant<<<1,1>>>(constant,which?roots1[i]:roots0[i],st);}
        multiply(h,product,30);inverse_remainder<<<(nn+127)/128,128>>>(product,r,n,constant,st);trace_kernel<<<1,1>>>(which,r,n,constant,st);multiply(r,product,45);final_check<<<(nn+127)/128,128>>>(which,product,k,n,st);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());ck(cudaMemcpy(constants+which,constant,8,cudaMemcpyDeviceToHost));bin.write((char*)&n,4);bin.write((char*)&scale,4);bin.write((char*)(constants+which),8);
        auto save=[&](auto* ptr,size_t count){using T=std::remove_pointer_t<decltype(ptr)>;std::vector<T> v(count);ck(cudaMemcpy(v.data(),ptr,count*sizeof(T),cudaMemcpyDeviceToHost));bin.write((char*)v.data(),count*sizeof(T));};save(k,nn);save(h,nn);save(r,nn);
        ck(cudaFree(index));ck(cudaFree(projection));ck(cudaFree(k));ck(cudaFree(kd));ck(cudaFree(h));ck(cudaFree(product));ck(cudaFree(r));ck(cudaFree(digit));ck(cudaFree(partial));ck(cudaFree(constant));
    }
    gate<<<1,1>>>(st);ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats value{};ck(cudaMemcpy(&value,st,sizeof(value),cudaMemcpyDeviceToHost));bin.write((char*)&value,sizeof(value));bin.close();bool pass=!value.bad&&!value.overflow;
    printf("passed=%d bad=%u overflow=%u gram=%u,%u polynomial=%u,%u controls=%u,%u integer=%u max_k=%llu max_limb_dot=%llu max_coefficient=%llu constants=%lld,%lld\n",pass,value.bad,value.overflow,value.gram_checks[0],value.gram_checks[1],value.polynomial_checks[0],value.polynomial_checks[1],value.controls[0],value.controls[1],value.integer_checks,value.max_k,value.max_limb_dot,value.max_coefficient,constants[0],constants[1]);
    std::ofstream report(argv[2]);report<<"{\"schema\":\"fermion-quadratic-lifting-inverse-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<value.bad<<",\"overflow\":"<<value.overflow<<",\"gram_checks\":["<<value.gram_checks[0]<<","<<value.gram_checks[1]<<"],\"polynomial_checks\":["<<value.polynomial_checks[0]<<","<<value.polynomial_checks[1]<<"],\"integer_checks\":"<<value.integer_checks<<",\"max_k\":"<<value.max_k<<",\"max_limb_dot\":"<<value.max_limb_dot<<",\"max_coefficient\":"<<value.max_coefficient<<",\"custom_shared_memory_kernels\":0,\"library_gemm\":\"cuBLAS FP64 with bounded exact integer limbs\",\"constants\":["<<constants[0]<<","<<constants[1]<<"]}\n";report.close();if(!bin||!report)throw std::runtime_error("write");cb(cublasDestroy(handle));ck(cudaDeviceReset());return pass?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
