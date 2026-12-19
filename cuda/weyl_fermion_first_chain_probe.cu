// Full first W-to-F chain join in Clifford-word scalar coordinates.
#include "physical_section_generator_types.cuh"
#include <cublas_v2.h>
#include <climits>
#include <cmath>
namespace wf_first {
struct Stats{unsigned bad,overflow,parity_checks,chain_checks,image_checks,controls;unsigned long long max_abs;};
void cb(cublasStatus_t s){if(s!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS");}
__device__ int eta(int a){return a?1:-1;}
__device__ int sg(int m,int a){return __popc(unsigned(m&((1<<a)-1)))%2?-1:1;}
__device__ int left(int m,int a){return sg(m,a)*((m&(1<<a))?1:eta(a));}
__device__ int right(int m,int a){return (__popc(unsigned(m>>(a+1)))%2?-1:1)*((m&(1<<a))?1:eta(a));}
__device__ long long mul(long long a,long long b,Stats* st){unsigned long long aa=a<0?-(unsigned long long)a:a,bb=b<0?-(unsigned long long)b:b;if(bb&&aa>LLONG_MAX/bb){atomicAdd(&st->overflow,1u);return 0;}return a*b;}
__device__ long long add(long long a,long long b,Stats* st){if((b>0&&a>LLONG_MAX-b)||(b<0&&a<LLONG_MIN-b)){atomicAdd(&st->overflow,1u);return 0;}return a+b;}
__device__ void count(unsigned* value,bool yes=true){unsigned m=__activemask(),v=__ballot_sync(m,yes);if((threadIdx.x&31)==__ffs(m)-1)atomicAdd(value,unsigned(__popc(v)));}
__global__ void index_init(int* index){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<2048)index[x]=-1;}
__global__ void indices(const int* masks,int n,int* index){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<n)index[masks[x]]=x;}
__global__ void projection(const int16_t* p,long long* pp){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<55*55)pp[x]=p[x];}
__global__ void bottom_raw(const int16_t* weyl,const int* pairs,const int* index,long long* raw,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*3025*11)return;int Lidx=x/(3025*11),col=(x/11)%3025,b=x%11,L=pairs[Lidx],M=pairs[col/55]^pairs[col%55];long long v=0;unsigned hits=0;
    for(int d=0;d<11;++d)if(d!=b){int pair=index[(1<<d)|(1<<b)],coefficient=weyl[(Lidx*55+pair)*3025+col];if(!coefficient)continue;
        if((L^(1<<d))!=(M^(1<<b)))atomicAdd(&st->bad,1u);++hits;
        int square=-(L&1?-1:1),sign=d<b?1:-1;v+=square*right(L,d)*sign*coefficient;
    }raw[x]=eta(b)*v;if(hits)atomicAdd(&st->parity_checks,hits);
}
__global__ void reorder_bottom(const long long* raw,long long* v){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*3025*11)return;int i=x/(3025*11),col=(x/11)%3025,b=x%11;v[(i*11+b)*3025+col]=raw[x];}
__device__ unsigned long long gcd(unsigned long long a,unsigned long long b){while(b){auto r=a%b;a=b;b=r;}return a;}
__global__ void gcd_init(const long long* den,unsigned long long* g){*g=*den;}
__global__ void gcd_collect(const long long* v,size_t n,unsigned long long* g){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=n)return;long long value=v[x];unsigned long long a=value<0?-(unsigned long long)value:value;unsigned mask=__activemask();int lane=threadIdx.x&31,lanes=__popc(mask);for(int step=16;step;step>>=1){auto b=__shfl_down_sync(mask,a,step);if(lane+step<lanes)a=gcd(a,b);}if(lane)return;unsigned long long old=atomicCAS(g,0ULL,0ULL);while(old!=1){auto prior=old;old=atomicCAS(g,prior,gcd(prior,a));if(old==prior)break;}}
__global__ void normalize(long long* v,size_t n,long long* den,const unsigned long long* g,Stats* st){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(!x)*den/=(long long)*g;if(x>=n)return;v[x]/=(long long)*g;}
__global__ void split(const long long* v,double* digit,size_t n,int bit,int bits,Stats* st){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=n)return;long long value=v[x];unsigned long long a=value<0?-(unsigned long long)value:value;if(a>=(1ULL<<bits))atomicAdd(&st->overflow,1u);digit[x]=double((long long)((a>>bit)&32767)*(value<0?-1:1));}
__global__ void combine(const double* partial,long long* out,size_t n,int shift,Stats* st){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=n)return;double v=partial[x];if(!isfinite(v)||fabs(v)>=9007199254740992.0||trunc(v)!=v){atomicAdd(&st->bad,1u);return;}out[x]=add(out[x],mul((long long)v,1LL<<shift,st),st);}
__device__ void pair(int q,int& a,int& b){for(a=0;a<11;++a){if(q<11-a){b=a+q;return;}q-=11-a;}}
__global__ void residual(const long long* v,const int* pairs,const int* triples,const int* index,long long* y,Stats* st){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(3630)*9075)return;int row=x/9075,col=x%9075,K=row/66,a,b;pair(row%66,a,b);int J=triples[col/55],V=pairs[col%55],M=J^V;long long value=0;
    if(J&(1<<b)){int prev=index[J^(1<<b)]*55+col%55;value=add(value,mul(eta(b)*sg(J,b),v[(K*11+a)*3025+prev],st),st);}
    if(a!=b&&(J&(1<<a))){int prev=index[J^(1<<a)]*55+col%55;value=add(value,mul(eta(a)*sg(J,a),v[(K*11+b)*3025+prev],st),st);}
    if(a!=b)value*=eta(a)*eta(b)*left(M^(1<<a)^(1<<b),a)*left(M^(1<<b),b);y[x]=value;
}
__global__ void differential(const int* triples,const int* index,const long long* p,long long* d,long long* dt){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(3630)*1815)return;int row=x/1815,col=x%1815,K=row/66,a,b;pair(row%66,a,b);int c=col%11,I=triples[col/11],axis=c==a?b:c==b?a:-1;long long value=0;
    if(axis>=0&&(I&(1<<axis)))value=(axis==c?eta(axis):axis<c?1:-1)*p[K*55+index[I^(1<<axis)]];
    d[x]=value;dt[size_t(col)*3630+row]=value*(a==b?2:1);
}
__global__ void denominator(const long long* a,const long long* b,long long* out,Stats* st){*out=mul(*a,*b,st);}
__global__ void check(const long long* dq,const long long* y,const long long* den0,const long long* den1,Stats* st){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(3630)*9075)return;long long lhs=mul(dq[x],*den0,st),rhs=mul(y[x],mul(90,*den1,st),st);if(lhs!=rhs)atomicAdd(&st->bad,1u);count(&st->chain_checks);count(&st->controls,add(lhs,lhs,st)!=rhs);}
__global__ void image_check(const long long* q,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*9075)return;int a=x/9075,col=x%9075;long long v=0;for(int i=0;i<165;++i)v=add(v,q[(i*11+a)*9075+col],st);if(v)atomicAdd(&st->bad,1u);count(&st->image_checks);}
__global__ void convert_word(long long* q,const int* pairs,const int* triples,Stats* st){size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(1815)*9075)return;int a=(x/9075)%11,col=x%9075,M=triples[col/55]^pairs[col%55];q[x]*=left(M,a);unsigned long long v=q[x]<0?-(unsigned long long)q[x]:(unsigned long long)q[x];unsigned mask=__activemask();int lane=threadIdx.x&31,lanes=__popc(mask);for(int step=16;step;step>>=1){auto other=__shfl_down_sync(mask,v,step);if(lane+step<lanes&&other>v)v=other;}if(!lane)atomicMax(&st->max_abs,v);}
}
int main(int argc,char** argv){using namespace wf_first;try{ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=5)throw std::runtime_error("usage: wf_first FERMRES GRAVW114 FQUADIV OUTPUT");
    auto load=[&](auto* ptr,const char* path,const char* magic,size_t off,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::ifstream f(path,std::ios::binary);char h[8];f.read(h,8);if(!f||std::string(h,8)!=magic)throw std::runtime_error("header");std::vector<T> v(n);f.seekg(off);f.read((char*)v.data(),n*sizeof(T));if(!f)throw std::runtime_error("read");ck(cudaMemcpy(ptr,v.data(),n*sizeof(T),cudaMemcpyHostToDevice));};
    auto* st=alloc<Stats>(1);auto* pairs=alloc<int>(55);auto* triples=alloc<int>(165);auto* index=alloc<int>(2048);auto* p16=alloc<int16_t>(55*55);auto* p=alloc<long long>(55*55);auto* weyl=alloc<int16_t>(3025*3025);
    size_t off=8+32+sizeof(full_susy::Stats)+(352+2048*32)*sizeof(sections::Step);load(pairs,argv[1],"FERMRES1",off,55);off+=55*4;load(triples,argv[1],"FERMRES1",off,165);off+=(165+330)*4;load(p16,argv[1],"FERMRES1",off,55*55);load(weyl,argv[2],"GRAVW114",8,3025*3025);
    auto* h=alloc<long long>(size_t(1815)*1815);auto* hc=alloc<long long>(1);load(hc,argv[3],"FQUADIV1",16,1);load(h,argv[3],"FQUADIV1",24+size_t(1815)*1815*8,size_t(1815)*1815);
    auto* den0=alloc<long long>(1);auto* den1=alloc<long long>(1);auto* dent=alloc<long long>(1);long long original=97200;ck(cudaMemcpy(den0,&original,8,cudaMemcpyHostToDevice));auto* gcdv=alloc<unsigned long long>(1);
    auto norm=[&](long long* v,size_t n,long long* den){gcd_init<<<1,1>>>(den,gcdv);gcd_collect<<<(n+127)/128,128>>>(v,n,gcdv);normalize<<<(n+127)/128,128>>>(v,n,den,gcdv,st);};
    cublasHandle_t handle;cb(cublasCreate(&handle));double one=1,zero=0;
    auto gemm=[&](const long long* a,const long long* b,long long* c,int m,int n,int k,int abits,int bbits){auto* ad=alloc<double>(size_t(m)*k);auto* bd=alloc<double>(size_t(k)*n);auto* partial=alloc<double>(size_t(m)*n);ck(cudaMemset(c,0,size_t(m)*n*8));
        for(int aa=0;aa<abits;aa+=15){split<<<(size_t(m)*k+127)/128,128>>>(a,ad,size_t(m)*k,aa,abits,st);for(int bb=0;bb<bbits;bb+=15){split<<<(size_t(k)*n+127)/128,128>>>(b,bd,size_t(k)*n,bb,bbits,st);cb(cublasDgemm(handle,CUBLAS_OP_N,CUBLAS_OP_N,n,m,k,&one,bd,n,ad,k,&zero,partial,n));combine<<<(size_t(m)*n+127)/128,128>>>(partial,c,size_t(m)*n,aa+bb,st);}}
        ck(cudaFree(ad));ck(cudaFree(bd));ck(cudaFree(partial));};
    auto* raw=alloc<long long>(55*3025*11);auto* proj=alloc<long long>(55*3025*11);auto* v0=alloc<long long>(55*3025*11);auto* y=alloc<long long>(size_t(3630)*9075);auto* d=alloc<long long>(size_t(3630)*1815);auto* dt=alloc<long long>(size_t(1815)*3630);auto* t=alloc<long long>(size_t(1815)*9075);auto* q=alloc<long long>(size_t(1815)*9075);auto* dq=alloc<long long>(size_t(3630)*9075);
    index_init<<<16,128>>>(index);indices<<<1,64>>>(pairs,55,index);projection<<<(55*55+127)/128,128>>>(p16,p);bottom_raw<<<(55*3025*11+127)/128,128>>>(weyl,pairs,index,raw,st);
    gemm(p,raw,proj,55,3025*11,55,15,15);reorder_bottom<<<(55*3025*11+127)/128,128>>>(proj,v0);norm(v0,55*3025*11,den0);norm(h,size_t(1815)*1815,hc);
    residual<<<(size_t(3630)*9075+127)/128,128>>>(v0,pairs,triples,index,y,st);differential<<<(size_t(3630)*1815+127)/128,128>>>(triples,index,p,d,dt);
    gemm(dt,y,t,1815,9075,3630,15,30);ck(cudaMemcpy(dent,den0,8,cudaMemcpyDeviceToDevice));norm(t,size_t(1815)*9075,dent);
    gemm(h,t,q,1815,9075,1815,30,30);denominator<<<1,1>>>(hc,dent,den1,st);norm(q,size_t(1815)*9075,den1);
    gemm(d,q,dq,3630,9075,1815,15,30);check<<<(size_t(3630)*9075+127)/128,128>>>(dq,y,den0,den1,st);image_check<<<(11*9075+127)/128,128>>>(q,st);convert_word<<<(size_t(1815)*9075+127)/128,128>>>(q,pairs,triples,st);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats value{};long long a,b;ck(cudaMemcpy(&value,st,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&a,den0,8,cudaMemcpyDeviceToHost));ck(cudaMemcpy(&b,den1,8,cudaMemcpyDeviceToHost));bool pass=!value.bad&&!value.overflow&&value.chain_checks==3630u*9075&&value.image_checks==11*9075&&value.controls;
    printf("passed=%d bad=%u overflow=%u parity=%u chain=%u image=%u controls=%u max=%llu denominators=%lld,%lld\n",pass,value.bad,value.overflow,value.parity_checks,value.chain_checks,value.image_checks,value.controls,value.max_abs,a,b);
    std::ofstream report(argv[4]);report<<"{\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<value.bad<<",\"overflow\":"<<value.overflow<<",\"chain_checks\":"<<value.chain_checks<<",\"image_checks\":"<<value.image_checks<<",\"max_abs\":"<<value.max_abs<<",\"denominators\":["<<a<<","<<b<<"]}\n";report.close();
    std::ofstream bin(std::string(argv[4])+".bin",std::ios::binary);bin.write("WFFIRST1",8);bin.write((char*)&value,sizeof(value));bin.write((char*)&a,8);bin.write((char*)&b,8);auto save=[&](const long long* v,size_t n){std::vector<long long> z(n);ck(cudaMemcpy(z.data(),v,n*8,cudaMemcpyDeviceToHost));bin.write((char*)z.data(),n*8);};save(v0,55*3025*11);save(q,size_t(1815)*9075);bin.close();if(!report||!bin)throw std::runtime_error("write");cb(cublasDestroy(handle));ck(cudaDeviceReset());return pass?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
