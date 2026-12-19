// Constant four-form-to-fermion chain maps, with exact GPU rational coefficients.
#include "physical_section_generator_types.cuh"
#include <climits>
namespace gf_chain {
using sections::Step;
constexpr int C=627,R=462,S=C*R;
struct DStep{int16_t mask;int8_t sign,reserved;};
struct Stats{unsigned bad,overflow,base_checks,chain_checks[8],image_checks,controls,clifford_checks; unsigned long long max_abs;};
__device__ int eta(int a){return a?1:-1;}
__device__ int parity(int m,int a){return __popc(unsigned(m&((1<<a)-1)))%2?-1:1;}
__device__ long long mul(long long a,long long b,Stats* s){
    unsigned long long aa=a<0?-(unsigned long long)a:a,bb=b<0?-(unsigned long long)b:b;
    if(bb&&aa>LLONG_MAX/bb){atomicAdd(&s->overflow,1u);return 0;}return a*b;
}
__device__ long long plus(long long a,long long b,Stats* s){if((b>0&&a>LLONG_MAX-b)||(b<0&&a<LLONG_MIN-b)){atomicAdd(&s->overflow,1u);return 0;}return a+b;}
__global__ void bases(int* sm,int* si,int* tm,int* ti,int* nc,int* nr){
    int l=blockIdx.x;if(threadIdx.x)return;int count=0;
    for(int m=0;m<2048;++m)si[l*2048+m]=abs(int(__popc(unsigned(m)))-4)==l?(sm[l*C+count]=m,count++):-1;
    nc[l]=count;count=theta29::choose(11,l+2);nr[l]=count;
    for(int m=0;m<2048;++m)ti[l*2048+m]=-1;
    for(int i=0;i<count;++i){int a[11],mask=0;theta29::tuple(i,11,l+2,a);for(int j=0;j<l+2;++j)mask|=1<<a[j];tm[l*R+i]=mask;ti[l*2048+mask]=i;}
}
__global__ void initial(long long* u,long long* den,const int* sm,const int* tm,const int16_t* p){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(!x)den[0]=180;if(x>=55*330)return;int i=x/330,j=x%330;long long v=0;
    for(int k=0;k<55;++k)if((tm[k]&sm[j])==tm[k])v-=p[i*55+k];u[i*C+j]=v;
}
__global__ void raw_lift(int l,const long long* u,long long* raw,long long* den,const int* sm,const int* si,const int* tm,const int* ti,const int* nc,const int* nr,const DStep* d,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(!x)den[l]=mul(den[l-1],l==1?8580:l==2?414720:l+2,st);
    if(x>=nr[l]*nc[l])return;int i=x/nc[l],j=x%nc[l],I=tm[l*R+i],J=sm[l*C+j];long long v=0;
    for(int a=0;a<11;++a)if(I&(1<<a)){
        auto step=d[(l*2048+J)*11+a];if(!step.sign)continue;
        int ii=ti[(l-1)*2048+(I^(1<<a))],jj=si[(l-1)*2048+step.mask];
        int factor=((l+1)%2?-1:1)*step.sign*parity(step.mask,a)*((step.mask&(1<<a))?1:eta(a));
        if(ii<0||jj<0){atomicAdd(&st->bad,1u);continue;}v=plus(v,factor*u[(l-1)*S+ii*C+jj],st);
    }raw[i*C+j]=v;
}
__global__ void matrix_product(const int64_t* a,const long long* in,long long* out,int n,int cols,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*cols)return;int i=x/cols,j=x%cols;long long v=0;
    for(int k=0;k<n;++k)v=plus(v,mul(a[i*n+k],in[k*C+j],st),st);out[i*C+j]=v;
}
__global__ void combine(int l,long long* u,const long long* raw,const long long* first,const long long* second,const int* nc,const int* nr,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=nr[l]*nc[l])return;int i=x/nc[l],j=x%nc[l],k=i*C+j;
    long long v=raw[k];if(l<3)v=plus(plus(second[k],-mul(l==1?422:1416,first[k],st),st),mul(l==1?43900:602640,raw[k],st),st);u[l*S+k]=v;
}
__device__ unsigned long long gcd(unsigned long long a,unsigned long long b){while(b){auto c=a%b;a=b;b=c;}return a;}
__global__ void gcd_init(const long long* den,int l,unsigned long long* g){*g=den[l];}
__global__ void gcd_collect(const long long* u,int l,const int* nc,const int* nr,unsigned long long* g){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=nr[l]*nc[l])return;long long v=u[l*S+(x/nc[l])*C+x%nc[l]];unsigned long long a=v<0?-(unsigned long long)v:v,old=atomicCAS(g,0ULL,0ULL);
    while(true){auto prior=old;old=atomicCAS(g,prior,gcd(prior,a));if(prior==old)break;}
}
__global__ void normalize(long long* u,long long* den,int l,const int* nc,const int* nr,const unsigned long long* g,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(!x)den[l]/=*g;if(x>=nr[l]*nc[l])return;auto& v=u[l*S+(x/nc[l])*C+x%nc[l]];v/=(long long)*g;atomicMax(&st->max_abs,v<0?-(unsigned long long)v:(unsigned long long)v);
}
__global__ void base_check(const long long* u,const long long* den,const Step* rotations,const Step* phi,const int* sm,const int* tm,const int* ti,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*330*32)return;int i=x/(330*32),j=(x/32)%330,alpha=x%32,J=sm[j],I=tm[i];
    auto g=rotations[J*32+alpha];g.sign*=J&1?-1:1;auto z=rotations[I*32+g.to];z.sign*=g.sign;
    auto expected=phi[(i*330+ti[2*2048+J])*32+alpha];long long value=mul(30*z.sign,u[i*C+j],st);
    if(mul(den[0],expected.sign,st)!=value||(value&&expected.to!=z.to))atomicAdd(&st->bad,1u);atomicAdd(&st->base_checks,1u);
}
__global__ void triple_sum(const long long* u,const int* tm,const int* ti,const int* sm,const int* nc,long long* sums,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*nc[2])return;int a=x/nc[2],j=x%nc[2];long long value=0;
    for(int k=0;k<165;++k)if(!(tm[R+k]&(1<<a)))value=plus(value,u[2*S+ti[2*2048+(tm[R+k]|(1<<a))]*C+j],st);sums[a*C+j]=value;
}
__global__ void verify(int l,const long long* u,const long long* den,const int* sm,const int* si,const int* tm,const int* ti,const int* nc,const int* nr,const DStep* d,const int16_t* p,const long long* sums,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=nr[l-1]*nc[l]*11)return;int k=x/(nc[l]*11),j=(x/11)%nc[l],a=x%11,K=tm[(l-1)*R+k],J=sm[l*C+j];long long lhs=0,rhs=0;
    if(l==1){for(int t=0;t<55;++t)if(!(tm[t]&(1<<a)))lhs=plus(lhs,mul(p[k*55+t],u[S+ti[2048+(tm[t]|(1<<a))]*C+j],st),st);}
    else {if(!(K&(1<<a)))lhs=u[l*S+ti[l*2048+(K|(1<<a))]*C+j];if(l==2)lhs=plus(mul(165,lhs,st),-sums[a*C+j],st);lhs*=((l+1)%2?-1:1);}
    auto step=d[(l*2048+J)*11+a];if(step.sign){int jj=si[(l-1)*2048+step.mask];if(jj<0){atomicAdd(&st->bad,1u);return;}
        int factor=step.sign*parity(J,a)*((J&(1<<a))?eta(a):1);rhs=factor*u[(l-1)*S+k*C+jj];}
    if(l==1)rhs=mul(90,rhs,st);if(l==2)rhs=mul(165,rhs,st);
    lhs=mul(lhs,den[l-1],st);rhs=mul(rhs,den[l],st);if(lhs!=rhs)atomicAdd(&st->bad,1u);if(plus(lhs,lhs,st)!=rhs)atomicAdd(&st->controls,1u);atomicAdd(&st->chain_checks[l],1u);
}
// Independently verify the common Clifford factor used by every scalar coefficient.
__global__ void clifford_check(const Step* rot,const int* sm,const int* nc,const DStep* d,Stats* st){
    int x=blockIdx.x*blockDim.x+threadIdx.x,l=blockIdx.y;
    if(x>=nc[l]*11*32)return;int j=x/(11*32),a=(x/32)%11,alpha=x%32,J=sm[l*C+j];
    auto first=rot[J*32+alpha];first.sign*=J&1?-1:1;
    auto left=rot[(1<<a)*32+first.to];left.sign*=first.sign*eta(a);
    auto right=rot[(J^(1<<a))*32+alpha];right.sign*=(J^(1<<a))&1?-1:1;
    int factor=parity(J,a)*((J&(1<<a))?eta(a):1);
    if(left.to!=right.to||left.sign!=factor*right.sign)atomicAdd(&st->bad,1u);
    atomicAdd(&st->clifford_checks,1u);
}
__global__ void gate(const int* nc,const int* nr,Stats* st){
    unsigned count=0;const int cols[8]={330,627,517,341,166,55,11,1};
    for(int l=0;l<8;++l){if(nc[l]!=cols[l])++st->bad;count+=nc[l]*11*32;
        if(l&&st->chain_checks[l]!=nr[l-1]*nc[l]*11)++st->bad;}
    if(st->clifford_checks!=count||st->base_checks!=55*330*32||st->image_checks!=627||!st->controls)++st->bad;
}
__global__ void image_check(const long long* u,const int* nc,Stats* st){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=nc[1])return;long long v=0;for(int i=0;i<165;++i)v=plus(v,u[S+i*C+j],st);if(v)atomicAdd(&st->bad,1u);atomicAdd(&st->image_checks,1u);}
}
int main(int argc,char** argv){using namespace gf_chain;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=5)throw std::runtime_error("usage: gf_chain FERMRES GRAVPOL G4SEED OUTPUT");
    auto read=[](const char* path,const char* magic,size_t offset,void* out,size_t n){std::ifstream f(path,std::ios::binary);char h[8];f.read(h,8);if(!f||std::string(h,8)!=magic)throw std::runtime_error("header");f.seekg(offset);f.read((char*)out,n);if(!f)throw std::runtime_error("read");};
    auto load=[&](auto* ptr,const char* path,const char* magic,size_t offset,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::vector<T> h(n);read(path,magic,offset,h.data(),n*sizeof(T));ck(cudaMemcpy(ptr,h.data(),n*sizeof(T),cudaMemcpyHostToDevice));};
    auto* rot=alloc<Step>(2048*32);auto* phi=alloc<Step>(55*330*32);auto* p=alloc<int16_t>(55*55);auto* a=alloc<int64_t>(165*165);auto* b=alloc<int64_t>(330*330);auto* d=alloc<DStep>(8*2048*11);
    size_t off=8+32+sizeof(full_susy::Stats)+352*sizeof(Step);load(rot,argv[1],"FERMRES1",off,2048*32);off+=2048*32*sizeof(Step)+(55+165+330)*sizeof(int);load(p,argv[1],"FERMRES1",off,55*55);off+=55*55*2;load(a,argv[1],"FERMRES1",off,165*165);off+=165*165*8;load(b,argv[1],"FERMRES1",off,330*330);
    load(phi,argv[2],"GRAVPOL1",8+55*55*32*sizeof(Step),55*330*32);load(d,argv[3],"G4SEEDH1",8+56+8*2048*2,8*2048*11);
    auto* u=alloc<long long>(8*S);auto* den=alloc<long long>(8);auto* raw=alloc<long long>(S);auto* first=alloc<long long>(S);auto* second=alloc<long long>(S);auto* sums=alloc<long long>(11*C);auto* gcdv=alloc<unsigned long long>(1);
    auto* sm=alloc<int>(8*C);auto* si=alloc<int>(8*2048);auto* tm=alloc<int>(8*R);auto* ti=alloc<int>(8*2048);auto* nc=alloc<int>(8);auto* nr=alloc<int>(8);auto* st=alloc<Stats>(1);
    auto no_shared=[](auto kernel){cudaFuncAttributes attr{};ck(cudaFuncGetAttributes(&attr,kernel));if(attr.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
    no_shared(bases);no_shared(initial);no_shared(raw_lift);no_shared(matrix_product);no_shared(combine);no_shared(gcd_init);no_shared(gcd_collect);no_shared(normalize);no_shared(base_check);no_shared(triple_sum);no_shared(verify);no_shared(clifford_check);no_shared(image_check);no_shared(gate);
    bases<<<8,1>>>(sm,si,tm,ti,nc,nr);initial<<<(55*330+127)/128,128>>>(u,den,sm,tm,p);
    for(int l=0;l<8;++l){if(l){raw_lift<<<(S+127)/128,128>>>(l,u,raw,den,sm,si,tm,ti,nc,nr,d,st);
        if(l<3){int n=l==1?165:330,cols=l==1?627:517;auto* m=l==1?a:b;matrix_product<<<(n*cols+127)/128,128>>>(m,raw,first,n,cols,st);matrix_product<<<(n*cols+127)/128,128>>>(m,first,second,n,cols,st);}
        combine<<<(S+127)/128,128>>>(l,u,raw,first,second,nc,nr,st);}
        gcd_init<<<1,1>>>(den,l,gcdv);gcd_collect<<<(S+127)/128,128>>>(u,l,nc,nr,gcdv);normalize<<<(S+127)/128,128>>>(u,den,l,nc,nr,gcdv,st);
    }
    base_check<<<(55*330*32+127)/128,128>>>(u,den,rot,phi,sm,tm,ti,st);triple_sum<<<(11*C+127)/128,128>>>(u,tm,ti,sm,nc,sums,st);
    for(int l=1;l<8;++l)verify<<<(R*C*11+127)/128,128>>>(l,u,den,sm,si,tm,ti,nc,nr,d,p,sums,st);image_check<<<(C+127)/128,128>>>(u,nc,st);
    clifford_check<<<dim3((C*11*32+127)/128,8),128>>>(rot,sm,nc,d,st);gate<<<1,1>>>(nc,nr,st);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats stats{};long long dh[8];ck(cudaMemcpy(&stats,st,sizeof(stats),cudaMemcpyDeviceToHost));ck(cudaMemcpy(dh,den,sizeof(dh),cudaMemcpyDeviceToHost));
    printf("bad=%u overflow=%u base=%u image=%u controls=%u max=%llu\n",stats.bad,stats.overflow,stats.base_checks,stats.image_checks,stats.controls,stats.max_abs);
    for(int l=0;l<8;++l)printf("level=%d den=%lld checks=%u\n",l,dh[l],stats.chain_checks[l]);
    bool pass=!stats.bad&&!stats.overflow&&stats.base_checks==55*330*32&&stats.image_checks==627&&stats.controls;
    std::ofstream out(argv[4]);out<<"{\"schema\":\"fourform-fermion-susy-chain-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<stats.bad<<",\"overflow\":"<<stats.overflow<<",\"base_checks\":"<<stats.base_checks<<",\"image_checks\":"<<stats.image_checks<<",\"controls\":"<<stats.controls<<",\"max_abs\":"<<stats.max_abs<<",\"clifford_checks\":"<<stats.clifford_checks<<",\"shared_memory_kernels\":0,\"denominators\":[";for(int l=0;l<8;++l)out<<(l?",":"")<<dh[l];out<<"]}\n";
    std::ofstream bin(std::string(argv[4])+".bin",std::ios::binary);bin.write("GFCHAIN1",8);bin.write((char*)&stats,sizeof(stats));bin.write((char*)dh,sizeof(dh));
    auto save=[&](auto* ptr,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::vector<T> v(n);ck(cudaMemcpy(v.data(),ptr,n*sizeof(T),cudaMemcpyDeviceToHost));bin.write((char*)v.data(),n*sizeof(T));};save(nc,8);save(nr,8);save(sm,8*C);save(tm,8*R);save(u,8*S);out.close();bin.close();if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
