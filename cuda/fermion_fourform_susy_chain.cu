// Momentum-linear fermion-to-four-form supersymmetry on the finite resolutions.
#include "fourform_quadratic_fischer_library.cuh"
#include <climits>
namespace fg_chain {
using sections::Step;
constexpr int C=627,R=462,S=C*R*11,MAX=39;
struct DStep{int16_t mask;int8_t sign,reserved;};
struct Stats{unsigned bad,overflow,base_checks,clifford_checks,fischer_checks,image_checks[2],chain_checks[9],controls;unsigned long long max_abs;};
__device__ int eta(int a){return a?1:-1;}
__device__ int sg(int m,int a){return __popc(unsigned(m&((1<<a)-1)))%2?-1:1;}
__device__ int right(int m,int a){int above=__popc(unsigned(m>>(a+1)));return (above%2?-1:1)*((m&(1<<a))?1:eta(a));}
__device__ long long mul(long long a,long long b,Stats* s){unsigned long long aa=a<0?-(unsigned long long)a:a,bb=b<0?-(unsigned long long)b:b;if(bb&&aa>LLONG_MAX/bb){atomicAdd(&s->overflow,1u);return 0;}return a*b;}
__device__ long long add(long long a,long long b,Stats* s){if((b>0&&a>LLONG_MAX-b)||(b<0&&a<LLONG_MIN-b)){atomicAdd(&s->overflow,1u);return 0;}return a+b;}
__device__ void count(unsigned* value,bool condition=true){unsigned mask=__activemask(),votes=__ballot_sync(mask,condition);if((threadIdx.x&31)==__ffs(mask)-1)atomicAdd(value,unsigned(__popc(votes)));}
__device__ int position(int j,int i,int a){return (j*R+i)*11+a;}
__global__ void bases(int* gm,int* gi,int* fm,int* fi,int* nc,int* nr){int l=blockIdx.x;if(threadIdx.x)return;int count=0;
    if(l<8){for(int m=0;m<2048;++m)gi[l*2048+m]=abs(int(__popc(unsigned(m)))-4)==l?(gm[l*C+count]=m,count++):-1;nc[l]=count;}
    count=theta29::choose(11,l+2);nr[l]=count;for(int m=0;m<2048;++m)fi[l*2048+m]=-1;
    for(int i=0;i<count;++i){int a[11],mask=0;theta29::tuple(i,11,l+2,a);for(int k=0;k<l+2;++k)mask|=1<<a[k];fm[l*R+i]=mask;fi[l*2048+mask]=i;}
}
__global__ void initial(long long* w,long long* den,const int* gm,const int* fm,const int16_t* p){int x=blockIdx.x*blockDim.x+threadIdx.x;if(!x)den[0]=90;if(x>=330*55*11)return;int j=x/(55*11),i=(x/11)%55,a=x%11,J=gm[j];long long v=0;
    for(int k=0;k<55;++k)if((fm[k]&J)==fm[k])v-=(1-2*int((J&~fm[k])&(1<<a)?1:0))*p[k*55+i];
    v*=sg(J,a)*((J&(1<<a))?1:eta(a));w[position(j,i,a)]=v;
}
__device__ long long residual(int l,int j,int I,int a,int b,const long long* w,const int* gm,const int* fi,Stats* st){int J=gm[(l-1)*C+j];long long v=0;
    if(I&(1<<b))v=add(v,mul(right(J^(1<<a),b),w[(l-1)*S+position(j,fi[(l-1)*2048+(I^(1<<b))],a)],st),st);
    if(a!=b&&(I&(1<<a)))v=add(v,mul(right(J^(1<<b),a),w[(l-1)*S+position(j,fi[(l-1)*2048+(I^(1<<a))],b)],st),st);
    return ((l+1)%2?-1:1)*v;
}
__global__ void fischer_square(const int* k,const int* sizes,long long* k2,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x,Q=blockIdx.y,n=sizes[Q];if(x>=n*n)return;int i=x/n,j=x%n;long long v=0;for(int a=0;a<n;++a)v=add(v,mul(k[(Q*MAX+i)*MAX+a],k[(Q*MAX+a)*MAX+j],st),st);k2[(Q*MAX+i)*MAX+j]=v;}
__global__ void fischer_polynomial(const int* k,const long long* k2,const int* sizes,long long* h,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x,Q=blockIdx.y,n=sizes[Q];if(x>=n*n)return;int i=x/n,j=x%n;long long k3=0;
    for(int a=0;a<n;++a)k3=add(k3,mul(k[(Q*MAX+i)*MAX+a],k2[(Q*MAX+a)*MAX+j],st),st);
    h[(Q*MAX+i)*MAX+j]=add(add(-k3,mul(30,k2[(Q*MAX+i)*MAX+j],st),st),-305LL*k[(Q*MAX+i)*MAX+j]+1200LL*(i==j),st);
}
__global__ void first_residual(const long long* w,const int* gm,const int* gi,const int* fm,const int* fi,const int* masks,const int* a,const int* b,const int* sizes,long long* y,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x,Q=blockIdx.y;if(x>=sizes[Q]*165)return;int row=x/165,i=x%165,k=Q*MAX+row,j=gi[masks[k]];if(j<0){atomicAdd(&st->bad,1u);return;}y[k*165+i]=residual(1,j,fm[R+i],a[k],b[k],w,gm,fi,st);}
__global__ void fischer_solve(const long long* h,const long long* y,long long* z,const int* sizes,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x,Q=blockIdx.y;if(x>=sizes[Q]*165)return;int row=x/165,i=x%165;long long v=0;for(int k=0;k<sizes[Q];++k)v=add(v,mul(h[(Q*MAX+row)*MAX+k],y[(Q*MAX+k)*165+i],st),st);z[(Q*MAX+row)*165+i]=v;}
__global__ void fischer_check(const int* k,const long long* y,const long long* z,const int* sizes,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x,Q=blockIdx.y;if(x>=sizes[Q]*165)return;int row=x/165,i=x%165;long long v=0;for(int a=0;a<sizes[Q];++a)v=add(v,mul(k[(Q*MAX+row)*MAX+a],z[(Q*MAX+a)*165+i],st),st);if(v!=mul(1404,y[(Q*MAX+row)*165+i],st))atomicAdd(&st->bad,1u);count(&st->fischer_checks);}
__global__ void tuple_index(const int* a,const int* b,const int* sizes,int* index){int Q=blockIdx.x;for(int i=threadIdx.x;i<121;i+=blockDim.x)index[Q*121+i]=-1;__syncthreads();for(int i=threadIdx.x;i<sizes[Q];i+=blockDim.x){int x=a[Q*MAX+i],y=b[Q*MAX+i];index[Q*121+x*11+y]=i;index[Q*121+y*11+x]=i;}}
__global__ void lift(int l,long long* w,long long* den,const long long* z,const int* index,const int* gm,const int* gi,const int* fm,const int* fi,const int* nc,const int* nr,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(!x)den[l]=mul(den[l-1],l==1?1404:(l+8)*(l+5),st);if(x>=nc[l]*nr[l]*11)return;int j=x/(nr[l]*11),i=(x/11)%nr[l],b=x%11,J=gm[l*C+j],I=fm[l*R+i],r=__popc(unsigned(J));bool low=r<4;long long v=0;
    for(int a=0;a<11;++a)if(low?!(J&(1<<a)):(J&(1<<a))){int previous=J^(1<<a);long long term=0;
        if(l==1){int Q=J^(1<<b),row=index[Q*121+a*11+b];if(row<0){atomicAdd(&st->bad,1u);continue;}term=z[(Q*MAX+row)*165+i];}
        else {int jj=gi[(l-1)*2048+previous];if(jj<0){atomicAdd(&st->bad,1u);continue;}term=residual(l,jj,I,a,b,w,gm,fi,st);}
        int factor=sg(previous,a)*(low?1:eta(a))*(1+(a==b));v=add(v,mul(factor,term,st),st);
    }
    if(l>1)v=mul(v,low?l+5:l+8,st);w[l*S+position(j,i,b)]=v;
}
__device__ unsigned long long gcd(unsigned long long a,unsigned long long b){while(b){auto r=a%b;a=b;b=r;}return a;}
__global__ void gcd_init(const long long* den,int l,unsigned long long* value){*value=den[l];}
__global__ void gcd_collect(const long long* w,int l,const int* nc,const int* nr,unsigned long long* value){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=nc[l]*nr[l]*11)return;int j=x/(nr[l]*11),i=(x/11)%nr[l],a=x%11;long long v=w[l*S+position(j,i,a)];unsigned long long aa=v<0?-(unsigned long long)v:v;unsigned mask=__activemask();int lane=threadIdx.x&31,lanes=__popc(mask);for(int step=16;step;step>>=1){auto other=__shfl_down_sync(mask,aa,step);if(lane+step<lanes)aa=gcd(aa,other);}if(lane)return;unsigned long long old=atomicCAS(value,0ULL,0ULL);while(true){auto prior=old;old=atomicCAS(value,prior,gcd(prior,aa));if(old==prior)break;}}
__global__ void normalize(long long* w,long long* den,int l,const int* nc,const int* nr,const unsigned long long* g,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(!x)den[l]/=*g;if(x>=nc[l]*nr[l]*11)return;int j=x/(nr[l]*11),i=(x/11)%nr[l],a=x%11;auto& v=w[l*S+position(j,i,a)];v/=(long long)*g;atomicMax(&st->max_abs,v<0?-(unsigned long long)v:(unsigned long long)v);}
__device__ int wedge_sign(int left,int rightmask){int sign=1;for(int a=0;a<11;++a)if(rightmask&(1<<a))sign*=__popc(unsigned(left>>(a+1)))%2?-1:1;return sign;}
__global__ void base_check(const long long* w,const long long* den,const int* gm,const int* fm,const int16_t* p,const Step* rot,const Step* g,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=330*55*11*32)return;int alpha=x%32,a=(x/32)%11,i=(x/(32*11))%55,j=x/(32*11*55),J=gm[j];auto expected=rot[(J^(1<<a))*32+alpha];long long value=0;
    for(int k=0;k<55;++k)if((fm[k]&J)==fm[k]){int K=fm[k],L=J^K;auto z=rot[K*32+alpha];auto middle=g[a*32+z.to];middle.sign*=z.sign;auto last=rot[L*32+middle.to];last.sign*=middle.sign;
        long long coefficient=-wedge_sign(L,K)*p[k*55+i]*last.sign;if(coefficient&&last.to!=expected.to)atomicAdd(&st->bad,1u);value=add(value,coefficient,st);}
    if(mul(den[0],value,st)!=mul(90*expected.sign,w[position(j,i,a)],st))atomicAdd(&st->bad,1u);count(&st->base_checks);
}
__global__ void clifford_check(const Step* rot,const Step* g,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=2048*11*32)return;int alpha=x%32,a=(x/32)%11,J=x/(32*11);auto first=g[a*32+alpha];auto last=rot[J*32+first.to];last.sign*=first.sign;auto expected=rot[(J^(1<<a))*32+alpha];if(last.to!=expected.to||last.sign!=right(J,a)*expected.sign)atomicAdd(&st->bad,1u);count(&st->clifford_checks);}
__global__ void image_check(const long long* w,const int16_t* p,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<330*55*11){int j=x/(55*11),i=(x/11)%55,a=x%11;long long v=0;for(int k=0;k<55;++k)v=add(v,mul(w[position(j,k,a)],p[k*55+i],st),st);if(v!=mul(90,w[position(j,i,a)],st))atomicAdd(&st->bad,1u);count(&st->image_checks[0]);}
    if(x<627*11){int j=x/11,a=x%11;long long v=0;for(int i=0;i<165;++i)v=add(v,w[S+position(j,i,a)],st);if(v)atomicAdd(&st->bad,1u);count(&st->image_checks[1]);}
}
__global__ void verify(int l,const long long* w,const long long* den,const int* gm,const int* gi,const int* fm,const int* fi,const int* nc,const int* nr,const DStep* d,Stats* st){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=nc[l-1]*nr[l]*66)return;int j=x/(nr[l]*66),i=(x/66)%nr[l],pair=x%66,a=0,b=0;
    for(a=0;a<11;++a){if(pair<11-a){b=a+pair;break;}pair-=11-a;}
    int J=gm[(l-1)*C+j],I=fm[l*R+i];long long rhs=residual(l,j,I,a,b,w,gm,fi,st),lhs=0;
    if(l<8){int jj=gi[l*2048+(J^(1<<a))];if(jj>=0){auto ds=d[(l*2048+(J^(1<<a)))*11+a];if(ds.sign&&ds.mask!=J)atomicAdd(&st->bad,1u);lhs=add(lhs,mul(ds.sign,w[l*S+position(jj,i,b)],st),st);}
        if(a!=b){jj=gi[l*2048+(J^(1<<b))];if(jj>=0){auto ds=d[(l*2048+(J^(1<<b)))*11+b];if(ds.sign&&ds.mask!=J)atomicAdd(&st->bad,1u);lhs=add(lhs,mul(ds.sign,w[l*S+position(jj,i,a)],st),st);}}
        lhs=mul(lhs,den[l-1],st);rhs=mul(rhs,den[l],st);
    }
    if(lhs!=rhs)atomicAdd(&st->bad,1u);count(&st->controls,add(lhs,lhs,st)!=rhs);count(&st->chain_checks[l]);
}
__global__ void gate(const int* nc,const int* nr,const unsigned* block_bad,Stats* st){if(*block_bad)++st->bad;
    if(st->base_checks!=330*55*11*32||st->clifford_checks!=2048*11*32||st->fischer_checks!=21780*165||st->image_checks[0]!=330*55*11||st->image_checks[1]!=627*11||!st->controls)++st->bad;
    for(int l=1;l<=8;++l)if(st->chain_checks[l]!=nc[l-1]*nr[l]*66)++st->bad;
}
}
int main(int argc,char** argv){using namespace fg_chain;try{ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=4)throw std::runtime_error("usage: fg_chain FERMRES G4SEED OUTPUT");
    auto load=[&](auto* ptr,const char* path,const char* magic,size_t off,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::ifstream f(path,std::ios::binary);char h[8];f.read(h,8);if(!f||std::string(h,8)!=magic)throw std::runtime_error("header");std::vector<T> v(n);f.seekg(off);f.read((char*)v.data(),n*sizeof(T));if(!f)throw std::runtime_error("read");ck(cudaMemcpy(ptr,v.data(),n*sizeof(T),cudaMemcpyHostToDevice));};
    auto* g=alloc<Step>(352);auto* rot=alloc<Step>(2048*32);auto* p=alloc<int16_t>(55*55);auto* d=alloc<DStep>(8*2048*11);size_t off=8+32+sizeof(full_susy::Stats);load(g,argv[1],"FERMRES1",off,352);off+=352*sizeof(Step);load(rot,argv[1],"FERMRES1",off,2048*32);off+=2048*32*sizeof(Step)+(55+165+330)*4;load(p,argv[1],"FERMRES1",off,55*55);load(d,argv[2],"G4SEEDH1",8+56+8*2048*2,8*2048*11);
    auto* w=alloc<long long>(8*S);auto* den=alloc<long long>(8);auto* gm=alloc<int>(8*C);auto* gi=alloc<int>(8*2048);auto* fm=alloc<int>(10*R);auto* fi=alloc<int>(10*2048);auto* nc=alloc<int>(8);auto* nr=alloc<int>(10);auto* st=alloc<Stats>(1);auto* gcdv=alloc<unsigned long long>(1);
    auto* k=alloc<int>(2048*MAX*MAX);auto* masks=alloc<int>(2048*MAX);auto* ax=alloc<int>(2048*MAX);auto* bx=alloc<int>(2048*MAX);auto* sizes=alloc<int>(2048);auto* bad=alloc<unsigned>(1);auto* index=alloc<int>(2048*121);auto* k2=alloc<long long>(2048*MAX*MAX);auto* h=alloc<long long>(2048*MAX*MAX);auto* y=alloc<long long>(2048*MAX*165);auto* z=alloc<long long>(2048*MAX*165);
    auto no_shared=[](auto kernel){cudaFuncAttributes attr{};ck(cudaFuncGetAttributes(&attr,kernel));if(attr.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
    no_shared(bases);no_shared(initial);no_shared(fischer_blocks::build);no_shared(fischer_square);no_shared(fischer_polynomial);no_shared(first_residual);no_shared(fischer_solve);no_shared(fischer_check);no_shared(tuple_index);no_shared(lift);no_shared(gcd_init);no_shared(gcd_collect);no_shared(normalize);no_shared(base_check);no_shared(clifford_check);no_shared(image_check);no_shared(verify);no_shared(gate);
    bases<<<10,1>>>(gm,gi,fm,fi,nc,nr);initial<<<(330*55*11+127)/128,128>>>(w,den,gm,fm,p);
    fischer_blocks::build<<<2048,1>>>(k,masks,ax,bx,sizes,bad);tuple_index<<<2048,128>>>(ax,bx,sizes,index);fischer_square<<<dim3((MAX*MAX+127)/128,2048),128>>>(k,sizes,k2,st);fischer_polynomial<<<dim3((MAX*MAX+127)/128,2048),128>>>(k,k2,sizes,h,st);
    for(int l=0;l<8;++l){if(l==1){first_residual<<<dim3((MAX*165+127)/128,2048),128>>>(w,gm,gi,fm,fi,masks,ax,bx,sizes,y,st);fischer_solve<<<dim3((MAX*165+127)/128,2048),128>>>(h,y,z,sizes,st);fischer_check<<<dim3((MAX*165+127)/128,2048),128>>>(k,y,z,sizes,st);}
        if(l)lift<<<(S+127)/128,128>>>(l,w,den,z,index,gm,gi,fm,fi,nc,nr,st);
        gcd_init<<<1,1>>>(den,l,gcdv);gcd_collect<<<(S+127)/128,128>>>(w,l,nc,nr,gcdv);normalize<<<(S+127)/128,128>>>(w,den,l,nc,nr,gcdv,st);
    }
    base_check<<<(330*55*11*32+127)/128,128>>>(w,den,gm,fm,p,rot,g,st);clifford_check<<<(2048*11*32+127)/128,128>>>(rot,g,st);image_check<<<(330*55*11+127)/128,128>>>(w,p,st);
    for(int l=1;l<=8;++l)verify<<<(C*R*66+127)/128,128>>>(l,w,den,gm,gi,fm,fi,nc,nr,d,st);gate<<<1,1>>>(nc,nr,bad,st);
    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats stats{};long long dh[8];ck(cudaMemcpy(&stats,st,sizeof(stats),cudaMemcpyDeviceToHost));ck(cudaMemcpy(dh,den,sizeof(dh),cudaMemcpyDeviceToHost));bool pass=!stats.bad&&!stats.overflow;
    printf("passed=%d bad=%u overflow=%u base=%u clifford=%u fischer=%u image=%u,%u controls=%u max=%llu\n",pass,stats.bad,stats.overflow,stats.base_checks,stats.clifford_checks,stats.fischer_checks,stats.image_checks[0],stats.image_checks[1],stats.controls,stats.max_abs);for(int l=0;l<8;++l)printf("level=%d den=%lld chain=%u\n",l,dh[l],stats.chain_checks[l]);printf("endpoint_chain=%u\n",stats.chain_checks[8]);
    std::ofstream out(argv[3]);out<<"{\"schema\":\"fermion-fourform-susy-chain-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<stats.bad<<",\"overflow\":"<<stats.overflow<<",\"base_checks\":"<<stats.base_checks<<",\"clifford_checks\":"<<stats.clifford_checks<<",\"fischer_checks\":"<<stats.fischer_checks<<",\"controls\":"<<stats.controls<<",\"max_abs\":"<<stats.max_abs<<",\"shared_memory_kernels\":0,\"denominators\":[";for(int l=0;l<8;++l)out<<(l?",":"")<<dh[l];out<<"]}\n";
    std::ofstream bin(std::string(argv[3])+".bin",std::ios::binary);bin.write("FGCHAIN1",8);bin.write((char*)&stats,sizeof(stats));bin.write((char*)dh,sizeof(dh));auto save=[&](auto* ptr,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::vector<T> v(n);ck(cudaMemcpy(v.data(),ptr,n*sizeof(T),cudaMemcpyDeviceToHost));bin.write((char*)v.data(),n*sizeof(T));};save(nc,8);save(nr,10);save(gm,8*C);save(fm,10*R);save(w,8*S);save(sizes,2048);save(masks,2048*MAX);save(ax,2048*MAX);save(bx,2048*MAX);save(k,2048*MAX*MAX);save(h,2048*MAX*MAX);out.close();bin.close();if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
