// Global polynomial transport of the existing 4D genome equation and gauge map.
// U4=4U, E3=3E, K3=3K. All coefficient arithmetic stays on device.
#define main old_minimal_join_embedded_main
#include "fourd_old_minimal_polynomial_probe.cu"
#undef main
namespace afjoin {
using oldmin::ck; using oldmin::alloc;
constexpr int M=625,A=96,C=72,L=64;
struct Block {int p,q,l,r,offset,dim,den;};
struct Entry {int m,index;long long value;};
struct Stats {unsigned bad,guard,controls,maximum;unsigned long long checks;};
__device__ int embedding2(int degree,int label,int alpha,int state,int target){
    if(degree!=1)return alpha==target?2:0;
    int row=2*alpha+state;
    if(label==0)return target?0:row==1?1:row==2?-1:0;
    return (row==0&&target==0)||(row==3&&target==2)?2:
        (row==1||row==2)&&target==1?1:0;
}
__device__ int projection(int degree,int label,int alpha,int state,int target){
    if(degree!=1)return alpha==target;
    int row=2*alpha+state;
    if(label==0)return target?0:row==1?1:row==2?-1:0;
    return (row==0&&target==0)||(row==3&&target==2)||((row==1||row==2)&&target==1);
}
__device__ int mask(int degree,int state){return degree==0?0:degree==2?3:1<<state;}
__global__ void hcoords(const Block*b,long long*u,long long*p,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=16*256)return;
    Block t=b[x/256];int i=x%256,tr=i%4,tl=(i/4)%4,a=(i/16)%2,d=(i/32)%2;
    int ls=(i/64)%2,rs=(i/128)%2;
    if(tl>t.l||tr>t.r||(t.p!=1&&ls)||(t.q!=1&&rs))return;
    int row=(2*a+d)*16+mask(t.p,ls)+4*mask(t.q,rs),col=t.offset+tl*(t.r+1)+tr;
    int numerator=embedding2(t.p,t.l,a,ls,tl)*embedding2(t.q,t.r,d,rs,tr);
    if(!t.den||numerator%t.den){atomicAdd(&s->guard,1u);return;}
    u[row*C+col]=numerator/t.den;
    p[col*A+row]=projection(t.p,t.l,a,ls,tl)*projection(t.q,t.r,d,rs,tr)*t.den;
}
__global__ void chcoords(const long long*h,long long*u,long long*p){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=2*81*16*4)return;
    int c=x%4,r=(x/4)%16,m3=(x/64)%81,ch=x/(64*81),m=0,v=m3;
    for(int j=0;j<4;++j){m+=(v%3)*oldmin::p5(j);v/=3;}
    int pure=ch?4*c:c,row=64+16*ch+r,col=64+4*ch+c;
    u[(size_t(m)*A+row)*C+col]=h[((ch*81+m3)*16+r)*16+pure]*(c==3?1:2);
    if(!m3&&r==pure)p[col*A+row]=c==3?2:1;
}
__global__ void sparse(const long long*u,const long long*p,Entry*ur,Entry*uc,Entry*pc,int*nr,int*nc,int*np,Stats*s){
    int row=blockIdx.x*blockDim.x+threadIdx.x;
    if(row<A){int n=0,k=0;for(int m=0;m<M;++m)for(int c=0;c<C;++c){long long v=u[(size_t(m)*A+row)*C+c];if(v){if(n<L)ur[row*L+n]={m,c,v};else atomicAdd(&s->guard,1u);++n;}}
        for(int c=0;c<C;++c)if(p[c*A+row]){if(k<L)pc[row*L+k]={0,c,p[c*A+row]};else atomicAdd(&s->guard,1u);++k;}nr[row]=n;np[row]=k;}
    if(row<C){int n=0;for(int m=0;m<M;++m)for(int r=0;r<A;++r){long long v=u[(size_t(m)*A+r)*C+row];if(v){if(n<L)uc[row*L+n]={m,r,v};else atomicAdd(&s->guard,1u);++n;}}nc[row]=n;}
}
__device__ int plus(int a,int b,Stats*s){for(int i=0;i<4;++i)if((a/oldmin::p5(i))%5+(b/oldmin::p5(i))%5>4){atomicAdd(&s->guard,1u);return -1;}return a+b;}
__device__ void add(long long*p,long long v){atomicAdd((unsigned long long*)p,(unsigned long long)v);}
__global__ void right_u(const long long*e,const Entry*u,const int*n,long long*out,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=M*A*A||!e[x])return;
    int m=x/(A*A),r=(x/A)%A,k=x%A;
    for(int j=0;j<n[k]&&j<L;++j){Entry t=u[k*L+j];int mm=plus(m,t.m,s);if(mm>=0)add(out+(size_t(mm)*A+r)*C+t.index,e[x]*t.value);}
}
__global__ void left_p(const long long*in,int width,const Entry*p,const int*n,long long*out){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=M*A*width||!in[x])return;
    int m=x/(A*width),k=(x/width)%A,c=x%width;
    for(int j=0;j<n[k]&&j<L;++j){Entry t=p[k*L+j];add(out+(size_t(m)*C+t.index)*width+c,in[x]*t.value);}
}
__global__ void left_u(const long long*in,int width,const Entry*u,const int*n,long long*out,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=M*C*width||!in[x])return;
    int m=x/(C*width),k=(x/width)%C,c=x%width;
    for(int j=0;j<n[k]&&j<L;++j){Entry t=u[k*L+j];int mm=plus(m,t.m,s);if(mm>=0)add(out+(size_t(mm)*A+t.index)*width+c,in[x]*t.value);}
}
__global__ void verify(const long long*a,const long long*b,int size,int width,Stats*s,bool identity=false,bool mutation=false){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=size)return;
    long long expected=identity?((x<width*width&&x/width==x%width)?4:0):4*b[x];
    if(a[x]!=expected){if(mutation)atomicAdd(&s->controls,1u);else atomicAdd(&s->bad,1u);}
    if(!mutation){atomicAdd(&s->checks,1ull);long long v=a[x];atomicMax(&s->maximum,unsigned(v<0?-v:v));}
}
__global__ void mutate(Entry*p){++p[0].value;}
void read(std::ifstream&f,void*p,size_t n){f.read((char*)p,n);if(!f)throw std::runtime_error("truncated input");}
void write(std::ofstream&f,const long long*p,size_t n){std::vector<long long>h(n);ck(cudaMemcpy(h.data(),p,n*8,cudaMemcpyDeviceToHost));f.write((char*)h.data(),n*8);}
}
int main(int argc,char**argv){using namespace afjoin;try{
    if(argc!=5)throw std::runtime_error("usage: join BLOCKS CHIRAL EULER OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    char magic[8];int count;std::ifstream blocks(argv[1],std::ios::binary);read(blocks,magic,8);read(blocks,&count,4);
    if(std::string(magic,8)!="AFBLOCK1"||count!=16)throw std::runtime_error("block header");Block bh[16];read(blocks,bh,sizeof(bh));auto*b=alloc<Block>(16);ck(cudaMemcpy(b,bh,sizeof(bh),cudaMemcpyHostToDevice));
    std::ifstream ch(argv[2],std::ios::binary);read(ch,magic,8);if(std::string(magic,8)!="CHRPOLY1")throw std::runtime_error("chiral header");ch.seekg(32,std::ios::cur);std::vector<long long>hh(2*81*256);read(ch,hh.data(),hh.size()*8);auto*h=alloc<long long>(hh.size());ck(cudaMemcpy(h,hh.data(),hh.size()*8,cudaMemcpyHostToDevice));
    std::ifstream ef(argv[3],std::ios::binary);read(ef,magic,8);int counts[2];oldmin::Stats prior;read(ef,counts,8);read(ef,&prior,sizeof(prior));
    if(std::string(magic,8)!="OLDMPOL1"||counts[0]!=90||counts[1]!=12||prior.bad)throw std::runtime_error("Euler header");ef.seekg(102*sizeof(oldmin::Term),std::ios::cur);
    std::vector<long long>he(M*A*A);read(ef,he.data(),he.size()*8);auto*e=alloc<long long>(he.size());ck(cudaMemcpy(e,he.data(),he.size()*8,cudaMemcpyHostToDevice));he.resize(M*A*64);read(ef,he.data(),he.size()*8);auto*k=alloc<long long>(he.size());ck(cudaMemcpy(k,he.data(),he.size()*8,cudaMemcpyHostToDevice));
    auto*u=alloc<long long>(M*A*C);auto*p=alloc<long long>(C*A);auto*s=alloc<Stats>(1);
    hcoords<<<16,256>>>(b,u,p,s);chcoords<<<(2*81*64+255)/256,256>>>(h,u,p);
    auto*ur=alloc<Entry>(A*L);auto*uc=alloc<Entry>(C*L);auto*pc=alloc<Entry>(A*L);auto*nr=alloc<int>(A);auto*nc=alloc<int>(C);auto*np=alloc<int>(A);
    sparse<<<1,128>>>(u,p,ur,uc,pc,nr,nc,np,s);
    auto*pu=alloc<long long>(M*C*C);left_p<<<(M*A*C+255)/256,256>>>(u,C,pc,np,pu);verify<<<(M*C*C+255)/256,256>>>(pu,nullptr,M*C*C,C,s,true);
    auto*eu=alloc<long long>(M*A*C);auto*ea=alloc<long long>(M*C*C);auto*ka=alloc<long long>(M*C*64);auto*re=alloc<long long>(M*A*C);auto*rk=alloc<long long>(M*A*64);
    right_u<<<(M*A*A+255)/256,256>>>(e,ur,nr,eu,s);left_p<<<(M*A*C+255)/256,256>>>(eu,C,pc,np,ea);left_p<<<(M*A*64+255)/256,256>>>(k,64,pc,np,ka);
    left_u<<<(M*C*C+255)/256,256>>>(ea,C,uc,nc,re,s);left_u<<<(M*C*64+255)/256,256>>>(ka,64,uc,nc,rk,s);
    verify<<<(M*A*C+255)/256,256>>>(re,eu,M*A*C,C,s);verify<<<(M*A*64+255)/256,256>>>(rk,k,M*A*64,64,s);
    ck(cudaMemset(pu,0,M*C*C*8));mutate<<<1,1>>>(pc);left_p<<<(M*A*C+255)/256,256>>>(u,C,pc,np,pu);verify<<<(M*C*C+255)/256,256>>>(pu,nullptr,M*C*C,C,s,true,true);ck(cudaGetLastError());
    Stats value;ck(cudaMemcpy(&value,s,sizeof(value),cudaMemcpyDeviceToHost));bool passed=!value.bad&&!value.guard&&value.controls&&value.checks==11400000;
    std::ofstream bin(std::string(argv[4])+".bin",std::ios::binary);bin.write("AFPOLY01",8);bin.write((char*)&value,sizeof(value));write(bin,u,M*A*C);write(bin,p,C*A);write(bin,ea,M*C*C);write(bin,ka,M*C*64);bin.close();
    std::ofstream out(argv[4]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<value.bad<<",\"guard\":"<<value.guard<<",\"coefficient_checks\":"<<value.checks<<",\"mutation_residuals\":"<<value.controls<<",\"maximum_checked_coefficient\":"<<value.maximum<<",\"global_polynomial_join\":true,\"gauge_invariance_deduced_from_bound_EK\":true,\"action_variation_verified\":false,\"prototype_only\":true}\n";out.close();if(!out||!bin)throw std::runtime_error("write");
    printf("passed=%d bad=%u guard=%u checks=%llu controls=%u\n",passed,value.bad,value.guard,value.checks,value.controls);ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
