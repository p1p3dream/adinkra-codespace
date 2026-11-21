// Compare the source quadratic-action Hessian to the independent Euler map.
// All momentum coefficients are checked; no interpolation degree assumption.
#define main old_minimal_polynomial_embedded_main
#include "fourd_old_minimal_polynomial_probe.cu"
#undef main
namespace action4 {
using oldmin::ck;using oldmin::alloc;using oldmin::MON;using oldmin::OUT;
constexpr int SIZE=MON*OUT*OUT;
struct Pair {int left,right,coefficient,lword,llen,lmomentum,rword,rlen,rmomentum,sym;};
struct Receipt {unsigned bad,degree,quartic,controls;unsigned long long checks;};
__device__ void add(Pair*p,int&n,int l,int r,int c,int lw,int ll,int lm,int rw,int rl,int rm,int sym){p[n++]={l,r,c,lw,ll,lm,rw,rl,rm,sym};}
__global__ void pairs(Pair*p,int*count){if(threadIdx.x||blockIdx.x)return;using namespace oldmin;int n=0;
    add(p,n,5,4,-18,0,0,0,0,0,0,1);
    for(int c=0;c<4;++c){
        add(p,n,4,c,12*eta(c),0,0,0,0,0,p5(3-c),1);
        add(p,n,5,c,-12*eta(c),0,0,0,0,0,p5(3-c),1);
        add(p,n,3-c,c,12*eta(c),0,0,0,0,0,p5(0)+p5(3),1);
        add(p,n,3-c,c,-12*eta(c),0,0,0,0,0,p5(1)+p5(2),1);
        add(p,n,3-c,c,3*eta(c),0,0,0,((1*4+0)*4+3)*4+2,4,0,1);
        add(p,n,3-c,c,3*eta(c),0,0,0,((3*4+2)*4+1)*4+0,4,0,1);
        for(int d=0;d<4;++d){
            add(p,n,c,d,12*eta(c)*eta(d),0,0,p5(3-c),0,0,p5(3-d),0);
            for(int v=0;v<2;++v)for(int w=0;w<2;++w){int a=(3-c)/2,b=2+(3-c)%2,x=(3-d)/2,y=2+(3-d)%2;
                add(p,n,c,d,eta(c)*eta(d)*(v?-1:1)*(w?-1:1),v?a*4+b:b*4+a,2,0,w?x*4+y:y*4+x,2,0,0);}
        }
    }*count=n;
}
__device__ int degree(int m){int d=0;for(int i=0;i<4;++i){d+=m%5;m/=5;}return d;}
__device__ int wedge(int a,int b){int z=0;for(int i=0;i<4;++i)if(a&(1<<i))z+=__popc(unsigned(b&((1<<i)-1)));return (z&1)?-1:1;}
__global__ void source(const Pair*p,int n,long long*out,oldmin::Stats*guard){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*256*81)return;
    int path=x%81,l=(x/81)%16,r=(x/(81*16))%16;Pair t=p[x/(81*256)];
    if(path>=oldmin::p3(t.llen+t.rlen))return;
    int ml=t.lmomentum,mr=t.rmomentum;
    int al=oldmin::apply(t.lword,t.llen,l,path%oldmin::p3(t.llen),ml,guard);
    int ar=oldmin::apply(t.rword,t.rlen,r,path/oldmin::p3(t.llen),mr,guard);if(!al||!ar)return;
    int lm=(al<0?-al:al)-1,rm=(ar<0?-ar:ar)-1;if((lm&rm)||(lm|rm)!=15)return;
    for(int i=0;i<4;++i)if((ml/oldmin::p5(i))%5+(mr/oldmin::p5(i))%5>4){atomicAdd(&guard->bad,1u);return;}
    int m=ml+mr,row=t.left*16+l,col=t.right*16+r;
    long long value=t.coefficient*(al<0?-1ll:1ll)*(ar<0?-1ll:1ll)*wedge(lm,rm)*((degree(ml)&1)?-1:1);
    atomicAdd((unsigned long long*)(out+(size_t(m)*OUT+row)*OUT+col),(unsigned long long)value);
    if(t.sym){int sign=((degree(m)+(__popc(unsigned(l))&1)*(__popc(unsigned(r))&1))&1)?-1:1;
        atomicAdd((unsigned long long*)(out+(size_t(m)*OUT+col)*OUT+row),(unsigned long long)(sign*value));}
}
__global__ void euler(const long long*e,long long*f){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=SIZE)return;
    int m=x/(OUT*OUT),row=(x/OUT)%OUT,col=x%OUT,l=row%16,c=row/16,r=15^l;long long v=0;
    if(c<4)v=-2ll*oldmin::eta(c)*e[(size_t(m)*OUT+(3-c)*16+r)*OUT+col];
    else if(col%16==r){int target=col/16;
        if(!m&&target==(c==4?5:4))v=-18;
        if(target<4&&m==oldmin::p5(3-target))v=(c==4?12:-12)*oldmin::eta(target);}
    f[x]=wedge(l,r)*v;
}
__global__ void compare(const long long*a,const long long*f,Receipt*report,bool mutation){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=SIZE)return;
    if(a[x]!=f[x]){if(mutation)atomicAdd(&report->controls,1u);else atomicAdd(&report->bad,1u);}
    if(mutation)return;
    int m=x/(OUT*OUT),row=(x/OUT)%OUT,col=x%OUT,d=degree(m);
    int sign=((d+(__popc(unsigned(row%16))&1)*(__popc(unsigned(col%16))&1))&1)?-1:1;
    if(f[x]!=sign*f[(size_t(m)*OUT+col)*OUT+row])atomicAdd(&report->bad,1u);
    if(f[x]){atomicMax(&report->degree,unsigned(d));if(d==4)atomicAdd(&report->quartic,1u);}
    atomicAdd(&report->checks,1ull);
}
__global__ void mutate(Pair*p){++p[0].coefficient;}
}
int main(int argc,char**argv){using namespace action4;try{
    if(argc!=3)throw std::runtime_error("usage: action_polynomial EULER_PAYLOAD OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream in(argv[1],std::ios::binary);char magic[8];int counts[2];oldmin::Stats prior{};in.read(magic,8);in.read((char*)counts,8);in.read((char*)&prior,sizeof(prior));
    if(!in||std::string(magic,8)!="OLDMPOL1"||prior.bad||counts[0]!=90||counts[1]!=12)throw std::runtime_error("Euler input");
    in.seekg((counts[0]+counts[1])*sizeof(oldmin::Term),std::ios::cur);std::vector<long long> host(SIZE);in.read((char*)host.data(),host.size()*8);if(!in)throw std::runtime_error("truncated Euler input");
    auto*e=alloc<long long>(SIZE);ck(cudaMemcpy(e,host.data(),host.size()*8,cudaMemcpyHostToDevice));auto*a=alloc<long long>(SIZE);auto*f=alloc<long long>(SIZE);auto*p=alloc<Pair>(192);auto*n=alloc<int>(1);auto*r=alloc<Receipt>(1);auto*guard=alloc<oldmin::Stats>(1);
    pairs<<<1,1>>>(p,n);int count;ck(cudaMemcpy(&count,n,4,cudaMemcpyDeviceToHost));if(count!=105)throw std::runtime_error("action pair count");
    source<<<(count*256*81+255)/256,256>>>(p,count,a,guard);euler<<<(SIZE+255)/256,256>>>(e,f);compare<<<(SIZE+255)/256,256>>>(a,f,r,false);
    ck(cudaMemset(a,0,SIZE*8));mutate<<<1,1>>>(p);source<<<(count*256*81+255)/256,256>>>(p,count,a,guard);compare<<<(SIZE+255)/256,256>>>(a,f,r,true);ck(cudaGetLastError());
    Receipt value{};oldmin::Stats g{};ck(cudaMemcpy(&value,r,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&g,guard,sizeof(g),cudaMemcpyDeviceToHost));
    bool passed=!g.bad&&!value.bad&&value.checks==5760000&&value.controls>0;ck(cudaMemcpy(host.data(),f,SIZE*8,cudaMemcpyDeviceToHost));
    std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("OLDMACT1",8);bin.write((char*)&value,sizeof(value));bin.write((char*)host.data(),SIZE*8);bin.close();
    std::ofstream out(argv[2]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<value.bad<<",\"arithmetic_guard_bad\":"<<g.bad<<",\"Hessian_coefficient_checks\":"<<value.checks<<",\"mutation_residuals\":"<<value.controls<<",\"maximum_Hessian_momentum_degree\":"<<value.degree<<",\"quartic_Hessian_entries\":"<<value.quartic<<",\"degree_two_Hessian_bound_valid\":"<<(value.degree<=2?"true":"false")<<",\"prototype_only\":true,\"nonlinear_action_verified\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");
    printf("passed=%d bad=%u guard=%u checks=%llu degree=%u quartic=%u controls=%u\n",passed,value.bad,g.bad,value.checks,value.degree,value.quartic,value.controls);ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
