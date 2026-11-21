// Join the exported kinetic symbols to the recovered curvature/Euler formulas.
// Independently check E K=0 in all required formal momentum coefficients.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace reference_join {
constexpr int B=232,RB=231,F=352;
struct Prior {unsigned bad,max_kb,max_kf,pivot[2],controls;unsigned long long checks;int x[2],y[2];};
struct Stats {unsigned bad,controls;unsigned long long reference_checks,gauge_checks;};
__device__ int eta(int a){return a?1:-1;}
__device__ int mon(int u,int v,int a,int b){return (u==a&&v==b)||(u==b&&v==a);}
__device__ int h(int col,int a,int b){int i,j;null_arrow::sympair(col,i,j);return (a==i&&b==j)||(a==j&&b==i);}
__device__ int form(int col,int a,int b,int c){
    if(a==b||a==c||b==c)return 0;int sign=1,t[3]={a,b,c};for(int i=0;i<3;++i)for(int j=i+1;j<3;++j)if(t[i]>t[j]){int z=t[i];t[i]=t[j];t[j]=z;sign=-sign;}
    int i,j,k;null_arrow::triple(col,i,j,k,0);return i==t[0]&&j==t[1]&&k==t[2]?sign:0;
}
__device__ int curvature(int col,int u,int v,int a,int b,int c,int d){
    return mon(u,v,a,c)*h(col,b,d)-mon(u,v,a,d)*h(col,b,c)-mon(u,v,b,c)*h(col,a,d)+mon(u,v,b,d)*h(col,a,c);
}
__global__ void reference_boson(const short*kb,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=66*RB*RB)return;
    int m=x/(RB*RB),r=(x/RB)%RB,k=x%RB,u,v;null_arrow::sympair(m,u,v);long long residual=kb[(m*B+r)*B+k];
    if(r<66&&k<66){int a,b;null_arrow::sympair(r,a,b);long long ricci=0,scalar=0;
        for(int d=0;d<11;++d){ricci+=eta(d)*curvature(k,u,v,d,a,d,b);if(a==b)for(int e=0;e<11;++e)scalar+=eta(d)*eta(e)*curvature(k,u,v,d,e,d,e);}
        int weight=eta(a)*eta(b)*(a==b?1:2);residual=2*residual+weight*(-2*ricci+(a==b?eta(a)*scalar:0));
        if(residual+weight*ricci)atomicAdd(&s->controls,1u);
    }else if(r>=66&&k>=66){int a,b,c;null_arrow::triple(r-66,a,b,c,0);int euler=0;
        for(int d=0;d<11;++d)if(d!=a&&d!=b&&d!=c){int q[4]={d,a,b,c};for(int j=0;j<4;++j){int rest[3],n=0;for(int t=0;t<4;++t)if(t!=j)rest[n++]=q[t];euler+=eta(d)*(j&1?-1:1)*mon(u,v,d,q[j])*form(k-66,rest[0],rest[1],rest[2]);}}
        residual-=eta(a)*eta(b)*eta(c)*euler;
    }if(residual)atomicAdd(&s->bad,1u);atomicAdd(&s->reference_checks,1ull);
}
__global__ void reference_fermion(const full_susy::Step*g,const int8_t*c,const short*kf,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*F*F)return;
    int p=x/(F*F),row=(x/F)%F,col=x%F,a=row/32,v=col/32,z=0;
    for(int b=0;b<11;++b)for(int d=b+1;d<11;++d)if(a!=b&&a!=d){int factor=(p==b&&v==d)-(p==d&&v==b);if(factor){int axes[3]={a,b,d};auto t=full_susy::word(g,axes,3,col%32);z+=factor*t.sign*c[(row%32)*32+t.to];}}
    if(z!=kf[x])atomicAdd(&s->bad,1u);atomicAdd(&s->reference_checks,1ull);
}
__device__ void pair(int col,int&a,int&b){a=0;while(col>=10-a){col-=10-a;++a;}b=a+1+col;}
__device__ int gauge_column(int p,int param,int&sign){sign=1;if(param<11){sign=p==param?2:1;return null_arrow::symidx(p,param);}
    int a,b;pair(param-11,a,b);if(p==a||p==b)return -1;int q[3]={p,a,b};for(int i=0;i<3;++i)for(int j=i+1;j<3;++j)if(q[i]>q[j]){int t=q[i];q[i]=q[j];q[j]=t;sign=-sign;}
    int index=0;for(int i=0;i<11;++i)for(int j=i+1;j<11;++j)for(int k=j+1;k<11;++k){if(q[0]==i&&q[1]==j&&q[2]==k)return 66+index;++index;}return -1;
}
__device__ void triple_symmetric(int index,int&a,int&b,int&c){for(a=0;a<11;++a)for(b=a;b<11;++b)for(c=b;c<11;++c)if(index--==0)return;}
__global__ void gauge_boson(const short*kb,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=286*RB*66)return;
    int param=x%66,row=(x/66)%RB,m=x/(66*RB),q[3];triple_symmetric(m,q[0],q[1],q[2]);long long z=0;
    for(int j=0;j<3;++j){if(j&&q[j]==q[j-1])continue;int rest[2],n=0;for(int i=0;i<3;++i)if(i!=j)rest[n++]=q[i];int sign,col=gauge_column(q[j],param,sign);if(col>=0)z+=sign*kb[(null_arrow::symidx(rest[0],rest[1])*B+row)*B+col];}
    if(z)atomicAdd(&s->bad,1u);atomicAdd(&s->gauge_checks,1ull);
}
__global__ void gauge_fermion(const short*kf,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=66*F*32)return;
    int param=x%32,row=(x/32)%F,m=x/(32*F),a,b;null_arrow::sympair(m,a,b);
    int z=kf[(a*F+row)*F+b*32+param];if(a!=b)z+=kf[(b*F+row)*F+a*32+param];
    if(z)atomicAdd(&s->bad,1u);atomicAdd(&s->gauge_checks,1ull);
}
}
int main(int argc,char**argv){using namespace reference_join;try{
    if(argc!=4)throw std::runtime_error("usage: reference_join BASIS KINETIC OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    char magic[8];std::ifstream in(argv[2],std::ios::binary);in.read(magic,8);Prior prior;in.read((char*)&prior,sizeof(prior));if(std::string(magic,8)!="EQSUSYP1"||prior.bad||prior.checks!=171730944)throw std::runtime_error("kinetic input");
    std::vector<short>data(66*B*B);in.read((char*)data.data(),data.size()*2);auto*kb=alloc<short>(data.size());ck(cudaMemcpy(kb,data.data(),data.size()*2,cudaMemcpyHostToDevice));data.resize(11*F*F);in.read((char*)data.data(),data.size()*2);if(!in)throw std::runtime_error("kinetic read");auto*kf=alloc<short>(data.size());ck(cudaMemcpy(kf,data.data(),data.size()*2,cudaMemcpyHostToDevice));
    std::ifstream basis(argv[1],std::ios::binary);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*st=alloc<full_susy::Step>(352);auto*gs=alloc<full_susy::Stats>(1);auto*s=alloc<Stats>(1);
    full_susy::steps<<<4,256>>>(g,g+11264,st,gs);reference_boson<<<(66*RB*RB+255)/256,256>>>(kb,s);reference_fermion<<<(11*F*F+255)/256,256>>>(st,g+11264,kf,s);gauge_boson<<<(286*RB*66+255)/256,256>>>(kb,s);gauge_fermion<<<(66*F*32+255)/256,256>>>(kf,s);ck(cudaGetLastError());
    Stats value{};full_susy::Stats guard{};ck(cudaMemcpy(&value,s,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&guard,gs,sizeof(guard),cudaMemcpyDeviceToHost));bool passed=!value.bad&&!guard.bad&&value.controls&&value.reference_checks==4884770&&value.gauge_checks==5103780;
    std::ofstream bin(std::string(argv[3])+".bin",std::ios::binary);bin.write("EQREFJP1",8);bin.write((char*)&value,sizeof(value));bin.close();std::ofstream out(argv[3]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<value.bad<<",\"gamma_guard_bad\":"<<guard.bad<<",\"reference_coefficient_checks\":"<<value.reference_checks<<",\"gauge_coefficient_checks\":"<<value.gauge_checks<<",\"mutation_residuals\":"<<value.controls<<",\"prototype_only\":true,\"historical_formulas_translated_and_compared\":true,\"historical_binary_replayed\":false,\"off_shell_closure_verified\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");
    printf("passed=%d bad=%u gamma=%u reference=%llu gauge=%llu controls=%u\n",passed,value.bad,guard.bad,value.reference_checks,value.gauge_checks,value.controls);ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
