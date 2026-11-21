// Full-field gauge compatibility of the linear 11D component laws.
// This is Q_fields K=K Q_parameters, not Euler compatibility or closure.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace gauge_poly {
constexpr int B=231,F=352,G=66,NBF=32*B*F,NFB=11*NBF;
constexpr unsigned long long CHECKS=32ull*B*32*11+32ull*F*G*66;
struct Stats {unsigned bad,controls,max_bf,max_fb;unsigned long long checks;};
__device__ int h(int col,int a,int b){int i,j;null_arrow::sympair(col,i,j);return (a==i&&b==j)||(a==j&&b==i);}
__device__ void pair(int col,int&a,int&b){a=0;while(col>=10-a){col-=10-a;++a;}b=a+1+col;}
__device__ int triple_index(int a,int b,int c){int n=0;for(int i=0;i<11;++i)for(int j=i+1;j<11;++j)for(int k=j+1;k<11;++k){if(i==a&&j==b&&k==c)return n;++n;}return -1;}
__global__ void maps(const full_susy::Step*g,const int8_t*c,int*bf,int*fb,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<NBF){int alpha=x/(B*F),row=(x/F)%B,col=x%F,v=col/32,t=col%32,z=0;
        if(row<66){int a,b;null_arrow::sympair(row,a,b);z=defect::bh(g,c,a,b,alpha,v,t);}
        else{int a,b,d;null_arrow::triple(row-66,a,b,d,0);z=defect::ba(g,c,a,b,d,alpha,v,t);}bf[x]=z;atomicMax(&s->max_bf,unsigned(abs(z)));}
    if(x<NFB){int p=x/NBF,y=x%NBF,alpha=y/(F*B),row=(y/B)%F,col=y%B,v=row/32,t=row%32,z=0;
        if(col<66){for(int j=0;j<11;++j)if(j!=p&&h(col,v,j)){int axes[2]={p,j};auto w=full_susy::word(g,axes,2,alpha);if(w.to==t)z-=3*w.sign;}}
        else{int a,b,d;null_arrow::triple(col-66,a,b,d,0);if(p!=a&&p!=b&&p!=d){
            int axes[5]={v,p,a,b,d};auto w=full_susy::word(g,axes,5,alpha);if(w.to==t)z+=(v?1:-1)*w.sign;
            int quad[4]={p,a,b,d},position=-1;for(int j=0;j<4;++j)if(quad[j]==v)position=j;
            if(position>=0){int rest[3],n=0;for(int j=0;j<4;++j)if(j!=position)rest[n++]=quad[j];auto u=full_susy::word(g,rest,3,alpha);if(u.to==t)z+=(position&1?3:-3)*u.sign;}
        }}fb[x]=z;atomicMax(&s->max_fb,unsigned(abs(z)));}
}
__device__ int from_gauge(const int*fb,int charge,int row,int derivative,int gauge_p,int parameter){
    int col,sign=1;
    if(parameter<11){col=null_arrow::symidx(gauge_p,parameter);sign=gauge_p==parameter?2:1;}
    else{int a,b;pair(parameter-11,a,b);if(gauge_p==a||gauge_p==b)return 0;
        int triple[3]={gauge_p,a,b};for(int i=0;i<3;++i)for(int j=i+1;j<3;++j)if(triple[i]>triple[j]){int t=triple[i];triple[i]=triple[j];triple[j]=t;sign=-sign;}
        col=66+triple_index(triple[0],triple[1],triple[2]);}
    return sign*fb[((derivative*32+charge)*F+row)*B+col];
}
__device__ int ghost_fermion(const full_susy::Step*g,int charge,int spin,int derivative,int parameter){
    if(parameter>=11||derivative==parameter)return 0;int axes[2]={derivative,parameter};auto v=full_susy::word(g,axes,2,charge);return v.to==spin?-3*v.sign:0;
}
__global__ void check_boson(const full_susy::Step*g,const int8_t*c,const int*bf,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*B*32*11)return;
    int p=x%11,t=(x/11)%32,row=(x/(11*32))%B,alpha=x/(11*32*B);
    long long lhs=bf[(alpha*B+row)*F+p*32+t],rhs=0;
    if(row<66){int a,b;null_arrow::sympair(row,a,b);if(p==a)rhs+=defect::bilinear(g,c,&b,1,alpha,t);if(p==b)rhs+=defect::bilinear(g,c,&a,1,alpha,t);
        if(lhs!=-rhs)atomicAdd(&s->controls,1u);}
    else{int a,b,d;null_arrow::triple(row-66,a,b,d,0);int ab[2]={a,b},ad[2]={a,d},bd[2]={b,d};
        if(p==a)rhs-=defect::bilinear(g,c,bd,2,alpha,t);if(p==b)rhs+=defect::bilinear(g,c,ad,2,alpha,t);if(p==d)rhs-=defect::bilinear(g,c,ab,2,alpha,t);}
    if(lhs!=rhs)atomicAdd(&s->bad,1u);atomicAdd(&s->checks,1ull);
}
__global__ void check_fermion(const full_susy::Step*g,const int*fb,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*F*G*66)return;
    int mon=x%66,param=(x/66)%G,row=(x/(66*G))%F,alpha=x/(66*G*F),a,b;null_arrow::sympair(mon,a,b);
    long long lhs=from_gauge(fb,alpha,row,a,b,param),rhs=0;
    if(row/32==b)rhs+=ghost_fermion(g,alpha,row%32,a,param);
    if(a!=b){lhs+=from_gauge(fb,alpha,row,b,a,param);if(row/32==a)rhs+=ghost_fermion(g,alpha,row%32,b,param);}
    if(lhs!=rhs)atomicAdd(&s->bad,1u);atomicAdd(&s->checks,1ull);
}
}
int main(int argc,char**argv){using namespace gauge_poly;try{
    if(argc!=3)throw std::runtime_error("usage: component_gauge BASIS OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream in(argv[1],std::ios::binary);char magic[8];in.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");
    in.seekg(16392);std::vector<int8_t>host(12288);in.read((char*)host.data(),host.size());if(!in)throw std::runtime_error("basis read");
    auto*g=alloc<int8_t>(host.size());ck(cudaMemcpy(g,host.data(),host.size(),cudaMemcpyHostToDevice));auto*st=alloc<full_susy::Step>(352);auto*guard=alloc<full_susy::Stats>(1);auto*s=alloc<Stats>(1);
    auto*bf=alloc<int>(NBF);auto*fb=alloc<int>(NFB);full_susy::steps<<<4,256>>>(g,g+11264,st,guard);
    maps<<<(NFB+255)/256,256>>>(st,g+11264,bf,fb,s);check_boson<<<(32*B*32*11+255)/256,256>>>(st,g+11264,bf,s);check_fermion<<<(32*F*G*66+255)/256,256>>>(st,fb,s);ck(cudaGetLastError());
    Stats value{};full_susy::Stats gs{};ck(cudaMemcpy(&value,s,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&gs,guard,sizeof(gs),cudaMemcpyDeviceToHost));
    bool passed=!gs.bad&&!value.bad&&value.controls&&value.max_bf<=2&&value.max_fb<=4&&value.checks==CHECKS;
    std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("QGAUGEP1",8);bin.write((char*)&value,sizeof(value));std::vector<int>data(NFB);
    ck(cudaMemcpy(data.data(),bf,NBF*4,cudaMemcpyDeviceToHost));bin.write((char*)data.data(),NBF*4);ck(cudaMemcpy(data.data(),fb,NFB*4,cudaMemcpyDeviceToHost));bin.write((char*)data.data(),NFB*4);bin.close();
    std::ofstream out(argv[2]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<value.bad<<",\"gamma_guard_bad\":"<<gs.bad<<",\"coefficient_checks\":"<<value.checks<<",\"mutation_residuals\":"<<value.controls<<",\"max_BF\":"<<value.max_bf<<",\"max_six_FB\":"<<value.max_fb<<",\"full_field_dimension\":583,\"gauge_dimension\":98,\"supercharges\":32,\"Euler_compatibility_verified\":false,\"off_shell_closure_verified\":false,\"prototype_only\":true}\n";out.close();if(!out||!bin)throw std::runtime_error("write");
    printf("passed=%d bad=%u guard=%u checks=%llu controls=%u max=%u,%u\n",passed,value.bad,gs.bad,value.checks,value.controls,value.max_bf,value.max_fb);ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
