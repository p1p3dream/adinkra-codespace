// Bounded actual quartic equation, not an off-shell construction.
#include "physical_section_generator_types.cuh"
#define main cubic_tail_unused_main
#include "weyl_fermion_cubic_tensor_probe.cu"
#undef main
#include "quartic_charge_products.cuh"
namespace quartic_wg {
using namespace cubic_wf;
constexpr int NG=517, NH=341, NS=3025, NF=330;
__global__ void lookup(const int* fm,const int* gm,const int* codes,int* fi,int* gi,int* ci){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<10){for(int m=0;m<2048;++m)fi[x*2048+m]=-1;for(int j=0;j<theta29::choose(11,x+2);++j)fi[x*2048+fm[x*462+j]]=j;}
    if(x<8){int gd[8]={330,627,517,341,166,55,11,1};for(int m=0;m<2048;++m)gi[x*2048+m]=-1;for(int j=0;j<gd[x];++j)gi[x*2048+gm[x*627+j]]=j;}
    if(x<5984)ci[codes[x]]=x;
}
__global__ void matrices(int batch,int incoming,const long long* tw,const long long* tf,
                         const long long* V,const int32_t* wf,double* a1,double* b1,
                         double* a2,double* b2,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(x<size_t(O)*NF*batch){int o=x/(NF*batch),i=(x/batch)%NF,j=x%batch;long long v=tw[(size_t(o)*NF+i)*incoming+j];if(llabs(v)>1000000)atomicAdd(&st->overflow,1u);b1[x]=double(v);}
    if(x<size_t(NG)*11*NF){int g=x/(11*NF),a=(x/NF)%11,i=x%NF;long long v=V[((size_t(2)*627+g)*462+i)*11+a];if(llabs(v)>2000)atomicAdd(&st->overflow,1u);a1[x]=double(v);}
    if(x<size_t(O)*NG*55){long long v=tf[x];if(llabs(v)>1000000)atomicAdd(&st->overflow,1u);a2[x]=double(v);}
    if(x<size_t(55)*11*batch){int i=x/(11*batch),a=(x/batch)%11,j=x%batch;int v=wf[(i*11+a)*NS+j];if(llabs((long long)v)>8000000)atomicAdd(&st->overflow,1u);b2[x]=double(v);}
}
__global__ void left_groups(int groups,int bit,const int* rows,const int32_t* wg,double* left,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(groups)*NG*11*55)return;
    int group=x/(NG*11*55),g=(x/(11*55))%NG,a=(x/55)%11,b=x%55,k=rows[group*55+b];
    long long v=k<0?0:wg[(size_t(g)*9075+k)*11+a];auto z=v<0?-(unsigned long long)v:(unsigned long long)v;
    if(z>=(1ULL<<30))atomicAdd(&st->overflow,1u);
    left[x]=double((long long)((z>>bit)&32767)*(v<0?-1:1));
}
__global__ void common_den(const long long* vd,const long long* td,const long long* fgd,
                            const long long* wd,const long long* ggd,const long long* wg0d,
                            const long long* wg1d,const long long* wwd,long long* divisors,
                            long long* rd,Stats* st){
    divisors[0]=mul(vd[2],*td,st);divisors[1]=mul(*fgd,wd[0],st);
    divisors[2]=mul(*ggd,*wg0d,st);divisors[3]=mul(*wg1d,*wwd,st);
    long long d=1;for(int j=0;j<4;++j)d=lcm64(d,divisors[j],st);*rd=d;
}
__global__ void residual(int batch,const double* p1,const double* p2,const long long* pg,
    const long long* gg,const int32_t* wg0,const long long* divisors,const long long* rd,
    const int* fm,const int* gm,const int* gi,const int* group_ids,const unsigned* dims,
    const int* offsets,const int* pair_code,const unsigned* counts,const int16_t* words,
    const int8_t* signs,const int* ci,const int* orbits,const int8_t* transport,
    const Step* rot,const int8_t* c,const int* shifts,const int* kappa,long long* result,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(O)*NG*batch*11)return;
    int slot=x/(NG*batch*11),g=(x/(batch*11))%NG,j=(x/11)%batch,a=x%11;
    int J=gm[2*627+g],M=fm[j/55]^fm[j%55],K=J^M^(1<<a);
    if(slot>=dims[K]){result[x]=0;return;}
    int pair=offsets[K]+slot,code=pair_code[pair],v[4]={code>>15,(code>>10)&31,(code>>5)&31,code&31};
    long long total[4]={};
    for(int l=0;l<4;++l){
        if(l&&v[l]==v[l-1])continue;int rest[3],n=0;for(int t=0;t<4;++t)if(t!=l)rest[n++]=v[t];
        int mono=ci[(rest[0]<<10)|(rest[1]<<5)|rest[2]],o=orbits[mono],sum=rest[0]^rest[1]^rest[2];
        int beta=sum^shifts[M]^*kappa;auto sr=rot[(J^(1<<a))*32+beta];
        int sign1=c[v[l]*32+sr.to]*sr.sign*transport[(size_t(2048)+M)*5984+mono];
        beta=sum^shifts[J];sr=rot[(M^(1<<a))*32+v[l]];
        int sign2=(sr.to==beta?sr.sign:0)*transport[size_t(J)*5984+mono];
        double z1=p1[((size_t(o)*NG+g)*11+a)*batch+j],z2=p2[(size_t(o)*NG+g)*(batch*11)+a*batch+j];
        if(!isfinite(z1)||!isfinite(z2)||trunc(z1)!=z1||trunc(z2)!=z2||fabs(z1)>1e15||fabs(z2)>1e15){atomicAdd(&st->bad,1u);return;}
        total[0]=add(total[0],mul(sign1,(long long)z1,st),st);total[1]=add(total[1],mul(sign2,(long long)z2,st),st);
    }
    for(unsigned n=0;n<counts[pair];++n){
        int P=words[pair*quartic_products::CAP+n],sign=signs[pair*quartic_products::CAP+n];
        int L=gi[2048+(J^P)];
        if(L>=0)total[2]=add(total[2],mul(sign,mul(gg[g*627+L],wg0[(size_t(L)*NS+j)*11+a],st),st),st);
        int group=group_ids[J^(1<<a)^P];
        if(group>=0)total[3]=add(total[3],mul(sign,pg[((size_t(group)*NG+g)*11+a)*batch+j],st),st);
    }
    long long value=0;for(int t=0;t<4;++t)value=add(value,mul(-total[t],*rd/divisors[t],st),st);result[x]=value;
}
__global__ void lift(int batch,const long long* r,const int* gm,const int* gi,const DStep* d,
                     long long* h,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(O)*NH*batch)return;
    int slot=x/(NH*batch),g=(x/batch)%NH,j=x%batch,N=gm[3*627+g];long long sum=0;
    for(int a=0;a<11;++a){auto step=d[(3*2048+N)*11+a];if(!step.sign)continue;int row=gi[2*2048+step.mask];if(row<0){atomicAdd(&st->bad,1u);return;}sum=add(sum,mul(step.sign,r[((size_t(slot)*NG+row)*batch+j)*11+a],st),st);}
    h[x]=mul(__popc(unsigned(N))==1?7:10,sum,st);
}
__global__ void verify(int batch,const long long* r,const long long* h,const int* gm,
                       const int* gi,const DStep* d,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(O)*NG*batch*11)return;
    int slot=x/(NG*batch*11),g=(x/(batch*11))%NG,j=(x/11)%batch,a=x%11;
    int J=gm[2*627+g],N=J^(1<<a),col=gi[3*2048+N];long long value=0;
    if(col>=0){auto step=d[(3*2048+N)*11+a];if(step.sign&&step.mask==J)value=mul(step.sign,h[(size_t(slot)*NH+col)*batch+j],st);}
    if(value!=mul(70,r[x],st))atomicAdd(&st->bad,1u);count(&st->residual_checks);
}
__global__ void denominator70(const long long* rd,long long* hd,Stats* st){*hd=mul(70,*rd,st);}
}

namespace quartic_raw {
using namespace quartic_wg;
constexpr int POINTS=4;
__device__ int sort3(int a,int b,int c){if(a>b){int t=a;a=b;b=t;}if(b>c){int t=b;b=c;c=t;}if(a>b){int t=a;a=b;b=t;}return(a<<10)|(b<<5)|c;}
__device__ int sort4(int a,int b,int c,int d){int v[4]={a,b,c,d};for(int i=1;i<4;++i)for(int j=i;j&&v[j]<v[j-1];--j){int t=v[j];v[j]=v[j-1];v[j-1]=t;}return(v[0]<<15)|(v[1]<<10)|(v[2]<<5)|v[3];}
__global__ void prepare(const int* cubic_codes,const int* quartic_codes,const int* canonical4,
 const int* representatives4,int* inv3,int* inv4,int* orbit4){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<5984)inv3[cubic_codes[x]]=x;if(x<52360)inv4[quartic_codes[x]]=x;if(x<1768)orbit4[representatives4[x]]=x;}
__global__ void point_data(const int* inv3,const int* inv4,int* mono3,int* value3,int* mono4,int* value4,int* xi){
 int p=blockIdx.x*blockDim.x+threadIdx.x;if(p>=POINTS)return;int v[4]={p,(p+3)%32,(p+7)%32,(p+15)%32},w[4]={1,-1,2,1};for(int i=0;i<4;++i)xi[p*32+v[i]]=w[i];int n=0;for(int a=0;a<4;++a)for(int b=a;b<4;++b)for(int c=b;c<4;++c){mono3[p*20+n]=inv3[sort3(v[a],v[b],v[c])];value3[p*20+n++]=w[a]*w[b]*w[c];}n=0;for(int a=0;a<4;++a)for(int b=a;b<4;++b)for(int c=b;c<4;++c)for(int d=c;d<4;++d){mono4[p*35+n]=inv4[sort4(v[a],v[b],v[c],v[d])];value4[p*35+n++]=w[a]*w[b]*w[c]*w[d];}}
__global__ void gamma_values(const int* xi,const Step* rot,const int8_t* C,int* columns,int* rows,int* bilinear){
 int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=POINTS*2048*32)return;int p=x/(2048*32),word=(x/32)%2048,beta=x%32;int col=0,row=0;auto step=rot[word*32+beta];for(int k=0;k<32;++k){auto v=rot[word*32+k];if(v.to==beta)col+=v.sign*xi[p*32+k];row+=xi[p*32+k]*C[k*32+step.to]*step.sign;}columns[x]=col;rows[x]=row;if(!beta){int sum=0;for(int a=0;a<32;++a)for(int b=0;b<32;++b){auto v=rot[word*32+b];sum+=xi[p*32+a]*C[a*32+v.to]*v.sign*xi[p*32+b];}bilinear[p*2048+word]=sum;}}
__global__ void evaluate_tw(int batch,int incoming,const long long* tw,const int* fm,const int* codes,
 const int* orbits,const int8_t* transport,const int* shifts,const int* kappa,const int* monomials,const int* values,long long* result,Stats* st){
 size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(POINTS)*NF*batch*32)return;int p=x/(NF*batch*32),I=(x/(batch*32))%NF,j=(x/32)%batch,beta=x%32,M=fm[j/55]^fm[j%55];long long sum=0;
 for(int n=0;n<20;++n){int m=monomials[p*20+n],code=codes[m];int b=(code>>10)^((code>>5)&31)^(code&31)^shifts[M]^*kappa;if(b==beta){int o=orbits[m],sign=transport[(size_t(2048)+M)*5984+m];sum=add(sum,mul(values[p*20+n]*sign,tw[(size_t(o)*NF+I)*incoming+j],st),st);}}result[x]=sum;}
__global__ void evaluate_tf(const long long* tf,const int* gm,const int* codes,const int* orbits,
 const int8_t* transport,const int* shifts,const int* monomials,const int* values,long long* result,Stats* st){
 size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(POINTS)*NG*55*32)return;int p=x/(NG*55*32),g=(x/(55*32))%NG,I=(x/32)%55,beta=x%32,J=gm[2*627+g];long long sum=0;
 for(int n=0;n<20;++n){int m=monomials[p*20+n],code=codes[m];int b=(code>>10)^((code>>5)&31)^(code&31)^shifts[J];if(b==beta){int o=orbits[m],sign=transport[size_t(J)*5984+m];sum=add(sum,mul(values[p*20+n]*sign,tf[(size_t(o)*NG+g)*55+I],st),st);}}result[x]=sum;}
__global__ void slots(const unsigned* dims,const int* offsets,const int* pair_orbit,int* inverse){int K=blockIdx.x*blockDim.x+threadIdx.x;if(K>=2048)return;for(int o=0;o<1768;++o)inverse[K*1768+o]=-1;for(unsigned slot=0;slot<dims[K];++slot)inverse[K*1768+pair_orbit[offsets[K]+slot]]=slot;}
__global__ void evaluate_z(int batch,int incoming,const long long* z,const int* fm,const int* gm,
 const int* canonical,const int* orbit4,const int* slots,const int8_t* transport,const int* monomials,
 const int* values,long long* result,Stats* st){
 size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(POINTS)*NH*batch)return;int p=x/(NH*batch),g=(x/batch)%NH,j=x%batch,K=gm[3*627+g]^fm[j/55]^fm[j%55];long long sum=0;
 for(int n=0;n<35;++n){int m=monomials[p*35+n],sign=transport[size_t(K)*52360+m];if(!sign)continue;int o=orbit4[canonical[m]],slot=slots[K*1768+o];if(slot<0||slot>=187){atomicAdd(&st->bad,1u);return;}sum=add(sum,mul(values[p*35+n]*sign,z[(size_t(slot)*NH+g)*incoming+j],st),st);}result[x]=sum;}
__global__ void all_denominators(const long long* vd,const long long* td,const long long* fgd,
 const long long* wd,const long long* ggd,const long long* wg0d,const long long* wg1d,
 const long long* wwd,const long long* zd,long long* divisors,long long* common,Stats* st){
 divisors[0]=mul(vd[2],*td,st);divisors[1]=mul(*fgd,wd[0],st);divisors[2]=mul(*ggd,*wg0d,st);divisors[3]=mul(*wg1d,*wwd,st);divisors[4]=*zd;long long d=1;for(int i=0;i<5;++i)d=lcm64(d,divisors[i],st);*common=d;}
__global__ void direct_composition(int batch,const long long* tw,const long long* tf,const long long* z,
 const long long* V,const int32_t* wf,const long long* gg,const int32_t* wg0,const int32_t* wg1,
 const COO* csc,const unsigned* counts,const int* fm,const int* gm,const int* gi,const DStep* d,
 const int* columns,const int* rows,const int* bilinear,const long long* divisors,const long long* common,Stats* st){
 size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(POINTS)*NG*batch*11)return;
 int p=x/(NG*batch*11),g=(x/(batch*11))%NG,j=(x/11)%batch,a=x%11,J=gm[2*627+g],M=fm[j/55]^fm[j%55];long long terms[5]={};
 for(int I=0;I<NF;++I){long long v=V[((size_t(2)*627+g)*462+I)*11+a];if(!v)continue;long long sum=0;for(int b=0;b<32;++b){int row=rows[(p*2048+(J^(1<<a)))*32+b];if(row)sum=add(sum,mul(row,tw[((size_t(p)*NF+I)*batch+j)*32+b],st),st);}terms[0]=add(terms[0],mul(v,sum,st),st);}
 for(int I=0;I<55;++I){int v=wf[(I*11+a)*NS+j];if(!v)continue;long long sum=0;for(int b=0;b<32;++b){int col=columns[(p*2048+(M^(1<<a)))*32+b];if(col)sum=add(sum,mul(col,tf[((size_t(p)*NG+g)*55+I)*32+b],st),st);}terms[1]=add(terms[1],mul(v,sum,st),st);}
 for(int L=0;L<627;++L){int mask=gm[627+L],left=bilinear[p*2048+(J^mask)],right=bilinear[p*2048+(mask^M^(1<<a))];if(left&&right)terms[2]=add(terms[2],mul(left*right,mul(gg[g*627+L],wg0[(size_t(L)*NS+j)*11+a],st),st),st);}
 for(unsigned n=0;n<counts[j];++n){auto entry=csc[j*CCAP+n];int k=entry.index,X=fm[462+k/55]^fm[k%55],left=bilinear[p*2048+(J^X^(1<<a))],right=bilinear[p*2048+(X^M)];if(left&&right)terms[3]=add(terms[3],mul(left*right,mul(entry.value,wg1[(size_t(g)*9075+k)*11+a],st),st),st);}
 int N=J^(1<<a),col=gi[3*2048+N];if(col>=0){auto step=d[(3*2048+N)*11+a];if(step.sign&&step.mask==J)terms[4]=mul(step.sign,z[(size_t(p)*NH+col)*batch+j],st);}
 long long sum=0;for(int t=0;t<5;++t)sum=add(sum,mul(terms[t],*common/divisors[t],st),st);if(sum)atomicAdd(&st->bad,1u);count(&st->residual_checks);count(&st->controls,terms[0]!=0);
}
}
int main(int argc,char** argv){using namespace quartic_wg;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=4)throw std::runtime_error("usage: quartic_raw ROOT OUTPUT COUNT");
    std::string root=argv[1];int batch=std::stoi(argv[3]);if(batch<1||batch>32)throw std::runtime_error("range");
    auto path=[&](const char* s){return root+"/results/"+s+"/device_report.json.bin";};
    auto load=[&](auto* ptr,const std::string& file,const char* magic,size_t off,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::ifstream f(file,std::ios::binary);char head[8];f.read(head,8);if(!f||std::string(head,8)!=magic)throw std::runtime_error("header "+file);std::vector<T> data(n);f.seekg(off);f.read((char*)data.data(),n*sizeof(T));if(!f)throw std::runtime_error("read "+file);ck(cudaMemcpy(ptr,data.data(),n*sizeof(T),cudaMemcpyHostToDevice));};
    auto* st=alloc<Stats>(1);auto gate=[&](){ck(cudaGetLastError());Stats h{};ck(cudaMemcpy(&h,st,sizeof(h),cudaMemcpyDeviceToHost));if(h.bad||h.overflow){printf("bad=%u overflow=%u\n",h.bad,h.overflow);fflush(stdout);throw std::runtime_error("gate");}};
    auto* fm=alloc<int>(10*462);auto* gm=alloc<int>(8*627);auto* fi=alloc<int>(10*2048);auto* gi=alloc<int>(8*2048);auto* ci=alloc<int>(32768);
    auto* codes=alloc<int>(5984);auto* orbits=alloc<int>(5984);auto* transport=alloc<int8_t>(size_t(2)*2048*5984);auto* shifts=alloc<int>(2048);auto* kappa=alloc<int>(1);
    auto* rot=alloc<Step>(2048*32);auto* c=alloc<int8_t>(1024);auto* d=alloc<DStep>(8*2048*11);
    auto* V=alloc<long long>(size_t(8)*627*462*11);auto* vd=alloc<long long>(8);auto* wd=alloc<long long>(10);auto* wf=alloc<int32_t>(55*11*NS);
    load(fm,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",20288,10*462);load(gm,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",224,8*627);
    load(V,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",38768,size_t(8)*627*462*11);load(vd,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",88,8);
    load(wd,path("weyl_fermion_susy_chain_v1"),"WFCHAIN1",80,10);load(wf,path("weyl_fermion_susy_chain_v1"),"WFCHAIN1",160,55*11*NS);
    load(rot,path("fermion_finite_gauge_resolution_v1"),"FERMRES1",7008,2048*32);load(c,root+"/results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin","H1760MJ1",27656,1024);
    load(d,path("fourform_finite_seed_homotopy_v1"),"G4SEEDH1",32832,8*2048*11);
    size_t off=8+sizeof(cubic_wf::OrbitStats);auto of=path("higher_charge_orbits_v1");load(kappa,of,"CHGORBT1",off,1);off+=4;load(shifts,of,"CHGORBT1",off,2048);off+=2048*4+32*4+1024*4+32*4;
    load(codes,of,"CHGORBT1",off,5984);load(orbits,of,"CHGORBT1",off+3*5984*4,5984);load(transport,of,"CHGORBT1",off+4*5984*4+187*4,size_t(2)*2048*5984);
    quartic_wg::lookup<<<(5984+127)/128,128>>>(fm,gm,codes,fi,gi,ci);
    auto* dims=alloc<unsigned>(2048);auto* offsets=alloc<int>(2048);auto* pair_codes=alloc<int>(quartic_products::PAIRS);auto* counts=alloc<unsigned>(quartic_products::PAIRS);auto* words=alloc<int16_t>(quartic_products::PAIRS*quartic_products::CAP);auto* signs=alloc<int8_t>(quartic_products::PAIRS*quartic_products::CAP);
    auto qp=root+"/results/quartic_charge_products_probe_v1/report.json.bin";off=8+sizeof(quartic_products::Stats);load(dims,qp,"Q4PROD01",off,2048);off+=2048*4;load(offsets,qp,"Q4PROD01",off,2048);off+=2048*4+quartic_products::PAIRS*4;load(pair_codes,qp,"Q4PROD01",off,quartic_products::PAIRS);off+=quartic_products::PAIRS*8;load(counts,qp,"Q4PROD01",off,quartic_products::PAIRS);off+=quartic_products::PAIRS*4;load(words,qp,"Q4PROD01",off,quartic_products::PAIRS*quartic_products::CAP);off+=quartic_products::PAIRS*quartic_products::CAP*2;load(signs,qp,"Q4PROD01",off,quartic_products::PAIRS*quartic_products::CAP);
    auto* td=alloc<long long>(1);auto* fgd=alloc<long long>(1);auto* tf=alloc<long long>(size_t(O)*NG*55);auto twfile=root+"/results/weyl_fermion_cubic_bottom_stream_v1/optimized_report.json.bin";
    int incoming;{std::ifstream f(twfile,std::ios::binary);char head[8];int header[3],rec[2];f.read(head,8);f.read((char*)header,12);f.read((char*)rec,8);if(!f||std::string(head,8)!="WFCUBST1"||header[0]!=O||header[1]!=0||header[2]!=NS||rec[0]!=0||rec[1]<batch)throw std::runtime_error("TW layout");incoming=rec[1];}
    auto* tw=alloc<long long>(size_t(O)*NF*incoming);load(td,twfile,"WFCUBST1",28,1);load(tw,twfile,"WFCUBST1",36,size_t(O)*NF*incoming);
    load(fgd,path("fermion_fourform_cubic_homotopy_v1"),"FGA3HOM1",24,1);load(tf,path("fermion_fourform_cubic_homotopy_v1"),"FGA3HOM1",32,size_t(O)*NG*55);
    auto* gg=alloc<long long>(NG*627);auto* ggd=alloc<long long>(1);load(ggd,path("fourform_quadratic_closure_homotopy_v1"),"GGA2HOM1",168,1);
    off=216+size_t(330)*11*330*8+size_t(627)*330*8+size_t(627)*11*627*8;load(gg,path("fourform_quadratic_closure_homotopy_v1"),"GGA2HOM1",off,NG*627);
    auto* wg0=alloc<int32_t>(size_t(627)*NS*11);auto* wg1=alloc<int32_t>(size_t(NG)*9075*11);auto* wg0d=alloc<long long>(1);auto* wg1d=alloc<long long>(1);
    load(wg0d,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",20,1);load(wg0,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",28,size_t(627)*NS*11);off=28+size_t(627)*NS*11*4;load(wg1d,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",off+12,1);load(wg1,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",off+20,size_t(NG)*9075*11);
    auto* wwd=alloc<long long>(1);auto* ww=alloc<int32_t>(size_t(9075)*NS);int nnz;{std::ifstream f(path("weyl_quadratic_closure_homotopy_v1"),std::ios::binary);int rec[4];f.seekg(8);f.read((char*)rec,16);if(!f||rec[0]!=0||rec[1]!=9075||rec[2]!=NS||rec[3]<0)throw std::runtime_error("WW layout");nnz=rec[3];}
    auto* coo=alloc<COO>(nnz);load(coo,path("weyl_quadratic_closure_homotopy_v1"),"WWA2HOM1",32,nnz);load(wwd,path("weyl_quadratic_closure_homotopy_v1"),"WWA2HOM1",24,1);dense_ww<<<(nnz+127)/128,128>>>(coo,nnz,ww);

    using namespace quartic_raw;
    auto* csc=alloc<COO>(NS*CCAP);auto* csc_counts=alloc<unsigned>(NS);cubic_wf::columns<<<(nnz+127)/128,128>>>(coo,nnz,csc,csc_counts,st);gate();
    auto* qcodes=alloc<int>(52360);auto* qcanonical=alloc<int>(52360);auto* qreps=alloc<int>(1768);auto* qtransport=alloc<int8_t>(size_t(2048)*52360);auto* qorbits=alloc<int>(52360);auto* qslots=alloc<int>(2048*1768);auto* pair_orbit=alloc<int>(quartic_products::PAIRS);
    size_t qoff=8+sizeof(cubic_wf::OrbitStats)+4+2048*4+32*4+1024*4+32*4+4*5984*4+187*4+size_t(2)*2048*5984;load(qcodes,of,"CHGORBT1",qoff,52360);load(qcanonical,of,"CHGORBT1",qoff+52360*4,52360);load(qreps,of,"CHGORBT1",qoff+3*52360*4,1768);
    load(qtransport,path("quartic_charge_orbits_v1"),"Q4ORBIT1",8+sizeof(quartic_products::QuarticStats)+2048*4+2048*1768*2,size_t(2048)*52360);
    load(pair_orbit,qp,"Q4PROD01",8+sizeof(quartic_products::Stats)+2048*8+quartic_products::PAIRS*8,quartic_products::PAIRS);
    auto* inv3=alloc<int>(32768);auto* inv4=alloc<int>(1<<20);auto* mono3=alloc<int>(POINTS*20);auto* values3=alloc<int>(POINTS*20);auto* mono4=alloc<int>(POINTS*35);auto* values4=alloc<int>(POINTS*35);auto* xi=alloc<int>(POINTS*32);
    prepare<<<(52360+127)/128,128>>>(codes,qcodes,qcanonical,qreps,inv3,inv4,qorbits);point_data<<<1,32>>>(inv3,inv4,mono3,values3,mono4,values4,xi);slots<<<16,128>>>(dims,offsets,pair_orbit,qslots);gate();
    auto* raw_columns=alloc<int>(POINTS*2048*32);auto* raw_rows=alloc<int>(POINTS*2048*32);auto* raw_bilinear=alloc<int>(POINTS*2048);gamma_values<<<(POINTS*2048*32+127)/128,128>>>(xi,rot,c,raw_columns,raw_rows,raw_bilinear);
    auto* tw_eval=alloc<long long>(size_t(POINTS)*NF*batch*32);auto* tf_eval=alloc<long long>(size_t(POINTS)*NG*55*32);auto* z_eval=alloc<long long>(size_t(POINTS)*NH*batch);
    evaluate_tw<<<(size_t(POINTS)*NF*batch*32+127)/128,128>>>(batch,incoming,tw,fm,codes,orbits,transport,shifts,kappa,mono3,values3,tw_eval,st);
    evaluate_tf<<<(size_t(POINTS)*NG*55*32+127)/128,128>>>(tf,gm,codes,orbits,transport,shifts,mono3,values3,tf_eval,st);gate();
    auto zfile=root+"/results/weyl_fourform_quartic_bottom_stream_v1/full.json.bin";int zincoming;{std::ifstream f(zfile,std::ios::binary);char magic[8];int total,rec[2];f.read(magic,8);f.read((char*)&total,4);f.read((char*)rec,8);if(!f||std::string(magic,8)!="WGA4BST1"||total!=NS||rec[0]!=0||rec[1]<batch)throw std::runtime_error("Z layout");zincoming=rec[1];}
    auto* zd=alloc<long long>(1);auto* z=alloc<long long>(size_t(O)*NH*zincoming);load(zd,zfile,"WGA4BST1",20,1);load(z,zfile,"WGA4BST1",28,size_t(O)*NH*zincoming);
    evaluate_z<<<(size_t(POINTS)*NH*batch+127)/128,128>>>(batch,zincoming,z,fm,gm,qcanonical,qorbits,qslots,qtransport,mono4,values4,z_eval,st);gate();
    auto* divisors=alloc<long long>(5);auto* common=alloc<long long>(1);all_denominators<<<1,1>>>(vd,td,fgd,wd,ggd,wg0d,wg1d,wwd,zd,divisors,common,st);gate();size_t checks=size_t(POINTS)*NG*batch*11;
    direct_composition<<<(checks+127)/128,128>>>(batch,tw_eval,tf_eval,z_eval,V,wf,gg,wg0,wg1,csc,csc_counts,fm,gm,gi,d,raw_columns,raw_rows,raw_bilinear,divisors,common,st);gate();
    Stats stats{};ck(cudaMemcpy(&stats,st,sizeof(stats),cudaMemcpyDeviceToHost));bool passed=!stats.bad&&!stats.overflow&&stats.residual_checks==checks&&stats.controls>0;
    printf("passed=%d points=%d source_columns=%d checks=%llu wrong_product_sign_controls=%llu\n",passed,POINTS,batch,stats.residual_checks,stats.controls);
    std::ofstream out(argv[2]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"charge_points\":"<<POINTS<<",\"source_columns\":"<<batch<<",\"checks\":"<<stats.residual_checks<<",\"wrong_product_sign_controls\":"<<stats.controls<<",\"bounded_independent_raw_check\":true,\"complete_coefficient_certificate\":false}\n";out.close();if(!out)throw std::runtime_error("write");ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
