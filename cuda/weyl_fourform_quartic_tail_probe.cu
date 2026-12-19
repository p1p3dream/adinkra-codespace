// Bounded actual quartic equation, not an off-shell construction.
#include "physical_section_generator_types.cuh"
#define main cubic_tail_unused_main
#include "weyl_fermion_cubic_tensor_probe.cu"
#undef main
#include "quartic_charge_products.cuh"
namespace quartic_wg {
using namespace cubic_wf;
#ifndef A4_LEVEL
#define A4_LEVEL 1
#endif
constexpr int LEVEL=A4_LEVEL;
static_assert(LEVEL>=1&&LEVEL<=4,"actual nonterminal quartic tail");
constexpr int FD[10]={55,165,330,462,462,330,165,55,11,1};
constexpr int GD[8]={330,627,517,341,166,55,11,1};
constexpr int NG=GD[LEVEL+2],NH=GD[LEVEL+3],NS=FD[LEVEL]*55,NF=FD[LEVEL+2];
constexpr int F=FD[LEVEL],NW=FD[LEVEL+1]*55,GAUGE=GD[LEVEL+1],PREV=FD[LEVEL-1]*55;
constexpr int LIFT_DEN=(LEVEL+10)*(LEVEL+7);
__global__ void lookup(const int* fm,const int* gm,const int* codes,int* fi,int* gi,int* ci){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<10){for(int m=0;m<2048;++m)fi[x*2048+m]=-1;for(int j=0;j<theta29::choose(11,x+2);++j)fi[x*2048+fm[x*462+j]]=j;}
    if(x<8){int gd[8]={330,627,517,341,166,55,11,1};for(int m=0;m<2048;++m)gi[x*2048+m]=-1;for(int j=0;j<gd[x];++j)gi[x*2048+gm[x*627+j]]=j;}
    if(x<5984)ci[codes[x]]=x;
}
__global__ void matrices(int first,int batch,int incoming,const long long* tw,const long long* tf,
                         const long long* V,const int32_t* wf,const long long* td,const long long* tden,int bit,double* a1,double* b1,
                         double* a2,double* b2,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(x<size_t(O)*NF*batch){int o=x/(NF*batch),i=(x/batch)%NF,j=x%batch;long long v=mul(tw[(size_t(o)*NF+i)*incoming+first+j],*tden/td[first+j],st);auto z=v<0?-(unsigned long long)v:(unsigned long long)v;if(z>=(1ULL<<60))atomicAdd(&st->overflow,1u);b1[x]=double((long long)((z>>bit)&32767)*(v<0?-1:1));}
    if(x<size_t(NG)*11*NF){int g=x/(11*NF),a=(x/NF)%11,i=x%NF;long long v=V[((size_t(LEVEL+2)*627+g)*462+i)*11+a];if(llabs(v)>2000)atomicAdd(&st->overflow,1u);a1[x]=double(v);}
    if(x<size_t(O)*NG*F){long long v=tf[x];if(llabs(v)>1000000)atomicAdd(&st->overflow,1u);a2[x]=double(v);}
    if(x<size_t(F)*11*batch){int i=x/(11*batch),a=(x/batch)%11,j=x%batch;int v=wf[(i*11+a)*NS+first+j];if(llabs((long long)v)>8000000)atomicAdd(&st->overflow,1u);b2[x]=double(v);}
}
__global__ void left_groups(int groups,int bit,const int* rows,const int32_t* wg,double* left,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(groups)*NG*11*55)return;
    int group=x/(NG*11*55),g=(x/(11*55))%NG,a=(x/55)%11,b=x%55,k=rows[group*55+b];
    long long v=k<0?0:wg[(size_t(g)*NW+k)*11+a];auto z=v<0?-(unsigned long long)v:(unsigned long long)v;
    if(z>=(1ULL<<30))atomicAdd(&st->overflow,1u);
    left[x]=double((long long)((z>>bit)&32767)*(v<0?-1:1));
}
__global__ void common_den(const long long* vd,const long long* td,const long long* fgd,
                            const long long* wd,const long long* ggd,const long long* wg0d,
                            const long long* wg1d,const long long* wwd,long long* divisors,
                            const long long* previous_den,long long* rd,Stats* st){
    divisors[0]=mul(vd[LEVEL+2],*td,st);divisors[1]=mul(*fgd,wd[LEVEL],st);
    divisors[2]=mul(*ggd,*wg0d,st);divisors[3]=mul(*wg1d,*wwd,st);
    long long d=1;for(int j=0;j<4;++j)d=lcm64(d,divisors[j],st);for(int j=0;j<PREV;++j)d=lcm64(d,previous_den[j],st);*rd=d;
}
__global__ void residual(int first,int batch,const long long* p1,const double* p2,const long long* pg,
    const long long* gg,const int32_t* wg0,const long long* divisors,const long long* rd,
    const int* fm,const int* gm,const int* gi,const int* group_ids,const unsigned* dims,
    const int* offsets,const int* pair_code,const unsigned* counts,const int16_t* words,
    const int8_t* signs,const int* ci,const int* orbits,const int8_t* transport,
    const Step* rot,const int8_t* c,const int* shifts,const int* kappa,const int* fi,const long long* previous,const long long* previous_den,long long* result,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(O)*NG*batch*11)return;
    int slot=x/(NG*batch*11),g=(x/(batch*11))%NG,j=(x/11)%batch,a=x%11;
    int J=gm[(LEVEL+2)*627+g],U=fm[LEVEL*462+(first+j)/55],M=U^fm[(first+j)%55],K=J^M^(1<<a);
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
        long long z1=p1[((size_t(o)*NG+g)*11+a)*batch+j];double z2=p2[(size_t(o)*NG+g)*(batch*11)+a*batch+j];
        if(!isfinite(z2)||trunc(z2)!=z2||fabs(z2)>4e15){atomicAdd(&st->bad,1u);return;}
        total[0]=add(total[0],mul(sign1,(long long)z1,st),st);total[1]=add(total[1],mul(sign2,(long long)z2,st),st);
    }
    for(unsigned n=0;n<counts[pair];++n){
        int P=words[pair*quartic_products::CAP+n],sign=signs[pair*quartic_products::CAP+n];
        int L=gi[(LEVEL+1)*2048+(J^P)];
        if(L>=0)total[2]=add(total[2],mul(sign,mul(gg[g*GAUGE+L],wg0[(size_t(L)*NS+first+j)*11+a],st),st),st);
        int group=group_ids[J^(1<<a)^P];
        if(group>=0)total[3]=add(total[3],mul(sign,pg[((size_t(group)*NG+g)*11+a)*batch+j],st),st);
    }
    long long value=0;for(int t=0;t<4;++t)value=add(value,mul(-total[t],*rd/divisors[t],st),st);
    if(U&(1<<a)){int row=fi[(LEVEL-1)*2048+(U^(1<<a))];if(row<0){atomicAdd(&st->bad,1u);return;}int col=row*55+(first+j)%55;long long z=mul(previous[(size_t(slot)*NG+g)*PREV+col],*rd/previous_den[col],st);value=add(value,mul(-(a?1:-1)*sg(U,a),z,st),st);}result[x]=value;
}
__global__ void lift(int batch,const long long* r,const int* gm,const int* gi,const DStep* d,
                     long long* h,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(O)*NH*batch)return;
    int slot=x/(NH*batch),g=(x/batch)%NH,j=x%batch,N=gm[(LEVEL+3)*627+g];long long sum=0;
    for(int a=0;a<11;++a){auto step=d[((LEVEL+3)*2048+N)*11+a];if(!step.sign)continue;int row=gi[(LEVEL+2)*2048+step.mask];if(row<0){atomicAdd(&st->bad,1u);return;}sum=add(sum,mul(step.sign,r[((size_t(slot)*NG+row)*batch+j)*11+a],st),st);}
    h[x]=mul(__popc(unsigned(N))==1-LEVEL?LEVEL+7:LEVEL+10,sum,st);
}
__global__ void verify(int batch,const long long* r,const long long* h,const int* gm,
                       const int* gi,const DStep* d,Stats* st){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(O)*NG*batch*11)return;
    int slot=x/(NG*batch*11),g=(x/(batch*11))%NG,j=(x/11)%batch,a=x%11;
    int J=gm[(LEVEL+2)*627+g],N=J^(1<<a),col=gi[(LEVEL+3)*2048+N];long long value=0;
    if(col>=0){auto step=d[((LEVEL+3)*2048+N)*11+a];if(step.sign&&step.mask==J)value=mul(step.sign,h[(size_t(slot)*NH+col)*batch+j],st);}
    if(value!=mul(LIFT_DEN,r[x],st))atomicAdd(&st->bad,1u);count(&st->residual_checks);
}
__global__ void equal_denominators(const long long* ds,long long* den,Stats* st){if(threadIdx.x||blockIdx.x)return;long long d=1;for(int i=0;i<NS;++i)d=lcm64(d,ds[i],st);*den=d;}
__global__ void denominator70(const long long* rd,long long* hd,Stats* st){*hd=mul(LIFT_DEN,*rd,st);}
}
int main(int argc,char** argv){using namespace quartic_wg;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=5)throw std::runtime_error("usage: wg_quartic_tail ROOT OUTPUT COUNT PREVIOUS");
    std::string root=argv[1];int total=std::stoi(argv[3]);if(total<1||total>NS)throw std::runtime_error("range");
    auto path=[&](const char* s){return root+"/results/"+s+"/device_report.json.bin";};
    auto load=[&](auto* ptr,const std::string& file,const char* magic,size_t off,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::ifstream f(file,std::ios::binary);char head[8];f.read(head,8);if(!f||std::string(head,8)!=magic)throw std::runtime_error("header "+file);std::vector<T> data(n);f.seekg(off);f.read((char*)data.data(),n*sizeof(T));if(!f)throw std::runtime_error("read "+file);ck(cudaMemcpy(ptr,data.data(),n*sizeof(T),cudaMemcpyHostToDevice));};
    auto* st=alloc<Stats>(1);auto gate=[&](){ck(cudaGetLastError());Stats h{};ck(cudaMemcpy(&h,st,sizeof(h),cudaMemcpyDeviceToHost));if(h.bad||h.overflow){printf("bad=%u overflow=%u\n",h.bad,h.overflow);fflush(stdout);throw std::runtime_error("gate");}};
    auto* fm=alloc<int>(10*462);auto* gm=alloc<int>(8*627);auto* fi=alloc<int>(10*2048);auto* gi=alloc<int>(8*2048);auto* ci=alloc<int>(32768);
    auto* codes=alloc<int>(5984);auto* orbits=alloc<int>(5984);auto* transport=alloc<int8_t>(size_t(2)*2048*5984);auto* shifts=alloc<int>(2048);auto* kappa=alloc<int>(1);
    auto* rot=alloc<Step>(2048*32);auto* c=alloc<int8_t>(1024);auto* d=alloc<DStep>(8*2048*11);
    auto* V=alloc<long long>(size_t(8)*627*462*11);auto* vd=alloc<long long>(8);auto* wd=alloc<long long>(10);auto* wf=alloc<int32_t>(F*11*NS);
    load(fm,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",20288,10*462);load(gm,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",224,8*627);
    load(V,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",38768,size_t(8)*627*462*11);load(vd,path("fermion_fourform_susy_chain_v1"),"FGCHAIN1",88,8);
    load(wd,path("weyl_fermion_susy_chain_v1"),"WFCHAIN1",80,10);{size_t offset=160;for(int l=0;l<LEVEL;++l)offset+=size_t(FD[l])*FD[l]*55*11*4;load(wf,path("weyl_fermion_susy_chain_v1"),"WFCHAIN1",offset,size_t(F)*11*NS);}
    load(rot,path("fermion_finite_gauge_resolution_v1"),"FERMRES1",7008,2048*32);load(c,root+"/results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin","H1760MJ1",27656,1024);
    load(d,path("fourform_finite_seed_homotopy_v1"),"G4SEEDH1",32832,8*2048*11);
    size_t off=8+sizeof(cubic_wf::OrbitStats);auto of=path("higher_charge_orbits_v1");load(kappa,of,"CHGORBT1",off,1);off+=4;load(shifts,of,"CHGORBT1",off,2048);off+=2048*4+32*4+1024*4+32*4;
    load(codes,of,"CHGORBT1",off,5984);load(orbits,of,"CHGORBT1",off+3*5984*4,5984);load(transport,of,"CHGORBT1",off+4*5984*4+187*4,size_t(2)*2048*5984);
    quartic_wg::lookup<<<(5984+127)/128,128>>>(fm,gm,codes,fi,gi,ci);
    auto* dims=alloc<unsigned>(2048);auto* offsets=alloc<int>(2048);auto* pair_codes=alloc<int>(quartic_products::PAIRS);auto* counts=alloc<unsigned>(quartic_products::PAIRS);auto* words=alloc<int16_t>(quartic_products::PAIRS*quartic_products::CAP);auto* signs=alloc<int8_t>(quartic_products::PAIRS*quartic_products::CAP);
    auto qp=root+"/results/quartic_charge_products_probe_v1/report.json.bin";off=8+sizeof(quartic_products::Stats);load(dims,qp,"Q4PROD01",off,2048);off+=2048*4;load(offsets,qp,"Q4PROD01",off,2048);off+=2048*4+quartic_products::PAIRS*4;load(pair_codes,qp,"Q4PROD01",off,quartic_products::PAIRS);off+=quartic_products::PAIRS*8;load(counts,qp,"Q4PROD01",off,quartic_products::PAIRS);off+=quartic_products::PAIRS*4;load(words,qp,"Q4PROD01",off,quartic_products::PAIRS*quartic_products::CAP);off+=quartic_products::PAIRS*quartic_products::CAP*2;load(signs,qp,"Q4PROD01",off,quartic_products::PAIRS*quartic_products::CAP);
    auto* td=alloc<long long>(1);auto* fgd=alloc<long long>(1);auto* tf=alloc<long long>(size_t(O)*NG*F);const char* names[5]={"unused","weyl_fermion_cubic_level1_probe_v1/full_report.json.bin","weyl_fermion_cubic_tail_probe_v1/level2_full.json.bin","weyl_fermion_cubic_tail_probe_v1/level3_full.json.bin","weyl_fermion_cubic_tail_probe_v1/level4_full.json.bin"};auto twfile=root+"/results/"+names[LEVEL];
    int incoming=NS;auto* tw=alloc<long long>(size_t(O)*NF*NS);auto* twds=alloc<long long>(NS);
    {std::ifstream f(twfile,std::ios::binary);char head[8];int header[4];f.read(head,8);f.read((char*)header,16);bool mixed=std::string(head,8)=="WFCUBG02";if(!f||(!mixed&&std::string(head,8)!="WFCUBG01")||header[0]!=LEVEL||header[1]!=O||header[2]!=0||header[3]!=NS)throw std::runtime_error("TW layout");
    for(int first=0;first<NS;){int rec[3]={0,0,4};long long den;f.read((char*)rec,mixed?12:8);f.read((char*)&den,8);if(!f||rec[0]!=first||rec[1]<1||first+rec[1]>NS||den<=0||(rec[2]!=4&&rec[2]!=8))throw std::runtime_error("TW chunk");size_t n=size_t(O)*NF*rec[1];auto* dd=alloc<long long>(1);ck(cudaMemcpy(dd,&den,8,cudaMemcpyHostToDevice));if(rec[2]==8){std::vector<long long> host(n);f.read((char*)host.data(),n*8);if(!f)throw std::runtime_error("TW truncated");auto* block=alloc<long long>(n);ck(cudaMemcpy(block,host.data(),n*8,cudaMemcpyHostToDevice));previous_chunk<<<(n+127)/128,128>>>(first,rec[1],NF,NS,O,block,dd,tw,twds,st);ck(cudaFree(block));}else{std::vector<int32_t> host(n);f.read((char*)host.data(),n*4);if(!f)throw std::runtime_error("TW truncated");auto* block=alloc<int32_t>(n);ck(cudaMemcpy(block,host.data(),n*4,cudaMemcpyHostToDevice));previous_chunk<<<(n+127)/128,128>>>(first,rec[1],NF,NS,O,block,dd,tw,twds,st);ck(cudaFree(block));}ck(cudaFree(dd));first+=rec[1];}}
    equal_denominators<<<1,1>>>(twds,td,st);gate();
    auto* previous=alloc<long long>(size_t(O)*NG*PREV);auto* previous_den=alloc<long long>(PREV);
    {std::ifstream f(argv[4],std::ios::binary);char head[8];f.read(head,8);int l=0,n=0;if(std::string(head,8)=="WGA4BST1")f.read((char*)&n,4);else if(std::string(head,8)=="WGA4GEN1"){f.read((char*)&l,4);f.read((char*)&n,4);}else throw std::runtime_error("previous header");if(l!=LEVEL-1||n!=PREV)throw std::runtime_error("previous layout");for(int first=0;first<PREV;){int rec[2];long long den;f.read((char*)rec,8);f.read((char*)&den,8);if(!f||rec[0]!=first||rec[1]<1||first+rec[1]>PREV||den<=0)throw std::runtime_error("previous chunk");size_t count=size_t(O)*NG*rec[1];std::vector<long long> host(count);f.read((char*)host.data(),count*8);if(!f)throw std::runtime_error("previous truncated");auto* block=alloc<long long>(count);auto* dd=alloc<long long>(1);ck(cudaMemcpy(block,host.data(),count*8,cudaMemcpyHostToDevice));ck(cudaMemcpy(dd,&den,8,cudaMemcpyHostToDevice));previous_chunk<<<(count+127)/128,128>>>(first,rec[1],NG,PREV,O,block,dd,previous,previous_den,st);ck(cudaFree(block));ck(cudaFree(dd));first+=rec[1];}}
    off=12;for(int l=0;l<LEVEL;++l)off+=20+size_t(O)*GD[l+2]*FD[l]*8;load(fgd,path("fermion_fourform_cubic_homotopy_v1"),"FGA3HOM1",off+12,1);load(tf,path("fermion_fourform_cubic_homotopy_v1"),"FGA3HOM1",off+20,size_t(O)*NG*F);
    auto* gg=alloc<long long>(NG*GAUGE);auto* ggd=alloc<long long>(1);load(ggd,path("fourform_quadratic_closure_homotopy_v1"),"GGA2HOM1",160+(LEVEL+1)*8,1);
    off=216;for(int l=0;l<=LEVEL+1;++l){off+=size_t(GD[l])*11*GD[l]*8;if(l<LEVEL+1)off+=size_t(GD[l+1])*GD[l]*8;}load(gg,path("fourform_quadratic_closure_homotopy_v1"),"GGA2HOM1",off,NG*GAUGE);
    auto* wg0=alloc<int32_t>(size_t(GAUGE)*NS*11);auto* wg1=alloc<int32_t>(size_t(NG)*NW*11);auto* wg0d=alloc<long long>(1);auto* wg1d=alloc<long long>(1);
    off=8;for(int l=0;l<LEVEL;++l)off+=20+size_t(GD[l+1])*FD[l]*55*11*4;load(wg0d,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",off+12,1);load(wg0,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",off+20,size_t(GAUGE)*NS*11);off+=20+size_t(GAUGE)*NS*11*4;load(wg1d,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",off+12,1);load(wg1,path("weyl_fourform_quadratic_homotopy_v1"),"WGA2HOM1",off+20,size_t(NG)*NW*11);
    auto* wwd=alloc<long long>(1);auto* ww=alloc<int32_t>(size_t(NW)*NS);int nnz;size_t cooff;{std::ifstream f(path("weyl_quadratic_closure_homotopy_v1"),std::ios::binary);f.seekg(8);for(int l=0;l<=LEVEL;++l){int rec[4];long long den;f.read((char*)rec,16);f.read((char*)&den,8);if(!f||rec[0]!=l||rec[3]<0)throw std::runtime_error("WW record");if(l==LEVEL){if(rec[1]!=NW||rec[2]!=NS||den<=0)throw std::runtime_error("WW dimensions");nnz=rec[3];cooff=f.tellg();ck(cudaMemcpy(wwd,&den,8,cudaMemcpyHostToDevice));}else f.seekg(size_t(rec[3])*8,std::ios::cur);}}
    auto* coo=alloc<COO>(nnz);load(coo,path("weyl_quadratic_closure_homotopy_v1"),"WWA2HOM1",cooff,nnz);dense_ww<<<(nnz+127)/128,128>>>(coo,nnz,ww);ck(cudaFree(coo));
    auto* rows=alloc<int>(1024*55);auto* group_ids=alloc<int>(2048);auto* gn=alloc<int>(1);group_basis<<<1,1>>>(LEVEL,NW,fm,fi,group_ids,rows,gn,st);gate();int groups;ck(cudaMemcpy(&groups,gn,4,cudaMemcpyDeviceToHost));
    cublasHandle_t handle;auto cb=[](cublasStatus_t s){if(s!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS");};cb(cublasCreate(&handle));double one=1,zero=0;
    std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("WGA4GEN1",8);int exported_level=LEVEL;bin.write((char*)&exported_level,4);bin.write((char*)&total,4);
    for(int first=0;first<total;first+=32){int batch=std::min(32,total-first);
    auto* a1=alloc<double>(size_t(NG)*11*NF);auto* b1=alloc<double>(size_t(O)*NF*batch);auto* a2=alloc<double>(size_t(O)*NG*F);auto* b2=alloc<double>(F*11*batch);size_t pc=size_t(O)*NG*batch*11;auto* p1=alloc<long long>(pc);auto* p1part=alloc<double>(pc);auto* p2=alloc<double>(pc);
    for(int bit=0;bit<60;bit+=15){quartic_wg::matrices<<<(std::max(size_t(O)*NG*F,size_t(O)*NF*batch)+127)/128,128>>>(first,batch,incoming,tw,tf,V,wf,twds,td,bit,a1,b1,a2,b2,st);gate();cb(cublasDgemmStridedBatched(handle,CUBLAS_OP_N,CUBLAS_OP_N,batch,NG*11,NF,&one,b1,batch,NF*batch,a1,NF,0,&zero,p1part,batch,NG*11*batch,O));group_accumulate<<<(pc+127)/128,128>>>(pc,bit,p1part,p1,st);}gate();
    cb(cublasDgemmStridedBatched(handle,CUBLAS_OP_N,CUBLAS_OP_N,batch*11,NG,F,&one,b2,batch*11,0,a2,F,NG*F,&zero,p2,batch*11,NG*batch*11,O));
    auto* gl=alloc<double>(size_t(groups)*NG*11*55);auto* gr=alloc<double>(size_t(groups)*55*batch);size_t gc=size_t(groups)*NG*11*batch;auto* part=alloc<double>(gc);auto* pg=alloc<long long>(gc);
    for(int left=0;left<30;left+=15){left_groups<<<(size_t(groups)*NG*11*55+127)/128,128>>>(groups,left,rows,wg1,gl,st);for(int right=0;right<30;right+=15){group_right<<<(size_t(groups)*55*batch+127)/128,128>>>(first,batch,groups,right,NS,rows,ww,gr,st);gate();cb(cublasDgemmStridedBatched(handle,CUBLAS_OP_N,CUBLAS_OP_N,batch,NG*11,55,&one,gr,batch,55*batch,gl,55,NG*11*55,&zero,part,batch,NG*11*batch,groups));group_accumulate<<<(gc+127)/128,128>>>(gc,left+right,part,pg,st);}}gate();
    auto* divisors=alloc<long long>(4);auto* rd=alloc<long long>(1);auto* hd=alloc<long long>(1);auto* r=alloc<long long>(pc);size_t hc=size_t(O)*NH*batch;auto* h=alloc<long long>(hc);auto* gcd=alloc<unsigned long long>(1);
    common_den<<<1,1>>>(vd,td,fgd,wd,ggd,wg0d,wg1d,wwd,divisors,previous_den,rd,st);gate();
    residual<<<(pc+127)/128,128>>>(first,batch,p1,p2,pg,gg,wg0,divisors,rd,fm,gm,gi,group_ids,dims,offsets,pair_codes,counts,words,signs,ci,orbits,transport,rot,c,shifts,kappa,fi,previous,previous_den,r,st);gate();
    norm_init<<<1,1>>>(rd,gcd);norm_gcd<<<(pc+127)/128,128>>>(r,pc,gcd);normalize<<<(pc+127)/128,128>>>(r,pc,rd,gcd,st);quartic_wg::lift<<<(hc+127)/128,128>>>(batch,r,gm,gi,d,h,st);quartic_wg::verify<<<(pc+127)/128,128>>>(batch,r,h,gm,gi,d,st);gate();
    denominator70<<<1,1>>>(rd,hd,st);norm_init<<<1,1>>>(hd,gcd);norm_gcd<<<(hc+127)/128,128>>>(h,hc,gcd);normalize<<<(hc+127)/128,128>>>(h,hc,hd,gcd,st);export_stats<<<(hc+127)/128,128>>>(h,hc,st);gate();
    long long den;ck(cudaMemcpy(&den,hd,8,cudaMemcpyDeviceToHost));int rec[2]={first,batch};bin.write((char*)rec,8);bin.write((char*)&den,8);std::vector<long long> host(hc);ck(cudaMemcpy(host.data(),h,hc*8,cudaMemcpyDeviceToHost));bin.write((char*)host.data(),hc*8);if(!bin)throw std::runtime_error("write");printf("first=%d columns=%d den=%lld checks=%zu\n",first,batch,den,pc);fflush(stdout);
    for(auto* ptr:{a1,b1,a2,b2,p1part,p2,gl,gr,part})ck(cudaFree(ptr));for(auto* ptr:{p1,pg,divisors,rd,hd,r,h})ck(cudaFree(ptr));ck(cudaFree(gcd));
    }
    Stats stats{};ck(cudaMemcpy(&stats,st,sizeof(stats),cudaMemcpyDeviceToHost));bool passed=!stats.bad&&!stats.overflow&&stats.residual_checks==size_t(O)*NG*total*11&&stats.coefficients==size_t(O)*NH*total;
    printf("passed=%d checks=%llu nonzero=%llu coefficients=%llu max=%llu\n",passed,stats.residual_checks,stats.nonzero,stats.coefficients,stats.maximum);bin.write((char*)&stats,sizeof(stats));bin.close();
    std::ofstream out(argv[2]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"source_columns\":"<<total<<",\"residual_checks\":"<<stats.residual_checks<<",\"max_abs\":"<<stats.maximum<<",\"prototype_only\":true}\n";out.close();if(!out||!bin)throw std::runtime_error("write");cb(cublasDestroy(handle));ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
