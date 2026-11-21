// Complete constant fermion-to-Weyl supercharge block on the finite resolutions.
#include "weyl_biform_operator_library.cuh"
namespace fw_chain {
using sections::Step;
using biform::Tensor;
struct Stats {unsigned bad,bilinear_columns,trace_columns,cube_columns,normalization_entries,trace_controls,vector_controls;};
__global__ void masks(int* pairs,int* triples,int* index) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<2048)index[x]=-1;
    if(x<55){int a,b;sections::pair(x,a,b);pairs[x]=(1<<a)|(1<<b);}
    if(x<165){int a[3];theta29::tuple(x,11,3,a);triples[x]=(1<<a[0])|(1<<a[1])|(1<<a[2]);}
}
__global__ void index_pairs(const int* pairs,int* index){int x=threadIdx.x;if(x<55)index[pairs[x]]=x;}
__device__ Step lower_word(const Step* g,int mask,int alpha) {
    Step v{alpha,1};for(int a=10;a>=0;--a)if(mask&(1<<a)){auto w=g[a*32+v.to];v={w.to,v.sign*w.sign*biform::eta(a)};}return v;
}
__global__ void bilinears(const Step* g,const int8_t* c,const int* pairs,Step* out,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*32)return;
    auto v=lower_word(g,pairs[x/32],x%32);int count=0;Step result{0,0};
    for(int alpha=0;alpha<32;++alpha)if(c[alpha*32+v.to]){result={alpha,c[alpha*32+v.to]*v.sign};++count;}
    if(count!=1)atomicAdd(&stats->bad,1u);out[x]=result;atomicAdd(&stats->bilinear_columns,1u);
}
__global__ void gamma_trace_join(const Step* g,const Step* b,const int* pairs,Tensor<256>* scratch,biform::Stats* sparse,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*32*32)return;
    int vector=x/(32*32),alpha=(x/32)%32,beta=x%32;biform::WorkStats work{};
    auto* t=scratch+5*x;t[0].count=0;
    for(int a=0;a<11;++a)if(a!=vector) {
        auto v=g[a*32+beta];int coefficient=v.sign*biform::eta(a)*biform::sign(1<<vector,a);
        for(int pair=0;pair<55;++pair){auto w=b[pair*32+v.to];if(w.to==alpha)biform::add(t[0],(((1<<a)|(1<<vector))<<11)|pairs[pair],coefficient*w.sign,0,&work);}
    }
    biform::young(t[0],t[1],t[2],t[3],2,&work);biform::weyl(t[1],t[4],t[2],t[3],&work);
    if(t[4].count)atomicAdd(&stats->bad,1u);
    biform::act(t[1],t[2],biform::L,&work);biform::act(t[2],t[3],biform::G,&work);
    atomicAdd(&stats->trace_controls,unsigned(t[3].count));biform::merge_work(work,sparse);atomicAdd(&stats->trace_columns,1u);
}
__global__ void gamma_cube_join(const Step* g,const Step* b,const int* pairs,const int* triples,Tensor<512>* scratch,biform::Stats* sparse,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*32)return;
    int alpha=x/32,beta=x%32;biform::WorkStats work{};auto* t=scratch+5*x;t[0].count=0;
    for(int i=0;i<165;++i){auto v=lower_word(g,triples[i],beta);
        for(int pair=0;pair<55;++pair){auto w=b[pair*32+v.to];if(w.to==alpha)biform::add(t[0],(triples[i]<<11)|pairs[pair],6*v.sign*w.sign,0,&work);}}
    biform::young(t[0],t[1],t[2],t[3],3,&work);biform::remove_vector(t[1],t[4],t[2],t[3],&work);
    if(t[4].count)atomicAdd(&stats->bad,1u);
    atomicAdd(&stats->vector_controls,unsigned(t[1].count));biform::merge_work(work,sparse);atomicAdd(&stats->cube_columns,1u);
}
__global__ void young_columns(const int* pairs,const int* index,Tensor<256>* scratch,int16_t* out,biform::Stats* sparse) {
    int col=blockIdx.x*blockDim.x+threadIdx.x;if(col>=3025)return;
    biform::WorkStats work{};auto* t=scratch+5*col;t[0].count=0;biform::add(t[0],(pairs[col/55]<<11)|pairs[col%55],1,0,&work);
    biform::young(t[0],t[1],t[2],t[3],2,&work);
    for(int j=0;j<t[1].count;++j){auto v=t[1].entry[j];int row=index[v.key>>11]*55+index[v.key&2047];
        if(row<0||row>=3025||v.im||llabs(v.re)>32767){++work.bad;continue;}out[row*3025+col]=v.re;}
    biform::merge_work(work,sparse);
}
__device__ int delta2(int a,int b,int c,int d){return int(a==c&&b==d)-int(a==d&&b==c);}
__device__ int sym(int a,int b,int c,int d,int i,int j,int k,int l){return delta2(a,b,i,j)*delta2(c,d,k,l)+delta2(c,d,i,j)*delta2(a,b,k,l);}
__global__ void normalization(const int16_t* young,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025*3025)return;
    int row=x/3025,col=x%3025,a,b,c,d,i,j,k,l;sections::pair(row/55,a,b);sections::pair(row%55,c,d);
    sections::pair(col/55,i,j);sections::pair(col%55,k,l);
    int omega=2*sym(a,b,c,d,i,j,k,l)+sym(a,c,b,d,i,j,k,l)-sym(a,d,b,c,i,j,k,l);
    if(young[x]!=2*omega)atomicAdd(&stats->bad,1u);
    unsigned active=__activemask();if(!(threadIdx.x&31))atomicAdd(&stats->normalization_entries,unsigned(__popc(active)));
}
}
int main(int argc,char** argv) {
    using namespace fw_chain;
    try {
        ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=3)throw std::runtime_error("usage: fw_chain BASIS OUTPUT");
        std::ifstream in(argv[1],std::ios::binary);char magic[8];in.read(magic,8);if(!in||std::string(magic,8)!="H1760MJ1")throw std::runtime_error("header");
        in.seekg(16392);std::vector<int8_t> rh(12288);in.read((char*)rh.data(),rh.size());if(!in)throw std::runtime_error("read");
        auto* raw=alloc<int8_t>(rh.size());auto* g=alloc<Step>(352);auto* b=alloc<Step>(55*32);
        auto* basis=alloc<full_susy::Stats>(1);auto* sparse=alloc<biform::Stats>(1);auto* stats=alloc<Stats>(1);
        auto* pairs=alloc<int>(55);auto* triples=alloc<int>(165);auto* index=alloc<int>(2048);
        auto* small=alloc<Tensor<256>>(5*11*32*32);auto* large=alloc<Tensor<512>>(5*32*32);auto* young=alloc<int16_t>(3025*3025);
        ck(cudaMemcpy(raw,rh.data(),rh.size(),cudaMemcpyHostToDevice));
        auto no_shared=[](auto k){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,k));if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
        no_shared(full_susy::steps);no_shared(masks);no_shared(index_pairs);no_shared(bilinears);no_shared(gamma_trace_join);no_shared(gamma_cube_join);no_shared(young_columns);no_shared(normalization);
        full_susy::steps<<<4,256>>>(raw,raw+11264,g,basis);masks<<<16,128>>>(pairs,triples,index);index_pairs<<<1,64>>>(pairs,index);
        bilinears<<<(55*32+127)/128,128>>>(g,raw+11264,pairs,b,stats);
        gamma_trace_join<<<(11*32*32+31)/32,32>>>(g,b,pairs,small,sparse,stats);
        gamma_cube_join<<<32,32>>>(g,b,pairs,triples,large,sparse,stats);
        young_columns<<<(3025+31)/32,32>>>(pairs,index,small,young,sparse);
        normalization<<<(3025*3025+127)/128,128>>>(young,stats);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats value{};biform::Stats sp{};full_susy::Stats bs{};
        ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&sp,sparse,sizeof(sp),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&bs,basis,sizeof(bs),cudaMemcpyDeviceToHost));
        bool pass=!value.bad&&!sp.bad&&!bs.bad&&value.bilinear_columns==55*32&&value.trace_columns==11*32*32&&value.cube_columns==32*32&&value.normalization_entries==3025*3025&&value.trace_controls&&value.vector_controls;
        printf("passed=%d bad=%u sparse=%u basis=%u trace=%u cube=%u normalization=%u controls=%u,%u max_sparse=%u max_coefficient=%llu\n",pass,value.bad,sp.bad,bs.bad,value.trace_columns,value.cube_columns,value.normalization_entries,value.trace_controls,value.vector_controls,sp.max_sparse,sp.max_coefficient);
        std::ofstream out(argv[2]);out<<"{\"schema\":\"fermion-weyl-susy-chain-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<value.bad
            <<",\"gamma_trace_columns\":"<<value.trace_columns<<",\"gamma_cube_columns\":"<<value.cube_columns<<",\"normalization_entries\":"<<value.normalization_entries
            <<",\"trace_controls\":"<<value.trace_controls<<",\"vector_controls\":"<<value.vector_controls<<",\"max_sparse\":"<<sp.max_sparse<<",\"max_coefficient\":"<<sp.max_coefficient<<",\"shared_memory_kernels\":0}\n";out.close();
        std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("FWCHAIN1",8);bin.write((char*)&value,sizeof(value));bin.write((char*)&sp,sizeof(sp));bin.write((char*)&bs,sizeof(bs));
        std::vector<Step> bh(55*32);ck(cudaMemcpy(bh.data(),b,bh.size()*sizeof(Step),cudaMemcpyDeviceToHost));bin.write((char*)bh.data(),bh.size()*sizeof(Step));
        std::vector<int16_t> yh(3025*3025);ck(cudaMemcpy(yh.data(),young,yh.size()*2,cudaMemcpyDeviceToHost));bin.write((char*)yh.data(),yh.size()*2);bin.close();
        if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;
    }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}
}
