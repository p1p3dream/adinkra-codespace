// Independent double-form join and irreducible-channel witnesses.
#include "weyl_biform_operator_library.cuh"
namespace weyl_resolution {
using namespace biform;
constexpr int AMBIENT=3025;
__global__ void pairs(int* masks,int* index) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<2048)index[x]=-1;
    if(x<55){int a,b;sections::pair(x,a,b);masks[x]=(1<<a)|(1<<b);}
}
__global__ void pair_indices(const int* masks,int* index){int i=threadIdx.x;if(i<55)index[masks[i]]=i;}
__global__ void projector_columns(const int* masks,const int* index,Tensor<256>* scratch,int16_t* out,Stats* stats) {
    int col=blockIdx.x*blockDim.x+threadIdx.x;if(col>=AMBIENT)return;
    WorkStats work{};auto* t=scratch+5*col;t[0].count=0;
    add(t[0],(masks[col/55]<<11)|masks[col%55],1,0,&work);
    young(t[0],t[1],t[2],t[3],2,&work);weyl(t[1],t[4],t[2],t[3],&work);
    for(int j=0;j<t[4].count;++j) {
        auto v=t[4].entry[j];int a=index[v.key>>11],b=index[v.key&2047];
        if(a<0||b<0||v.im||llabs(v.re)>32767){atomicAdd(&stats->bad,1u);continue;}
        out[(a*55+b)*AMBIENT+col]=int16_t(v.re);
    }
    act(t[1],t[2],L,&work);act(t[2],t[3],G,&work);
    atomicAdd(&stats->trace_controls,unsigned(t[3].count));
    merge_work(work,stats);atomicAdd(&stats->projector_columns,1u);
}
__global__ void projector_compare(const int16_t* actual,const int16_t* physical,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=AMBIENT*AMBIENT)return;
    if(actual[x]!=4*physical[x])atomicAdd(&stats->bad,1u);
    unsigned active=__activemask();if(!(threadIdx.x&31))atomicAdd(&stats->projector_entries,unsigned(__popc(active)));
}
__global__ void witnesses(Tensor<2048>* scratch,Stats* stats,unsigned* sizes) {
    int c=threadIdx.x;if(c>=5)return;
    WorkStats work{};auto* t=scratch+6*c;auto* cur=&t[0];auto* next=&t[1];cur->count=0;add(*cur,0,1,0,&work);
    int first[5]={3,2,4,3,2},second[5]={2,1,2,1,0},metric[5]={0,1,0,1,2},axis[5]={3,3,4,4,3};
    for(int j=1;j<=first[c];++j){null_wedge(*cur,*next,t[2],t[3],0,j,&work);auto* swap=cur;cur=next;next=swap;}
    for(int j=1;j<=second[c];++j){null_wedge(*cur,*next,t[2],t[3],1,j,&work);auto* swap=cur;cur=next;next=swap;}
    act(*cur,t[2],E,&work);if(t[2].count)atomicAdd(&stats->bad,1u);
    act(*cur,t[2],L,&work);if(t[2].count)atomicAdd(&stats->bad,1u);
    for(int j=0;j<metric[c];++j){act(*cur,*next,G,&work);auto* swap=cur;cur=next;next=swap;}
    act(*cur,t[2],E,&work);if(t[2].count)atomicAdd(&stats->bad,1u);
    act(*cur,t[2],DX,&work,2*axis[c]-1);assign(*next,t[2],1,&work);
    act(*cur,t[2],DX,&work,2*axis[c]);axpy(*next,t[2],0,(c==0||c==2)?-1:1,&work);
    int r=c<2?2:3;young(*next,t[4],t[2],t[3],r,&work);
    if(c<2)weyl(t[4],t[5],t[2],t[3],&work);else remove_vector(t[4],t[5],t[2],t[3],&work);
    sizes[c]=t[5].count;if(!sizes[c])atomicAdd(&stats->bad,1u);
    merge_work(work,stats);atomicAdd(&stats->witnesses,1u);
}
__global__ void vector_kernel(Tensor<256>* scratch,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=121)return;
    WorkStats work{};auto* t=scratch+5*x;t[0].count=0;add(t[0],(1<<(x/11))<<11,1,0,&work);
    act(t[0],t[1],G,&work);act(t[1],t[0],G,&work);
    act(t[0],t[2],E,&work);if(t[2].count)atomicAdd(&stats->bad,1u);
    act(t[0],t[2],L,&work);act(t[2],t[3],L,&work);
    if(t[3].count!=1||t[3].entry[0].key!=((1<<(x/11))<<11)||t[3].entry[0].re!=180||t[3].entry[0].im)atomicAdd(&stats->bad,1u);
    remove_vector(t[0],t[4],t[2],t[3],&work);if(t[4].count)atomicAdd(&stats->bad,1u);
    act(t[0],t[1],DX,&work,x%11);
    young(t[1],t[0],t[2],t[3],2,&work);weyl(t[0],t[4],t[2],t[3],&work);
    if(t[4].count)atomicAdd(&stats->bad,1u);merge_work(work,stats);atomicAdd(&stats->kernel_columns,1u);
}
__global__ void tail_witnesses(Tensor<256>* scratch,Stats* stats) {
    int x=threadIdx.x;if(x>=7)return;int r=x+5;
    WorkStats work{};auto* t=scratch+5*x;t[0].count=0;add(t[0],(((1<<r)-1)<<11)|3,1,0,&work);
    act(t[0],t[2],E,&work);if(t[2].count)atomicAdd(&stats->bad,1u);
    act(t[0],t[1],DX,&work,r-1);young(t[1],t[0],t[2],t[3],r-1,&work);
    if(t[0].count!=1||t[0].entry[0].key!=((((1<<(r-1))-1)<<11)|3)||
       llabs(t[0].entry[0].re)!=2*r*(r-1)||t[0].entry[0].im)atomicAdd(&stats->bad,1u);
    merge_work(work,stats);atomicAdd(&stats->tail_witnesses,1u);
}
__global__ void dimensions(unsigned long long* out,Stats* stats,sections::Stats* arithmetic) {
    if(threadIdx.x||blockIdx.x)return;
    const int betti[10]={1144,5434,13068,20328,21780,16335,8470,2904,594,55};
    for(int r=2;r<=11;++r) {
        int d=theta29::choose(11,r)*55-theta29::choose(11,r+1)*11;
        if(r==2)d-=66;if(r==3)d-=11;out[r-2]=d;
        if(d!=betti[r-2])++stats->bad;++stats->dimension_rows;
    }
    const int weights[6][5]={{4,4,2,0,0},{4,2,0,0,0},{2,0,0,0,0},{4,4,2,2,0},{4,2,2,0,0},{2,2,0,0,0}};
    const int expected[6]={5005,429,11,11583,1430,55};
    for(int j=0;j<6;++j){out[10+j]=sections::dimension(weights[j],5,arithmetic);if(out[10+j]!=expected[j])++stats->bad;++stats->dimension_rows;}
}
}
int main(int argc,char** argv) {
    using namespace weyl_resolution;
    try {
        ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
        if(argc!=3)throw std::runtime_error("usage: finite_weyl GRAVW OUTPUT");
        std::ifstream input(argv[1],std::ios::binary);char magic[8];input.read(magic,8);
        if(!input||std::string(magic,8)!="GRAVW114")throw std::runtime_error("header");
        std::vector<int16_t> host(AMBIENT*AMBIENT);input.read((char*)host.data(),host.size()*2);if(!input)throw std::runtime_error("read");
        auto* physical=alloc<int16_t>(host.size());auto* actual=alloc<int16_t>(host.size());
        auto* masks=alloc<int>(55);auto* index=alloc<int>(2048);auto* stats=alloc<Stats>(1);
        auto* scratch=alloc<Tensor<256>>(5*AMBIENT);auto* large=alloc<Tensor<2048>>(6*5);
        auto* sizes=alloc<unsigned>(5);auto* dims=alloc<unsigned long long>(16);auto* arithmetic=alloc<sections::Stats>(1);
        ck(cudaMemcpy(physical,host.data(),host.size()*2,cudaMemcpyHostToDevice));
        auto no_shared=[](auto k){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,k));if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
        no_shared(pairs);no_shared(pair_indices);no_shared(projector_columns);no_shared(projector_compare);no_shared(witnesses);no_shared(vector_kernel);no_shared(tail_witnesses);no_shared(dimensions);
        pairs<<<16,128>>>(masks,index);pair_indices<<<1,64>>>(masks,index);
        projector_columns<<<(AMBIENT+31)/32,32>>>(masks,index,scratch,actual,stats);
        projector_compare<<<(AMBIENT*AMBIENT+127)/128,128>>>(actual,physical,stats);
        witnesses<<<1,5>>>(large,stats,sizes);vector_kernel<<<4,32>>>(scratch,stats);tail_witnesses<<<1,7>>>(scratch,stats);dimensions<<<1,1>>>(dims,stats,arithmetic);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());
        Stats value{};sections::Stats ar{};unsigned counts[5]{};unsigned long long dh[16]{};
        ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&ar,arithmetic,sizeof(ar),cudaMemcpyDeviceToHost));
        ck(cudaMemcpy(counts,sizes,sizeof(counts),cudaMemcpyDeviceToHost));ck(cudaMemcpy(dh,dims,sizeof(dh),cudaMemcpyDeviceToHost));
        bool pass=!value.bad&&!ar.bad&&value.projector_columns==AMBIENT&&value.projector_entries==AMBIENT*AMBIENT&&value.witnesses==5&&value.kernel_columns==121&&value.dimension_rows==16&&value.tail_witnesses==7&&value.trace_controls;
        printf("passed=%d bad=%u arithmetic=%u max_sparse=%u max_coefficient=%llu projector=%u witnesses=%u kernel=%u\n",pass,value.bad,ar.bad,value.max_sparse,value.max_coefficient,value.projector_entries,value.witnesses,value.kernel_columns);
        printf("tail=%u trace_controls=%u\n",value.tail_witnesses,value.trace_controls);
        printf("witness_sizes=%u,%u,%u,%u,%u\n",counts[0],counts[1],counts[2],counts[3],counts[4]);
        std::ofstream out(argv[2]);out<<"{\"schema\":\"weyl-finite-gauge-resolution-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<value.bad
            <<",\"max_sparse\":"<<value.max_sparse<<",\"max_coefficient\":"<<value.max_coefficient<<",\"projector_entries\":"<<value.projector_entries
            <<",\"witnesses\":"<<value.witnesses<<",\"kernel_columns\":"<<value.kernel_columns<<",\"dimension_rows\":"<<value.dimension_rows<<",\"tail_witnesses\":"<<value.tail_witnesses<<",\"trace_controls\":"<<value.trace_controls<<",\"shared_memory_kernels\":0,\"witness_sizes\":[";
        for(int j=0;j<5;++j)out<<(j?",":"")<<counts[j];out<<"],\"dimensions\":[";for(int j=0;j<16;++j)out<<(j?",":"")<<dh[j];out<<"]}\n";out.close();
        std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("WEYLRES1",8);bin.write((char*)&value,sizeof(value));bin.write((char*)&ar,sizeof(ar));bin.write((char*)counts,sizeof(counts));bin.write((char*)dh,sizeof(dh));
        ck(cudaMemcpy(host.data(),actual,host.size()*2,cudaMemcpyDeviceToHost));bin.write((char*)host.data(),host.size()*2);
        std::vector<Tensor<2048>> witness_data(6*5);ck(cudaMemcpy(witness_data.data(),large,witness_data.size()*sizeof(Tensor<2048>),cudaMemcpyDeviceToHost));
        for(int j=0;j<5;++j)for(int slot=0;slot<6;++slot) {
            auto& t=witness_data[6*j+slot];bin.write((char*)&t.count,sizeof(t.count));bin.write((char*)t.entry,t.count*sizeof(Entry));
        }
        bin.close();
        if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;
    }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}
}
