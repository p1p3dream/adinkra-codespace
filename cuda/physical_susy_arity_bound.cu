// Finite homogeneous block inventory for a curved supersymmetry lift.
#include "physical_section_generator_types.cuh"
namespace susy_arity {
constexpr int ROWS=2*8*3*3*10;
struct Input {unsigned bad,rows,walls;int depth[3],regularity[3],pd[3];int64_t betti[3][12],tail[3],rank[3];};
static_assert(sizeof(Input)==384);
struct Row {int kind,arity,source,target,stage,target_stage,twice_degree,allowed;uint64_t dense_coefficients;};
struct Stats {unsigned bad,rows,allowed[2][8],max_arity,max_degree,boundary_controls;uint64_t dense_coefficients[2][8];};
__global__ void inventory(const Input* in,Row* out,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=ROWS)return;
    int z=x;Row row{};row.stage=z%10;z/=10;row.target=z%3;z/=3;row.source=z%3;z/=3;row.arity=z%8+1;row.kind=z/8;
    int cs=2*in->regularity[row.source]-row.source,ct=2*in->regularity[row.target]-row.target;
    row.target_stage=row.stage+row.arity-(row.kind?2:1);
    row.twice_degree=(row.kind?4:2)-row.arity+cs-ct;
    bool exists=row.stage<=in->pd[row.source]&&row.target_stage>=0&&row.target_stage<=in->pd[row.target];
    row.allowed=exists&&row.twice_degree>=0&&row.twice_degree%2==0;
    if(!row.kind) {
        bool block=false;
        if(row.arity==1)block=(row.source==0&&row.target==1)||(row.source==1&&row.target!=1)||(row.source==2&&row.target==1);
        if(row.arity==2)block=row.source==row.target||(row.source==2&&row.target==0);
        if(row.arity==3)block=(row.source==1&&row.target==0)||(row.source==2&&row.target==1);
        if(row.arity==4)block=row.source==2&&row.target==0;
        if(row.allowed!=(exists&&block))atomicAdd(&stats->bad,1u);
        // A wrong +2 shift would admit forbidden arity-five/six maps.
        int wrong=row.twice_degree+2;
        if(exists&&row.arity>=5&&wrong>=0&&wrong%2==0&&!row.allowed)atomicAdd(&stats->boundary_controls,1u);
    }
    if(row.allowed) {
        int degree=row.twice_degree/2;
        uint64_t value=in->betti[row.source][row.stage],factors[3]={uint64_t(in->betti[row.target][row.target_stage]),
            uint64_t(theta29::choose(31+row.arity,row.arity)),uint64_t(theta29::choose(10+degree,degree))};
        for(int j=0;j<3;++j){if(factors[j]&&value>0x7fffffffffffffffULL/factors[j])atomicAdd(&stats->bad,1u);else value*=factors[j];}
        row.dense_coefficients=value;
        atomicAdd(&stats->allowed[row.kind][row.arity-1],1u);
        atomicAdd((unsigned long long*)&stats->dense_coefficients[row.kind][row.arity-1],(unsigned long long)value);
        if(!row.kind){atomicMax(&stats->max_arity,unsigned(row.arity));atomicMax(&stats->max_degree,unsigned(degree));}
    }
    out[x]=row;atomicAdd(&stats->rows,1u);
}
__global__ void gate(const Input* in,Stats* stats) {
    if(in->bad||in->pd[0]!=7||in->pd[1]!=9||in->pd[2]!=9||in->regularity[0]!=2||in->regularity[1]!=3||in->regularity[2]!=4)++stats->bad;
    const unsigned expected[8]={36,32,14,5,0,0,0,0};
    for(int a=0;a<8;++a){if(stats->allowed[0][a]!=expected[a])++stats->bad;if(a>=6&&stats->allowed[1][a])++stats->bad;}
    if(stats->rows!=ROWS||stats->max_arity!=4||stats->max_degree!=1||!stats->boundary_controls)++stats->bad;
}
}
int main(int argc,char** argv) {
    using namespace susy_arity;
    try {
        ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));if(argc!=3)throw std::runtime_error("usage: arity_bound PHYREG OUTPUT");
        std::ifstream input(argv[1],std::ios::binary);char header[8];Input ih{};input.read(header,8);input.read((char*)&ih,sizeof(ih));
        if(!input||std::string(header,8)!="PHYSREG1")throw std::runtime_error("read");
        auto* in=alloc<Input>(1);auto* rows=alloc<Row>(ROWS);auto* stats=alloc<Stats>(1);ck(cudaMemcpy(in,&ih,sizeof(ih),cudaMemcpyHostToDevice));
        auto no_shared=[](auto k){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,k));if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
        no_shared(inventory);no_shared(gate);inventory<<<(ROWS+127)/128,128>>>(in,rows,stats);gate<<<1,1>>>(in,stats);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());Stats value{};ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));
        printf("bad=%u rows=%u max_arity=%u max_degree=%u boundary_controls=%u\n",value.bad,value.rows,value.max_arity,value.max_degree,value.boundary_controls);
        for(int k=0;k<2;++k){printf("kind=%d slots=",k);for(int a=0;a<8;++a)printf("%s%u",a?",":"",value.allowed[k][a]);puts("");}
        std::ofstream out(argv[2]);out<<"{\"schema\":\"physical-susy-arity-bound-v1\",\"passed\":"<<(value.bad?"false":"true")<<",\"bad\":"<<value.bad
            <<",\"rows\":"<<value.rows<<",\"max_operation_arity\":"<<value.max_arity<<",\"max_operation_momentum_degree\":"<<value.max_degree
            <<",\"boundary_controls\":"<<value.boundary_controls<<",\"shared_memory_kernels\":0,\"inventories\":[";
        for(int k=0;k<2;++k){out<<(k?",":"")<<"{\"slots\":[";for(int a=0;a<8;++a)out<<(a?",":"")<<value.allowed[k][a];out<<"],\"dense_coefficients_before_Lorentz_reduction\":[";for(int a=0;a<8;++a)out<<(a?",":"")<<value.dense_coefficients[k][a];out<<"]}";}out<<"]}\n";out.close();
        std::vector<Row> rh(ROWS);ck(cudaMemcpy(rh.data(),rows,rh.size()*sizeof(Row),cudaMemcpyDeviceToHost));
        std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("SUSYART1",8);bin.write((char*)&value,sizeof(value));bin.write((char*)&ih,sizeof(ih));bin.write((char*)rh.data(),rh.size()*sizeof(Row));bin.close();
        if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return value.bad?1:0;
    }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}
}
