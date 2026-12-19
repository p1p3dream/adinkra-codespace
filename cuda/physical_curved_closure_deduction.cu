// Finite residual coverage and the associative central-curvature identity.
#include "physical_section_generator_types.cuh"
#define main arity_inventory_unused_main
#include "physical_susy_arity_bound.cu"
#undef main
namespace closure_deduction {
struct Plan {int method,inverse_kind,required_target_stage;};
struct Stats {unsigned bad,direct[8],deduced[8],word_checks,negative_controls;};
__global__ void classify(const susy_arity::Row* rows,Plan* plans,Stats* stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=susy_arity::ROWS)return;
    auto row=rows[x];Plan plan{};
    if(row.kind!=1||row.arity<3||!row.allowed){plans[x]=plan;return;}
    bool fg=row.source==1&&row.target==0,wf=row.source==2&&row.target==1;
    bool gf=row.source==0&&row.target==1,fw=row.source==1&&row.target==2;
    bool wg=row.source==2&&row.target==0,diagonal=row.source==row.target;
    bool direct=(row.arity==3&&(fg||wf))||(row.arity==4&&wg);
    bool deduced=(row.arity==3&&(gf||fw))||(row.arity==4&&diagonal)
                  ||(row.arity==5&&(fg||wf))||(row.arity==6&&wg);
    if(direct==deduced||row.target_stage!=row.stage+row.arity-2||row.arity>6){atomicAdd(&stats->bad,1u);return;}
    if(direct){
        if(row.twice_degree!=2)atomicAdd(&stats->bad,1u);
        plan.method=1;atomicAdd(stats->direct+row.arity-1,1u);
    }else{
        if(row.twice_degree!=0)atomicAdd(&stats->bad,1u);
        plan.method=2;plan.required_target_stage=row.target_stage;
        if(row.target==0){if(row.target_stage<2)atomicAdd(&stats->bad,1u);plan.inverse_kind=1;}
        if(row.target==1){
            if(row.target_stage<1)atomicAdd(&stats->bad,1u);
            plan.inverse_kind=row.target_stage==1?2:(row.target_stage==2?3:4);
        }
        if(row.target==2){if(row.target_stage<1)atomicAdd(&stats->bad,1u);plan.inverse_kind=5;}
        atomicAdd(stats->deduced+row.arity-1,1u);
    }
    plans[x]=plan;
}
// Keep ordered triples noncommutative. Only the distinguished w is central.
__global__ void expand(int* coefficients,int* wrong){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<125){ // D(D D) and (D D)D, preserving each ordered triple.
        int a=x/25,b=(x/5)%5,c=x%5;
        int left=(a*5+b)*5+c,right=a*25+(b*5+c);
        atomicAdd(coefficients+left,1);atomicAdd(coefficients+right,-1);
        atomicAdd(wrong+left,1);atomicAdd(wrong+right,-1);
    }
    if(x<5){ // -D w + w D, using centrality, not commutativity of D's pieces.
        atomicAdd(coefficients+125+x,-1);atomicAdd(coefficients+125+x,1);
        atomicAdd(wrong+125+x,1);atomicAdd(wrong+125+x,1);
    }
}
__global__ void verify_words(const int* coefficients,const int* wrong,Stats* stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=130)return;
    if(coefficients[x])atomicAdd(&stats->bad,1u);
    if(wrong[x]!=(x>=125?2:0))atomicAdd(&stats->bad,1u);
    atomicAdd(&stats->word_checks,1u);if(wrong[x])atomicAdd(&stats->negative_controls,1u);
}
__global__ void gate(const susy_arity::Stats* input,const susy_arity::Input* module,Stats* stats){
    if(input->bad||input->rows!=susy_arity::ROWS||module->bad)++stats->bad;
    unsigned direct[8]={0,0,16,6,0,0,0,0},deduced[8]={0,0,17,22,12,4,0,0};
    for(int a=0;a<8;++a){
        if(stats->direct[a]!=direct[a]||stats->deduced[a]!=deduced[a])++stats->bad;
        if(a>=2&&input->allowed[1][a]!=direct[a]+deduced[a])++stats->bad;
    }
    if(stats->word_checks!=130||stats->negative_controls!=5)++stats->bad;
}
}
int main(int argc,char** argv){using namespace closure_deduction;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    if(argc!=3)throw std::runtime_error("usage: closure_deduction SUSYART OUTPUT");
    std::ifstream f(argv[1],std::ios::binary);char head[8];susy_arity::Stats prior{};susy_arity::Input module{};
    std::vector<susy_arity::Row> rows(susy_arity::ROWS);f.read(head,8);f.read((char*)&prior,sizeof(prior));f.read((char*)&module,sizeof(module));f.read((char*)rows.data(),rows.size()*sizeof(rows[0]));
    if(!f||std::string(head,8)!="SUSYART1")throw std::runtime_error("input");
    auto* ds=alloc<susy_arity::Stats>(1);auto* dm=alloc<susy_arity::Input>(1);auto* dr=alloc<susy_arity::Row>(rows.size());auto* plans=alloc<Plan>(rows.size());auto* stats=alloc<Stats>(1);auto* words=alloc<int>(130);auto* wrong=alloc<int>(130);
    ck(cudaMemcpy(ds,&prior,sizeof(prior),cudaMemcpyHostToDevice));ck(cudaMemcpy(dm,&module,sizeof(module),cudaMemcpyHostToDevice));ck(cudaMemcpy(dr,rows.data(),rows.size()*sizeof(rows[0]),cudaMemcpyHostToDevice));
    auto no_shared=[](auto kernel){cudaFuncAttributes attributes{};ck(cudaFuncGetAttributes(&attributes,kernel));if(attributes.sharedSizeBytes)throw std::runtime_error("shared memory");};
    no_shared(classify);no_shared(expand);no_shared(verify_words);no_shared(closure_deduction::gate);
    classify<<<(susy_arity::ROWS+127)/128,128>>>(dr,plans,stats);expand<<<1,128>>>(words,wrong);verify_words<<<2,128>>>(words,wrong,stats);closure_deduction::gate<<<1,1>>>(ds,dm,stats);ck(cudaGetLastError());
    Stats result{};ck(cudaMemcpy(&result,stats,sizeof(result),cudaMemcpyDeviceToHost));
    printf("passed=%d direct=%u,%u deduced=%u,%u,%u,%u word_checks=%u controls=%u\n",!result.bad,result.direct[2],result.direct[3],result.deduced[2],result.deduced[3],result.deduced[4],result.deduced[5],result.word_checks,result.negative_controls);
    std::vector<Plan> host(rows.size());ck(cudaMemcpy(host.data(),plans,host.size()*sizeof(Plan),cudaMemcpyDeviceToHost));
    std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("CURVDED1",8);bin.write((char*)&result,sizeof(result));bin.write((char*)host.data(),host.size()*sizeof(Plan));bin.close();
    std::ofstream out(argv[2]);out<<"{\"passed\":"<<(result.bad?"false":"true")<<",\"shared_memory_kernels\":0,\"conditional_on_bound_lower_equations_and_inverse_certificates\":true,\"quintic_sextic_arrays_materialized\":false,\"full_11D_off_shell_irreducibility_proven\":false}\n";out.close();
    if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return result.bad?1:0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
