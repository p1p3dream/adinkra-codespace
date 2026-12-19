// Generic-momentum obstruction to a strict off-shell parent in the fixed target.
#define EULER_FACTOR_LIBRARY
#include "euler_factor_26.cu"
namespace parent_obstruction {
struct Result {unsigned ranks[7][3],boson_bad,nonzero_translation,first_charge_injection_bad;};
__global__ void injection(const int*bf,const int*fb,const full_susy::Stats*s,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=175*175)return;int row=x/175,col=x%175;int64_t z=0;
    for(int k=0;k<320;++k)z+=int64_t(bf[row*320+k])*fb[k*175+col];if(z!=6*s->translation[0]*int(row==col))atomicAdd(&r->first_charge_injection_bad,1u);
    if(!x)r->nonzero_translation=s->translation[0]!=0;
}
}
int main(int argc,char**argv){using namespace factor26;try{if(argc!=3)throw std::runtime_error("usage: parent_obstruction BASIS.bin OUTPUT.json");
    std::ifstream basis(argv[1],std::ios::binary|std::ios::ate);if(!basis||basis.tellg()!=28680)throw std::runtime_error("basis size");char magic[8];basis.seekg(0);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*st=alloc<full_susy::Step>(352);auto*ss=alloc<full_susy::Stats>(1);auto*dr=alloc<defect::Result>(1);auto*r=alloc<parent_obstruction::Result>(1);
    auto*bf=alloc<int>(32*B*F),*fb=alloc<int>(32*B*F),*d=alloc<int>(32*F*F);auto*gram=alloc<int64_t>(F*F);auto*w=alloc<unsigned>(3*F*F);
    full_susy::steps<<<4,256>>>(g,g+11264,st,ss);old_maps<<<(32*B*F+255)/256,256>>>(st,g+11264,bf,fb,ss);
    defect::boson_closure<<<dim3(121,528),dim3(16,16)>>>(bf,fb,ss,dr);defect::diagonal_closure<<<dim3(400,32),dim3(16,16)>>>(bf,fb,ss,d,dr);
    parent_obstruction::injection<<<(B*B+255)/256,256>>>(bf,fb,ss,r);
    int prefixes[7]={1,2,3,4,8,16,32};std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("TIMEPAR1",8);
    for(int k=0;k<7;++k){defect::gram<<<dim3(20,20),dim3(16,16)>>>(d,gram,prefixes[k]*F,F);defect::rank<<<3,256>>>(gram,w,r->ranks[k],F);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
        std::vector<int64_t>h(F*F);ck(cudaMemcpy(h.data(),gram,h.size()*8,cudaMemcpyDeviceToHost));payload.write((char*)h.data(),h.size()*8);}
    parent_obstruction::Result h{};defect::Result dh{};full_susy::Stats sh{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&dh,dr,sizeof(dh),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&sh,ss,sizeof(sh),cudaMemcpyDeviceToHost));
    for(int k=0;k<7;++k)printf("first %d diagonal defects common-kernel codimension=%u,%u,%u\n",prefixes[k],h.ranks[k][0],h.ranks[k][1],h.ranks[k][2]);
    printf("boson closure=%u first-charge injection=%u translation_nonzero=%u\n",dh.boson_closure_bad,h.first_charge_injection_bad,h.nonzero_translation);fflush(stdout);
    if(sh.bad||dh.boson_closure_bad||h.first_charge_injection_bad||!h.nonzero_translation)throw std::runtime_error("fixed target gate");
    for(int pi=0;pi<3;++pi)if(h.ranks[6][pi]!=320)throw std::runtime_error("generic parent exclusion gate");payload.close();
    std::ofstream out(std::string(argv[2])+".tmp");out<<"{\"schema\":\"timelike-common-parent-obstruction-v1\",\"passed\":true,\"fixed_gauge_quotient_dimensions\":[175,320],\"prefixes\":[";
    for(int k=0;k<7;++k)out<<(k?",":"")<<"{\"charges\":"<<prefixes[k]<<",\"defect_stack_rank_three_primes\":["<<h.ranks[k][0]<<","<<h.ranks[k][1]<<","<<h.ranks[k][2]<<"]}";
    out<<"],\"fermionic_common_kernel_dimension\":0,\"bosonic_first_charge_injection_dimension\":175,\"boson_closure_residuals\":0,\"injection_residuals\":0,\"scope\":\"Fixed unextended component target. Any generically off-shell parent with strict SUSY intertwining modulo target gauge has zero image in the target quotient. Does not exclude auxiliary targets, on-shell-constrained sources, or prove physical irreducibility.\"}\n";out.close();if(!payload||!out||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("report write");ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
