// Independent finite controls for the generalized contraction and exterior catalogs.
#include "first_momentum_metric_gauge_basis_shared_v2.cuh"
#include "first_momentum_metric_target_basis_shared_v1.cuh"
namespace metric_catalog {
using namespace threepoint;
struct Result {unsigned bad,attachment_checks,matching_checks,gauge_partition_checks,target_partition_checks,broken_sign_controls,bad_by_section[4];};
__global__ void verify(Result*z){if(threadIdx.x||blockIdx.x)return;
for(int at=0;at<76;++at){int ex[3];metric_gauge::attachments(at,ex);if(metric_gauge::encode(ex)!=at)++z->bad;for(int j=0;j<3;++j)if(ex[j]>=4&&(ex[j]==j+4||ex[ex[j]-4]!=j+4))++z->bad;++z->attachment_checks;}
z->bad_by_section[0]=z->bad;
for(int bits=0;bits<128;++bits){int n=__popc(unsigned(bits));if(!n||(n&1))continue;int expected=n==2?1:n==4?3:15;unsigned long long codes[15]={};for(int option=0;option<expected;++option){int p[7]={-1,-1,-1,-1,-1,-1,-1};metric_gauge::match(bits,option,p);unsigned long long code=0;for(int j=0;j<7;++j)if(bits&(1<<j)){if(p[j]<0||p[j]>=7||p[j]==j||!(bits&(1<<p[j]))||p[p[j]]!=j)++z->bad;code|=(unsigned long long)(p[j]+1)<<(j*3);}for(int k=0;k<option;++k)if(codes[k]==code)++z->bad;codes[option]=code;++z->matching_checks;}}
z->bad_by_section[1]=z->bad-z->bad_by_section[0];
int gcodes[90]={};for(int c=0;c<90;++c){int p[6],sign;metric_gauge::partition(c,p,sign);int mask=0,inv=0,code=0;for(int j=0;j<6;++j){mask|=1<<p[j];code=code*6+p[j];for(int k=j+1;k<6;++k)inv+=p[j]>p[k];}if(mask!=63||p[0]>=p[1]||p[2]>=p[3]||p[4]>=p[5]||sign!=(inv&1?-1:1))++z->bad;for(int k=0;k<c;++k)if(gcodes[k]==code)++z->bad;gcodes[c]=code;++z->gauge_partition_checks;int swapped=inv+1;if(sign!=(swapped&1?-1:1))++z->broken_sign_controls;}
z->bad_by_section[2]=z->bad-z->bad_by_section[0]-z->bad_by_section[1];
int tcodes[30]={};for(int c=0;c<30;++c){int p[5],sign;metric_target::partition(c,p,sign);int mask=0,inv=0,code=0;for(int j=0;j<5;++j){mask|=1<<p[j];code=code*5+p[j];for(int k=j+1;k<5;++k)inv+=p[j]>p[k];}if(mask!=31||p[1]>=p[2]||p[3]>=p[4]||sign!=(inv&1?-1:1))++z->bad;for(int k=0;k<c;++k)if(tcodes[k]==code)++z->bad;tcodes[c]=code;++z->target_partition_checks;}
z->bad_by_section[3]=z->bad-z->bad_by_section[0]-z->bad_by_section[1]-z->bad_by_section[2];
}
}
int main(int argc,char**argv){using namespace threepoint;using namespace metric_catalog;try{if(argc!=2)throw std::runtime_error("OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));auto*z=alloc<metric_catalog::Result>(1);verify<<<1,1>>>(z);ck(cudaGetLastError());metric_catalog::Result h{};ck(cudaMemcpy(&h,z,sizeof h,cudaMemcpyDeviceToHost));bool ok=!h.bad&&h.attachment_checks==76&&h.matching_checks==231&&h.gauge_partition_checks==90&&h.target_partition_checks==30&&h.broken_sign_controls==90;std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);bin.write("METCAT01",8);bin.write((char*)&h,sizeof h);bin.close();std::ofstream out(argv[1]);out<<"{\"passed\":"<<(ok?"true":"false")<<",\"bad\":"<<h.bad<<",\"attachment_checks\":"<<h.attachment_checks<<",\"matching_checks\":"<<h.matching_checks<<",\"gauge_partition_checks\":"<<h.gauge_partition_checks<<",\"target_partition_checks\":"<<h.target_partition_checks<<",\"broken_sign_controls\":"<<h.broken_sign_controls<<",\"irreducibility_proved\":false}\n";out.close();if(!bin||!out)throw std::runtime_error("write");std::cout<<"passed="<<ok<<" bad="<<h.bad<<" sections="<<h.bad_by_section[0]<<","<<h.bad_by_section[1]<<","<<h.bad_by_section[2]<<","<<h.bad_by_section[3]<<std::endl;return ok?0:1;}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
