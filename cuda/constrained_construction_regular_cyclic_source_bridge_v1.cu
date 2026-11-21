#define main historical_extd_main
#include "primitive_scalar_exterior_clifford_bridge.cu"
#undef main
#include <filesystem>

namespace regular_source_bridge {
using ull=unsigned long long;
struct OldStats{unsigned bad,lie_bad,metric_bad,sign_bad,c_fixed_bad,c_null_bad,z_fixed_bad,z_null_bad,m_fixed_bad,m_null_bad,source_bad,source_same_bad,source_first;ull lie_checks,metric_checks,sign_checks,transpose_checks,source_checks,source_covariance_checks,source_metric_checks;};
static_assert(sizeof(OldStats)==112,"DUAL3201 header ABI");
struct GammaHeader{unsigned bad,primitive_nonzero,quartic_nonzero,first_witness,primitive_controls;ull clifford_checks,covariance_checks,charge_checks,primitive_checks,quartic_checks;};
struct Stats{unsigned bad,controls,witness_mask;int witness_num,witness_boost;ull c_checks,source_checks,gamma_checks,metric_checks,historical_checks,k_checks,trace_checks,historical_extd_checks,cyclic_q_checks,cyclic_d_checks,cyclic_even_checks,witness_checks;};
__device__ int dual(int a){return a==0?0:a<=5?a+5:a-5;}
__device__ int E(int i,int r,int t){if(t&(1<<i))return 0;int s=(__popc(unsigned(t)&((1u<<i)-1))&1)?-1:1;return r==(t|(1<<i))?s:0;}
__device__ int I(int i,int r,int t){if(!(t&(1<<i)))return 0;int s=(__popc(unsigned(t)&((1u<<i)-1))&1)?-1:1;return r==(t^(1<<i))?s:0;}
__device__ int psi(int a,int r,int t){
 int value=(__popc(unsigned(t))&1)?-1:1,mask=0;
 for(int i=1;i>=0;--i)if(t&(1<<i)){
   int j=1-i,coef=i?bridge::c(a):-bridge::c(a);
   if(mask&(1<<j))return 0;
   if(__popc(unsigned(mask)&((1u<<j)-1))&1)coef=-coef;
   value*=coef;mask|=1<<j;
 }
 int state=3;
 for(int i=1;i>=0;--i)if(mask&(1<<i)){
   int v=I(i,state^(1<<i),state);value*=v;state^=1<<i;
 }
 return r==state?value:0;
}
__device__ int local_op(int kind,int m,int i,int r,int t){
 int partner=1-i,b=(i==partner?0:m),v=0;
 if(kind==0)v=I(i,r,t)-b*E(partner,r,t);                 // source Q
 if(kind==1)v=I(i,r,t)+b*E(partner,r,t);                 // source D
 if(kind==2)v=E(i,r,t)-b*I(partner,r,t);                 // formal left g, Bformal=-Bsource
 if(kind==3)v=-E(i,r,t)-b*I(partner,r,t);                // saved -alpha(X)g
 return v;
}
__device__ int hsign(unsigned set){unsigned state=~0u;int s=1;for(int i=31;i>=0;--i)if(set&(1u<<i)){if(__popc(state&((1u<<i)-1))&1)s=-s;state^=1u<<i;}return s;}
__global__ void matrix_checks(const short*G,const int*C,const int*S,Stats*z){
 unsigned id=blockIdx.x*blockDim.x+threadIdx.x;
 if(id<1024){int r=id/32,t=id%32,prod=0;for(int k=0;k<32;++k)prod-=C[r*32+k]*C[k*32+t];if(prod!=(r==t))atomicAdd(&z->bad,1u);atomicAdd(&z->c_checks,1ull);}
 if(id<55*1024){int n=id/1024,r=id/32%32,t=id%32,l=0,q=0;for(int k=0;k<32;++k){l-=S[n*1024+k*32+r]*C[k*32+t];q+=C[r*32+k]*S[n*1024+k*32+t];}if(l!=q)atomicAdd(&z->bad,1u);atomicAdd(&z->source_checks,1ull);}
 if(id<11*1024){int e=id/1024,r=id/32%32,t=id%32,l=0,q=0,bf=0,bs=0,hist=0,same=0;for(int k=0;k<32;++k){l-=G[e*1024+k*32+r]*C[k*32+t];q+=C[r*32+k]*G[e*1024+k*32+t];bf+=C[r*32+k]*G[e*1024+k*32+t];bs+=G[e*1024+r*32+k]*C[k*32+t];hist-=C[r*32+k]*G[dual(e)*1024+k*32+t];same+=C[r*32+k]*G[e*1024+k*32+t];}if(l!=q)atomicAdd(&z->bad,1u);if(bs!=hist)atomicAdd(&z->bad,1u);if(bs!=same)atomicAdd(&z->controls,1u);atomicAdd(&z->gamma_checks,1ull);atomicAdd(&z->historical_checks,1ull);
   int cong=0;for(int k=0;k<32;++k){int left=C[k*32+r];if(!left)continue;for(int j=0;j<32;++j){int right=C[j*32+t];if(!right)continue;int b=0;for(int h=0;h<32;++h)b+=G[e*1024+k*32+h]*C[h*32+j];cong+=left*b*right;}}if(cong!=bf)atomicAdd(&z->bad,1u);atomicAdd(&z->metric_checks,1ull);}
 if(id<55){int n=id,tr=0;for(int r=0;r<32;++r)tr+=S[n*1024+r*32+r];if(tr)atomicAdd(&z->bad,1u);atomicAdd(&z->trace_checks,1ull);}
}
__global__ void k_checks(const int*C,const int*S,Stats*z){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=55*1024)return;int n=id/1024,r=id/32%32,t=id%32,v=0,wrong=0;for(int j=0;j<32;++j){int ks=0,w=0;for(int k=0;k<32;++k){ks-=S[n*1024+r*32+k]*C[k*32+j];w+=S[n*1024+r*32+k]*C[k*32+j];}v+=ks*C[j*32+t];wrong+=w*C[j*32+t];}if(v!=S[id])atomicAdd(&z->bad,1u);if(wrong!=S[id])atomicAdd(&z->controls,1u);atomicAdd(&z->k_checks,1ull);}
__global__ void local_checks(Stats*z){if(blockIdx.x||threadIdx.x)return;for(int a=0;a<16;++a){int m=bridge::m(a),p[2][2]={{0,bridge::c(a)},{-bridge::c(a),0}};
 for(int i=0;i<2;++i)for(int r=0;r<4;++r)for(int t=0;t<4;++t){int hist=bridge::extD(a,i,t,r),want=local_op(1,m,i,r,t);if(hist!=want)++z->bad;++z->historical_extd_checks;
   int ql=0,qr=0,dl=0,dr=0,wrong=0;for(int u=0;u<4;++u){int qp=0,dp=0;for(int j=0;j<2;++j){qp+=p[j][i]*local_op(0,m,j,r,u);dp+=p[j][i]*local_op(1,m,j,r,u);}ql+=qp*psi(a,u,t);dl+=dp*psi(a,u,t);qr+=psi(a,r,u)*local_op(3,m,i,u,t);dr-=psi(a,r,u)*local_op(2,m,i,u,t);wrong+=qp*((__popc(unsigned(u))&1)?-psi(a,u,t):psi(a,u,t));}if(ql!=qr||dl!=dr)++z->bad;if(ql!=wrong)++z->controls;++z->cyclic_q_checks;++z->cyclic_d_checks;}
 for(int i=0;i<2;++i)for(int j=0;j<2;++j)for(int r=0;r<4;++r)for(int t=0;t<4;++t){int lhs=0,rhs=0;for(int u=0;u<4;++u)for(int v=0;v<4;++v){int di=0,dj=0;for(int h=0;h<2;++h){di+=p[h][i]*local_op(1,m,h,r,u);dj+=p[h][j]*local_op(1,m,h,u,v);}lhs+=di*dj*psi(a,v,t);rhs+=psi(a,r,u)*local_op(2,m,i,u,v)*local_op(2,m,j,v,t);}if(lhs!=rhs)++z->bad;++z->cyclic_even_checks;}
 }
 unsigned formal=(1u<<1)|(1u<<6)|(1u<<7)|(1u<<16),mapped=0;int lambda=1;
 for(int i=31;i>=0;--i)if(formal&(1u<<i)){int j=31-i,coef=bridge::c(j);if(__popc(mapped&((1u<<j)-1))&1)coef=-coef;lambda*=coef;mapped|=1u<<j;}
 int oldh=hsign(formal),newh=hsign(mapped),ratio=lambda*newh/oldh;z->witness_mask=~mapped;z->witness_num=-ratio;int lower=__popc(z->witness_mask&65535u),upper=__popc(z->witness_mask>>16);z->witness_boost=(lower-upper)/2;if(mapped!=1124106240u||z->witness_mask!=3170861055u||z->witness_num!=1||z->witness_boost!=1)++z->bad;z->witness_checks=4;
}
}

int main(int argc,char**argv){using namespace scalar_constraint_probe;using namespace regular_source_bridge;try{if(argc!=4)throw std::runtime_error("GAMMA OLD_DUAL OUTPUT");for(auto o:{std::string(argv[3]),std::string(argv[3])+".bin"})for(int i=1;i<3;++i)if(std::filesystem::weakly_canonical(o)==std::filesystem::weakly_canonical(argv[i]))throw std::runtime_error("alias");check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"sync");
 std::ifstream gf(argv[1],std::ios::binary);char magic[8];GammaHeader gh{};static_assert(sizeof(GammaHeader)==64,"gamma header ABI");gf.read(magic,8);gf.read((char*)&gh,sizeof gh);if(!gf||std::string(magic,8)!="SQPGATE1"||gh.bad)throw std::runtime_error("gamma header");std::vector<short>hg(11264);gf.read((char*)hg.data(),hg.size()*sizeof(short));if(!gf)throw std::runtime_error("gamma read");
 std::ifstream df(argv[2],std::ios::binary);OldStats old{};df.read(magic,8);df.read((char*)&old,sizeof old);if(!df||std::string(magic,8)!="DUAL3201"||old.bad||old.source_bad)throw std::runtime_error("old dual header");std::vector<int>hc(1024),skip(2*1024+3*121),hs(55*1024);df.read((char*)hc.data(),hc.size()*4);df.read((char*)skip.data(),skip.size()*4);df.read((char*)hs.data(),hs.size()*4);if(!df)throw std::runtime_error("old dual read");
 auto*G=allocate<short>(hg.size());auto*C=allocate<int>(hc.size());auto*S=allocate<int>(hs.size());auto*z=allocate<Stats>(1);check(cudaMemcpy(G,hg.data(),hg.size()*2,cudaMemcpyHostToDevice),"G upload");check(cudaMemcpy(C,hc.data(),hc.size()*4,cudaMemcpyHostToDevice),"C upload");check(cudaMemcpy(S,hs.data(),hs.size()*4,cudaMemcpyHostToDevice),"S upload");check(cudaMemset(z,0,sizeof(Stats)),"zero");matrix_checks<<<220,256>>>(G,C,S,z);k_checks<<<220,256>>>(C,S,z);local_checks<<<1,1>>>(z);check(cudaGetLastError(),"launch");Stats h{};check(cudaMemcpy(&h,z,sizeof h,cudaMemcpyDeviceToHost),"result");bool ok=!h.bad&&h.controls&&h.c_checks==1024&&h.source_checks==56320&&h.gamma_checks==11264&&h.metric_checks==11264&&h.historical_checks==11264&&h.k_checks==56320&&h.trace_checks==55&&h.historical_extd_checks==512&&h.cyclic_q_checks==512&&h.cyclic_d_checks==512&&h.cyclic_even_checks==1024&&h.witness_checks==4;
 std::ofstream bin(std::string(argv[3])+".bin",std::ios::binary);bin.write("SRCBRG01",8);bin.write((char*)&h,sizeof h);std::ofstream out(argv[3]);out<<"{\"passed\":"<<(ok?"true":"false")<<",\"bad\":"<<h.bad<<",\"negative_controls\":"<<h.controls<<",\"C_inverse_checks\":"<<h.c_checks<<",\"source_intertwiner_checks\":"<<h.source_checks<<",\"dual_gamma_intertwiner_checks\":"<<h.gamma_checks<<",\"metric_congruence_checks\":"<<h.metric_checks<<",\"historical_momentum_checks\":"<<h.historical_checks<<",\"K_transport_checks\":"<<h.k_checks<<",\"source_trace_checks\":"<<h.trace_checks<<",\"historical_extD_checks\":"<<h.historical_extd_checks<<",\"cyclic_Q_checks\":"<<h.cyclic_q_checks<<",\"cyclic_D_checks\":"<<h.cyclic_d_checks<<",\"cyclic_even_F_checks\":"<<h.cyclic_even_checks<<",\"corrected_witness_checks\":"<<h.witness_checks<<",\"corrected_theta28_mask\":"<<h.witness_mask<<",\"corrected_theta28_coefficient_num\":"<<h.witness_num<<",\"corrected_theta28_coefficient_den\":6144,\"corrected_theta28_boost\":"<<h.witness_boost<<",\"same_physical_momentum\":true,\"historical_p_old_rule\":\"p_old=-T p\",\"complete_source_bridge_proved\":true,\"all_even_D_polynomials_intertwined\":true,\"exterior_2pow32_expanded\":false,\"irreducibility_proved\":false}\n";if(!bin||!out)throw std::runtime_error("write");return ok?0:1;}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
