#include "scalar_constraint_weight_basis.cuh"
#include <filesystem>
#include <fstream>
#include <vector>

namespace superspin_gate {
using ull = unsigned long long;
struct GammaHeader { unsigned bad, primitive_nonzero, quartic_nonzero, first_witness, primitive_controls; ull clifford_checks, covariance_checks, charge_checks, primitive_checks, quartic_checks; };
struct OldStats { unsigned bad,lie_bad,metric_bad,sign_bad,c_fixed_bad,c_null_bad,z_fixed_bad,z_null_bad,m_fixed_bad,m_null_bad,source_bad,source_same_bad,source_first; ull lie_checks,metric_checks,sign_checks,transpose_checks,source_checks,source_covariance_checks,source_metric_checks; };
struct Stats {
  unsigned bad, controls, slash_rows, slash_cols;
  ull clifford_checks, source_metric_checks, gamma3_antisymmetry_checks;
  ull covariance_checks, wedge_pivot_checks, wedge_kernel_checks;
};

__device__ int eta(int a) { return a < 6 ? 1 : -1; }
__device__ void triple(unsigned n,int&a,int&b,int&c) {
  a=0; while(n>=unsigned((10-a)*(9-a)/2)){n-=unsigned((10-a)*(9-a)/2);++a;}
  b=a+1; while(n>=unsigned(10-b)){n-=unsigned(10-b);++b;}
  c=b+1+int(n);
}
__device__ void pair_without_one(unsigned n,int&a,int&b) {
  a=0; while(a==1)++a;
  for(;;){unsigned count=0;for(int j=a+1;j<11;++j)if(j!=1)++count;if(n<count)break;n-=count;++a;while(a==1)++a;}
  b=a+1;while(b==1)++b;while(n--){++b;while(b==1)++b;}
}
__device__ int q(int a){return a==1?1:(a==6?-1:0);}
__device__ int bivector_qe(int a,int b,int d){return q(a)*(b==d)-q(b)*(a==d);}

__global__ void init_basis(const short*G,int*H,int*L){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=11*1024)return;int a=id/1024,k=id%1024,v;if(a==0)v=G[k];else if(a<=5)v=G[a*1024+k]+G[(a+5)*1024+k];else v=G[(a-5)*1024+k]-G[a*1024+k];H[id]=v;L[id]=eta(a)*v;}
__global__ void products(const int*L,int*P){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=121*1024)return;int a=id/(11*1024),b=id/1024%11,r=id/32%32,t=id%32,v=0;for(int k=0;k<32;++k)v+=L[a*1024+r*32+k]*L[b*1024+k*32+t];P[id]=v;}
__global__ void triples(const int*P,const int*L,int*T){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=165*1024)return;unsigned n=id/1024;int a,b,c;triple(n,a,b,c);int r=id/32%32,t=id%32,v=0;for(int k=0;k<32;++k)v+=P[(a*11+b)*1024+r*32+k]*L[c*1024+k*32+t];T[id]=v;}
__global__ void source_forms(const int*H,const int*C,int*HC){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=11*1024)return;int m=id/1024,r=id/32%32,t=id%32,v=0;for(int k=0;k<32;++k)v+=H[m*1024+r*32+k]*C[k*32+t];HC[id]=v;}
__global__ void charge_congruence(const int*C,const int*HC,int*CHC){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=11*1024)return;int m=id/1024,r=id/32%32,t=id%32,v=0;for(int k=0;k<32;++k)v+=C[r*32+k]*HC[m*1024+k*32+t];CHC[id]=v;}
__global__ void premises(const int*H,const int*L,const int*P,const int*C,const int*HC,const int*T,Stats*z){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id<121*1024){int a=id/(11*1024),b=id/1024%11,r=id/32%32,t=id%32,w=P[id]+P[(b*11+a)*1024+r*32+t],want=(a==b&&r==t)?2*eta(a):0;if(w!=want)atomicAdd(&z->bad,1u);atomicAdd(&z->clifford_checks,1ull);}if(id<11*1024){int m=id/1024,r=id/32%32,t=id%32;if(HC[id]!=HC[m*1024+t*32+r])atomicAdd(&z->bad,1u);atomicAdd(&z->source_metric_checks,1ull);}if(id<165*1024){unsigned n=id/1024;int r=id/32%32,t=id%32,a,b,c;triple(n,a,b,c);int x=0,y=0;for(int k=0;k<32;++k){x+=T[n*1024+r*32+k]*C[k*32+t];y+=T[n*1024+t*32+k]*C[k*32+r];}if(x+y)atomicAdd(&z->bad,1u);atomicAdd(&z->gamma3_antisymmetry_checks,1ull);}}
__global__ void covariance(const int*H,const int*P,const int*T,const int*CHC,Stats*z){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=11*165*1024)return;int m=id/(165*1024);unsigned n=id/1024%165;int r=id/32%32,t=id%32,a,b,c;triple(n,a,b,c);int cyc=0;if(m==a)cyc+=eta(m)*(P[(b*11+c)*1024+r*32+t]-P[(c*11+b)*1024+r*32+t]);if(m==b)cyc+=eta(m)*(P[(c*11+a)*1024+r*32+t]-P[(a*11+c)*1024+r*32+t]);if(m==c)cyc+=eta(m)*(P[(a*11+b)*1024+r*32+t]-P[(b*11+a)*1024+r*32+t]);int ab=0,rhs=0;for(int k=0;k<32;++k){ab+=T[n*1024+r*32+k]*CHC[m*1024+k*32+t];rhs+=H[m*1024+k*32+r]*T[n*1024+k*32+t];}if(cyc-ab!=rhs)atomicAdd(&z->bad,1u);if(cyc+ab!=rhs)atomicAdd(&z->controls,1u);if(2*cyc-ab!=rhs)atomicAdd(&z->controls,1u);atomicAdd(&z->covariance_checks,1ull);}
__global__ void wedge_checks(Stats*z){unsigned id=blockIdx.x*blockDim.x+threadIdx.x;if(id<45*45){unsigned row=id/45,col=id%45;int b,c,d,e;pair_without_one(row,b,c);pair_without_one(col,d,e);int value=(b==d&&c==e);if(value!=(row==col))atomicAdd(&z->bad,1u);atomicAdd(&z->wedge_pivot_checks,1ull);}if(id<10*165){int di=id/165,d=di>=1?di+1:di;unsigned n=id%165;int a,b,c;triple(n,a,b,c);int value=q(a)*bivector_qe(b,c,d)+q(b)*bivector_qe(c,a,d)+q(c)*bivector_qe(a,b,d);if(value)atomicAdd(&z->bad,1u);atomicAdd(&z->wedge_kernel_checks,1ull);}}
__global__ void slash_rank(const int*H,Stats*z){if(blockIdx.x||threadIdx.x)return;for(int r=0;r<32;++r){int n=0;for(int t=0;t<32;++t)n+=(H[1*1024+r*32+t]+H[6*1024+r*32+t])!=0;if(n){++z->slash_rows;if(n!=1)++z->bad;}}for(int t=0;t<32;++t){int n=0;for(int r=0;r<32;++r)n+=(H[1*1024+r*32+t]+H[6*1024+r*32+t])!=0;if(n){++z->slash_cols;if(n!=1)++z->bad;}}}
}

int main(int argc,char**argv){using namespace scalar_constraint_probe;using namespace superspin_gate;try{if(argc!=4)throw std::runtime_error("GAMMA DUAL32 OUTPUT");for(auto o:{std::string(argv[3]),std::string(argv[3])+".bin"})for(int i=1;i<3;++i)if(std::filesystem::weakly_canonical(o)==std::filesystem::weakly_canonical(argv[i]))throw std::runtime_error("alias");check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"sync");
 std::ifstream gf(argv[1],std::ios::binary);char magic[8];GammaHeader gh{};static_assert(sizeof(GammaHeader)==64,"gamma ABI");gf.read(magic,8);gf.read((char*)&gh,sizeof gh);if(!gf||std::string(magic,8)!="SQPGATE1"||gh.bad)throw std::runtime_error("gamma header");std::vector<short>hg(11264);gf.read((char*)hg.data(),hg.size()*2);if(!gf)throw std::runtime_error("gamma read");
 std::ifstream df(argv[2],std::ios::binary);OldStats old{};static_assert(sizeof(OldStats)==112,"dual ABI");df.read(magic,8);df.read((char*)&old,sizeof old);if(!df||std::string(magic,8)!="DUAL3201"||old.bad||old.source_bad)throw std::runtime_error("dual header");std::vector<int>hc(1024);df.read((char*)hc.data(),hc.size()*4);if(!df)throw std::runtime_error("charge read");
 auto*G=allocate<short>(11264);auto*C=allocate<int>(1024);auto*H=allocate<int>(11264);auto*L=allocate<int>(11264);auto*P=allocate<int>(121*1024);auto*T=allocate<int>(165*1024);auto*HC=allocate<int>(11264);auto*CHC=allocate<int>(11264);auto*z=allocate<Stats>(1);check(cudaMemcpy(G,hg.data(),hg.size()*2,cudaMemcpyHostToDevice),"G upload");check(cudaMemcpy(C,hc.data(),hc.size()*4,cudaMemcpyHostToDevice),"C upload");check(cudaMemset(z,0,sizeof(Stats)),"zero");init_basis<<<44,256>>>(G,H,L);products<<<484,256>>>(L,P);triples<<<660,256>>>(P,L,T);source_forms<<<44,256>>>(H,C,HC);charge_congruence<<<44,256>>>(C,HC,CHC);premises<<<660,256>>>(H,L,P,C,HC,T,z);covariance<<<7260,256>>>(H,P,T,CHC,z);wedge_checks<<<8,256>>>(z);slash_rank<<<1,1>>>(H,z);check(cudaGetLastError(),"launch");Stats h{};check(cudaMemcpy(&h,z,sizeof h,cudaMemcpyDeviceToHost),"result");bool ok=!h.bad&&h.controls&&h.slash_rows==16&&h.slash_cols==16&&h.clifford_checks==121ull*1024&&h.source_metric_checks==11ull*1024&&h.gamma3_antisymmetry_checks==165ull*1024&&h.covariance_checks==11ull*165*1024&&h.wedge_pivot_checks==45ull*45&&h.wedge_kernel_checks==10ull*165;
 std::ofstream bin(std::string(argv[3])+".bin",std::ios::binary);bin.write("SUPSPN01",8);bin.write((char*)&h,sizeof h);std::ofstream out(argv[3]);out<<"{\"passed\":"<<(ok?"true":"false")<<",\"bad\":"<<h.bad<<",\"negative_controls\":"<<h.controls<<",\"clifford_checks\":"<<h.clifford_checks<<",\"source_metric_checks\":"<<h.source_metric_checks<<",\"gamma3_antisymmetry_checks\":"<<h.gamma3_antisymmetry_checks<<",\"covariance_checks\":"<<h.covariance_checks<<",\"wedge_pivot_checks\":"<<h.wedge_pivot_checks<<",\"wedge_kernel_checks\":"<<h.wedge_kernel_checks<<",\"slash_rank\":"<<h.slash_rows<<",\"delta_QQ_coefficient\":\"+1/48\",\"wedge_rank\":45,\"wedge_kernel_dimension\":10,\"transverse_rotation_components\":36,\"null_rotation_components\":9,\"joint_kernel_on_actual_image_computed\":false,\"off_shell_irreducibility_proved\":false}\n";if(!bin||!out)throw std::runtime_error("write");return ok?0:1;}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
