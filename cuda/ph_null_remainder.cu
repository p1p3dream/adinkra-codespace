// Exact null-curvature classification and transverse spin-two controls.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
namespace {
void ck(cudaError_t e,const char*w){if(e!=cudaSuccess)throw std::runtime_error(std::string(w)+": "+cudaGetErrorString(e));}
template<class T>T*alloc(size_t n){T*p=nullptr;ck(cudaMalloc(&p,n*sizeof(T)),"allocate");return p;}
struct Channel {int q,lambda[5],count,hom;};
struct Classification {int category,forced,zero,scalar;uint32_t bad;};
struct Control {uint32_t bad,profile_curvature_nonzeros,tt_curvature_nonzeros,
 scalar_einstein_nonzeros,tt_einstein_nonzeros,profile_tt_nonzeros,tt_control_nonzeros;};
__global__ void classify(const Channel*c,Classification*out,int n){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
 auto v=c[i];Classification r{};int first=2*(v.lambda[0]+v.lambda[1]+v.lambda[2]+v.lambda[3])+v.lambda[4];
 bool tailzero=!v.lambda[2]&&!v.lambda[3]&&!v.lambda[4];
 bool leading=tailzero&&((v.lambda[0]==v.q+2&&!v.lambda[1])||
  (v.q>=1&&v.lambda[0]==v.q&&v.lambda[1]==1)||(v.q>=2&&v.lambda[0]==v.q-2&&v.lambda[1]==2));
 if(v.q<0||v.q>8||v.count<=0||v.hom<=0||v.count%v.hom){r.bad=1;out[i]=r;return;}
 if(first<2*v.q){r.category=0;r.zero=v.count;}
 else if(leading){r.category=1;r.forced=v.count;if(v.hom!=1||v.q>4)++r.bad;}
 else if(tailzero&&!v.lambda[1]&&v.lambda[0]==v.q&&(v.q==1||v.q==3||v.q==4)){
  r.category=2;r.scalar=v.count/v.hom;r.zero=v.count-r.scalar;
  if(v.hom!=(v.q==1?1:2))++r.bad;
 }else ++r.bad;
 if(r.forced+r.zero+r.scalar!=v.count)++r.bad;out[i]=r;
}
__device__ int eta(int a){return a?1:-1;}
__device__ int p(int a){return a<2;}
__device__ int h(int mode,int a,int b){
 if(mode==0){int va=a==0?-1:0,vb=b==0?-1:0;return 11*(p(a)*vb+p(b)*va)-2*(a==b)*eta(a);}
 if(mode==1)return a==b?eta(a):0;
 return a==b?(a==2?1:a==3?-1:0):0;
}
__device__ int curvature(int mode,int a,int b,int c,int d){return p(a)*p(c)*h(mode,b,d)-p(a)*p(d)*h(mode,b,c)-p(b)*p(c)*h(mode,a,d)+p(b)*p(d)*h(mode,a,c);}
__device__ int ricci2(int mode,int a,int b){int trace=0,pa=0,pb=0;for(int c=0;c<11;++c){trace+=eta(c)*h(mode,c,c);pa+=eta(c)*p(c)*h(mode,a,c);pb+=eta(c)*p(c)*h(mode,b,c);}return p(a)*pb+p(b)*pa-p(a)*p(b)*trace;}
__global__ void controls(Control*out){if(blockIdx.x||threadIdx.x)return;int trace=0;for(int a=0;a<11;++a)trace+=eta(a)*h(0,a,a);if(trace)++out->bad;
 for(int a=0;a<11;++a)for(int b=a+1;b<11;++b)for(int c=0;c<11;++c)for(int d=c+1;d<11;++d){
  int f=curvature(0,a,b,c,d),conformal=curvature(1,a,b,c,d),tt=curvature(2,a,b,c,d);
  if(f+2*conformal)++out->bad;out->profile_curvature_nonzeros+=f!=0;out->tt_curvature_nonzeros+=tt!=0;}
 int scalar2[3]{};for(int mode=0;mode<3;++mode)for(int a=0;a<11;++a)scalar2[mode]+=eta(a)*ricci2(mode,a,a);
 for(int a=0;a<11;++a)for(int b=0;b<11;++b){int einstein4=2*ricci2(0,a,b)-(a==b)*eta(a)*scalar2[0];
  if(einstein4!=36*p(a)*p(b))++out->bad;
  out->scalar_einstein_nonzeros+=einstein4!=0;
  out->tt_einstein_nonzeros+=(2*ricci2(2,a,b)-(a==b)*eta(a)*scalar2[2])!=0;}
 for(int mode=0;mode<3;mode+=2){int transverse_trace=0;for(int i=2;i<11;++i)transverse_trace+=curvature(mode,0,i,0,i);
  for(int i=2;i<11;++i)for(int j=2;j<11;++j){int tt=9*curvature(mode,0,i,0,j)-(i==j)*transverse_trace;
   if(mode==0)out->profile_tt_nonzeros+=tt!=0;else out->tt_control_nonzeros+=tt!=0;}}
 if(!out->profile_curvature_nonzeros||!out->tt_curvature_nonzeros||out->scalar_einstein_nonzeros!=4||out->tt_einstein_nonzeros||out->profile_tt_nonzeros||out->tt_control_nonzeros!=2)++out->bad;
}
}
int main(int argc,char**argv){try{if(argc!=3)throw std::runtime_error("usage: ph_null_remainder PLAN.tsv OUTPUT.json");
 std::ifstream in(argv[1]);std::vector<Channel>c;Channel v{};while(in>>v.q>>v.lambda[0]>>v.lambda[1]>>v.lambda[2]>>v.lambda[3]>>v.lambda[4]>>v.count>>v.hom)c.push_back(v);
 if(c.empty())throw std::runtime_error("empty channel plan");auto*dc=alloc<Channel>(c.size());auto*dr=alloc<Classification>(c.size());auto*dp=alloc<Control>(1);ck(cudaMemset(dp,0,sizeof(Control)),"clear");
 ck(cudaMemcpy(dc,c.data(),c.size()*sizeof(Channel),cudaMemcpyHostToDevice),"metadata upload");classify<<<(c.size()+127)/128,128>>>(dc,dr,c.size());controls<<<1,1>>>(dp);
 std::vector<Classification>r(c.size());Control control{};ck(cudaMemcpy(r.data(),dr,r.size()*sizeof(Classification),cudaMemcpyDeviceToHost),"classification receipt");ck(cudaMemcpy(&control,dp,sizeof(control),cudaMemcpyDeviceToHost),"physical controls");
 if(control.bad)throw std::runtime_error("physical control gate");for(auto x:r)if(x.bad)throw std::runtime_error("unclassified or malformed channel");
 std::ofstream o(std::string(argv[2])+".tmp");o<<"{\"schema\":\"ph-null-remainder-v1\",\"passed\":true,\"channels\":[";
 for(size_t i=0;i<c.size();++i){auto x=c[i];auto y=r[i];o<<(i?",":"")<<"{\"q\":"<<x.q<<",\"label\":\"";for(int a:x.lambda)o<<a;o<<"\",\"width\":"<<x.count<<",\"target_hom\":"<<x.hom<<",\"leading_forced_zero\":"<<y.forced<<",\"null_curvature_zero_dimensions\":"<<y.zero<<",\"scalar_null_curvature_dimensions\":"<<y.scalar<<"}";}
 o<<"],\"physical_controls\":{\"residuals\":0,\"scalar_profile_curvature_nonzeros\":"<<control.profile_curvature_nonzeros<<",\"scalar_profile_Einstein_nonzeros\":"<<control.scalar_einstein_nonzeros<<",\"scalar_profile_transverse_traceless_nonzeros\":0,\"spin_two_control_curvature_nonzeros\":"<<control.tt_curvature_nonzeros<<",\"spin_two_control_Einstein_nonzeros\":0,\"spin_two_control_transverse_traceless_nonzeros\":"<<control.tt_control_nonzeros<<"},\"boundary\":\"Eight scalar curvature combinations are an upper bound before the remaining coupled equations, not eight established solutions. No frozen-basis coordinates for the target Hom quotients are asserted.\"}\n";
 o.close();if(!o||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("publish");std::cout<<"passed=true all_channels_classified physical_controls_passed=true\n";return 0;
 }catch(std::exception const&e){std::cerr<<"PH_NULL_REMAINDER_FAIL "<<e.what()<<"\n";return 1;}}
