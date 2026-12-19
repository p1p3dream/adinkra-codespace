// Basis-independent leading-channel test. No source coefficients are expanded.
#define Q2_PH24_PHYSICAL_JOIN_NO_MAIN
#include "q2_ph24_physical_join.cu"
namespace leading {
struct Case {int q,kind,columns,l1,l2;};
struct Result {uint32_t bad,admissible_saturation_blocks,injective;
 int largest_effective_h,psi_bound,torsion_bound,witness_weight;};
__device__ int simple(int row,int col,int root){
 for(int a=0;a<5;++a){int delta=root<4?(a==root?2:a==root+1?-2:0):(a==4?2:0);
  if((1-2*((row>>(4-a))&1))!=(1-2*((col>>(4-a))&1))+delta)return 0;}
 return 1;
}
__global__ void root_audit(uint32_t*out){
 __shared__ int e[1024],next[1024];
 for(int k=threadIdx.x;k<1024;k+=blockDim.x)e[k]=simple(k/32,k%32,4);
 __syncthreads();
 for(int root=3;root>=1;--root){
  for(int k=threadIdx.x;k<1024;k+=blockDim.x){int row=k/32,col=k%32,z=0;
   for(int j=0;j<32;++j)z+=simple(row,j,root)*e[j*32+col]-e[row*32+j]*simple(j,col,root);
   next[k]=z;}
  __syncthreads();for(int k=threadIdx.x;k<1024;k+=blockDim.x)e[k]=next[k];__syncthreads();
 }
 for(int k=threadIdx.x;k<1024;k+=blockDim.x){int row=k/32,col=k%32;
  bool allowed=(col&8)&&row==(col^8);if(allowed){if(abs(e[k])!=1)atomicAdd(out,1u);else atomicAdd(out+1,1u);}else if(e[k])atomicAdd(out,1u);
  int z=0;for(int j=0;j<32;++j)z+=e[row*32+j]*e[col*32+j]-e[j*32+row]*e[j*32+col];
  int want=row==col?1-2*((row>>3)&1):0;if(z!=want)atomicAdd(out,1u);
  // Deliberately remove E. Then [E,E^T] cannot equal H on any diagonal.
  if(want)atomicAdd(out+2,1u);
 }
}
__global__ void certify(const Case*cases,Result*out,uint32_t count,bool mutation){
 uint32_t id=threadIdx.x;if(id>=count)return;Case c=cases[id];Result r{};int n=17-2*c.q;
 r.largest_effective_h=-99;
 if(c.kind==0){
  // Joint kernel of wedging all sixteen positive-first spinors.
  if(n>=16)for(int free=-1;free<=1;free+=2)if(32-n+free==c.l1)++r.admissible_saturation_blocks;
  r.injective=!r.admissible_saturation_blocks;
  r.psi_bound=2*c.q+3;r.torsion_bound=2*c.q+2;r.witness_weight=c.l1+1;
  if(r.witness_weight<=r.psi_bound||(c.q&&r.witness_weight-1<=r.torsion_bound))++r.bad;
 }else{
  // Joint wedge kernel fills all eight (++). Let k count remaining (+-).
  // The active e2 sl2 acts on the negative-first exterior sector and free S.
  // Its H eigenvalue is lambda_2 - 8 + k. Negative H has no highest vector.
  for(int k=0;k<=8;++k){int rest=n-8-k;if(rest<0||rest>16)continue;
   for(int free=-1;free<=1;free+=2)if(16-n+2*k+free==c.l1){
    ++r.admissible_saturation_blocks;int h=(mutation?16:c.l2)-8+k;
    r.largest_effective_h=max(r.largest_effective_h,h);}}
  r.injective=r.largest_effective_h<0;
  r.psi_bound=2*c.q+4;r.torsion_bound=2*c.q+2;r.witness_weight=c.l1+c.l2+2;
  if(r.witness_weight<=r.psi_bound||r.witness_weight-2<=r.torsion_bound)++r.bad;
 }
 if(!r.injective)++r.bad;out[id]=r;
}
// Equivariant contraction models for the A, B, C Cartan products have
// highest outputs e0^2, e0 sym e2, e2^2, times (p dot e0)^q. Evaluate F.
__global__ void highest_curvature(uint32_t*out){uint32_t kind=blockIdx.x;if(threadIdx.x||kind>=3)return;
 int64_t s[66]{};for(uint32_t k=0;k<66;++k){uint8_t powers[11];unrank_comp(2,k,powers);
  if((kind==0&&powers[0]==2)||(kind==1&&powers[0]==1&&powers[2]==1)||(kind==2&&powers[2]==2))s[k]=1;}
 auto pairing=binding::add(binding::scale(binding::join(0,0),-1),binding::join(1,0));
 if(pairing.re||pairing.im!=2)atomicAdd(out,1u);
 for(uint32_t row=0;row<3025;++row){uint32_t a,b,c,d;binding::pairaxes(row/55,a,b);binding::pairaxes(row%55,c,d);binding::Z z{};
  if(a<2&&c<2)z=binding::add(z,binding::hval(s,b,d));
  if(a<2&&d<2)z=binding::add(z,binding::scale(binding::hval(s,b,c),-1));
  if(b<2&&c<2)z=binding::add(z,binding::scale(binding::hval(s,a,d),-1));
  if(b<2&&d<2)z=binding::add(z,binding::hval(s,a,c));
  if(z.re||z.im)++out[1+kind];}
}
}
int main(int argc,char**argv){using namespace leading;try{
 if(argc!=3)throw std::runtime_error("usage: ph_leading_bound PLAN.tsv OUTPUT.json");
 std::ifstream plan(argv[1]);std::vector<Case>cases;Case c{};while(plan>>c.q>>c.kind>>c.columns>>c.l1>>c.l2)cases.push_back(c);
 if(cases.size()!=11)throw std::runtime_error("case count");auto*dc=al<Case>(cases.size());ck(cudaMemcpy(dc,cases.data(),cases.size()*sizeof(Case),cudaMemcpyHostToDevice),"case upload");
 auto*dr=al<Result>(cases.size());auto*dm=al<Result>(cases.size());auto*root=al<uint32_t>(3);auto*curv=al<uint32_t>(4);
 ck(cudaMemset(root,0,12),"root clear");ck(cudaMemset(curv,0,16),"curvature clear");
 root_audit<<<1,128>>>(root);certify<<<1,32>>>(dc,dr,cases.size(),false);certify<<<1,32>>>(dc,dm,cases.size(),true);highest_curvature<<<3,1>>>(curv);
 std::vector<Result>r(cases.size()),mut(cases.size());uint32_t hr[3]{},hc[4]{};
 ck(cudaMemcpy(r.data(),dr,r.size()*sizeof(Result),cudaMemcpyDeviceToHost),"results");ck(cudaMemcpy(mut.data(),dm,mut.size()*sizeof(Result),cudaMemcpyDeviceToHost),"mutations");
 ck(cudaMemcpy(hr,root,12,cudaMemcpyDeviceToHost),"root audit");ck(cudaMemcpy(hc,curv,16,cudaMemcpyDeviceToHost),"curvature witnesses");
 if(hr[0]||hr[1]!=16||hr[2]!=32||hc[0]||!hc[1]||!hc[2]||!hc[3])throw std::runtime_error("representation gate");
 uint32_t mutations=0;for(size_t i=0;i<r.size();++i){if(r[i].bad)throw std::runtime_error("leading-channel gate");if(cases[i].kind&&mut[i].bad)++mutations;}
 if(mutations!=7)throw std::runtime_error("saturation mutation gate");
 std::ofstream o(std::string(argv[2])+".tmp");o<<"{\"schema\":\"ph-leading-channel-bound-v1\",\"passed\":true,\"root_residuals\":0,\"e2_root_nonzeros\":16,\"zero_root_mutation_failures\":32,\"saturation_mutations_detected\":"<<mutations<<",\"highest_curvature_nonzeros\":["<<hc[1]<<","<<hc[2]<<","<<hc[3]<<"],\"cases\":[";
 for(size_t i=0;i<r.size();++i){auto v=r[i];auto c=cases[i];o<<(i?",":"")<<"{\"q\":"<<c.q<<",\"kind\":"<<c.kind<<",\"columns\":"<<c.columns<<",\"first_two_highest_weights\":["<<c.l1<<","<<c.l2<<"],\"saturation_blocks\":"<<v.admissible_saturation_blocks<<",\"max_effective_H_if_saturated\":"<<v.largest_effective_h<<",\"highest_creation_injective\":true,\"witness_weight\":"<<v.witness_weight<<",\"gravitino_weight_bound\":"<<v.psi_bound<<",\"preceding_Ph_torsion_weight_bound\":"<<v.torsion_bound<<"}";}
 o<<"],\"boundary\":\"Weight and highest-vector argument for listed Cartan channels; multiplicity and triangularity are separately bound by the runner inventory. No full differential or irreducibility claim.\"}\n";
 o.close();if(!o||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("publish");std::cout<<"passed=true listed_leading_channels=11\n";return 0;
 }catch(std::exception const&e){std::cerr<<"PH_LEADING_BOUND_FAIL "<<e.what()<<"\n";return 1;}}
