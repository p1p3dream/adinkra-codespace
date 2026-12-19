// Exact 4D N=1 scalar-superfield benchmark, including the null-momentum pole.
// Fourier phases are chosen so {D_a,Dbar_b}=2p_ab and {Q_a,Qbar_b}=-2p_ab.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
namespace {
constexpr int DIM=16,CELLS=256,MATRICES=20;
struct Result {uint32_t bad,algebra_residuals,chirality_residuals,invariance_residuals,
 projector_residuals,naive_projector_commutator_nonzeros,broken_Q_residuals,
 numerator_nonzeros,chiral_constraint_ranks[3];int determinant,denominator;
 int64_t chiral_trace,antichiral_trace,linear_trace;};
void ck(cudaError_t e,const char*w){if(e!=cudaSuccess)throw std::runtime_error(std::string(w)+": "+cudaGetErrorString(e));}
template<class T>T*alloc(size_t n){T*p=nullptr;ck(cudaMalloc(&p,n*sizeof(T)),"allocate");return p;}
__device__ int create(int bit,int row,int col){if(col&(1<<bit)||row!=(col|(1<<bit)))return 0;return (__popc(unsigned(col&((1<<bit)-1)))&1)?-1:1;}
__device__ int destroy(int bit,int row,int col){if(!(col&(1<<bit))||row!=(col^(1<<bit)))return 0;return (__popc(unsigned(col&((1<<bit)-1)))&1)?-1:1;}
__device__ void mm(const int64_t*a,const int64_t*b,int64_t*c){int x=threadIdx.x,row=x/16,col=x%16;int64_t sum=0;for(int j=0;j<16;++j)sum+=a[row*16+j]*b[j*16+col];c[x]=sum;__syncthreads();}
__device__ uint32_t power(uint32_t a,uint32_t n,uint32_t p){uint32_t r=1;while(n){if(n&1)r=uint64_t(r)*a%p;a=uint64_t(a)*a%p;n>>=1;}return r;}
__device__ uint32_t constraint_rank(const int64_t*a,const int64_t*b,int lane){
 uint32_t p=lane==0?1073741783u:lane==1?1073741723u:1073741719u,w[512];
 for(int i=0;i<512;++i){int64_t z=(i<256?a[i]:b[i-256])%int64_t(p);w[i]=z<0?z+p:z;}
 uint32_t rank=0;for(int col=0;col<16;++col){uint32_t pivot=rank;while(pivot<32&&!w[pivot*16+col])++pivot;if(pivot==32)continue;
  for(int j=0;j<16;++j){uint32_t z=w[rank*16+j];w[rank*16+j]=w[pivot*16+j];w[pivot*16+j]=z;}
  uint32_t inv=power(w[rank*16+col],p-2,p);
  for(uint32_t row=rank+1;row<32;++row){uint32_t factor=uint64_t(w[row*16+col])*inv%p;for(int j=col;j<16;++j)w[row*16+j]=(uint64_t(w[row*16+j])+p-uint64_t(factor)*w[rank*16+j]%p)%p;}++rank;}
 return rank;
}
__global__ void benchmark(int64_t*workspace,Result*results){uint32_t case_id=blockIdx.x;int x=threadIdx.x,row=x/16,col=x%16;
 int matrices[4][4]={{1,0,0,1},{2,1,1,3},{1,0,0,0},{0,0,0,0}};int*p=matrices[case_id];
 int det=p[0]*p[3]-p[1]*p[2],den=4*det;Result*r=results+case_id;int64_t*w=workspace+case_id*MATRICES*CELLS;
 int64_t*d[4],*q[4];for(int i=0;i<4;++i){d[i]=w+i*CELLS;q[i]=w+(4+i)*CELLS;int value=destroy(i,row,col),extra=0;
  for(int j=0;j<2;++j)extra+=(i<2?p[2*i+j]*create(j+2,row,col):p[2*j+i-2]*create(j,row,col));d[i][x]=value+extra;q[i][x]=value-extra;}
 auto*a=w+8*CELLS;auto*b=w+9*CELLS;auto*linear=w+10*CELLS;auto*t0=w+11*CELLS;auto*t1=w+12*CELLS;auto*t2=w+13*CELLS;
 auto*s=w+14*CELLS;auto*e=w+15*CELLS;auto*injection=w+16*CELLS;auto*y=w+17*CELLS;auto*reduced=w+18*CELLS;
 if(!x){r->determinant=det;r->denominator=den;}__syncthreads();
 for(int i=0;i<4;++i)for(int j=0;j<4;++j){int expected=i<2&&j>=2?2*p[2*i+j-2]:j<2&&i>=2?2*p[2*j+i-2]:0;
  mm(d[i],d[j],t0);mm(d[j],d[i],t1);if(t0[x]+t1[x]!=expected*int(row==col))atomicAdd(&r->algebra_residuals,1u);__syncthreads();
  mm(q[i],q[j],t0);mm(q[j],q[i],t1);if(t0[x]+t1[x]!=-expected*int(row==col))atomicAdd(&r->algebra_residuals,1u);__syncthreads();
  mm(d[i],q[j],t0);mm(q[j],d[i],t1);if(t0[x]+t1[x])atomicAdd(&r->algebra_residuals,1u);__syncthreads();}
 mm(d[2],d[3],t0);mm(d[0],d[1],t1);mm(t0,t1,a);mm(t1,t0,b);a[x]=-a[x];b[x]=-b[x];linear[x]=den*int(row==col)-a[x]-b[x];__syncthreads();
 for(int k=0;k<3;++k){auto*z=k==0?a:k==1?b:linear;mm(z,z,t0);if(t0[x]!=den*z[x])atomicAdd(&r->projector_residuals,1u);__syncthreads();}
 mm(a,b,t0);mm(b,a,t1);if(t0[x]||t1[x])atomicAdd(&r->projector_residuals,1u);__syncthreads();
 for(int i=0;i<4;++i){mm(a,q[i],t0);mm(q[i],a,t1);if(t0[x]!=t1[x])atomicAdd(&r->projector_residuals,1u);__syncthreads();
  mm(i<2?d[i+2]:d[i-2],i<2?a:b,t0);if(t0[x])atomicAdd(&r->chirality_residuals,1u);__syncthreads();}
 // Polynomial chiral embedding exp(theta p bartheta) times four theta monomials.
 int64_t value=0;for(int i=0;i<2;++i)for(int j=0;j<2;++j)for(int k=0;k<16;++k)value+=p[2*i+j]*create(i,row,k)*create(j+2,k,col);s[x]=value;__syncthreads();
 mm(s,s,t0);if(t0[x]%2)atomicAdd(&r->bad,1u);e[x]=int(row==col)+s[x]+t0[x]/2;injection[x]=col<4?e[x]:0;
 if(row<4&&col<4&&injection[x]!=int(row==col))atomicAdd(&r->bad,1u);__syncthreads();
 mm(d[2],injection,t0);mm(d[3],injection,t1);if(t0[x]||t1[x])atomicAdd(&r->chirality_residuals,1u);__syncthreads();
 for(int i=0;i<4;++i){mm(q[i],injection,y);reduced[x]=row<4?y[x]:0;__syncthreads();mm(injection,reduced,t0);
  if(t0[x]!=y[x])atomicAdd(&r->invariance_residuals,1u);__syncthreads();
  mm(injection,q[i],t1);if(t1[x]!=y[x])atomicAdd(&r->naive_projector_commutator_nonzeros,1u);__syncthreads();}
 if(x<3)r->chiral_constraint_ranks[x]=constraint_rank(d[2],d[3],x);__syncthreads();
 if(!x){for(int j=0;j<16;++j){r->chiral_trace+=a[17*j];r->antichiral_trace+=b[17*j];r->linear_trace+=linear[17*j];}}
 if(a[x])atomicAdd(&r->numerator_nonzeros,1u);
 // An explicitly broken supercharge must violate its nilpotence relation.
 if(!x)++q[0][0];__syncthreads();mm(q[0],q[0],t2);if(t2[x])atomicAdd(&r->broken_Q_residuals,1u);
}
}
int main(int argc,char**argv){try{if(argc!=2)throw std::runtime_error("usage: fourd_chiral_benchmark OUTPUT.json");auto*w=alloc<int64_t>(4*MATRICES*CELLS);auto*dr=alloc<Result>(4);ck(cudaMemset(dr,0,4*sizeof(Result)),"clear");benchmark<<<4,256>>>(w,dr);Result r[4]{};ck(cudaMemcpy(r,dr,sizeof(r),cudaMemcpyDeviceToHost),"receipt");
 for(auto v:r){if(v.bad||v.algebra_residuals||v.chirality_residuals||v.invariance_residuals||v.projector_residuals||!v.naive_projector_commutator_nonzeros||!v.broken_Q_residuals||!v.numerator_nonzeros)throw std::runtime_error("benchmark identity gate");
  for(auto rank:v.chiral_constraint_ranks)if(rank!=12)throw std::runtime_error("chiral constraint rank");
  if(v.chiral_trace!=4*v.denominator||v.antichiral_trace!=4*v.denominator||v.linear_trace!=8*v.denominator)throw std::runtime_error("projector trace gate");}
 std::ofstream o(std::string(argv[1])+".tmp");o<<"{\"schema\":\"fourd-chiral-splitting-benchmark-v1\",\"passed\":true,\"cases\":[";
 for(int i=0;i<4;++i){auto v=r[i];o<<(i?",":"")<<"{\"case\":"<<i<<",\"momentum_determinant\":"<<v.determinant<<",\"projector_denominator\":"<<v.denominator<<",\"supersymmetry_algebra_residuals\":0,\"chiral_constraint_ranks\":[12,12,12],\"chiral_submodule_dimension\":4,\"chiral_invariance_residuals\":0,\"projector_identities_residuals\":0,\"rational_projector_defined\":"<<(v.denominator?"true":"false")<<",\"projector_ranks_when_defined\":"<<(v.denominator?"[4,4,8]":"null")<<",\"chiral_numerator_nonzeros\":"<<v.numerator_nonzeros<<",\"naive_component_projector_commutator_nonzeros\":"<<v.naive_projector_commutator_nonzeros<<",\"broken_supercharge_residuals\":"<<v.broken_Q_residuals<<"}";}
 o<<"],\"boundary\":\"Known scalar-superfield benchmark only. The null pole obstructs these rational projectors, not the existence of the chiral submodule and not every conceivable projector. This does not yet benchmark 4D supergravity prepotential or gauge relations.\"}\n";
 o.close();if(!o||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("publish");std::cout<<"passed=true generic_projector_ranks=4,4,8 chiral_submodule_at_null=4\n";return 0;
 }catch(std::exception const&e){std::cerr<<"FOURD_CHIRAL_BENCHMARK_FAIL "<<e.what()<<"\n";return 1;}}
