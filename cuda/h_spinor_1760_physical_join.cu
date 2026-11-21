// Join the Lorentz-module projector to the source-pinned Majorana convention.
#define main embedded_1760_projector_main
#include "h_spinor_1760_projector.cu"
#undef main
namespace physical_join {
struct Data {Z basis[1024],inverse2[1024];int8_t gm[11*1024],charge[1024];
 Step steps[11*32];uint32_t bad,pairs,inverse_bad,clifford_bad,bilinear_bad,
 bare_gamma_differences,projector_bad,gamma_bad,trace_bad,omitted_wick_bad;
 unsigned long long trace_numerator;};
__device__ int eta(uint32_t a){return a?1:-1;}
__device__ bool nz(Z z){return z.re||z.im;}
__device__ Step word(uint32_t f,bool charge){Step r{f,{1,0}};
 for(int a=charge?9:10;a>=int(charge?1:2);a-=2){auto g=gamma(a,r.to);r.to=g.to;r.value=mul(g.value,r.value);}return r;}
__global__ void basis(Data*d){if(blockIdx.x||threadIdx.x)return;bool used[32]{};uint32_t c=0;
 for(uint32_t f=0;f<32;++f)if(!used[f]){auto b=word(f,false);auto back=word(b.to,false);
  if(b.to<=f||b.value.im||abs(b.value.re)!=1||back.to!=f||back.value.re!=b.value.re||back.value.im){++d->bad;return;}
  uint32_t s=b.to;int sign=b.value.re;used[f]=used[s]=true;
  d->basis[f*32+c]={1,0};d->basis[s*32+c]={sign,0};d->inverse2[c*32+f]={1,0};d->inverse2[c*32+s]={sign,0};++c;
  d->basis[f*32+c]={0,1};d->basis[s*32+c]={0,-sign};d->inverse2[c*32+f]={0,-1};d->inverse2[c*32+s]={0,sign};++c;++d->pairs;
 }if(c!=32)++d->bad;
}
__global__ void convert(Data*d){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=12*1024)return;
 uint32_t axis=x/1024,row=(x%1024)/32,col=x%32;Z sum{};
 for(uint32_t f=0;f<32;++f){Z s=d->basis[f*32+col];if(!nz(s))continue;
  Step g=axis==11?word(f,true):gamma(axis,f);if(axis==0)g.value=mul({0,1},g.value);
  Z left=axis==11?d->basis[g.to*32+row]:d->inverse2[row*32+g.to];sum=add(sum,mul(left,mul(g.value,s)));}
 if(sum.im||sum.re%2||abs(sum.re)>2){atomicAdd(&d->bad,1u);return;}
 if(axis==11)d->charge[row*32+col]=sum.re/2;else d->gm[axis*1024+row*32+col]=sum.re/2;
}
__global__ void checks(Data*d){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;
 if(x<1024){uint32_t row=x/32,col=x%32;Z l{},r{};for(uint32_t j=0;j<32;++j){l=add(l,mul(d->inverse2[row*32+j],d->basis[j*32+col]));r=add(r,mul(d->basis[row*32+j],d->inverse2[j*32+col]));}
  if(l.re!=2*int(row==col)||l.im||r.re!=2*int(row==col)||r.im)atomicAdd(&d->inverse_bad,1u);
  if(d->charge[x]!=-d->charge[col*32+row])atomicAdd(&d->bilinear_bad,1u);}
 if(x<11*1024){uint32_t a=x/1024,row=(x%1024)/32,col=x%32;int lhs=0,rhs=0;
  for(uint32_t j=0;j<32;++j){lhs+=d->charge[row*32+j]*d->gm[a*1024+j*32+col];rhs+=d->charge[col*32+j]*d->gm[a*1024+j*32+row];}
  if(lhs!=rhs)atomicAdd(&d->bilinear_bad,1u);if(lhs!=d->gm[x])atomicAdd(&d->bare_gamma_differences,1u);}
 if(x<11*32){uint32_t a=x/32,col=x%32,count=0;Step step{};for(uint32_t row=0;row<32;++row)if(int z=d->gm[a*1024+row*32+col]){++count;step={row,{z,0}};}
  if(count!=1)atomicAdd(&d->bad,1u);d->steps[x]=step;}
 if(x<11*11*1024){uint32_t col=x%32,row=(x/32)%32,b=(x/1024)%11,a=x/(11*1024);int sum=0;
  for(uint32_t j=0;j<32;++j)sum+=d->gm[a*1024+row*32+j]*d->gm[b*1024+j*32+col]+d->gm[b*1024+row*32+j]*d->gm[a*1024+j*32+col];
  if(sum!=2*eta(a)*int(a==b&&row==col))atomicAdd(&d->clifford_bad,1u);}
}
__device__ Step gp(const Data*d,uint32_t lower,uint32_t upper,uint32_t f){auto b=d->steps[upper*32+f],a=d->steps[lower*32+b.to];return {a.to,scale(mul(a.value,b.value),eta(lower))};}
__global__ void build_physical(const Data*d,int32_t*m){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=N*N)return;
 uint32_t row=x/N,col=x%N,t=row%32,f=col%32,a,b,u,v;axes(col/32,a,b);axes(row/32,u,v);
 int z=13*int(row==col)-eta(a)*eta(u)*int(a==b&&u==v&&t==f);
 if(v==b){auto g=gp(d,u,a,f);if(g.to==t)z-=g.value.re;}
 if(a!=b&&v==a){auto g=gp(d,u,b,f);if(g.to==t)z-=g.value.re;}
 if(u==b){auto g=gp(d,v,a,f);if(g.to==t)z-=g.value.re;}
 if(a!=b&&u==a){auto g=gp(d,v,b,f);if(g.to==t)z-=g.value.re;}
 m[x]=z;
}
__device__ Z wick(uint32_t pair_id){uint32_t a,b;axes(pair_id,a,b);return mul(a?Z{1,0}:Z{0,-1},b?Z{1,0}:Z{0,-1});}
__global__ void compare_projector(const int32_t*physical,const Z*euclidean,Data*d){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=N*N)return;
 uint32_t row=x/N,col=x%N,t=row%32,f=col%32,rp=row/32,cp=col/32;Z left{},right{};
 for(uint32_t j=0;j<32;++j){Z invcol=d->inverse2[j*32+f],invrow=d->inverse2[t*32+j];
  if(nz(invcol))left=add(left,scale(invcol,physical[row*N+cp*32+j]));
  if(nz(invrow))right=add(right,mul(invrow,euclidean[(rp*32+j)*N+col]));}
 Z residual=add(mul(left,wick(cp)),scale(mul(wick(rp),right),-1));if(nz(residual))atomicAdd(&d->projector_bad,1u);
 if(nz(add(left,scale(right,-1))))atomicAdd(&d->omitted_wick_bad,1u);
 if(row==col)atomicAdd(&d->trace_numerator,(unsigned long long)(long long)physical[x]);
}
__global__ void physical_annihilation(const int32_t*m,Data*d){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;
 if(x<352*N){uint32_t col=x%N,v=(x/N)/32,t=(x/N)%32;int z=0;
  for(uint32_t a=0;a<11;++a){auto inverse=d->steps[a*32+t];uint32_t f=inverse.to;int coefficient=d->steps[a*32+f].value.re;z+=coefficient*m[(pair(a,v)*32+f)*N+col];}
  if(z)atomicAdd(&d->gamma_bad,1u);}
 if(x<32*N){uint32_t col=x%N,t=x/N;int z=0;for(uint32_t a=0;a<11;++a)z+=eta(a)*m[(pair(a,a)*32+t)*N+col];if(z)atomicAdd(&d->trace_bad,1u);}
}
}
int main(int argc,char**argv){using namespace physical_join;try{if(argc!=2)throw std::runtime_error("usage: h_spinor_physical_join OUTPUT.json");
 auto*d=alloc<Data>(1);auto*old=alloc<Stats>(1);auto*pe=alloc<Z>(N*N);auto*pm=alloc<int32_t>(N*N);ck(cudaMemset(d,0,sizeof(Data)),"join clear");ck(cudaMemset(old,0,sizeof(Stats)),"old clear");
 basis<<<1,1>>>(d);convert<<<(12*1024+255)/256,256>>>(d);checks<<<(11*11*1024+255)/256,256>>>(d);
 build<<<(N*N+255)/256,256>>>(pe,old);build_physical<<<(N*N+255)/256,256>>>(d,pm);
 compare_projector<<<(N*N+255)/256,256>>>(pm,pe,d);physical_annihilation<<<(352*N+255)/256,256>>>(pm,d);
 Data result{};ck(cudaMemcpy(&result,d,sizeof(result),cudaMemcpyDeviceToHost),"join receipt");
 if(result.bad||result.pairs!=16||result.inverse_bad||result.clifford_bad||result.bilinear_bad||!result.bare_gamma_differences||result.projector_bad||result.gamma_bad||result.trace_bad||!result.omitted_wick_bad||result.trace_numerator!=22880)throw std::runtime_error("physical join gate bad="+std::to_string(result.bad)+" projector="+std::to_string(result.projector_bad)+" gamma="+std::to_string(result.gamma_bad)+" trace="+std::to_string(result.trace_bad));
 std::ofstream payload(std::string(argv[1])+".basis.bin",std::ios::binary);payload.write("H1760MJ1",8);payload.write((char*)result.basis,sizeof(result.basis));payload.write((char*)result.inverse2,sizeof(result.inverse2));payload.write((char*)result.gm,sizeof(result.gm));payload.write((char*)result.charge,sizeof(result.charge));payload.close();if(!payload)throw std::runtime_error("basis payload");
 std::ofstream o(std::string(argv[1])+".tmp");o<<"{\"schema\":\"h-spinor-1760-physical-join-v1\",\"passed\":true,\"majorana_pairs\":16,\"basis_inverse_residuals\":0,\"Lorentz_Clifford_residuals\":0,\"charge_bilinear_residuals\":0,\"bare_gamma_substitution_differences\":"<<result.bare_gamma_differences<<",\"projector_entries_compared\":"<<N*N<<",\"projector_intertwining_residuals\":0,\"physical_gamma_projector_residuals\":0,\"physical_trace_projector_residuals\":0,\"projector_rank\":1760,\"omitted_Wick_residuals\":"<<result.omitted_wick_bad<<",\"boundary\":\"Binds the source-defined Majorana and C Gamma conventions for this Lorentz projector. Does not certify a new supercharge arrow or SUSY closure.\"}\n";
 o.close();if(!o||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("publish");std::cout<<"passed=true physical_projector_rank=1760 entries_compared="<<N*N<<"\n";return 0;
 }catch(std::exception const&e){std::cerr<<"H_SPINOR_PHYSICAL_JOIN_FAIL "<<e.what()<<"\n";return 1;}}
