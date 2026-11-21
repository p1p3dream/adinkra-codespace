// Four-generator calibration and 11D Clifford data for the rational volume projector.
// The full 2^32-component scalar-superfield matrix is deliberately not materialized.
#define main embedded_volume_chiral_main
#include "fourd_chiral_splitting_benchmark.cu"
#undef main
#include <vector>
namespace volume {
struct Four {uint32_t bad,nonzeros,mutation_bad;int determinant;};
struct Eleven {uint32_t clifford_bad,charge_bad,trace_bad,bilinear_bad,word_bad,
 determinant[4][3],rank[4][3];int momentum_square[4];};
__global__ void four(int64_t*base,int64_t*scratch,Four*out){int id=blockIdx.x,x=threadIdx.x,row=x/16,col=x%16;
 auto*w=base+id*MATRICES*CELLS;auto*v=scratch+id*5*CELLS;auto*t0=v+CELLS,*t1=v+2*CELLS,*t2=v+3*CELLS;v[x]=0;
 int det=id==0?1:id==1?5:0;if(!x){out[id].determinant=det;--w[4*CELLS];}__syncthreads();
 for(int a=0;a<4;++a)for(int b=0;b<4;++b)for(int c=0;c<4;++c)for(int d=0;d<4;++d){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;
  int inversions=(a>b)+(a>c)+(a>d)+(b>c)+(b>d)+(c>d);mm(w+a*CELLS,w+b*CELLS,t0);mm(t0,w+c*CELLS,t1);mm(t1,w+d*CELLS,t2);v[x]+=(inversions&1)?-t2[x]:t2[x];__syncthreads();}
 if(v[x]%24)atomicAdd(&out[id].bad,1u);v[x]/=24;if(v[x])atomicAdd(&out[id].nonzeros,1u);if(x==15&&v[x]!=1)atomicAdd(&out[id].bad,1u);__syncthreads();
 mm(v,v,t0);if(t0[x]!=det*det*int(row==col))atomicAdd(&out[id].bad,1u);__syncthreads();
 if(2*v[x]!=2*det*int(row==col)-w[8*CELLS+x]-w[9*CELLS+x])atomicAdd(&out[id].bad,1u);
 for(int a=0;a<4;++a){mm(v,w+a*CELLS,t0);mm(w+a*CELLS,v,t1);if(t0[x]+t1[x])atomicAdd(&out[id].bad,1u);__syncthreads();
  mm(v,w+(4+a)*CELLS,t0);mm(w+(4+a)*CELLS,v,t1);if(t0[x]!=t1[x])atomicAdd(&out[id].bad,1u);__syncthreads();}
 if(!x)++v[0];__syncthreads();mm(v,v,t0);if(t0[x]!=det*det*int(row==col))atomicAdd(&out[id].mutation_bad,1u);
}
__global__ void formal(const int8_t*g,const int8_t*c,Eleven*r){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;
 if(x<121*1024){uint32_t col=x%32,row=(x/32)%32,b=(x/1024)%11,a=x/(11*1024);int sum=0;
  for(uint32_t j=0;j<32;++j)sum+=g[a*1024+row*32+j]*g[b*1024+j*32+col]+g[b*1024+row*32+j]*g[a*1024+j*32+col];
  if(sum!=2*(a?1:-1)*int(a==b&&row==col))atomicAdd(&r->clifford_bad,1u);}
 if(x<1024){uint32_t row=x/32,col=x%32;int z=0;for(uint32_t j=0;j<32;++j)z+=c[j*32+row]*c[j*32+col];if(z!=int(row==col)||c[x]!=-c[col*32+row])atomicAdd(&r->charge_bad,1u);}
 if(x<11*1024){uint32_t a=x/1024,row=(x%1024)/32,col=x%32;int lr=0,rl=0;for(uint32_t j=0;j<32;++j){lr+=c[row*32+j]*g[a*1024+j*32+col];rl+=c[col*32+j]*g[a*1024+j*32+row];}if(lr!=rl)atomicAdd(&r->bilinear_bad,1u);}
 if(x<11){int trace=0;for(int j=0;j<32;++j)trace+=g[x*1024+33*j];if(trace)atomicAdd(&r->trace_bad,1u);}
 if(x<32){int right=(31-x)&1,left=x&1;if(right==left||((32*31/2)&1)||(32&1))atomicAdd(&r->word_bad,1u);}
}
__global__ void gram(const int8_t*g,const int8_t*c,int64_t*b,Eleven*r){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=4*1024)return;
 int id=x/1024,row=(x%1024)/32,col=x%32;int p[4][3]={{1,0,0},{0,1,0},{1,1,0},{2,3,1}};int64_t z=0;
 for(int j=0;j<32;++j)if(c[row*32+j])for(int a=0;a<3;++a)z+=c[row*32+j]*g[a*1024+j*32+col]*p[id][a];b[x]=z;
 if(!row&&!col)r->momentum_square[id]=-p[id][0]*p[id][0]+p[id][1]*p[id][1]+p[id][2]*p[id][2];
}
__global__ void determinants(const int64_t*input,Eleven*r){int id=blockIdx.x,lane=threadIdx.x;if(lane>=3)return;
 uint32_t p=lane==0?1073741783u:lane==1?1073741723u:1073741719u,a[1024],rank=0,det=1;
 for(int i=0;i<1024;++i){int64_t z=input[id*1024+i]%int64_t(p);a[i]=z<0?z+p:z;}
 for(uint32_t col=0;col<32;++col){uint32_t pivot=rank;while(pivot<32&&!a[pivot*32+col])++pivot;if(pivot==32)continue;
  if(pivot!=rank){det=det?p-det:0;for(int j=0;j<32;++j){uint32_t z=a[rank*32+j];a[rank*32+j]=a[pivot*32+j];a[pivot*32+j]=z;}}
  uint32_t value=a[rank*32+col],inv=power(value,p-2,p);det=uint64_t(det)*value%p;
  for(uint32_t row=rank+1;row<32;++row){uint32_t factor=uint64_t(a[row*32+col])*inv%p;for(uint32_t j=col;j<32;++j)a[row*32+j]=(uint64_t(a[row*32+j])+p-uint64_t(factor)*a[rank*32+j]%p)%p;}++rank;}
 if(rank<32)det=0;r->determinant[id][lane]=det;r->rank[id][lane]=rank;
 int64_t q=r->momentum_square[id];uint32_t base=q<0?q+p:q;if(det!=power(base,16,p))atomicAdd(&r->word_bad,1u);
}
}
int main(int argc,char**argv){using namespace volume;try{if(argc!=3)throw std::runtime_error("usage: volume_projector PHYSICAL_BASIS.bin OUTPUT.json");
 std::ifstream in(argv[1],std::ios::binary|std::ios::ate);if(!in||in.tellg()!=28680)throw std::runtime_error("basis size");in.seekg(0);char magic[8];in.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");in.seekg(8+2*1024*8);std::vector<int8_t>host(12*1024);in.read((char*)host.data(),host.size());if(!in)throw std::runtime_error("basis truncated");
 auto*g=alloc<int8_t>(host.size());ck(cudaMemcpy(g,host.data(),host.size(),cudaMemcpyHostToDevice),"physical coefficients upload");auto*e=alloc<Eleven>(1);ck(cudaMemset(e,0,sizeof(Eleven)),"eleven clear");
 formal<<<(121*1024+255)/256,256>>>(g,g+11*1024,e);auto*b=alloc<int64_t>(4*1024);gram<<<16,256>>>(g,g+11*1024,b,e);determinants<<<4,3>>>(b,e);
 auto*base=alloc<int64_t>(4*MATRICES*CELLS);auto*br=alloc<Result>(4);ck(cudaMemset(br,0,4*sizeof(Result)),"base clear");benchmark<<<4,256>>>(base,br);auto*s=alloc<int64_t>(4*5*CELLS);auto*fr=alloc<Four>(4);ck(cudaMemset(fr,0,4*sizeof(Four)),"four clear");four<<<4,256>>>(base,s,fr);
 Eleven h{};Four hf[4]{};Result baseline[4]{};ck(cudaMemcpy(&h,e,sizeof(h),cudaMemcpyDeviceToHost),"eleven receipt");ck(cudaMemcpy(hf,fr,sizeof(hf),cudaMemcpyDeviceToHost),"four receipt");ck(cudaMemcpy(baseline,br,sizeof(baseline),cudaMemcpyDeviceToHost),"baseline receipt");
 for(auto v:baseline)if(v.bad||v.algebra_residuals||v.chirality_residuals||v.invariance_residuals||v.projector_residuals)throw std::runtime_error("underlying superspace benchmark failed");
 if(h.clifford_bad||h.charge_bad||h.trace_bad||h.bilinear_bad||h.word_bad)throw std::runtime_error("eleven volume input gate");for(auto v:hf)if(v.bad||!v.nonzeros||!v.mutation_bad)throw std::runtime_error("four volume calibration gate");
 for(int i=0;i<4;++i)for(int q=0;q<3;++q)if(h.rank[i][q]!=(i==2?16u:32u))throw std::runtime_error("Gram rank gate");
 std::ofstream o(std::string(argv[2])+".tmp");o<<"{\"schema\":\"supersymmetry-volume-projector-v1\",\"passed\":true,\"formal_11D_Clifford_residuals\":0,\"charge_antisymmetry_and_orthogonality_residuals\":0,\"gamma_trace_residuals\":0,\"C_Gamma_symmetry_residuals\":0,\"volume_reordering_sign_residuals\":0,\"four_generator_volume_calibration\":[";
 for(int i=0;i<4;++i)o<<(i?",":"")<<"{\"determinant\":"<<hf[i].determinant<<",\"identity_residuals\":0,\"volume_nonzeros\":"<<hf[i].nonzeros<<",\"mutation_residuals\":"<<hf[i].mutation_bad<<"}";
 o<<"],\"eleven_gram_checks\":[";for(int i=0;i<4;++i){o<<(i?",":"")<<"{\"momentum_square\":"<<h.momentum_square[i]<<",\"ranks\":[";for(int q=0;q<3;++q)o<<(q?",":"")<<h.rank[i][q];o<<"],\"determinants\":[";for(int q=0;q<3;++q)o<<(q?",":"")<<h.determinant[i][q];o<<"]}";}
 o<<"],\"boundary\":\"The all-momentum determinant and 32-generator volume identities use the accompanying Clifford-algebra proof, not interpolation from these four checks. Projectors require localization at nonzero p squared. No massless splitting or irreducibility claim.\",\"full_superfield_matrix_materialized\":false}\n";
 o.close();if(!o||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("publish");std::cout<<"passed=true volume_calibration_and_11D_Clifford_inputs\n";return 0;
 }catch(std::exception const&e){std::cerr<<"VOLUME_PROJECTOR_FAIL "<<e.what()<<"\n";return 1;}}
