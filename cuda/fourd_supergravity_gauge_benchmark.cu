// Linearized conformal-supergravity H -> (W,Wbar) benchmark in flat superspace.
// Complexified gauge parameters are independent. No compensator action is claimed.
#define main embedded_chiral_benchmark_main
#include "fourd_chiral_splitting_benchmark.cu"
#undef main
namespace supergravity4 {
struct Receipt {uint32_t fk_bad,chirality_bad,intertwining_bad,mutation_fk_nonzeros,
 rank_k[3],rank_f[3],chosen_mutation_row,bad;};
__global__ void construct(int64_t*base,int64_t*operators,int64_t*kall,int64_t*fall){
 int id=blockIdx.x,x=threadIdx.x;int64_t*w=base+id*MATRICES*CELLS,*op=operators+id*4*CELLS,*k=kall+id*4096,*f=fall+id*8192;
 int pm[4][4]={{1,0,0,1},{2,1,1,3},{1,0,0,0},{0,0,0,0}};int*p=pm[id];
 if(!x)--w[4*CELLS];__syncthreads(); // Restore the deliberate broken-Q control.
 auto*tmp=w+11*CELLS;mm(w+2*CELLS,w+3*CELLS,tmp);mm(tmp,w,op);mm(tmp,w+CELLS,op+CELLS);
 mm(w,w+CELLS,tmp);mm(tmp,w+2*CELLS,op+2*CELLS);mm(tmp,w+3*CELLS,op+3*CELLS);
 for(int z=x;z<4096;z+=256){int row=z/64,col=z%64,h=row/16,parameter=col/16,i=row%16,j=col%16,ha=h/2,hb=h%2;
  k[z]=parameter<2?(parameter==ha?w[(2+hb)*CELLS+i*16+j]:0):(parameter-2==hb?-w[ha*CELLS+i*16+j]:0);}
 int permutations[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
 for(int z=x;z<8192;z+=256){int row=z/64,col=z%64,half=row/64,type=(row%64)/16,i=row%16,h=col/16,j=col%16;
  int triple[3]={type==3?1:0,type>=2?1:0,type>=1?1:0};int64_t value=0;
  for(int perm=0;perm<6;++perm){int a=triple[permutations[perm][0]],b=triple[permutations[perm][1]],c=triple[permutations[perm][2]];
   if(!half&&c==h/2){int dot=h%2,raised=dot?p[2*a]:-p[2*a+1];value+=raised*op[b*CELLS+i*16+j];}
   if(half&&c==h%2){int undot=h/2,raised=undot?p[a]:-p[2+a];value+=raised*op[(2+b)*CELLS+i*16+j];}}
  f[z]=value;}
}
__global__ void verify(const int64_t*base,const int64_t*kall,const int64_t*fall,Receipt*out,bool mutated){
 int id=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=8192)return;auto*r=out+id;
 const int64_t*w=base+id*MATRICES*CELLS,*k=kall+id*4096,*f=fall+id*8192;int row=x/64,col=x%64;int64_t z=0;
 for(int j=0;j<64;++j)z+=f[row*64+j]*k[j*64+col];
 if(z){if(mutated)atomicAdd(&r->mutation_fk_nonzeros,1u);else atomicAdd(&r->fk_bad,1u);}if(mutated)return;
 int output=row%16,input=col%16,fc=row/16,hc=col/16;
 for(int alpha=0;alpha<2;++alpha){const int64_t*d=w+(row<64?2+alpha:alpha)*CELLS;int64_t ch=0;
  for(int j=0;j<16;++j)ch+=d[output*16+j]*f[(fc*16+j)*64+col];if(ch)atomicAdd(&r->chirality_bad,1u);}
 for(int alpha=0;alpha<4;++alpha){const int64_t*q=w+(4+alpha)*CELLS;int64_t rel=0;
  for(int j=0;j<16;++j)rel+=q[output*16+j]*f[(fc*16+j)*64+col]+f[row*64+hc*16+j]*q[j*16+input];
  if(rel)atomicAdd(&r->intertwining_bad,1u);
  if(x<4096){int64_t kr=0;for(int j=0;j<16;++j)kr+=q[output*16+j]*k[(fc*16+j)*64+col]+k[row*64+hc*16+j]*q[j*16+input];
   if(kr)atomicAdd(&r->intertwining_bad,1u);}}
}
__device__ uint32_t rank_matrix(const int64_t*m,int rows,uint32_t p){uint32_t a[8192];for(int i=0;i<rows*64;++i){int64_t z=m[i]%int64_t(p);a[i]=z<0?z+p:z;}
 uint32_t rank=0;for(int col=0;col<64;++col){uint32_t pivot=rank;while(pivot<unsigned(rows)&&!a[pivot*64+col])++pivot;if(pivot==unsigned(rows))continue;
  for(int j=0;j<64;++j){uint32_t z=a[rank*64+j];a[rank*64+j]=a[pivot*64+j];a[pivot*64+j]=z;}
  uint32_t inv=power(a[rank*64+col],p-2,p);for(uint32_t i=rank+1;i<unsigned(rows);++i){uint32_t factor=uint64_t(a[i*64+col])*inv%p;
   for(int j=col;j<64;++j)a[i*64+j]=(uint64_t(a[i*64+j])+p-uint64_t(factor)*a[rank*64+j]%p)%p;}++rank;}
 return rank;
}
__global__ void ranks(const int64_t*k,const int64_t*f,Receipt*r){int id=blockIdx.x,lane=threadIdx.x;if(lane>=3)return;
 uint32_t p=lane==0?1073741783u:lane==1?1073741723u:1073741719u;
 r[id].rank_k[lane]=rank_matrix(k+id*4096,64,p);r[id].rank_f[lane]=rank_matrix(f+id*8192,128,p);
}
__global__ void mutate(int64_t*k,const int64_t*f,Receipt*r){int id=blockIdx.x;if(threadIdx.x||id==3)return;
 for(int x=0;x<8192;++x)if(f[id*8192+x]){uint32_t field=x%64;r[id].chosen_mutation_row=field;++k[id*4096+field*64];return;}++r[id].bad;
}
}
int main(int argc,char**argv){using namespace supergravity4;try{if(argc!=2)throw std::runtime_error("usage: fourd_supergravity_gauge_benchmark OUTPUT.json");
 auto*base=alloc<int64_t>(4*MATRICES*CELLS);auto*br=alloc<Result>(4);ck(cudaMemset(br,0,4*sizeof(Result)),"base clear");benchmark<<<4,256>>>(base,br);
 auto*ops=alloc<int64_t>(4*4*CELLS);auto*k=alloc<int64_t>(4*4096);auto*f=alloc<int64_t>(4*8192);auto*r=alloc<Receipt>(4);ck(cudaMemset(r,0,4*sizeof(Receipt)),"receipt clear");
 construct<<<4,256>>>(base,ops,k,f);verify<<<dim3(32,4),256>>>(base,k,f,r,false);ranks<<<4,3>>>(k,f,r);mutate<<<4,1>>>(k,f,r);verify<<<dim3(32,4),256>>>(base,k,f,r,true);
 Receipt h[4]{};Result baseline[4]{};ck(cudaMemcpy(h,r,sizeof(h),cudaMemcpyDeviceToHost),"receipt");ck(cudaMemcpy(baseline,br,sizeof(baseline),cudaMemcpyDeviceToHost),"baseline receipt");
 for(auto v:baseline)if(v.bad||v.algebra_residuals||v.chirality_residuals||v.invariance_residuals||v.projector_residuals)throw std::runtime_error("underlying superspace benchmark failed");
 for(int i=0;i<4;++i){auto v=h[i];if(v.bad||v.fk_bad||v.chirality_bad||v.intertwining_bad||(i<3&&!v.mutation_fk_nonzeros))throw std::runtime_error("gauge benchmark gate");
  for(int q=1;q<3;++q)if(v.rank_k[q]!=v.rank_k[0]||v.rank_f[q]!=v.rank_f[0])throw std::runtime_error("rank disagreement");
  if(v.rank_k[0]+v.rank_f[0]>64)throw std::runtime_error("complex rank contradiction");
  if(i<3&&(v.rank_k[0]!=48||v.rank_f[0]!=16))throw std::runtime_error("known nonzero-momentum ranks");}
 std::ofstream o(std::string(argv[1])+".tmp");o<<"{\"schema\":\"fourd-supergravity-gauge-benchmark-v1\",\"passed\":true,\"H_dimension\":64,\"gauge_parameter_dimension\":64,\"W_plus_Wbar_dimension\":128,\"cases\":[";
 for(int i=0;i<4;++i){auto v=h[i];o<<(i?",":"")<<"{\"case\":"<<i<<",\"FK_residuals\":0,\"curvature_chirality_residuals\":0,\"graded_SUSY_intertwining_residuals\":0,\"K_ranks\":["<<v.rank_k[0]<<","<<v.rank_k[1]<<","<<v.rank_k[2]<<"],\"F_ranks\":["<<v.rank_f[0]<<","<<v.rank_f[1]<<","<<v.rank_f[2]<<"],\"middle_exactness_certified_over_Q\":"<<(v.rank_k[0]+v.rank_f[0]==64?"true":"false")<<",\"gauge_mutation_FK_nonzeros\":"<<v.mutation_fk_nonzeros<<"}";}
 o<<"],\"boundary\":\"Flat linearized conformal-supergravity prepotential and Weyl curvatures only. No Poincare compensator action, physical on-shell count, or 11D conclusion. Ranks are three-field lower bounds over Q unless exactness supplies the matching upper bound.\"}\n";
 o.close();if(!o||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("publish");std::cout<<"passed=true conformal_supergravity_FK_zero";for(auto v:h)std::cout<<" ranks="<<v.rank_k[0]<<","<<v.rank_f[0];std::cout<<"\n";return 0;
 }catch(std::exception const&e){std::cerr<<"FOURD_SUPERGRAVITY_BENCHMARK_FAIL "<<e.what()<<"\n";return 1;}}
