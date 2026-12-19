// Finite null-curvature bound for the fixed-weight direct spinor parent.
// Device arithmetic checks the entire target frame, not sampled source maps.
#define Q2_PH24_PHYSICAL_JOIN_NO_MAIN
#include "q2_ph24_physical_join.cu"
namespace nullbound {
struct C {uint32_t re,im;};
struct BoundReceipt {uint32_t bad,negative,nonnegative,zero_columns;
 int source_max[9],required_min[9];uint32_t excluded[9],histogram[5];};
__device__ C multiply(C a,C b,uint32_t p){return {
 uint32_t((uint64_t(a.re)*b.re%p+p-uint64_t(a.im)*b.im%p)%p),
 uint32_t((uint64_t(a.re)*b.im+uint64_t(a.im)*b.re)%p)};}
__global__ void inspect(const int64_t*states,const int8_t*weights,const binding::Z*f,BoundReceipt*r,bool mutate){
 uint32_t t=blockIdx.x*blockDim.x+threadIdx.x;if(t>=65)return;
 bool nonzero=false,frame_nonzero=false;int first=weights[5*t];
 for(uint32_t k=0;k<66;++k)if(states[66*t+k]){
  frame_nonzero=true;if(states[66*t+k]>1000000000ll||states[66*t+k]<-1000000000ll)atomicAdd(&r->bad,1u);
  uint8_t powers[11];unrank_comp(2,k,powers);
  for(uint32_t a=0;a<5;++a){int w=0;for(uint32_t v=0;v<11;++v)w+=powers[v]*vw(v,a);
   if(w!=weights[5*t+a])atomicAdd(&r->bad,1u);}}
 if(!frame_nonzero||first<-4||first>4||(first&1)){atomicAdd(&r->bad,1u);return;}
 for(uint32_t row=0;row<3025;++row){auto z=f[t*3025+row];if(mutate&&first<0&&!row)++z.re;nonzero|=z.re||z.im;}
 atomicAdd(r->histogram+(first+4)/2,1u);
 if(first<0){atomicAdd(&r->negative,1u);if(nonzero)atomicAdd(&r->bad,1u);

 }else atomicAdd(&r->nonnegative,1u);
 if(!nonzero)atomicAdd(&r->zero_columns,1u);
}
__global__ void bounds(BoundReceipt*r){uint32_t q=threadIdx.x;if(q>8)return;
 int n=17-2*int(q);
 // Exterior weights: take positive-first states before negative-first states.
 int best=-99;for(int positive=0;positive<=16;++positive){int negative=n-positive;
  if(negative<0||negative>16)continue;
  for(int free=0;free<32;++free)best=max(best,positive-negative+1-2*((free>>4)&1));}
 r->source_max[q]=best;r->required_min[q]=2*q;r->excluded[q]=best<int(2*q);
 if(best!=1+min(n,32-n)||r->excluded[q]!=(q>=5))atomicAdd(&r->bad,1u);
}
__global__ void upload_matrix(const binding::Z*f,const int64_t*states,C*out,uint32_t rows,bool frame){
 uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3*rows*65)return;
 uint32_t lane=x/(rows*65),k=x%(rows*65),row=k/65,col=k%65,p=qp(lane);
 binding::Z z=frame?binding::Z{states[col*66+row],0}:f[col*3025+row];
 out[x]={binding::mod(z.re,p),binding::mod(z.im,p)};
}
// One cooperative block per exact field. The primes are 3 mod 4, so i^2=-1
// defines a field and the complex inverse has no nonzero zero-divisor.
__global__ void rank(C*all,uint32_t rows,uint32_t*out){
 uint32_t lane=blockIdx.x,p=qp(lane),tid=threadIdx.x;C*a=all+lane*rows*65;
 __shared__ uint32_t pivot,used;__shared__ C inv,pr[65],factors[3025];
 if(!tid)used=0;__syncthreads();
 for(uint32_t col=0;col<65;++col){
  if(!tid)pivot=rows;__syncthreads();
  for(uint32_t row=used+tid;row<rows;row+=blockDim.x){C z=a[row*65+col];if(z.re||z.im)atomicMin(&pivot,row);}
  __syncthreads();if(pivot==rows)continue;
  for(uint32_t j=tid;j<65;j+=blockDim.x){C z=a[used*65+j];a[used*65+j]=a[pivot*65+j];a[pivot*65+j]=z;}
  __syncthreads();if(!tid){C z=a[used*65+col];uint32_t norm=(uint64_t(z.re)*z.re+uint64_t(z.im)*z.im)%p;
   uint32_t ni=powmod(norm,p-2,p);inv={uint32_t(uint64_t(z.re)*ni%p),uint32_t(uint64_t(z.im?p-z.im:0)*ni%p)};}
  __syncthreads();for(uint32_t j=tid;j<65;j+=blockDim.x)pr[j]=multiply(a[used*65+j],inv,p);
  for(uint32_t row=used+1+tid;row<rows;row+=blockDim.x)factors[row]=a[row*65+col];
  __syncthreads();for(uint32_t k=tid;k<(rows-used-1)*65;k+=blockDim.x){uint32_t row=used+1+k/65,j=k%65;
   if(j<col)continue;C z=multiply(factors[row],pr[j],p),v=a[row*65+j];
   a[row*65+j]={uint32_t((uint64_t(v.re)+p-z.re)%p),uint32_t((uint64_t(v.im)+p-z.im)%p)};}
  __syncthreads();if(!tid)++used;__syncthreads();
 }
 if(!tid)out[lane]=used;
}
}
int main(int argc,char**argv){using namespace binding;using namespace nullbound;try{
 if(argc!=3)throw std::runtime_error("usage: ph_null_bound FRAME.bin OUTPUT.json");
 std::ifstream in(argv[1],std::ios::binary);FH h{};in.read((char*)&h,sizeof(h));
 if(!in||memcmp(h.magic,"ADQ2SFR1",8)||h.version!=3||h.target_dim!=65||std::string(h.target,5)!="20000")throw std::runtime_error("frame header");
 in.seekg(uint64_t(h.pair_count)*40,std::ios::cur);auto start=in.tellg();auto weights=read<int8_t>(in,325);in.seekg(start);auto target=frame(in,65,h.target_word_bytes);
 if(target.parent[0]!=UINT32_MAX||target.root[0]!=UINT32_MAX||target.div[0]!=1)throw std::runtime_error("highest normalization");
 auto*bad=al<uint32_t>(1);ck(cudaMemset(bad,0,4),"clear");auto*states=al<int64_t>(65*66);ck(cudaMemset(states,0,65*66*8),"states clear");
 Desc d=descriptor("20000");seed_highest<<<1,1>>>(d,states);
 for(uint32_t i=1;i<65;++i){if(target.parent[i]>=i||target.root[i]>=5||!target.div[i]||target.div[i]>INT64_MAX)throw std::runtime_error("frame topology");
  act_natural<-1><<<1,128>>>(d,states+66*target.parent[i],states+66*i,target.root[i],bad);divide<<<1,128>>>(states+66*i,target.div[i],bad);}
 physical_coordinates_gate<<<1,32>>>(bad);auto*f=al<Z>(65*3025);auto*dw=al<int8_t>(325);ck(cudaMemcpy(dw,weights.data(),325,cudaMemcpyHostToDevice),"weights");
 float ms[3]{};int selected=128;for(int i=0;i<3;++i){int block=128<<i;cudaEvent_t a,b;ck(cudaEventCreate(&a),"event");ck(cudaEventCreate(&b),"event");
  target_f<<<(65*3025+block-1)/block,block>>>(states,f,bad);ck(cudaEventRecord(a),"event");
  for(int rep=0;rep<3;++rep)target_f<<<(65*3025+block-1)/block,block>>>(states,f,bad);
  ck(cudaEventRecord(b),"event");ck(cudaEventSynchronize(b),"event");ck(cudaEventElapsedTime(ms+i,a,b),"elapsed");ms[i]/=3;
  if(ms[i]<ms[selected==128?0:selected==256?1:2])selected=block;cudaEventDestroy(a);cudaEventDestroy(b);}
 auto*dr=al<BoundReceipt>(1);ck(cudaMemset(dr,0,sizeof(BoundReceipt)),"receipt clear");inspect<<<1,128>>>(states,dw,f,dr,false);bounds<<<1,32>>>(dr);
 auto*dm=al<BoundReceipt>(1);ck(cudaMemset(dm,0,sizeof(BoundReceipt)),"mutation clear");inspect<<<1,128>>>(states,dw,f,dm,true);BoundReceipt mutated{};ck(cudaMemcpy(&mutated,dm,sizeof(mutated),cudaMemcpyDeviceToHost),"mutation receipt");
 auto*matrix=al<C>(3*3025*65);auto*rr=al<uint32_t>(3);uint32_t fr[3]{},cr[3]{};
 upload_matrix<<<(3*66*65+255)/256,256>>>(f,states,matrix,66,true);rank<<<3,256>>>(matrix,66,rr);ck(cudaMemcpy(fr,rr,12,cudaMemcpyDeviceToHost),"frame ranks");
 upload_matrix<<<(3*3025*65+255)/256,256>>>(f,states,matrix,3025,false);rank<<<3,256>>>(matrix,3025,rr);ck(cudaMemcpy(cr,rr,12,cudaMemcpyDeviceToHost),"curvature ranks");
 BoundReceipt r{};uint32_t hb=0;ck(cudaMemcpy(&r,dr,sizeof(r),cudaMemcpyDeviceToHost),"receipt");ck(cudaMemcpy(&hb,bad,4,cudaMemcpyDeviceToHost),"gates");
 if(r.bad||hb||r.negative!=10||r.nonnegative!=55||r.zero_columns!=10||mutated.bad!=10)throw std::runtime_error("weight support gate");
 for(int i=0;i<3;++i)if(fr[i]!=65||cr[i]!=55)throw std::runtime_error("rank gate");
 std::ofstream o(std::string(argv[2])+".tmp");o<<"{\"schema\":\"ph-null-momentum-bound-v1\",\"passed\":true,\"residuals\":0,\"target_frame_ranks\":[65,65,65],\"curvature_ranks\":[55,55,55],\"first_weight_histogram\":[";
 for(int i=0;i<5;++i)o<<(i?",":"")<<r.histogram[i];
 o<<"],\"negative_weight_kernel_dimension\":10,\"forbidden_column_mutations_detected\":10,\"target_f_kernel_ms\":["<<ms[0]<<","<<ms[1]<<","<<ms[2]<<"],\"selected_block\":"<<selected<<",\"grades\":[";
 for(int q=0;q<=8;++q)o<<(q?",":"")<<"{\"q\":"<<q<<",\"exterior_degree\":"<<17-2*q<<",\"source_first_weight_max\":"<<r.source_max[q]<<",\"minimum_source_weight_for_curvature\":"<<r.required_min[q]<<",\"null_curvature_forced_zero\":"<<(r.excluded[q]?"true":"false")<<"}";
 o<<"],\"boundary\":\"Fixed engineering weight 17, unconstrained spinor parent, Lorentz-equivariant polynomial Ph maps. Null curvature vanishing only; no global vanishing or irreducibility assertion.\"}\n";
 o.close();if(!o||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("publish");
 std::cout<<"passed=true curvature_rank=55 null_zero_grades=5,6,7,8\n";return 0;
 }catch(std::exception const&e){std::cerr<<"PH_NULL_BOUND_FAIL "<<e.what()<<"\n";return 1;}}
