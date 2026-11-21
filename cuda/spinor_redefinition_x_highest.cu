// Construct the non-Cartan (11000) highest coupling in S tensor (10001).
// No Cartesian torsion normalization or Bianchi identity is asserted here.
#include "vector_parent_highest_support.cuh"
namespace vector_parent_embedding {
using namespace pa_globality_streamed_projector;
__host__ __device__ int sy_weight(int s,int a){return spin_weight(s,a);}
__device__ int sy_shift(int s,int r,int d,int*c){*c=1;return shifted_spinor(s,r,d);}
std::vector<EndpointUse> sy_endpoints(const Weight&source,const Weight&target){
 std::vector<EndpointUse> out;for(int s=0;s<32;++s){Weight w=target;for(int a=0;a<5;++a)w.value[a]-=spin_weight(s,a);Coordinate c;if(lowering_coordinate(source,w,c))out.push_back({c,uint8_t(s),0});}return out;
}
__device__ uint64_t sy_key(unsigned root,unsigned mask,unsigned s){return (uint64_t(root*32+s)<<32)|mask;}
__global__ void sy_sketch(const uint32_t*masks,const int64_t*state,uint32_t dimension,uint32_t s,uint32_t unused,uint32_t col,uint32_t rows,int64_t*out){
 unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=dimension)return;int64_t a=state[i];if(!a)return;if(a>INT64_MAX/18||a< -INT64_MAX/18){atomicAdd(&vp_arithmetic_bad,1u);return;}unsigned mask=masks[i];
 for(unsigned root=0;root<5;++root){for(int from=0;from<32;++from)if(mask&(1u<<from)){int to=shifted_spinor(from,root,1);if(to<0||(mask&(1u<<to)))continue;unsigned moved=(mask^(1u<<from))|(1u<<to);add_sketch(sy_key(root,moved,s),col,rows,a*replacement_sign(mask,from,to),out);}int to=shifted_spinor(s,root,1);if(to>=0)add_sketch(sy_key(root,mask,to),col,rows,a,out);}
}

struct Stats {unsigned bad,control,nonzero,raising_bad[5];unsigned long long normalization;};
__device__ uint64_t mag(int64_t x){return x<0?uint64_t(-(x+1))+1:uint64_t(x);}
__global__ void accumulate(const int64_t*source,uint32_t n,const int64_t*primitive,uint32_t col,int64_t*out,Stats*s){
  uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;int64_t a=source[i],b=primitive[col];
  if(!a||!b)return;if(mag(a)>uint64_t(INT64_MAX)/mag(b)){atomicAdd(&s->bad,1u);return;}
  vp_checked_add(out+i,a*b);
}
__global__ void common_divisor(const int64_t*x,uint32_t n,unsigned long long*scale,int*sign,Stats*s){
  __shared__ uint64_t d[256];uint64_t a=0;for(uint32_t i=threadIdx.x;i<n;i+=blockDim.x)a=pa_gcd(a,mag(x[i]));d[threadIdx.x]=a;__syncthreads();
  for(int step=128;step;step>>=1){if(threadIdx.x<step)d[threadIdx.x]=pa_gcd(d[threadIdx.x],d[threadIdx.x+step]);__syncthreads();}
  if(!threadIdx.x){*scale=d[0];s->normalization=d[0];*sign=1;if(!d[0]){atomicAdd(&s->bad,1u);return;}for(uint32_t i=0;i<n;++i)if(x[i]){*sign=x[i]<0?-1:1;break;}}
}
__global__ void normalize(int64_t*x,uint32_t n,const unsigned long long*scale,const int*sign,Stats*s){uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i<n&&*scale){x[i]=x[i]/int64_t(*scale)*(*sign);if(x[i])atomicAdd(&s->nonzero,1u);}}
__global__ void vector_raise(const uint32_t*masks,const int64_t*values,uint32_t n,int vector,int target,int root,const uint32_t*tm,uint32_t tn,int64_t*out){
  uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n||!values[i])return;int factor=1;if(sy_shift(vector,root,1,&factor)!=target)return;int k=find_mask(tm,tn,masks[i]);if(k>=0)vp_checked_add(out+k,values[i]*factor);else atomicAdd(&vp_arithmetic_bad,1u);
}
__global__ void count_residual(const int64_t*x,uint32_t n,unsigned*bad){uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i<n&&x[i])atomicAdd(bad,1u);}
__global__ void vector_control(Stats*s){if(threadIdx.x||blockIdx.x)return;int c=0,to=sy_shift(16,0,1,&c);if(to!=8||c!=1)atomicAdd(&s->bad,1u);if(to==8&&c!=2)atomicAdd(&s->control,1u);}
struct Candidate {const Space*space;uint32_t basis,vector,offset;};
}
int main(int argc,char**argv){using namespace vector_parent_embedding;try{
  if(argc!=6)throw std::runtime_error("usage: vector_highest SOURCE TARGET FIXTURE WIDTH OUTPUT");
  check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"blocking sync");check(cudaSetDevice(0),"device");
  const std::string source_label=argv[1],target_label=argv[2];if(target_label!="11000"||source_label!="10001")throw std::runtime_error("target scope");
  Weight source=highest_weight(source_label),target=highest_weight(target_label);auto highest=read_fixture(argv[3],uint32_t(std::stoul(argv[4])));
  BasisWorkspace workspace;initialize_workspace(workspace);auto uses=sy_endpoints(source,target);if(uses.empty())throw std::runtime_error("empty endpoint set");
  auto retained=retain_endpoint_spaces(15,source,highest,endpoint_set(uses),workspace);
  std::vector<Candidate> candidates;uint32_t counts[32]{},offsets[32]{},total=0;
  const Space*spaces[32]{};
  for(const auto&u:uses){auto at=retained.spaces.find(u.coordinate);if(at==retained.spaces.end())continue;const Space&sp=at->second;spaces[u.momentum]=&sp;counts[u.momentum]=sp.dimension;}
  for(int v=0;v<32;++v){offsets[v]=total;total+=counts[v];if(spaces[v])for(uint32_t k=0;k<spaces[v]->multiplicity;++k)candidates.push_back({spaces[v],k,uint32_t(v),offsets[v]});}
  uint32_t domain=candidates.size();if(!domain||domain>4096||!total)throw std::runtime_error("highest domain capacity");
  std::cout<<"heartbeat stage=domain columns="<<domain<<" ambient_rows="<<total<<std::endl;
  uint32_t rows=PA_ROWS;auto*sketch=allocate<int64_t>(uint64_t(domain)*rows);check(cudaMemset(sketch,0,uint64_t(domain)*rows*8),"sketch clear");
  for(uint32_t k=0;k<domain;++k){const auto&c=candidates[k];sy_sketch<<<(c.space->dimension+THREADS-1)/THREADS,THREADS>>>(c.space->masks,c.space->states+uint64_t(c.basis)*c.space->dimension,c.space->dimension,c.vector,0,k,rows,sketch);}
  unsigned arithmetic=0;check(cudaMemcpyFromSymbol(&arithmetic,vp_arithmetic_bad,4),"sketch guard");if(arithmetic)throw std::runtime_error("sketch arithmetic bound");
  uint64_t wb=(uint64_t(domain)*rows+uint64_t(domain)*domain)*4+4;void*work=allocate<uint8_t>(wb);std::vector<uint32_t>pivots(domain),modular(3*domain);SelectorStats selected{};char error[512]{};
  int rc=adynkra_q1_source_spinor_select_dense_basis(0,sketch,domain,rows,work,wb,pivots.data(),domain,modular.data(),modular.size(),&selected,nullptr,error,sizeof(error));
  if(rc||!selected.consensus||selected.pivot_count+1!=domain)throw std::runtime_error(std::string("highest selection: ")+error);cudaFree(work);cudaFree(sketch);
  auto*dm=allocate<uint32_t>(modular.size());check(cudaMemcpy(dm,modular.data(),modular.size()*4,cudaMemcpyHostToDevice),"modular kernel");auto*num=allocate<int64_t>(domain);auto*den=allocate<uint64_t>(domain);auto*primitive=allocate<int64_t>(domain);auto*invalid=allocate<uint32_t>(1);check(cudaMemset(invalid,0,4),"reconstruction guard");
  reconstruct_primitive<<<(domain+THREADS-1)/THREADS,THREADS>>>(dm,domain,1,num,den,invalid);primitive_scale<<<1,1>>>(num,den,domain,1,primitive,invalid);unsigned broken=0;check(cudaMemcpy(&broken,invalid,4,cudaMemcpyDeviceToHost),"reconstruction result");if(broken)throw std::runtime_error("rational reconstruction failed");
  auto*values=allocate<int64_t>(total);check(cudaMemset(values,0,uint64_t(total)*8),"highest clear");auto*s=allocate<Stats>(1);check(cudaMemset(s,0,sizeof(Stats)),"stats clear");
  for(uint32_t k=0;k<domain;++k){const auto&c=candidates[k];accumulate<<<(c.space->dimension+255)/256,256>>>(c.space->states+uint64_t(c.basis)*c.space->dimension,c.space->dimension,primitive,k,values+c.offset,s);}
  auto*scale=allocate<unsigned long long>(1);auto*sign=allocate<int>(1);common_divisor<<<1,256>>>(values,total,scale,sign,s);normalize<<<(total+255)/256,256>>>(values,total,scale,sign,s);
  uint64_t maximum=device_max_absolute(values,total);if(!maximum||maximum>uint64_t(INT64_MAX)/18)throw std::runtime_error("natural highest raising bound");
  auto*zero=allocate<uint32_t>(1);check(cudaMemset(zero,0,4),"column zero");
  for(uint32_t root=0;root<5;++root){std::vector<uint32_t*>tm(32);std::vector<int64_t*>res(32);uint32_t dims[32]{};
    for(int v=0;v<32;++v){Weight w=target;for(int a=0;a<5;++a)w.value[a]+=ROOTS[root][a]-sy_weight(v,a);tm[v]=build_masks(15,w,workspace,dims[v]);res[v]=allocate<int64_t>(dims[v]);check(cudaMemset(res[v],0,uint64_t(dims[v])*8),"raising clear");}
    for(int v=0;v<32;++v)if(spaces[v]){const Space&sp=*spaces[v];raise_states_into_matrix<<<(sp.dimension+THREADS-1)/THREADS,THREADS>>>(sp.masks,values+offsets[v],sp.dimension,1,tm[v],dims[v],root,zero,1,res[v]);
      for(int to=0;to<32;++to)vector_raise<<<(sp.dimension+255)/256,256>>>(sp.masks,values+offsets[v],sp.dimension,v,to,root,tm[to],dims[to],res[to]);}
    for(int v=0;v<32;++v){count_residual<<<(dims[v]+255)/256,256>>>(res[v],dims[v],s->raising_bad+root);cudaFree(tm[v]);cudaFree(res[v]);}
  }
  vector_control<<<1,1>>>(s);check(cudaGetLastError(),"highest kernels");Stats result{};check(cudaMemcpy(&result,s,sizeof(result),cudaMemcpyDeviceToHost),"stats");check(cudaMemcpyFromSymbol(&arithmetic,vp_arithmetic_bad,4),"arithmetic guard");
  bool passed=!result.bad&&!arithmetic&&result.nonzero&&result.control;for(int i=0;i<5;++i)passed&=!result.raising_bad[i];
  std::ofstream payload(std::string(argv[5])+".bin",std::ios::binary);payload.write("SPCGHI15",8);char sl[8]{},tl[8]{};std::memcpy(sl,source_label.data(),5);std::memcpy(tl,target_label.data(),5);payload.write(sl,8);payload.write(tl,8);payload.write((char*)&total,4);payload.write((char*)counts,sizeof(counts));payload.write((char*)&result,sizeof(result));
  for(int v=0;v<32;++v)if(spaces[v]){std::vector<uint32_t>m(counts[v]);std::vector<int64_t>h(counts[v]);check(cudaMemcpy(m.data(),spaces[v]->masks,uint64_t(counts[v])*4,cudaMemcpyDeviceToHost),"mask serialization");check(cudaMemcpy(h.data(),values+offsets[v],uint64_t(counts[v])*8,cudaMemcpyDeviceToHost),"highest serialization");payload.write((char*)m.data(),m.size()*4);payload.write((char*)h.data(),h.size()*8);}payload.close();
  std::vector<int64_t> pc(domain);check(cudaMemcpy(pc.data(),primitive,uint64_t(domain)*8,cudaMemcpyDeviceToHost),"primitive plan serialization");
  std::ofstream plan(std::string(argv[5])+".plan.bin",std::ios::binary);plan.write("SPCGPLN1",8);plan.write((char*)&domain,4);
  for(uint32_t k=0;k<domain;++k){const auto&c=candidates[k];const auto&word=c.space->words[c.basis].roots;uint32_t length=word.size();plan.write((char*)&c.vector,4);plan.write((char*)&length,4);plan.write((char*)word.data(),length);plan.write((char*)&pc[k],8);}plan.close();if(!plan)throw std::runtime_error("plan write");
  std::ofstream out(argv[5]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"source\":\""<<source_label<<"\",\"target\":\""<<target_label<<"\",\"candidate_columns\":"<<domain<<",\"candidate_rank\":"<<selected.pivot_count<<",\"ambient_rows\":"<<total<<",\"nonzero\":"<<result.nonzero<<",\"arithmetic_bad\":"<<arithmetic<<",\"construction_bad\":"<<result.bad<<",\"raising_bad\":[";for(int i=0;i<5;++i)out<<(i?",":"")<<result.raising_bad[i];out<<"],\"spinor_action_mutation_controls\":"<<result.control<<",\"max_abs\":"<<maximum<<",\"highest_weight_embedding_only\":true,\"full_candidate_span_independence_verified\":false,\"Bianchi_identity_verified\":false,\"Cartesian_torsion_normalization_verified\":false,\"prototype_only\":true}\n";out.close();if(!out||!payload)throw std::runtime_error("write");return passed?0:1;
}catch(const std::exception&e){std::cerr<<"SPINOR_Y_HIGHEST_FAIL "<<e.what()<<std::endl;return 1;}}
