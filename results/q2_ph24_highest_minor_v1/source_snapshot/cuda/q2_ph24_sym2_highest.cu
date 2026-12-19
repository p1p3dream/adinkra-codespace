// Degree-correct q2 Ph Sym2(V) highest intertwiners including scalar and two-form calibration channels.
// Derived from the existing Sym2 carrier implementation; no Sym3 substitution.
// Natural Cartan-product ambients are used only as exact representation models.
// The host schedules immutable weight corridors and serializes accepted payloads.
#include <cuda_runtime.h>
#include "common_parent_q2_recoupler_sparse_solver.cuh"
#include <cub/cub.cuh>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#include <unistd.h>

namespace {
constexpr uint32_t T=256,SYM=66,BUCKETS=2048,SKETCHES=3,ROWS=BUCKETS*SKETCHES,MAXC=80;
struct SelectStats{uint32_t candidates,coordinates,ranks[3],pivot_count,consensus;uint64_t input_bytes,workspace_bytes;float residue_ms,elim_ms;};
extern "C" int adynkra_q1_source_spinor_select_dense_basis(int,const void*,uint32_t,uint32_t,void*,uint64_t,uint32_t*,uint32_t,uint32_t*,uint32_t,void*,void*,char*,size_t);
struct Spec{uint32_t system,candidates,nullity,mid_dim,target_kind;const char*label;};
constexpr Spec SPECS[]={
 {289,1,1,1,2,"00000"}, {291,3,1,55,2,"01000"},
 {292,8,1,1144,2,"02000"}, {296,9,1,2025,2,"21000"}, {297,3,1,935,2,"40000"}};
struct W{std::array<int,5>x{};bool operator<(W const&o)const{return x<o.x;}bool operator==(W const&o)const{return x==o.x;}};
struct Factor{uint32_t kind,degree,dim,stride;};
struct Desc{uint32_t factors,ambient;Factor f[4];int highest[5];};
struct Pair{uint32_t sym,state;};
__global__ void pair_sort_keys(const Pair*p,uint32_t n,uint64_t*k){uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i<n)k[i]=(uint64_t(p[i].sym)<<32)|p[i].state;}
struct State{std::vector<uint8_t>word;};
struct Space{W weight;uint32_t n=0;int64_t*data=nullptr;std::vector<State>states;};
struct Receipt{uint32_t invalid,free_columns[2],reconstruction_failures,exact_residuals[2],mutation_residuals[2];uint64_t common_denominators[2],maximum_accumulator,peak_bytes;};
void ck(cudaError_t e,const char*s){if(e!=cudaSuccess)throw std::runtime_error(std::string(s)+": "+cudaGetErrorString(e));}
template<class X>X*al(size_t n){X*p=nullptr;ck(cudaMalloc(&p,std::max<size_t>(n,1)*sizeof(X)),"cudaMalloc");return p;}
__host__ __device__ uint32_t choose(uint32_t n,uint32_t k){if(k>n)return 0;if(k>n-k)k=n-k;uint32_t v=1;for(uint32_t i=1;i<=k;++i)v=v*(n-k+i)/i;return v;}
__host__ __device__ int rc(int r,int a){return r<4?(a==r?2:(a==r+1?-2:0)):(a==4?2:0);}
__host__ __device__ int vw(int i,int a){if(i==10)return 0;return i/2==a?((i&1)?-2:2):0;}
__host__ __device__ void unrank_comp(uint32_t degree,uint32_t ordinal,uint8_t out[11]){uint32_t remaining=degree;uint64_t rank=ordinal;for(uint32_t axis=0;axis<10;++axis){uint32_t slots=10-axis,value=0;for(;value<=remaining;++value){uint64_t block=choose(remaining-value+slots-1,slots-1);if(rank<block)break;rank-=block;}out[axis]=value;remaining-=value;}out[10]=remaining;}
__host__ __device__ uint32_t rank_comp(uint32_t degree,const uint8_t powers[11]){uint32_t remaining=degree;uint64_t rank=0;for(uint32_t axis=0;axis<10;++axis){uint32_t slots=10-axis;for(uint32_t value=0;value<powers[axis];++value)rank+=choose(remaining-value+slots-1,slots-1);remaining-=powers[axis];}return rank;}
__host__ __device__ uint32_t unrank_mask(uint32_t rank,uint32_t degree){uint32_t mask=0,next=0;for(uint32_t slot=0;slot<degree;++slot){for(uint32_t x=next;x<11;++x){uint32_t block=choose(10-x,degree-slot-1);if(rank<block){mask|=1u<<x;next=x+1;break;}rank-=block;}}return mask;}
__host__ __device__ uint32_t rank_mask(uint32_t mask,uint32_t degree){uint32_t rank=0,left=degree;for(uint32_t x=0;x<11&&left;++x){if(mask&(1u<<x))--left;else rank+=choose(10-x,left-1);}return rank;}
__device__ int shift_vec(int index,int root,int dir,int*factor){int wanted[5];for(int a=0;a<5;++a)wanted[a]=vw(index,a)+dir*rc(root,a);for(int j=0;j<11;++j){bool ok=true;for(int a=0;a<5;++a)ok&=vw(j,a)==wanted[a];if(ok){*factor=(root==4&&index==10)?2:1;return j;}}return-1;}
__device__ int shift_spin(int index,int root,int dir){int wanted[5];for(int a=0;a<5;++a)wanted[a]=(((index>>(4-a))&1)?-1:1)+dir*rc(root,a);for(int j=0;j<32;++j){bool ok=true;for(int a=0;a<5;++a)ok&=((((j>>(4-a))&1)?-1:1)==wanted[a]);if(ok)return j;}return-1;}
__device__ int replace_sign(uint32_t mask,int from,int to){int lo=min(from,to),hi=max(from,to);uint32_t q=hi==lo+1?0u:(((1u<<hi)-1u)^((1u<<(lo+1))-1u));return(__popc(mask&q)&1)?-1:1;}
__device__ bool safe_add(int64_t*address,int64_t value,uint32_t*overflow){auto*p=reinterpret_cast<unsigned long long*>(address);unsigned long long old=*p;for(;;){int64_t current=int64_t(old);if((value>0&&current>INT64_MAX-value)||(value<0&&current<INT64_MIN-value)){atomicAdd(overflow,1u);return false;}unsigned long long next=static_cast<unsigned long long>(current+value);unsigned long long seen=atomicCAS(p,old,next);if(seen==old)return true;old=seen;}}
__device__ bool safe_mul(int64_t a,int64_t b,int64_t*out,uint32_t*overflow);
__global__ void seed_highest(Desc d,int64_t*out){if(blockIdx.x||threadIdx.x)return;uint32_t coord=0;for(uint32_t z=0;z<d.factors;++z){Factor f=d.f[z];uint32_t q=0;if(f.kind==0){uint8_t p[11]={};p[0]=f.degree;q=rank_comp(f.degree,p);}else if(f.kind==1){uint32_t m=0;for(uint32_t i=0;i<f.degree;++i)m|=1u<<(2*i);q=rank_mask(m,f.degree);}coord+=q*f.stride;}out[coord]=1;}
template<int DIR> __global__ void act_natural(Desc d,const int64_t*src,int64_t*dst,uint32_t root,uint32_t*overflow){uint32_t coord=blockIdx.x*blockDim.x+threadIdx.x;if(coord>=d.ambient)return;int64_t c=src[coord];if(!c)return;for(uint32_t z=0;z<d.factors;++z){Factor f=d.f[z];uint32_t ord=(coord/f.stride)%f.dim;if(f.kind==0){uint8_t p[11];unrank_comp(f.degree,ord,p);for(int from=0;from<11;++from)if(p[from]){int fac=1,to=shift_vec(from,root,DIR,&fac);if(to<0)continue;uint8_t q[11];for(int i=0;i<11;++i)q[i]=p[i];--q[from];int mono=q[to]+1;++q[to];uint32_t no=rank_comp(f.degree,q),next=coord+(no-ord)*f.stride;int64_t value=0;if(safe_mul(c,int64_t(fac)*mono,&value,overflow))safe_add(dst+next,value,overflow);}}else if(f.kind==1){uint32_t m=unrank_mask(ord,f.degree);for(int from=0;from<11;++from)if(m>>from&1u){int fac=1,to=shift_vec(from,root,DIR,&fac);if(to<0||(m>>to&1u))continue;uint32_t nm=(m^(1u<<from))|(1u<<to),no=rank_mask(nm,f.degree),next=coord+(no-ord)*f.stride;int64_t value=0;if(safe_mul(c,int64_t(fac)*replace_sign(m,from,to),&value,overflow))safe_add(dst+next,value,overflow);}}else{int to=shift_spin(ord,root,DIR);if(to>=0){uint32_t next=coord+(uint32_t(to)-ord)*f.stride;safe_add(dst+next,c,overflow);}}}}
__global__ void scan_nz(const int64_t*x,uint64_t n,unsigned*count,unsigned long long*maximum){uint64_t i=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;int64_t v=x[i];if(v){atomicAdd(count,1u);uint64_t a=v<0?uint64_t(-(v+1))+1:uint64_t(v);atomicMax(maximum,a);}}
W highest(std::string l){W w;for(int a=0;a<5;++a){for(int j=a;j<4;++j)w.x[a]+=2*(l[j]-'0');w.x[a]+=l[4]-'0';}return w;}
W target_high(uint32_t kind){if(kind==0)return W{{2,2,2,0,0}};if(kind==1)return W{{3,1,1,1,1}};return W{{4,0,0,0,0}};}
W subroot(W w,int root){for(int a=0;a<5;++a)w.x[a]-=rc(root,a);return w;}
bool coords(W upper,W lower,std::array<int,5>&out){int prev=0;for(int a=0;a<5;++a){int n=upper.x[a]-lower.x[a]+2*prev;if(n<0||(n&1))return false;out[a]=n/2;prev=out[a];}return true;}
W sym_weight(uint32_t ordinal){uint8_t p[11];unrank_comp(2,ordinal,p);W w;for(int v=0;v<11;++v)for(int a=0;a<5;++a)w.x[a]+=int(p[v])*vw(v,a);return w;}
Desc descriptor(std::string label){Desc d{};W h=highest(label);for(int a=0;a<5;++a)d.highest[a]=h.x[a];uint32_t stride=1;auto add=[&](uint32_t kind,uint32_t degree,uint32_t dim){d.f[d.factors++]={kind,degree,dim,stride};stride*=dim;};int a1=label[0]-'0';if(a1)add(0,a1,choose(10+a1,a1));for(int n=0;n<label[1]-'0';++n)add(1,2,55);for(int n=0;n<label[2]-'0';++n)add(1,3,165);for(int n=0;n<label[3]-'0';++n)add(1,4,330);for(int n=0;n<label[4]-'0';++n)add(2,1,32);d.ambient=stride;return d;}
void free_space(Space&s){cudaFree(s.data);s.data=nullptr;}
Space select_group(Desc d,W weight,std::vector<std::tuple<Space*,uint32_t,uint32_t,std::vector<uint8_t>>> refs,uint32_t*overflow,uint64_t&peak){std::sort(refs.begin(),refs.end(),[](auto const&a,auto const&b){return std::get<3>(a)<std::get<3>(b);});refs.erase(std::unique(refs.begin(),refs.end(),[](auto const&a,auto const&b){return std::get<3>(a)==std::get<3>(b);}),refs.end());uint32_t n=refs.size();int64_t*cand=al<int64_t>(uint64_t(n)*d.ambient);ck(cudaMemset(cand,0,uint64_t(n)*d.ambient*8),"clear weight candidates");for(uint32_t i=0;i<n;++i){auto[parent,basis,root,word]=refs[i];act_natural<-1><<<(d.ambient+T-1)/T,T>>>(d,parent->data+uint64_t(basis)*d.ambient,cand+uint64_t(i)*d.ambient,root,overflow);}uint64_t wb=(uint64_t(n)*d.ambient+uint64_t(n)*n)*4+4;void*ws=al<uint8_t>(wb);std::vector<uint32_t>piv(n);SelectStats st{};char err[512]{};int rc0=adynkra_q1_source_spinor_select_dense_basis(0,cand,n,d.ambient,ws,wb,piv.data(),n,nullptr,0,&st,nullptr,err,sizeof(err));if(rc0||!st.consensus)throw std::runtime_error(std::string("weight selector failed ")+err);Space out;out.weight=weight;out.n=st.pivot_count;out.data=al<int64_t>(uint64_t(out.n)*d.ambient);for(uint32_t i=0;i<out.n;++i){uint32_t q=piv[i];ck(cudaMemcpy(out.data+uint64_t(i)*d.ambient,cand+uint64_t(q)*d.ambient,uint64_t(d.ambient)*8,cudaMemcpyDeviceToDevice),"retain state");out.states.push_back({std::get<3>(refs[q])});}peak=std::max<uint64_t>(peak,uint64_t(n)*d.ambient*8+wb);cudaFree(cand);cudaFree(ws);return out;}
std::map<W,Space> endpoint_carrier(const Spec&s,Desc d,uint32_t*overflow,uint64_t&peak,uint32_t&spaces,uint32_t&maxcand){W hi=highest(s.label),target=target_high(s.target_kind);std::set<W>needed;uint32_t maxdepth=0;for(uint32_t sym=0;sym<SYM;++sym){W sw=sym_weight(sym),want=target;for(int a=0;a<5;++a)want.x[a]-=sw.x[a];std::array<int,5>c;if(coords(hi,want,c)){needed.insert(want);maxdepth=std::max<uint32_t>(maxdepth,std::accumulate(c.begin(),c.end(),0));}}
 Space initial;initial.weight=hi;initial.n=1;initial.data=al<int64_t>(d.ambient);ck(cudaMemset(initial.data,0,uint64_t(d.ambient)*8),"clear highest");seed_highest<<<1,1>>>(d,initial.data);initial.states.push_back({{}});std::map<W,Space>cur;cur.emplace(hi,std::move(initial));std::map<W,Space>retained;for(uint32_t depth=0;depth<=maxdepth;++depth){spaces+=cur.size();for(auto&[w,sp]:cur)if(needed.count(w)){Space copy;copy.weight=w;copy.n=sp.n;copy.states=sp.states;copy.data=al<int64_t>(uint64_t(sp.n)*d.ambient);ck(cudaMemcpy(copy.data,sp.data,uint64_t(sp.n)*d.ambient*8,cudaMemcpyDeviceToDevice),"retain endpoint");retained.emplace(w,std::move(copy));}if(depth==maxdepth)break;std::map<W,std::vector<std::tuple<Space*,uint32_t,uint32_t,std::vector<uint8_t>>>>groups;for(auto&[w,sp]:cur)for(uint32_t root=0;root<5;++root){W nw=subroot(w,root);std::array<int,5>hc;bool at_depth=coords(hi,nw,hc)&&uint32_t(std::accumulate(hc.begin(),hc.end(),0))==depth+1;if(!at_depth)continue;bool relevant=false;for(auto const&need:needed){std::array<int,5>rem;if(coords(nw,need,rem)){relevant=true;break;}}if(!relevant)continue;for(uint32_t b=0;b<sp.n;++b){auto word=sp.states[b].word;word.push_back(root+1);groups[nw].push_back({&sp,b,root,std::move(word)});}}
 std::map<W,Space>next;for(auto&[w,refs]:groups){maxcand=std::max<uint32_t>(maxcand,refs.size());Space z=select_group(d,w,std::move(refs),overflow,peak);if(z.n)next.emplace(w,std::move(z));else free_space(z);}for(auto&[w,sp]:cur)free_space(sp);cur=std::move(next);if(depth%4==0)std::cout<<"heartbeat system="<<s.system<<" stage=endpoint depth="<<depth<<"/"<<maxdepth<<" active="<<cur.size()<<" retained="<<retained.size()<<"\n"<<std::flush;}for(auto&[w,sp]:cur)free_space(sp);return retained;}
__device__ uint64_t mix(uint64_t x){x^=x>>30;x*=0xbf58476d1ce4e5b9ull;x^=x>>27;x*=0x94d049bb133111ebull;return x^(x>>31);}
__device__ void emit_sketch(uint64_t row,uint32_t col,int64_t v,int64_t*out){if(!v)return;for(uint32_t s=0;s<SKETCHES;++s){uint64_t h=mix(row+0x9e3779b97f4a7c15ull*(s+1));uint32_t b=h&(BUCKETS-1);atomicAdd(reinterpret_cast<unsigned long long*>(out+uint64_t(col)*ROWS+s*BUCKETS+b),static_cast<unsigned long long>((h>>63)?-v:v));}}
__global__ void mark_pairs(const int*weights,uint32_t weight_count,const int*target,Pair*raw,uint8_t*flags){uint32_t x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=SYM*weight_count)return;uint32_t sym=x/weight_count,w=x%weight_count;int wanted[5],sw[5]={};for(int a=0;a<5;++a)wanted[a]=target[a];uint8_t p[11];unrank_comp(2,sym,p);for(int v=0;v<11;++v)for(int a=0;a<5;++a)sw[a]+=int(p[v])*vw(v,a);for(int a=0;a<5;++a)wanted[a]-=sw[a];bool ok=true;for(int a=0;a<5;++a)ok&=weights[5*w+a]==wanted[a];flags[x]=ok;raw[x]={sym,w};}
__global__ void expand_pairs(const Pair*compact,uint32_t compact_n,const uint32_t*offsets,const uint32_t*counts,Pair*out,uint32_t*out_count){uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=compact_n)return;uint32_t base=offsets[compact[i].state],n=counts[compact[i].state],at=atomicAdd(out_count,n);for(uint32_t b=0;b<n;++b)out[at+b]={compact[i].sym,base+b};}
__global__ void count_raise_entries(Desc d,const Pair*pairs,uint32_t cols,const int64_t*states,unsigned long long*out){
  uint64_t flat=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x,total=uint64_t(cols)*d.ambient;
  if(flat>=total)return;
  uint32_t col=flat/d.ambient,k=flat%d.ambient;
  if(!states[uint64_t(pairs[col].state)*d.ambient+k])return;
  uint64_t local=0;uint8_t n[11];unrank_comp(2,pairs[col].sym,n);
  for(uint32_t root=0;root<5;++root){
    for(int from=0;from<11;++from)if(n[from]){int fac=1;if(shift_vec(from,root,1,&fac)>=0)++local;}
    for(uint32_t fslot=0;fslot<d.factors;++fslot){
      Factor f=d.f[fslot];uint32_t ord=(k/f.stride)%f.dim;
      if(f.kind==0){
        uint8_t p[11];unrank_comp(f.degree,ord,p);
        for(int from=0;from<11;++from)if(p[from]){int fac=1;if(shift_vec(from,root,1,&fac)>=0)++local;}
      }else if(f.kind==1){
        uint32_t m=unrank_mask(ord,f.degree);
        for(int from=0;from<11;++from)if(m>>from&1u){int fac=1,to=shift_vec(from,root,1,&fac);if(to>=0&&!(m>>to&1u))++local;}
      }else if(shift_spin(ord,root,1)>=0)++local;
    }
  }
  if(local)atomicAdd(out,local);
}
__device__ uint64_t mag64(int64_t v){return v<0?uint64_t(-(v+1))+1:uint64_t(v);}
__device__ bool safe_mul(int64_t a,int64_t b,int64_t*out,uint32_t*overflow){uint64_t aa=mag64(a),bb=mag64(b);if(bb&&aa>uint64_t(INT64_MAX)/bb){atomicAdd(overflow,1u);*out=0;return false;}*out=a*b;return true;}
template<bool EXACT> __device__ void emit_value(uint64_t row,uint32_t col,int64_t value,int64_t*out,uint32_t*overflow){if(EXACT)safe_add(out+row,value,overflow);else emit_sketch(row,col,value,out);}
template<bool EXACT> __global__ void raise_pairs(Desc d,const Pair*pairs,uint32_t cols,const int64_t*states,const int64_t*primitive,uint32_t copy,uint32_t mutate,int64_t*out,uint32_t*overflow){uint64_t flat=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x,total=uint64_t(cols)*d.ambient;if(flat>=total)return;uint32_t col=flat/d.ambient,k=flat%d.ambient;int64_t c=states[uint64_t(pairs[col].state)*d.ambient+k];if(!c)return;int64_t scale=EXACT?(primitive[uint64_t(copy)*cols+col]+((mutate&&col==0)?1:0)):1;if(!scale)return;if(!safe_mul(c,scale,&c,overflow))return;uint32_t sym=pairs[col].sym;uint8_t n[11];unrank_comp(2,sym,n);for(uint32_t root=0;root<5;++root){for(int from=0;from<11;++from)if(n[from]){int fac=1,to=shift_vec(from,root,1,&fac);if(to<0)continue;uint8_t moved[11];for(int a=0;a<11;++a)moved[a]=n[a];--moved[from];int mono=moved[to]+1;++moved[to];uint32_t ns=rank_comp(2,moved);int64_t z=0;if(safe_mul(c,int64_t(fac)*mono,&z,overflow))emit_value<EXACT>((uint64_t(root)*SYM+ns)*d.ambient+k,col,z,out,overflow);}for(uint32_t fslot=0;fslot<d.factors;++fslot){Factor f=d.f[fslot];uint32_t ord=(k/f.stride)%f.dim;if(f.kind==0){uint8_t p[11];unrank_comp(f.degree,ord,p);for(int from=0;from<11;++from)if(p[from]){int fac=1,to=shift_vec(from,root,1,&fac);if(to<0)continue;uint8_t q[11];for(int a=0;a<11;++a)q[a]=p[a];--q[from];int mono=q[to]+1;++q[to];uint32_t no=rank_comp(f.degree,q),nk=k+(no-ord)*f.stride;int64_t z=0;if(safe_mul(c,int64_t(fac)*mono,&z,overflow))emit_value<EXACT>((uint64_t(root)*SYM+sym)*d.ambient+nk,col,z,out,overflow);}}else if(f.kind==1){uint32_t m=unrank_mask(ord,f.degree);for(int from=0;from<11;++from)if(m>>from&1u){int fac=1,to=shift_vec(from,root,1,&fac);if(to<0||(m>>to&1u))continue;uint32_t nm=(m^(1u<<from))|(1u<<to),no=rank_mask(nm,f.degree),nk=k+(no-ord)*f.stride;int64_t z=0;if(safe_mul(c,int64_t(fac)*replace_sign(m,from,to),&z,overflow))emit_value<EXACT>((uint64_t(root)*SYM+sym)*d.ambient+nk,col,z,out,overflow);}}else{int to=shift_spin(ord,root,1);if(to>=0){uint32_t nk=k+(uint32_t(to)-ord)*f.stride;emit_value<EXACT>((uint64_t(root)*SYM+sym)*d.ambient+nk,col,c,out,overflow);}}}}}
__global__ void append_constraint(const int64_t*src,int64_t*dst,uint32_t cols,uint32_t constrained){uint64_t x=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x,total=uint64_t(cols)*(ROWS+1);if(x>=total)return;uint32_t c=x/(ROWS+1),r=x%(ROWS+1);dst[x]=r<ROWS?src[uint64_t(c)*ROWS+r]:(c==constrained);}
__device__ uint32_t qp(uint32_t s){return s==0?1073741783u:(s==1?1073741723u:1073741719u);}
__device__ uint32_t modi(int64_t x,uint32_t p){int64_t r=x%int64_t(p);return r<0?r+p:r;}
__device__ uint32_t powmod(uint32_t a,uint32_t e,uint32_t p){uint64_t r=1,b=a;while(e){if(e&1)r=r*b%p;b=b*b%p;e>>=1;}return r;}
__device__ uint64_t gcd64(uint64_t a,uint64_t b){while(b){uint64_t q=a%b;a=b;b=q;}return a;}
__global__ void reconstruct_rational(const uint32_t*basis,uint32_t cols,uint32_t nullity,int64_t*num,uint64_t*den,uint32_t*invalid){
  uint64_t i=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x,count=uint64_t(nullity)*cols;if(i>=count)return;
  constexpr uint64_t p0=1073741783ull,p1=1073741723ull,p2=1073741719ull,m01=1152921352135512109ull,bound=24879105234250ull;
  const uint64_t r0=basis[(i/cols*3+0)*cols+i%cols],r1=basis[(i/cols*3+1)*cols+i%cols],r2=basis[(i/cols*3+2)*cols+i%cols];
  uint64_t delta=(r1+p1-r0%p1)%p1,factor=delta*232644040ull%p1,r01=r0+p0*factor;
  uint64_t t=((r2+p2-r01%p2)%p2)*910163879ull%p2;
  unsigned __int128 modulus=(unsigned __int128)m01*p2,residue=(unsigned __int128)r01+(unsigned __int128)m01*t;
  if(!residue){num[i]=0;den[i]=1;return;}
  unsigned __int128 oldr=modulus,cr=residue;signed __int128 olds=0,cs=1;
  while(cr>bound){unsigned __int128 q=oldr/cr,nr=oldr-q*cr;signed __int128 ns=olds-(signed __int128)q*cs;oldr=cr;cr=nr;olds=cs;cs=ns;if(!cr||!cs)break;}
  signed __int128 nn=(signed __int128)cr,dd=cs;if(dd<0){nn=-nn;dd=-dd;}
  bool ok=dd>0&&nn<=(signed __int128)bound&&nn>=-(signed __int128)bound&&dd<=(signed __int128)bound;
  int64_t n=ok?int64_t(nn):0;uint64_t d=ok?uint64_t(dd):1,g=gcd64(mag64(n),d);if(g){n/=int64_t(g);d/=g;}
  for(uint32_t slot=0;slot<3&&ok;++slot){uint32_t p=qp(slot),expected=basis[(uint64_t(i/cols)*3+slot)*cols+i%cols];ok&=uint64_t(modi(n,p))*powmod(uint32_t(d%p),p-2,p)%p==expected;}
  if(!ok){atomicAdd(invalid,1u);n=0;d=1;}num[i]=n;den[i]=d;
}
__global__ void scale_primitive(const int64_t*num,const uint64_t*den,uint32_t cols,uint32_t nullity,int64_t*out,uint32_t*invalid){uint32_t copy=threadIdx.x;if(blockIdx.x||copy>=nullity)return;uint64_t lcm=1;for(uint32_t c=0;c<cols;++c){uint64_t d=den[uint64_t(copy)*cols+c];uint64_t g=gcd64(lcm,d);if(lcm/g>uint64_t(INT64_MAX)/d){atomicAdd(invalid,1u);return;}lcm=lcm/g*d;}uint64_t common=0;for(uint32_t c=0;c<cols;++c){uint64_t i=uint64_t(copy)*cols+c,scale=lcm/den[i],a=mag64(num[i]);if(a&&scale>uint64_t(INT64_MAX)/a){atomicAdd(invalid,1u);return;}out[i]=num[i]*int64_t(scale);common=gcd64(common,a*scale);}if(!common){atomicAdd(invalid,1u);return;}for(uint32_t c=0;c<cols;++c)out[uint64_t(copy)*cols+c]/=int64_t(common);for(uint32_t c=0;c<cols;++c)if(out[uint64_t(copy)*cols+c]){if(out[uint64_t(copy)*cols+c]<0)for(uint32_t k=0;k<cols;++k)out[uint64_t(copy)*cols+k]=-out[uint64_t(copy)*cols+k];break;}}
__global__ void stats(const int64_t*x,uint64_t n,unsigned*count,unsigned long long*mx){uint64_t i=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;if(i>=n)return;int64_t v=x[i];if(v)atomicAdd(count,1u);uint64_t a=v<0?uint64_t(-(v+1))+1:uint64_t(v);atomicMax(mx,a);}
struct Header{char magic[8];uint32_t version,system,mid_dim,natural_ambient,candidates,nullity,ranks[3],exact_residuals[2],mutation_residuals[2],endpoint_spaces,max_frontier_candidates;uint64_t peak_bytes;char intermediate[8],target[8];};
const Spec*find_spec(uint32_t system){for(auto const&s:SPECS)if(s.system==system)return&s;return nullptr;}
void writeout(std::string path,Header const&h,std::vector<Pair>const&p,std::vector<int64_t>const&v){std::string t=path+".tmp."+std::to_string(::getpid());std::ofstream o(t,std::ios::binary|std::ios::trunc);o.write(reinterpret_cast<const char*>(&h),sizeof(h));o.write(reinterpret_cast<const char*>(p.data()),p.size()*sizeof(Pair));o.write(reinterpret_cast<const char*>(v.data()),v.size()*8);o.flush();if(!o)throw std::runtime_error("write highest payload");o.close();if(rename(t.c_str(),path.c_str()))throw std::runtime_error("rename highest payload");}
}

int main(int argc,char**argv){try{if(argc!=3)throw std::runtime_error("usage: q2_ph24_sym2_highest SYSTEM OUTPUT");uint32_t system=std::stoul(argv[1]);auto*s=find_spec(system);if(!s)throw std::runtime_error("unsupported Ph Sym2 system");ck(cudaSetDevice(0),"device");Desc d=descriptor(s->label);uint32_t*overflow=al<uint32_t>(1);ck(cudaMemset(overflow,0,4),"overflow");uint64_t peak=0;uint32_t spaces=0,maxcand=0;auto endpoints=endpoint_carrier(*s,d,overflow,peak,spaces,maxcand);uint32_t endpoint_count=endpoints.size();std::vector<W>weights;std::vector<uint32_t>offsets,counts;std::vector<int64_t*>ptrs;uint32_t totalstates=0;for(auto&[w,sp]:endpoints){weights.push_back(w);offsets.push_back(totalstates);counts.push_back(sp.n);totalstates+=sp.n;ptrs.push_back(sp.data);}int64_t*all=al<int64_t>(uint64_t(totalstates)*d.ambient);for(uint32_t q=0;q<ptrs.size();++q)ck(cudaMemcpy(all+uint64_t(offsets[q])*d.ambient,ptrs[q],uint64_t(counts[q])*d.ambient*8,cudaMemcpyDeviceToDevice),"pack endpoints");for(auto&entry:endpoints)free_space(entry.second);endpoints.clear();ptrs.clear();std::vector<int>hw(5*weights.size());for(uint32_t q=0;q<weights.size();++q)for(int a=0;a<5;++a)hw[5*q+a]=weights[q].x[a];int*dw=al<int>(hw.size());uint32_t*doo=al<uint32_t>(offsets.size()),*dcc=al<uint32_t>(counts.size()),*paircount=al<uint32_t>(1);Pair*raw=al<Pair>(uint64_t(SYM)*weights.size()),*compact=al<Pair>(uint64_t(SYM)*weights.size()),*pairs=al<Pair>(uint64_t(SYM)*totalstates);uint8_t*flags=al<uint8_t>(uint64_t(SYM)*weights.size());ck(cudaMemcpy(dw,hw.data(),hw.size()*4,cudaMemcpyHostToDevice),"weights");ck(cudaMemcpy(doo,offsets.data(),offsets.size()*4,cudaMemcpyHostToDevice),"offsets");ck(cudaMemcpy(dcc,counts.data(),counts.size()*4,cudaMemcpyHostToDevice),"counts");W th=target_high(s->target_kind);int*dtarg=al<int>(5);ck(cudaMemcpy(dtarg,th.x.data(),20,cudaMemcpyHostToDevice),"target weight");mark_pairs<<<(uint64_t(SYM)*weights.size()+T-1)/T,T>>>(dw,weights.size(),dtarg,raw,flags);size_t tb=0;cub::DeviceSelect::Flagged(nullptr,tb,raw,flags,compact,paircount,uint64_t(SYM)*weights.size());void*temp=al<uint8_t>(tb);cub::DeviceSelect::Flagged(temp,tb,raw,flags,compact,paircount,uint64_t(SYM)*weights.size());uint32_t compact_n=0;ck(cudaMemcpy(&compact_n,paircount,4,cudaMemcpyDeviceToHost),"compact count");ck(cudaMemset(paircount,0,4),"pair count");expand_pairs<<<(compact_n+T-1)/T,T>>>(compact,compact_n,doo,dcc,pairs,paircount);uint32_t cols=0;ck(cudaMemcpy(&cols,paircount,4,cudaMemcpyDeviceToHost),"domain count");if(!cols)throw std::runtime_error("empty highest-weight domain");
// Atomic endpoint expansion has nondeterministic order. Canonicalize before
// choosing free columns so the primitive normalization and payload are stable.
uint64_t*pairkeys0=al<uint64_t>(cols),*pairkeys1=al<uint64_t>(cols);Pair*sorted_pairs=al<Pair>(cols);
pair_sort_keys<<<(cols+255)/256,256>>>(pairs,cols,pairkeys0);size_t pair_sort_bytes=0;
cub::DeviceRadixSort::SortPairs(nullptr,pair_sort_bytes,pairkeys0,pairkeys1,pairs,sorted_pairs,cols);void*pair_sort_temp=al<uint8_t>(pair_sort_bytes);
cub::DeviceRadixSort::SortPairs(pair_sort_temp,pair_sort_bytes,pairkeys0,pairkeys1,pairs,sorted_pairs,cols);cudaFree(pairs);pairs=sorted_pairs;cudaFree(pairkeys0);cudaFree(pairkeys1);cudaFree(pair_sort_temp);

 unsigned long long*entry_count=al<unsigned long long>(1);ck(cudaMemset(entry_count,0,8),"clear entry count");count_raise_entries<<<(uint64_t(cols)*d.ambient+T-1)/T,T>>>(d,pairs,cols,all,entry_count);uint64_t raw_entries=0;ck(cudaMemcpy(&raw_entries,entry_count,8,cudaMemcpyDeviceToHost),"download entry count");cudaFree(entry_count);std::cout<<"heartbeat system="<<system<<" stage=highest domain="<<cols<<" ambient="<<d.ambient<<" endpoints="<<totalstates<<" raw_raise_entries="<<raw_entries<<"\n"<<std::flush;
 std::vector<uint32_t> kernels(uint64_t(3)*cols*s->nullity);SelectStats base{};
 if(cols>2048){
   if(s->nullity!=1)throw std::runtime_error("sparse selector v1 only supports nullity one");
   Q2RecouplerDescV1 sd{};sd.factors=d.factors;sd.ambient=d.ambient;
   for(uint32_t i=0;i<4;++i)sd.factor[i]={d.f[i].kind,d.f[i].degree,d.f[i].dim,d.f[i].stride};
   for(int i=0;i<5;++i)sd.highest[i]=d.highest[i];
   Q2RecouplerSparseStatsV1 ss{};char serr[512]{};
   int src=adynkra_q2_recoupler_sparse_kernel_v1(0,sd,reinterpret_cast<const Q2RecouplerPairV1*>(pairs),cols,all,raw_entries,s->nullity,kernels.data(),kernels.size(),&ss,serr,sizeof(serr));
   if(src||ss.invalid)throw std::runtime_error(std::string("sparse highest failed ")+serr);
   base.candidates=cols;base.coordinates=ss.rows;base.pivot_count=cols-s->nullity;base.consensus=1;
   for(int i=0;i<3;++i)base.ranks[i]=ss.ranks[i];
   peak=std::max<uint64_t>(peak,ss.resident_bytes);
   std::cout<<"heartbeat system="<<system<<" stage=sparse_done rows="<<ss.rows<<" reduced_entries="<<ss.reduced_entries<<" resident="<<ss.resident_bytes<<" build_ms="<<ss.build_milliseconds<<" solve_ms="<<ss.solve_milliseconds<<"\n"<<std::flush;
 }else{
   int64_t*sketch=al<int64_t>(uint64_t(cols)*ROWS);ck(cudaMemset(sketch,0,uint64_t(cols)*ROWS*8),"sketch");
   raise_pairs<false><<<(uint64_t(cols)*d.ambient+T-1)/T,T>>>(d,pairs,cols,all,nullptr,0,0,sketch,overflow);
   uint64_t wb=(uint64_t(cols)*ROWS+uint64_t(cols)*cols)*4+4;void*ws=al<uint8_t>(wb);std::vector<uint32_t>piv(cols);char err[512]{};
   int rc0=adynkra_q1_source_spinor_select_dense_basis(0,sketch,cols,ROWS,ws,wb,piv.data(),cols,s->nullity==1?kernels.data():nullptr,s->nullity==1?kernels.size():0,&base,nullptr,err,sizeof(err));
   if(rc0||!base.consensus||base.pivot_count+s->nullity!=cols)throw std::runtime_error(std::string("highest rank failed ")+err);
   if(s->nullity==2){
     std::vector<uint8_t>used(cols);for(uint32_t i=0;i<base.pivot_count;++i)used[piv[i]]=1;std::vector<uint32_t>free;for(uint32_t i=0;i<cols;++i)if(!used[i])free.push_back(i);if(free.size()!=2)throw std::runtime_error("free column drift");
     int64_t*con=al<int64_t>(uint64_t(cols)*(ROWS+1));
     for(uint32_t q=0;q<2;++q){append_constraint<<<(uint64_t(cols)*(ROWS+1)+T-1)/T,T>>>(sketch,con,cols,free[q]);uint64_t wb2=(uint64_t(cols)*(ROWS+1)+uint64_t(cols)*cols)*4+4;void*ws2=al<uint8_t>(wb2);std::vector<uint32_t>pv(cols),kv(3*cols);SelectStats one{};rc0=adynkra_q1_source_spinor_select_dense_basis(0,con,cols,ROWS+1,ws2,wb2,pv.data(),cols,kv.data(),kv.size(),&one,nullptr,err,sizeof(err));if(rc0||!one.consensus||one.pivot_count+1!=cols)throw std::runtime_error("constrained kernel failed");std::copy(kv.begin(),kv.end(),kernels.begin()+uint64_t(q)*3*cols);cudaFree(ws2);}cudaFree(con);
   }
   cudaFree(ws);cudaFree(sketch);
 }
uint32_t*dk=al<uint32_t>(kernels.size());int64_t*primitive=al<int64_t>(uint64_t(s->nullity)*cols),*numerators=al<int64_t>(uint64_t(s->nullity)*cols);uint64_t*denominators=al<uint64_t>(uint64_t(s->nullity)*cols);uint32_t*recon_invalid=al<uint32_t>(1);ck(cudaMemset(recon_invalid,0,4),"reconstruction receipt");ck(cudaMemcpy(dk,kernels.data(),kernels.size()*4,cudaMemcpyHostToDevice),"kernels");reconstruct_rational<<<(uint64_t(s->nullity)*cols+T-1)/T,T>>>(dk,cols,s->nullity,numerators,denominators,recon_invalid);scale_primitive<<<1,s->nullity>>>(numerators,denominators,cols,s->nullity,primitive,recon_invalid);uint64_t exactn=5ull*SYM*d.ambient;int64_t*residual=al<int64_t>(exactn);unsigned*rnz=al<unsigned>(1);unsigned long long*rmax=al<unsigned long long>(1);Receipt hr{};for(uint32_t copy=0;copy<s->nullity;++copy)for(uint32_t mut=0;mut<2;++mut){ck(cudaMemset(residual,0,exactn*8),"residual clear");ck(cudaMemset(rnz,0,4),"residual count clear");ck(cudaMemset(rmax,0,8),"residual max clear");raise_pairs<true><<<(uint64_t(cols)*d.ambient+T-1)/T,T>>>(d,pairs,cols,all,primitive,copy,mut,residual,overflow);stats<<<(exactn+T-1)/T,T>>>(residual,exactn,rnz,rmax);uint32_t nz=0;uint64_t mx=0;ck(cudaMemcpy(&nz,rnz,4,cudaMemcpyDeviceToHost),"residual count");ck(cudaMemcpy(&mx,rmax,8,cudaMemcpyDeviceToHost),"residual max");if(mut)hr.mutation_residuals[copy]=nz;else hr.exact_residuals[copy]=nz;hr.maximum_accumulator=std::max(hr.maximum_accumulator,mx);}uint32_t recon_bad=0;ck(cudaMemcpy(&recon_bad,recon_invalid,4,cudaMemcpyDeviceToHost),"reconstruction receipt");hr.reconstruction_failures=recon_bad;uint32_t hover=0;ck(cudaMemcpy(&hover,overflow,4,cudaMemcpyDeviceToHost),"overflow receipt");if(hover||hr.reconstruction_failures)throw std::runtime_error("exact reconstruction overflow or failure");for(uint32_t q=0;q<s->nullity;++q)if(hr.exact_residuals[q]||(cols>1&&!hr.mutation_residuals[q]))throw std::runtime_error("exact replay or mutation failed");std::vector<Pair>hpairs(cols);std::vector<int64_t>hprimitive(uint64_t(s->nullity)*cols);ck(cudaMemcpy(hpairs.data(),pairs,cols*sizeof(Pair),cudaMemcpyDeviceToHost),"serialize pairs");ck(cudaMemcpy(hprimitive.data(),primitive,hprimitive.size()*8,cudaMemcpyDeviceToHost),"serialize primitive");Header h{};memcpy(h.magic,"ADQ2SHW1",8);h.version=1;h.system=system;h.mid_dim=s->mid_dim;h.natural_ambient=d.ambient;h.candidates=cols;h.nullity=s->nullity;for(int q=0;q<3;++q)h.ranks[q]=base.ranks[q];for(uint32_t q=0;q<s->nullity;++q){h.exact_residuals[q]=hr.exact_residuals[q];h.mutation_residuals[q]=hr.mutation_residuals[q];}h.endpoint_spaces=spaces;h.max_frontier_candidates=maxcand;h.peak_bytes=std::max<uint64_t>(peak,exactn*8);memcpy(h.intermediate,s->label,5);const char*tl=s->target_kind==0?"00100":(s->target_kind==1?"10001":"20000");memcpy(h.target,tl,5);writeout(argv[2],h,hpairs,hprimitive);std::cout<<"{\"schema\":\"adynkra-11d-q2-ph24-sym2-highest-device-v1\",\"passed\":true,\"system\":"<<system<<",\"intermediate\":\""<<s->label<<"\",\"target\":\""<<tl<<"\",\"mid_dimension\":"<<s->mid_dim<<",\"natural_ambient\":"<<d.ambient<<",\"endpoint_weight_spaces\":"<<endpoint_count<<",\"domain\":"<<cols<<",\"ranks\":["<<base.ranks[0]<<","<<base.ranks[1]<<","<<base.ranks[2]<<"],\"nullity\":"<<s->nullity<<",\"exact_residuals\":["<<hr.exact_residuals[0]<<","<<hr.exact_residuals[1]<<"],\"mutation_residuals\":["<<hr.mutation_residuals[0]<<","<<hr.mutation_residuals[1]<<"],\"carrier_weight_spaces\":"<<spaces<<",\"max_frontier_candidates\":"<<maxcand<<",\"peak_bytes\":"<<h.peak_bytes<<"}\n";return 0;
 }catch(std::exception const&e){std::cerr<<"Q2_PH24_SYM2_HIGHEST_FAIL "<<e.what()<<"\n";return 1;}}
