// Physical null-momentum binding for complete Sym2 Ph reciprocal tables.
// Coefficient arithmetic, frame reconstruction and comparison run on the device.
#define main ph24_highest_embedded_main
#include "q2_ph24_sym2_highest.cu"
#undef main
namespace binding {
struct FH{char magic[8];uint32_t version,system,target_dim,mid_dim,mid_ambient,product_ambient,domain,pair_count,scalar_residues[3],gram_mutations,exact_bad,overflow,cross_jobs,reciprocal_terms,null_unique,null_support,null_zero,inverse_mutations,reciprocal_identity_mutations;int64_t scalar_num;uint64_t scalar_den,inverse_denominator,peak_bytes,term_bytes,target_word_bytes,mid_word_bytes;char intermediate[8],target[8];};
struct Term {uint32_t target,sym,mid,reserved;int64_t numerator;uint64_t denominator;uint32_t lane[6];};
struct Z {int64_t re,im;};
struct Route {uint32_t row,mid,lane[6];};
__device__ Z add(Z a,Z b){return {a.re+b.re,a.im+b.im};}
__device__ Z mul(Z a,Z b){return {a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re};}
__device__ Z scale(Z a,int64_t s){return {a.re*s,a.im*s};}
__device__ Z join(uint32_t a,uint32_t w){
 if(w==10)return a==10?Z{2,0}:Z{0,0};
 uint32_t pair=w/2;bool plus=!(w&1);int64_t phase=(pair&1)?1:-1;
 if(a==2*pair){if(!pair)return plus?Z{0,-1}:Z{0,-phase};return plus?Z{1,0}:Z{phase,0};}
 if(a==2*pair+1)return plus?Z{0,1}:Z{0,-phase};return {0,0};
}
__device__ Z hval(const int64_t*s,uint32_t a,uint32_t b){Z z{};
 for(uint32_t k=0;k<66;++k)if(s[k]){uint8_t p[11];unrank_comp(2,k,p);int u=-1,v=-1;for(int j=0;j<11;++j)for(int c=0;c<p[j];++c){if(u<0)u=j;else v=j;}
 Z t=mul(join(a,u),join(b,v));if(u!=v)t=add(t,mul(join(a,v),join(b,u)));z=add(z,scale(t,s[k]));}return z;
}
__device__ void pairaxes(uint32_t k,uint32_t&a,uint32_t&b){uint32_t n=0;for(a=0;a<11;++a)for(b=a+1;b<11;++b)if(n++==k)return;}
__device__ uint32_t mod(int64_t x,uint32_t p){int64_t r=x%int64_t(p);return r<0?r+p:r;}
__global__ void divide(int64_t*s,uint64_t d,uint32_t*bad){uint32_t i=threadIdx.x;if(i<66){if(!d||s[i]%int64_t(d))atomicAdd(bad,1u);else s[i]/=int64_t(d);}}
__global__ void physical_coordinates_gate(uint32_t*bad){uint32_t a=threadIdx.x;if(a<11){Z v=mul(join(a,1),Z{0,-2});if(v.re!=2*int(a<2)||v.im)atomicAdd(bad,1u);}}
__global__ void target_f(const int64_t*states,Z*out,uint32_t*bad){uint32_t q=blockIdx.x*blockDim.x+threadIdx.x;if(q>=65*3025)return;uint32_t t=q/3025,r=q%3025,a,b,c,d;pairaxes(r/55,a,b);pairaxes(r%55,c,d);const int64_t*s=states+66*t;Z z{};
 if(a<2&&c<2)z=add(z,hval(s,b,d));if(a<2&&d<2)z=add(z,scale(hval(s,b,c),-1));if(b<2&&c<2)z=add(z,scale(hval(s,a,d),-1));if(b<2&&d<2)z=add(z,hval(s,a,c));out[q]=z;
 if(!r){Z tr=scale(hval(s,0,0),-1);for(int j=1;j<11;++j)tr=add(tr,hval(s,j,j));if(tr.re||tr.im)atomicAdd(bad,1u);}
}
// Pure weight specialization avoids any ambiguity from mixed monomial factors.
__global__ void specialize(const Term*terms,uint32_t n,uint32_t m,uint32_t weight,uint32_t*out,uint32_t*bad){uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;Term t=terms[i];if(t.target>=65||t.mid>=m||t.sym>=66||!t.denominator){atomicAdd(bad,1u);return;}uint8_t powers[11];unrank_comp(2,t.sym,powers);if(powers[weight]!=2)return;
 for(uint32_t s=0;s<3;++s){uint32_t p=qp(s);if(t.lane[2*s]>=p||t.lane[2*s+1]||uint64_t(t.lane[2*s])*(t.denominator%p)%p!=mod(t.numerator,p)){atomicAdd(bad,1u);continue;}uint32_t k=(s*65+t.target)*m+t.mid;if(atomicCAS(out+k,UINT32_MAX,t.lane[2*s])!=UINT32_MAX)atomicAdd(bad,1u);}
}
__global__ void compose(const Z*f,const uint32_t*r,uint32_t m,Route*out,uint8_t*flags){uint64_t q=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;if(q>=uint64_t(3025)*m)return;uint32_t row=q/m,mid=q%m;Route v{};v.row=row;v.mid=mid;bool nz=false;
 for(uint32_t s=0;s<3;++s){uint32_t p=qp(s),re=0,im=0;for(uint32_t t=0;t<65;++t){uint32_t c=r[(s*65+t)*m+mid];if(c==UINT32_MAX||!c)continue;Z z=f[t*3025+row];re=(re+uint64_t(mod(-z.re,p))*c)%p;im=(im+uint64_t(mod(-z.im,p))*c)%p;}v.lane[2*s]=re;v.lane[2*s+1]=im;nz|=re||im;}out[q]=v;flags[q]=nz;
}
// Scatter replay accumulates safely in u64: 65 products reduced below p each.
__global__ void scatter(const Z*f,const uint32_t*r,uint32_t m,unsigned long long*out){uint64_t q=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;if(q>=uint64_t(65)*m*3)return;uint32_t mid=q%m,t=(q/m)%65,s=q/(m*65),p=qp(s),c=r[q];if(c==UINT32_MAX||!c)return;for(uint32_t row=0;row<3025;++row){Z z=f[t*3025+row];uint64_t k=(uint64_t(row)*m+mid)*6+2*s;if(z.re)atomicAdd(out+k,uint64_t(mod(-z.re,p))*c%p);if(z.im)atomicAdd(out+k+1,uint64_t(mod(-z.im,p))*c%p);}}
__global__ void compare(const Route*v,const unsigned long long*ref,uint64_t n,uint32_t*bad){uint64_t i=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;if(i<n)for(int s=0;s<6;++s)if(v[i].lane[s]!=ref[6*i+s]%qp(s/2))atomicAdd(bad,1u);}
__global__ void mutate(uint32_t*r,uint32_t m){if(!threadIdx.x&&!blockIdx.x)for(int s=0;s<3;++s){uint32_t&v=r[(s*65)*m];v=v==UINT32_MAX?1:(v+1)%qp(s);}}
template<class X>std::vector<X> read(std::ifstream&i,size_t n){std::vector<X>x(n);i.read((char*)x.data(),n*sizeof(X));if(!i)throw std::runtime_error("truncated payload");return x;}
struct Frame{std::vector<uint32_t>parent,root;std::vector<uint64_t>div;};
Frame frame(std::ifstream&i,uint32_t n,uint64_t words){read<int8_t>(i,5*n);auto off=read<uint32_t>(i,n+1);if(off[0]||off[n]!=words)throw std::runtime_error("word offsets");read<uint8_t>(i,words);return {read<uint32_t>(i,n),read<uint32_t>(i,n),read<uint64_t>(i,n)};}
}
#ifndef Q2_PH24_PHYSICAL_JOIN_NO_MAIN
int main(int argc,char**argv){using namespace binding;try{if(argc!=3)throw std::runtime_error("usage: ph24_physical_join RECIPROCAL OUTPUT_PREFIX");std::ifstream in(argv[1],std::ios::binary);FH h{};in.read((char*)&h,sizeof(h));if(!in||memcmp(h.magic,"ADQ2SFR1",8)||h.version!=3||h.target_dim!=65||h.mid_dim>2025||h.reciprocal_terms>100000||h.term_bytes!=h.reciprocal_terms*sizeof(Term))throw std::runtime_error("unsupported reciprocal header");in.seekg(uint64_t(h.pair_count)*40,std::ios::cur);auto target=frame(in,65,h.target_word_bytes);frame(in,h.mid_dim,h.mid_word_bytes);auto terms=read<Term>(in,h.reciprocal_terms);if(in.peek()!=std::ifstream::traits_type::eof())throw std::runtime_error("trailing payload");
 uint32_t*bad=al<uint32_t>(1);ck(cudaMemset(bad,0,4),"bad clear");int64_t*states=al<int64_t>(65*66);ck(cudaMemset(states,0,65*66*8),"states clear");Desc d=descriptor("20000");seed_highest<<<1,1>>>(d,states);for(uint32_t i=1;i<65;++i){if(target.parent[i]>=i||target.root[i]>=5||!target.div[i]||target.div[i]>INT64_MAX)throw std::runtime_error("target frame topology");act_natural<-1><<<1,128>>>(d,states+66*target.parent[i],states+66*i,target.root[i],bad);divide<<<1,128>>>(states+66*i,target.div[i],bad);}physical_coordinates_gate<<<1,32>>>(bad);Z*f=al<Z>(65*3025);target_f<<<(65*3025+127)/128,128>>>(states,f,bad);Term*dt=al<Term>(terms.size());ck(cudaMemcpy(dt,terms.data(),terms.size()*sizeof(Term),cudaMemcpyHostToDevice),"terms upload");uint32_t*r=al<uint32_t>(3*65*h.mid_dim);uint64_t n=uint64_t(3025)*h.mid_dim;Route*v=al<Route>(n),*packed=al<Route>(n);uint8_t*flags=al<uint8_t>(n);uint32_t*count=al<uint32_t>(1);size_t tmpn=0;cub::DeviceSelect::Flagged(nullptr,tmpn,v,flags,packed,count,n);void*tmp=al<uint8_t>(tmpn);uint32_t counts[2]{},mutcount=0;float timings[3]{};int selected=128;float best=1e9;
 for(uint32_t mode=0;mode<2;++mode){ck(cudaMemset(r,255,3*65*h.mid_dim*4),"specialization clear");specialize<<<(terms.size()+127)/128,128>>>(dt,terms.size(),h.mid_dim,mode?0:1,r,bad);
 if(!mode){for(int k=0;k<3;++k){int block=128<<k;cudaEvent_t a,b;ck(cudaEventCreate(&a),"event");ck(cudaEventCreate(&b),"event");compose<<<(n+block-1)/block,block>>>(f,r,h.mid_dim,v,flags);ck(cudaEventRecord(a),"record");for(int rep=0;rep<3;++rep)compose<<<(n+block-1)/block,block>>>(f,r,h.mid_dim,v,flags);ck(cudaEventRecord(b),"record");ck(cudaEventSynchronize(b),"sync");ck(cudaEventElapsedTime(timings+k,a,b),"elapsed");timings[k]/=3;if(timings[k]<best){best=timings[k];selected=block;}cudaEventDestroy(a);cudaEventDestroy(b);}}
 compose<<<(n+selected-1)/selected,selected>>>(f,r,h.mid_dim,v,flags);cub::DeviceSelect::Flagged(tmp,tmpn,v,flags,packed,count,n);ck(cudaMemcpy(counts+mode,count,4,cudaMemcpyDeviceToHost),"route count");
 if(!mode){auto*ref=al<unsigned long long>(n*6);ck(cudaMemset(ref,0,n*6*8),"scatter clear");scatter<<<(uint64_t(65)*h.mid_dim*3+127)/128,128>>>(f,r,h.mid_dim,ref);compare<<<(n+127)/128,128>>>(v,ref,n,bad);cudaFree(ref);std::vector<Route>out(counts[0]);ck(cudaMemcpy(out.data(),packed,out.size()*sizeof(Route),cudaMemcpyDeviceToHost),"route download");std::ofstream o(std::string(argv[2])+".bin.tmp",std::ios::binary);o.write("ADPHFR01",8);uint32_t hdr[]={1,h.system,h.mid_dim,3025,counts[0],32};o.write((char*)hdr,sizeof(hdr));o.write((char*)out.data(),out.size()*sizeof(Route));if(!o)throw std::runtime_error("output write");
 mutate<<<1,1>>>(r,h.mid_dim);compose<<<(n+selected-1)/selected,selected>>>(f,r,h.mid_dim,v,flags);cub::DeviceSelect::Flagged(tmp,tmpn,v,flags,packed,count,n);ck(cudaMemcpy(&mutcount,count,4,cudaMemcpyDeviceToHost),"mutation count");}
 }
 uint32_t hb=0;ck(cudaMemcpy(&hb,bad,4,cudaMemcpyDeviceToHost),"gate receipt");bool calibration=h.system==289||h.system==291;if(hb||(calibration&&(counts[0]||!counts[1]||!mutcount)))throw std::runtime_error("physical join gate bad="+std::to_string(hb)+" physical="+std::to_string(counts[0])+" alternate="+std::to_string(counts[1]));
 if(std::rename((std::string(argv[2])+".bin.tmp").c_str(),(std::string(argv[2])+".bin").c_str()))throw std::runtime_error("publish rename");
 std::cout<<"{\"schema\":\"ph24-physical-null-join-v1\",\"passed\":true,\"system\":"<<h.system<<",\"physical_routes\":"<<counts[0]<<",\"alternate_weight0_routes\":"<<counts[1]<<",\"mutated_routes\":"<<mutcount<<",\"scatter_comparison_residuals\":0,\"coordinate_and_trace_residuals\":0,\"kernel_ms\":["<<timings[0]<<","<<timings[1]<<","<<timings[2]<<"],\"selected_block\":"<<selected<<",\"source_join_complete\":false}\n";return 0;
}catch(std::exception const&e){std::cerr<<"PH24_PHYSICAL_JOIN_FAIL "<<e.what()<<"\n";return 1;}}

#endif
