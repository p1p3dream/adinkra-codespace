// Restrict certified q1 derivative-curvature rows to the saved PA15 span.
// This reads existing lossless rows. It does not manufacture degree-17 rows,
// replace a missing projector, or infer a global identity from a zero sample.
#define ADYNKRA_Q2_READINESS_NO_MAIN
#include "common_parent_q2_coefficient_readiness_cuda.cu"
#include <array>
#include <chrono>
#include <sstream>
#include <unistd.h>

namespace pa15 {
using q2_readiness::ck;
constexpr unsigned C=30, N=15, R=10560;
struct Candidate { char magic[8]; uint32_t version,columns,rows,nullity;
  uint32_t ranks[3],free_columns[N]; uint64_t pairs; };
struct Archive { char magic[8]; uint32_t version,reserved;
  uint64_t contributions,runs; uint8_t provenance[32],reduced[32]; };
struct Entry { uint64_t key; uint32_t column,reserved,lane[6]; };
struct Contribution { Entry entry; uint64_t source,target; };
static_assert(sizeof(Candidate)==104 && sizeof(Archive)==96);
static_assert(sizeof(Entry)==40 && sizeof(Contribution)==56);
struct Z { uint32_t r,i; };
struct Torsion { uint32_t nonzero,symmetry_residuals,alpha,beta; int32_t value; };
__global__ void torsion(const uint8_t *raw,uint64_t bytes,Torsion *t,uint32_t *bad) {
  if(blockIdx.x||threadIdx.x)return;*t=Torsion{};
  if(bytes!=12304){++*bad;return;}const char magic[8]={'S','D','F','O','C','K','V','1'};
  for(int j=0;j<8;++j)if(raw[j]!=magic[j])++*bad;
  auto g=(const int8_t*)(raw+16);auto charge=g+11*1024;
  for(unsigned a=0;a<32;++a)for(unsigned b=0;b<32;++b){int z=0,w=0;
    for(unsigned k=0;k<32;++k){z+=int(charge[a*32+k])*(int(g[k*32+b])+int(g[1024+k*32+b]));
      w+=int(charge[b*32+k])*(int(g[k*32+a])+int(g[1024+k*32+a]));}
    t->symmetry_residuals+=z!=w;if(z){if(!t->nonzero){t->alpha=a;t->beta=b;t->value=z;}++t->nonzero;}
  }
  if(!t->nonzero||t->symmetry_residuals)++*bad;
}
struct State {
  uint32_t rank[3],pivot[3][N],invalid;
  Z echelon[3][N][N], witness[3][N][N];
  uint64_t row_key[3][N];
  uint32_t archive_ordinal[3][N];
};
__device__ uint32_t prime(unsigned s) {
  return s==0?1073741783u:s==1?1073741723u:1073741719u;
}
__device__ uint32_t powmod(uint32_t a,uint32_t n,uint32_t p) {
  uint32_t z=1;for(;n;n>>=1,a=uint64_t(a)*a%p)if(n&1)z=uint64_t(z)*a%p;return z;
}
__device__ uint32_t residue(int64_t n,uint32_t p) {
  int64_t z=n%int64_t(p);return z<0?uint32_t(z+p):uint32_t(z);
}
__device__ Z add(Z a,Z b,uint32_t p) { return {uint32_t((uint64_t(a.r)+b.r)%p),uint32_t((uint64_t(a.i)+b.i)%p)}; }
__device__ Z sub(Z a,Z b,uint32_t p) { return {a.r>=b.r?a.r-b.r:p-(b.r-a.r),a.i>=b.i?a.i-b.i:p-(b.i-a.i)}; }
__device__ Z mul(Z a,Z b,uint32_t p) {
  uint32_t ac=uint64_t(a.r)*b.r%p,bd=uint64_t(a.i)*b.i%p;
  return {ac>=bd?ac-bd:p-(bd-ac),uint32_t((uint64_t(a.r)*b.i+uint64_t(a.i)*b.r)%p)};
}
__device__ bool nz(Z z) { return z.r||z.i; }
__device__ Z inverse(Z a,uint32_t p) {
  uint32_t n=(uint64_t(a.r)*a.r+uint64_t(a.i)*a.i)%p,k=powmod(n,p-2,p);
  return {uint32_t(uint64_t(a.r)*k%p),a.i?uint32_t(p-uint64_t(a.i)*k%p):0u};
}
__global__ void basis(const uint8_t *raw,uint64_t bytes,Z *out,uint32_t *bad) {
  if(blockIdx.x||threadIdx.x)return;
  if(bytes!=sizeof(Candidate)+900*24){++*bad;return;}
  auto h=(const Candidate*)raw;const char magic[8]={'Q','1','P','A','K','R','2',0};
  for(int i=0;i<8;++i)if(h->magic[i]!=magic[i])++*bad;
  if(h->version!=2||h->columns!=C||h->rows!=R||h->nullity!=N||h->pairs!=450){++*bad;return;}
  auto num=(const int64_t*)(raw+sizeof(Candidate));auto den=(const uint64_t*)(num+900);
  for(unsigned s=0;s<3;++s) {
    uint32_t p=prime(s);
    for(unsigned v=0;v<N;++v)for(unsigned c=0;c<C;++c) {
      uint64_t q=(v*C+c)*2;
      if(!den[q]||!den[q+1]||den[q]%p==0||den[q+1]%p==0){++*bad;return;}
      Z z={uint32_t(uint64_t(residue(num[q],p))*powmod(den[q]%p,p-2,p)%p),
           uint32_t(uint64_t(residue(num[q+1],p))*powmod(den[q+1]%p,p-2,p)%p)};
      out[(s*N+v)*C+c]=z;
    }
    // The frozen free-column submatrix is identity, proving basis rank 15.
    for(unsigned v=0;v<N;++v)for(unsigned w=0;w<N;++w) {
      if(h->free_columns[w]>=C){++*bad;return;}
      Z z=out[(s*N+v)*C+h->free_columns[w]];
      if(z.r!=(v==w)||z.i)++*bad;
    }
  }
}
__global__ void layout(const uint8_t *raw,uint64_t bytes,uint32_t *bad) {
  if(blockIdx.x||threadIdx.x)return;
  if(bytes<sizeof(Archive)){++*bad;return;}
  auto h=(const Archive*)raw;const char magic[8]={'Q','1','R','P','L','V','1',0};
  for(int i=0;i<8;++i)if(h->magic[i]!=magic[i])++*bad;
  if(h->version!=1||h->reserved||h->contributions>bytes/56||h->runs>bytes/48||
     sizeof(Archive)+h->contributions*56+(h->runs+1)*8+h->runs*40!=bytes)++*bad;
}
__global__ void scatter(const uint8_t *raw,uint32_t mask,uint32_t free,Z *dense,uint32_t *seen,uint32_t *bad) {
  auto h=(const Archive*)raw;uint64_t r=uint64_t(blockIdx.x)*blockDim.x+threadIdx.x;if(r>=h->runs)return;
  auto con=(const Contribution*)(raw+sizeof(Archive));auto offsets=(const uint64_t*)(con+h->contributions);
  auto rows=(const Entry*)(offsets+h->runs+1);Entry e=rows[r];
  if(e.reserved||e.column>=87||(e.key>>61)!=6||((e.key>>19)&0xffffffffu)!=mask||
     ((e.key>>14)&31u)!=free||(e.key&0x3fffu)>=R||__popc(mask)!=16||
     offsets[r]>offsets[r+1]||offsets[r+1]>h->contributions||
     (r==0&&offsets[0])||(r+1==h->runs&&offsets[r+1]!=h->contributions)){atomicAdd(bad,1u);return;}
  // Replay every complete factor run in all three finite fields.
  for(unsigned s=0;s<3;++s){uint32_t p=prime(s);Z z{};
    for(uint64_t k=offsets[r];k<offsets[r+1];++k){auto c=con[k];
      if(c.entry.key!=e.key||c.entry.column!=e.column||c.entry.reserved||c.entry.lane[2*s]>=p||c.entry.lane[2*s+1]>=p){atomicAdd(bad,1u);return;}
      z=add(z,{c.entry.lane[2*s],c.entry.lane[2*s+1]},p);
    }
    if(z.r!=e.lane[2*s]||z.i!=e.lane[2*s+1]){atomicAdd(bad,1u);return;}
  }
  if(e.column>=C)return;
  unsigned row=e.key&0x3fffu;if(atomicAdd(seen+row*C+e.column,1u)){atomicAdd(bad,1u);return;}
  for(unsigned s=0;s<3;++s)dense[(s*R+row)*C+e.column]={e.lane[2*s],e.lane[2*s+1]};
}
__global__ void restrict_span(const Z *dense,const Z *b,Z *out) {
  unsigned t=blockIdx.x*blockDim.x+threadIdx.x;if(t>=3*R*N)return;
  unsigned v=t%N,row=(t/N)%R,s=t/(R*N);Z z{};uint32_t p=prime(s);
  for(unsigned c=0;c<C;++c)z=add(z,mul(dense[(s*R+row)*C+c],b[(s*N+v)*C+c],p),p);
  out[t]=z;
}
__global__ void rank_stream(const Z *a,State *st,uint32_t mask,uint32_t free,uint32_t ordinal) {
  unsigned s=blockIdx.x;if(s>=3||threadIdx.x)return;unsigned rank=st->rank[s];uint32_t p=prime(s);
  for(unsigned row=0;row<R&&rank<N;++row){Z v[N];for(unsigned c=0;c<N;++c)v[c]=a[(s*R+row)*N+c];
    for(unsigned k=0;k<rank;++k){Z f=v[st->pivot[s][k]];
      for(unsigned c=0;c<N;++c)v[c]=sub(v[c],mul(f,st->echelon[s][k][c],p),p);
    }
    unsigned pivot=0;while(pivot<N&&!nz(v[pivot]))++pivot;if(pivot==N)continue;
    Z inv=inverse(v[pivot],p);if(!nz(inv)){atomicAdd(&st->invalid,1u);return;}
    for(unsigned c=0;c<N;++c){st->echelon[s][rank][c]=mul(v[c],inv,p);st->witness[s][rank][c]=a[(s*R+row)*N+c];}
    st->pivot[s][rank]=pivot;st->row_key[s][rank]=(uint64_t(6)<<61)|(uint64_t(mask)<<19)|(uint64_t(free)<<14)|row;
    st->archive_ordinal[s][rank]=ordinal;++rank;
  }st->rank[s]=rank;
}
__global__ void determinant(const State *st,Z *det,uint32_t *ranks,bool mutate) {
  unsigned s=blockIdx.x;if(s>=3||threadIdx.x)return;Z a[N][N];uint32_t p=prime(s);Z d{1,0};unsigned rank=0;
  for(unsigned r=0;r<N;++r)for(unsigned c=0;c<N;++c)a[r][c]=st->witness[s][mutate&&r==N-1?0:r][c];
  for(unsigned c=0;c<N;++c){unsigned r=rank;while(r<N&&!nz(a[r][c]))++r;if(r==N)continue;
    if(r!=rank){for(unsigned j=0;j<N;++j){Z z=a[r][j];a[r][j]=a[rank][j];a[rank][j]=z;}d=sub({},d,p);}
    Z pivot=a[rank][c];d=mul(d,pivot,p);Z inv=inverse(pivot,p);
    for(unsigned j=c;j<N;++j)a[rank][j]=mul(a[rank][j],inv,p);
    for(unsigned k=rank+1;k<N;++k){Z f=a[k][c];for(unsigned j=c;j<N;++j)a[k][j]=sub(a[k][j],mul(f,a[rank][j],p),p);}
    ++rank;
  }ranks[s]=rank;det[s]=rank==N?d:Z{};
}
template<class T>T *alloc(size_t n){T *p=nullptr;ck(cudaMalloc(&p,n*sizeof(T)),"allocate");return p;}
std::vector<uint8_t> read(const std::string&p){return q2_readiness::read_all(p.c_str());}
uint8_t *upload(const std::vector<uint8_t>&b){auto d=alloc<uint8_t>(b.size());ck(cudaMemcpy(d,b.data(),b.size(),cudaMemcpyHostToDevice),"upload");return d;}
std::string digest(const uint8_t*d,size_t n){auto h=alloc<uint8_t>(32);q2_readiness::hash_one<<<1,1>>>(d,n,h);std::array<uint8_t,32>out{};ck(cudaMemcpy(out.data(),h,32,cudaMemcpyDeviceToHost),"digest");cudaFree(h);return q2_readiness::hex(out.data());}
void gate(uint32_t *bad){uint32_t n;ck(cudaGetLastError(),"kernel launch");ck(cudaMemcpy(&n,bad,4,cudaMemcpyDeviceToHost),"gate");if(n)throw std::runtime_error("validation errors="+std::to_string(n));}
void write(const std::string&p,const void*data,size_t n){std::string t=p+".tmp."+std::to_string(getpid());std::ofstream f(t,std::ios::binary);f.write((const char*)data,n);f.flush();if(!f)throw std::runtime_error("write failed");f.close();if(rename(t.c_str(),p.c_str()))throw std::runtime_error("rename failed");}
}
int main(int ac,char**av){using namespace pa15;try{
  if(ac!=7)throw std::runtime_error("usage: pa15 BASIS MANIFEST ARCHIVE_ROOT OUTPUT_PREFIX SOURCE GAMMA");
  auto started=std::chrono::steady_clock::now();ck(cudaSetDevice(0),"device");
  auto hb=read(av[1]),hm=read(av[2]),hs=read(av[5]),he=read(av[0]);
  auto db=upload(hb),dm=upload(hm),ds=upload(hs),de=upload(he);
  auto bsha=digest(db,hb.size()),msha=digest(dm,hm.size()),ssha=digest(ds,hs.size()),esha=digest(de,he.size());
  if(bsha!="2f008f49e78fa0e0f7615d60948e1ab31a5a11e38653d81fbfdc419309034707")throw std::runtime_error("candidate basis SHA mismatch");
  auto bad=alloc<uint32_t>(1);ck(cudaMemset(bad,0,4),"clear");auto b=alloc<Z>(3*N*C);
  basis<<<1,1>>>(db,hb.size(),b,bad);gate(bad);
  auto hg=read(av[6]);auto dg=upload(hg);auto gsha=digest(dg,hg.size());
  if(gsha!="93f4200583654637e547ab699042b0c6d6550b9dceac18f834b0b409043ae1d1")throw std::runtime_error("gamma SHA mismatch");
  auto dt=alloc<Torsion>(1);torsion<<<1,1>>>(dg,hg.size(),dt,bad);gate(bad);Torsion ht{};
  ck(cudaMemcpy(&ht,dt,sizeof(ht),cudaMemcpyDeviceToHost),"torsion receipt");
  auto dense=alloc<Z>(3*R*C),a=alloc<Z>(3*R*N);auto seen=alloc<uint32_t>(R*C);auto st=alloc<State>(1);ck(cudaMemset(st,0,sizeof(State)),"state clear");
  std::istringstream manifest(std::string(hm.begin(),hm.end()));std::string line;std::getline(manifest,line);
  if(line!="PA15_ARCHIVES_V1")throw std::runtime_error("manifest magic");
  State h{};unsigned scanned=0;std::ostringstream inputs;
  while(std::getline(manifest,line)){if(line.empty())continue;std::istringstream in(line);unsigned ordinal,mask,free;uint64_t bytes;std::string path,expected;
    if(!(in>>ordinal>>mask>>free>>bytes>>expected>>path))throw std::runtime_error("manifest row");
    auto raw=read(std::string(av[3])+"/"+path);if(raw.size()!=bytes)throw std::runtime_error("archive size");auto d=upload(raw);
    if(digest(d,raw.size())!=expected)throw std::runtime_error("archive SHA mismatch");
    layout<<<1,1>>>(d,raw.size(),bad);gate(bad);Archive header{};memcpy(&header,raw.data(),sizeof(header));
    ck(cudaMemset(dense,0,3*R*C*sizeof(Z)),"dense clear");ck(cudaMemset(seen,0,R*C*4),"seen clear");
    scatter<<<(header.runs+255)/256,256>>>(d,mask,free,dense,seen,bad);gate(bad);
    restrict_span<<<(3*R*N+255)/256,256>>>(dense,b,a);rank_stream<<<3,1>>>(a,st,mask,free,ordinal);
    ck(cudaMemcpy(&h,st,sizeof(h),cudaMemcpyDeviceToHost),"rank receipt");if(h.invalid)throw std::runtime_error("rank invalid");
    if(scanned++)inputs<<",";inputs<<"{\"ordinal\":"<<ordinal<<",\"sha256_device\":\""<<expected<<"\",\"ranks\":["<<h.rank[0]<<","<<h.rank[1]<<","<<h.rank[2]<<"]}";
    printf("heartbeat archives=%u ordinal=%u ranks=%u,%u,%u remaining=%u\n",scanned,ordinal,h.rank[0],h.rank[1],h.rank[2],N-h.rank[0]);fflush(stdout);cudaFree(d);
    if(h.rank[0]==N&&h.rank[1]==N&&h.rank[2]==N)break;
  }
  auto det=alloc<Z>(3);auto rank=alloc<uint32_t>(3);Z hd[3];uint32_t hr[3],mr[3];
  determinant<<<3,1>>>(st,det,rank,false);ck(cudaMemcpy(hd,det,sizeof(hd),cudaMemcpyDeviceToHost),"determinants");ck(cudaMemcpy(hr,rank,sizeof(hr),cudaMemcpyDeviceToHost),"minor ranks");
  determinant<<<3,1>>>(st,det,rank,true);ck(cudaMemcpy(mr,rank,sizeof(mr),cudaMemcpyDeviceToHost),"mutation ranks");
  bool excluded=true;for(unsigned s=0;s<3;++s){excluded&=h.rank[s]==N;if(h.rank[s]==N&&(hr[s]!=N||mr[s]>=N||(!hd[s].r&&!hd[s].i)))throw std::runtime_error("minor replay or mutation failure");}
  auto witness_sha=digest((const uint8_t*)st,sizeof(State));write(std::string(av[4])+".bin",&h,sizeof(h));
  double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();std::ostringstream j;
  j<<"{\n\"schema\":\"adynkra-11d-pa15-existing-derivative-row-restriction-v1\",\n\"passed\":true,\"candidate_dimension\":15,\"restricted_ranks\":["<<h.rank[0]<<","<<h.rank[1]<<","<<h.rank[2]<<"],\"candidate_span_excluded_from_this_kernel\":"<<(excluded?"true":"false")<<",\n\"basis_sha256_device\":\""<<bsha<<"\",\"manifest_sha256_device\":\""<<msha<<"\",\"source_sha256_device\":\""<<ssha<<"\",\"binary_sha256_device\":\""<<esha<<"\",\"witness_sha256_device\":\""<<witness_sha<<"\",\n\"archives\":["<<inputs.str()<<"],\"minor_determinants\":[";
  for(unsigned s=0;s<3;++s){if(s)j<<",";j<<"["<<hd[s].r<<","<<hd[s].i<<"]";}j<<"],\"duplicate_row_mutation_ranks\":["<<mr[0]<<","<<mr[1]<<","<<mr[2]<<"],\n\"pivot_rows\":[";
  for(unsigned s=0;s<3;++s){if(s)j<<",";j<<"[";for(unsigned k=0;k<h.rank[s];++k){if(k)j<<",";j<<"{\"archive\":"<<h.archive_ordinal[s][k]<<",\"key\":"<<h.row_key[s][k]<<"}";}j<<"]";}
  j<<"],\"null_momentum_torsion\":{\"gamma_sha256_device\":\""<<gsha<<"\",\"nonzero_entries\":"<<ht.nonzero<<",\"symmetry_residuals\":"<<ht.symmetry_residuals<<",\"alpha\":"<<ht.alpha<<",\"beta\":"<<ht.beta<<",\"B_alpha_beta\":"<<ht.value<<"},\"wall_seconds\":"<<wall<<",\"host_role\":\"manifest parsing, bulk I/O, allocation and report serialization only\",\n\"boundary\":\"Exact finite-field restriction of frozen q1 PA derivative-curvature rows to the exact saved 15-vector coefficient basis. This is not a replay of the extra degree-17 derivative, nor a construction of all 1362 Hom rows. Any global conclusion must explicitly bind the typed operator implication in the accompanying proof.\"\n}\n";auto out=j.str();write(std::string(av[4])+".json",out.data(),out.size());return excluded?0:2;
}catch(const std::exception&e){fprintf(stderr,"PA15_FAIL %s\n",e.what());return 1;}}
