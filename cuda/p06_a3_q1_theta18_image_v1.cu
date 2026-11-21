// Exact five-column A3 source-membership preflight at nonnull p=z.
#include "primitive_scalar_pbw_rectangular_v1.cuh"
#define main p06_a3_previous_main
#include "p06_a3_rank120_gauge_highest_v1.cu"
#undef main
#include <array>
#include <numeric>

namespace p06membership {
using namespace scalar_constraint_probe;
struct B8Stats {unsigned bad,charge_bad,eigen_bad,polynomial_bad,states[2],counts[2],nonzero;unsigned long long matrix_checks,polynomial_checks;long long maximum,trace[2],eigen[2],other[2];};
struct Stats {unsigned bad;unsigned long long checks[3],nonzero[3],maximum[3];};
__global__ void residuals(const long long*H,const long long*A,const long long*B,
                          const unsigned*states,const unsigned*target,const unsigned*size,
                          const unsigned*offset,const unsigned*ao,unsigned cells,long long*R,Stats*z){
  unsigned row=blockIdx.x,n=size[row],first=target[row];
  for(unsigned j=threadIdx.x;j<n;j+=blockDim.x){
    unsigned col=first+j,cell=offset[row]+j;
    int q=abs(p06a3::charge(states[col]));
    long long plus=0,minus=0,nold=0;
    if(q==8||q==3){
      for(unsigned k=0;k<n;++k){
        unsigned mid=first+k;long long h=H[offset[row]+k];
        if(q==8){
          long long a=A[ao[mid]+j];
          plus+=h*(a+(mid==col?3960:0));
          minus+=h*(a-(mid==col?3960:0));
        }else nold+=h*(B[ao[mid]+j]-(mid==col?960:0));
      }
    }
    long long values[3]={plus,minus,nold};
    for(int t=0;t<3;++t){
      R[t*(unsigned long long)cells+cell]=values[t];
      if(values[t])atomicAdd(&z->nonzero[t],1ull);
      atomicMax(&z->maximum[t],(unsigned long long)llabs(values[t]));
      atomicAdd(&z->checks[t],1ull);
    }
  }
}
}

namespace p06q1 {
using namespace scalar_constraint_probe;
__global__ void theta_map18(unsigned*mask,long long*value,unsigned n){
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=n)return;
  int sign=-1; // (-1)^(18*17/2) from field-to-D reversal.
  for(int a=0;a<32;++a)if(mask[i]&(1u<<a))sign*=pbw16::metric(a<16?a:31-a);
  mask[i]=__brev(mask[i]);value[i]*=sign;
}

__global__ void terms18(const unsigned*m,const long long*x,unsigned n,pbw16::Term*t,pbw16::Stats*z){
  unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=n)return;
  unsigned a=m[i]&65535,b=__brev(m[i])&65535,ann=a&~b,cre=b&~a,both=a&b,jw=both;
  int inv=0,scale=1;
  for(int k=0;k<16;++k){
    if(((ann|cre)>>k)&1)jw^=(1u<<k)-1;
    if(((ann|both)>>k)&1)scale*=pbw16::metric(k);
    if((b>>k)&1)inv+=__popc(a>>(k+1))+__popc(b>>(k+1));
  }
  scale*=1u<<__popc(ann);if(inv&1)scale=-scale;
  if(__popc(m[i])!=18||llabs(x[i])>100000)atomicAdd(&z->bad,1u);
  int seq[32],len=0,direct_inv=0;
  for(int k=0;k<16;++k){if(m[i]&(1u<<k))seq[len++]=k;if(m[i]&(1u<<(31-k)))seq[len++]=31-k;}
  for(int k=0;k<len;++k)for(int j=k+1;j<len;++j)direct_inv+=seq[k]>seq[j];
  t[i]={ann,cre,both,jw,unsigned(65535&~(ann|cre)),scale,(direct_inv&1)?-1:1};
  if(x[i])atomicAdd(&z->contributions,1ull<<__popc(t[i].free));
}

struct Payload {std::vector<unsigned> mask;std::vector<long long> value;int grade;};
Payload read_single(const std::string&path,const std::string&expected,int scale_denominator,int grade){
  std::ifstream f(path,std::ios::binary);char magic[8];unsigned n;long long denominator;
  f.read(magic,8);f.read((char*)&n,4);f.read((char*)&denominator,8);
  if(!f||std::string(magic,8)!=expected||n<1000||n>500000||denominator<=0||denominator>1000)
    throw std::runtime_error("single payload header");
  Payload p;p.grade=grade;p.mask.resize(n);p.value.resize(n);
  for(unsigned i=0;i<n;++i){
    long long numerator;f.read((char*)&p.mask[i],4);f.read((char*)&numerator,8);
    if(numerator%scale_denominator)throw std::runtime_error("payload scale");
    p.value[i]=numerator/scale_denominator;
  }
  if(!f)throw std::runtime_error("single payload body");
  return p;
}
std::vector<Payload> read_multi(const std::string&path,const std::string&expected,int grade){
  std::ifstream f(path,std::ios::binary);char magic[8];unsigned count;
  f.read(magic,8);f.read((char*)&count,4);
  if(!f||std::string(magic,8)!=expected||count!=2)throw std::runtime_error("multi payload header");
  std::vector<Payload> out;
  for(unsigned j=0;j<count;++j){
    unsigned n;f.read((char*)&n,4);if(!f||n<1000||n>500000)throw std::runtime_error("multi count");
    Payload p;p.grade=grade;p.mask.resize(n);p.value.resize(n);
    for(unsigned i=0;i<n;++i){f.read((char*)&p.mask[i],4);f.read((char*)&p.value[i],8);}
    if(!f)throw std::runtime_error("multi body");
    out.push_back(std::move(p));
  }
  return out;
}

long long mod(long long value,long long prime){long long q=value%prime;return q<0?q+prime:q;}
long long powmod(long long base,long long exponent,long long prime){
  long long result=1;
  while(exponent){if(exponent&1)result=result*base%prime;base=base*base%prime;exponent>>=1;}
  return result;
}
struct Rank {
  long long prime;
  int rank=0;
  std::array<std::array<long long,5>,5> echelon{};
  std::array<int,5> pivot{};
  std::array<std::array<long long,5>,5> witnesses{};
  std::array<std::array<unsigned long long,3>,5> locations{};
  explicit Rank(long long p):prime(p){}
  void add(const std::array<long long,5>&row,int mode,int op,unsigned long long cell){
    if(rank==5)return;
    std::array<long long,5> work{};
    for(int j=0;j<5;++j)work[j]=mod(row[j],prime);
    for(int k=0;k<rank;++k){
      long long factor=work[pivot[k]];
      if(!factor)continue;
      for(int j=pivot[k];j<5;++j)work[j]=mod(work[j]-factor*echelon[k][j],prime);
    }
    int p=0;while(p<5&&!work[p])++p;
    if(p==5)return;
    long long inverse=powmod(work[p],prime-2,prime);
    for(int j=p;j<5;++j)echelon[rank][j]=work[j]*inverse%prime;
    pivot[rank]=p;witnesses[rank]=row;locations[rank]={(unsigned long long)mode,(unsigned long long)op,cell};++rank;
  }
};
struct NullStats {unsigned long long checks,nonzero[3],maximum[3];};
__global__ void null_checks(const long long*all,unsigned long long stride,NullStats*z){
  unsigned long long i=(unsigned long long)blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=stride)return;
  long long a=all[i],b=all[stride+i],c=all[2*stride+i],h=all[4*stride+i];
  long long v[3]={-5*a-20*b+14*c,3*a+12*b+h,-5*a-20*b+15*c};
  for(int j=0;j<3;++j){
    if(v[j])atomicAdd(&z->nonzero[j],1ull);
    atomicMax(&z->maximum[j],(unsigned long long)llabs(v[j]));
  }
  atomicAdd(&z->checks,1ull);
}
__int128 minor3(const std::array<std::array<long long,5>,5>&a){
  auto x=[&](int i,int j)->__int128{return a[i][j];};
  return x(0,0)*(x(1,1)*x(2,3)-x(1,3)*x(2,1))
       - x(0,1)*(x(1,0)*x(2,3)-x(1,3)*x(2,0))
       + x(0,3)*(x(1,0)*x(2,1)-x(1,1)*x(2,0));
}
}

int main(int argc,char**argv){
  using namespace scalar_constraint_probe;using namespace p06a3;using namespace p06membership;using namespace p06q1;
  try{
    if(argc!=5)throw std::runtime_error("usage PBW B8 P06_DIRECTORY OUTPUT");
    check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"sync");
    std::ifstream pf(argv[1],std::ios::binary);char magic[8];pbw16::Stats prior{};
    pf.read(magic,8);pf.read((char*)&prior,sizeof prior);
    if(!pf||std::string(magic,8)!="OMEGAPB1"||prior.bad||prior.clifford_bad||prior.matrix_bad||prior.cells!=3140062)
      throw std::runtime_error("PBW prerequisite");
    auto*states=p06a3::read<unsigned>(pf,65536);
    pf.seekg(65536*2*4,std::ios::cur);
    auto*ao=p06a3::read<unsigned>(pf,65536);
    pf.seekg(65536*4,std::ios::cur);
    auto*A=p06a3::read<long long>(pf,prior.cells);
    auto*pre=allocate<p06a3::Stats>(1);check(cudaMemset(pre,0,sizeof(p06a3::Stats)),"pre zero");
    p06a3::normalize_omega<<<(prior.cells+255)/256,256>>>(A,prior.cells,pre);
    std::ifstream bf(argv[2],std::ios::binary);p06membership::B8Stats bs{};
    bf.read(magic,8);bf.read((char*)&bs,sizeof bs);
    if(!bf||std::string(magic,8)!="SCALP4B1"||bs.bad||bs.charge_bad||bs.eigen_bad||bs.polynomial_bad||bs.maximum>13440||bs.eigen[0]!=-5280||bs.eigen[1]!=-5280||bs.other[0]!=960||bs.other[1]!=960)
      throw std::runtime_error("B8 prerequisite");
    auto*B=p06a3::read<long long>(bf,prior.cells);
    auto*key=allocate<uint64_t>(65536);auto*inverse=allocate<unsigned>(65536);
    p06a3::keys<<<256,256>>>(states,key,inverse,pre);
    p06a3::Stats initial{};check(cudaMemcpy(&initial,pre,sizeof initial,cudaMemcpyDeviceToHost),"initial");
    if(initial.bad)throw std::runtime_error("PBW normalize");
    std::vector<std::vector<std::vector<long long>>> all(2,std::vector<std::vector<long long>>(5));
    std::vector<std::vector<std::vector<long long>>> images(2,std::vector<std::vector<long long>>(5));
    std::vector<unsigned>counts(2);
    unsigned long long max_residual[2][5]{};
    unsigned long long max_image[2][5]{};
    std::string dir=argv[3];
    auto old_g=read_multi(dir+"/actual-image-a3-gauge-highest-two-copy.bin","P06A3GH1",16);
    auto old_t=read_multi(dir+"/actual-image-a3-transverse-highest-two-copy.bin","P06A3GH1",16);
    auto four=read_multi(dir+"/actual-image-a3-q1-theta18-fourform-transverse-two-copy.bin","P06Q1F2!",18);
    auto hook_g=read_single(dir+"/actual-image-a3-q1-theta18-hook-gauge-highest.bin","P06Q1H2!",9,18);
    auto hook_t=read_single(dir+"/actual-image-a3-q1-theta18-hook-transverse-highest.bin","P06Q1T2!",1,18);
    for(int mode=0;mode<2;++mode){
      auto*target=allocate<unsigned>(65536);auto*size=allocate<unsigned>(65536);auto*offset=allocate<unsigned>(65536);
      p06a3::targets<<<256,256>>>(states,key,target,size,mode,pre);
      size_t temp_bytes=0;check(cub::DeviceScan::ExclusiveSum(nullptr,temp_bytes,size,offset,65536),"scan query");
      void*temp;check(cudaMalloc(&temp,temp_bytes),"temp");
      check(cub::DeviceScan::ExclusiveSum(temp,temp_bytes,size,offset,65536),"scan");
      unsigned last_offset,last_size;check(cudaMemcpy(&last_offset,offset+65535,4,cudaMemcpyDeviceToHost),"last offset");
      check(cudaMemcpy(&last_size,size+65535,4,cudaMemcpyDeviceToHost),"last size");
      unsigned cells=last_offset+last_size;counts[mode]=cells;
      if(!cells||cells>10000000)throw std::runtime_error("cells bound");
      std::vector<unsigned>sizes(65536);check(cudaMemcpy(sizes.data(),size,65536*4,cudaMemcpyDeviceToHost),"sizes");
      unsigned max_block=*std::max_element(sizes.begin(),sizes.end());
      auto*H=allocate<long long>(cells);auto*I=allocate<long long>(cells);auto*R=allocate<long long>(3ull*cells);
      auto*Y=allocate<long long>(cells);
      for(int col=0;col<5;++col){
        if(!mode&&(col==2||col==3)){
          all[mode][col].assign(3ull*cells,0);
          images[mode][col].assign(cells,0);
          continue;
        }
        Payload payload=col<2?(mode?old_t[col]:old_g[col]):col<4?four[col-2]:(mode?hook_t:hook_g);
        unsigned n=payload.mask.size();
        auto*m=allocate<unsigned>(n);auto*x=allocate<long long>(n);
        check(cudaMemcpy(m,payload.mask.data(),n*4ull,cudaMemcpyHostToDevice),"masks");
        check(cudaMemcpy(x,payload.value.data(),n*8ull,cudaMemcpyHostToDevice),"values");
        check(cudaMemset(H,0,cells*8ull),"H zero");check(cudaMemset(I,0,cells*8ull),"I zero");
        auto*t=allocate<pbw16::Term>(n);auto*guard=allocate<pbw16::Stats>(1);
        check(cudaMemset(guard,0,sizeof(pbw16::Stats)),"guard zero");
        if(payload.grade==16)p06a3::theta_map<<<(n+255)/256,256>>>(m,x,n);
        else theta_map18<<<(n+255)/256,256>>>(m,x,n);
        if(payload.grade==16)pbw16::terms<<<(n+255)/256,256>>>(m,x,n,t,guard);
        else terms18<<<(n+255)/256,256>>>(m,x,n,t,guard);
        pbw16::assemble<<<8192,256>>>(m,x,t,n,inverse,target,size,offset,H,I,guard);
        check(cudaMemset(pre,0,sizeof(p06a3::Stats)),"stage zero");
        p06a3::compare<<<(cells+255)/256,256>>>(H,I,cells,pre);
        p06a3::Stats stage{};pbw16::Stats g{};
        check(cudaMemcpy(&stage,pre,sizeof stage,cudaMemcpyDeviceToHost),"stage");
        check(cudaMemcpy(&g,guard,sizeof g,cudaMemcpyDeviceToHost),"guard");
        if(stage.bad||g.bad||!stage.nonzero_h)throw std::runtime_error("assembly");
        unsigned __int128 bound=(unsigned __int128)stage.max_h*14400u*max_block;
        if(bound>=(unsigned __int128)(1ull<<63))throw std::runtime_error("i64 bound");
        auto*z=allocate<p06membership::Stats>(1);check(cudaMemset(z,0,sizeof(p06membership::Stats)),"residual zero");
        p06membership::residuals<<<65536,128>>>(H,A,B,states,target,size,offset,ao,cells,R,z);
        check(cudaGetLastError(),"residual launch");check(cudaDeviceSynchronize(),"residual sync");
        p06membership::Stats zhost{};check(cudaMemcpy(&zhost,z,sizeof zhost,cudaMemcpyDeviceToHost),"residual stats");
        for(int t0=0;t0<3;++t0)if(zhost.checks[t0]!=cells||zhost.bad)throw std::runtime_error("residual checks");
        for(int t0=0;t0<3;++t0)max_residual[mode][col]=std::max(max_residual[mode][col],zhost.maximum[t0]);
        all[mode][col].resize(3ull*cells);
        check(cudaMemcpy(all[mode][col].data(),R,3ull*cells*8ull,cudaMemcpyDeviceToHost),"residual values");
        auto*image_stats=allocate<p06a3::Stats>(1);
        check(cudaMemset(image_stats,0,sizeof(p06a3::Stats)),"image stats zero");
        p06a3::image<<<65536,128>>>(H,A,states,target,size,offset,ao,Y,image_stats);
        check(cudaGetLastError(),"image launch");check(cudaDeviceSynchronize(),"image sync");
        p06a3::Stats ih{};check(cudaMemcpy(&ih,image_stats,sizeof ih,cudaMemcpyDeviceToHost),"image stats");
        if(ih.bad||ih.image_checks!=cells)throw std::runtime_error("image coverage");
        max_image[mode][col]=ih.max_y;
        images[mode][col].resize(cells);
        check(cudaMemcpy(images[mode][col].data(),Y,cells*8ull,cudaMemcpyDeviceToHost),"image values");
        cudaFree(image_stats);
        cudaFree(m);cudaFree(x);cudaFree(t);cudaFree(guard);cudaFree(z);
      }
      cudaFree(target);cudaFree(size);cudaFree(offset);cudaFree(temp);cudaFree(H);cudaFree(I);cudaFree(R);cudaFree(Y);
    }
    NullStats null_report[2]{};
    for(int mode=0;mode<2;++mode){
      unsigned __int128 b1=5*(unsigned __int128)max_residual[mode][0]+20*(unsigned __int128)max_residual[mode][1]+15*(unsigned __int128)max_residual[mode][2];
      unsigned __int128 b2=3*(unsigned __int128)max_residual[mode][0]+12*(unsigned __int128)max_residual[mode][1]+(unsigned __int128)max_residual[mode][4];
      if(std::max(b1,b2)>=(unsigned __int128)(1ull<<63))throw std::runtime_error("null combination bound");
      unsigned long long stride=3ull*counts[mode];
      auto*joined=allocate<long long>(5ull*stride);auto*z=allocate<NullStats>(1);
      for(int col=0;col<5;++col)check(cudaMemcpy(joined+col*stride,all[mode][col].data(),stride*8ull,cudaMemcpyHostToDevice),"join upload");
      check(cudaMemset(z,0,sizeof(NullStats)),"null zero");
      null_checks<<<(stride+255)/256,256>>>(joined,stride,z);
      check(cudaGetLastError(),"null launch");check(cudaDeviceSynchronize(),"null sync");
      check(cudaMemcpy(&null_report[mode],z,sizeof(NullStats),cudaMemcpyDeviceToHost),"null stats");
      if(null_report[mode].checks!=stride||null_report[mode].nonzero[0]||null_report[mode].nonzero[1])
        throw std::runtime_error("null identity or coverage");
      cudaFree(joined);cudaFree(z);
    }
    std::array<Rank,2> ranks{Rank(1000003),Rank(1000003)};
    for(int sign=0;sign<2;++sign){
      for(int mode=0;mode<2;++mode){size_t cells=counts[mode];
        for(int op:{sign,2})for(size_t i=0;i<cells;++i){
          std::array<long long,5> row{};
          for(int col=0;col<5;++col)row[col]=all[mode][col][op*cells+i];
          ranks[sign].add(row,mode,op,i);
        }
      }
    }
    if(!null_report[1].nonzero[2]||ranks[0].rank!=3||ranks[1].rank!=3||!minor3(ranks[0].witnesses)||!minor3(ranks[1].witnesses))
      throw std::runtime_error("rank or mutation witness");
    unsigned long long candidate_nonzero[2][2]{},candidate_max[2][2]{},candidate_mutated[2]{};
    unsigned long long first_cell[2]{~0ull,~0ull},second_cell[2]{~0ull,~0ull};
    long long first_value[2][2]{};
    int image_rank[2]{};__int128 image_minor[2]{};
    for(int mode=0;mode<2;++mode){
      unsigned __int128 b1=5*(unsigned __int128)max_image[mode][0]+20*(unsigned __int128)max_image[mode][1]+15*(unsigned __int128)max_image[mode][2];
      unsigned __int128 b2=3*(unsigned __int128)max_image[mode][0]+12*(unsigned __int128)max_image[mode][1]+(unsigned __int128)max_image[mode][4];
      if(std::max(b1,b2)>=(unsigned __int128)(1ull<<63))throw std::runtime_error("candidate image bound");
      for(size_t i=0;i<counts[mode];++i){
        __int128 x=-5*(__int128)images[mode][0][i]-20*(__int128)images[mode][1][i]+14*(__int128)images[mode][2][i];
        __int128 y=3*(__int128)images[mode][0][i]+12*(__int128)images[mode][1][i]+(__int128)images[mode][4][i];
        __int128 mutated=x+images[mode][2][i];
        if(mutated)++candidate_mutated[mode];
        if(x){++candidate_nonzero[mode][0];candidate_max[mode][0]=std::max(candidate_max[mode][0],(unsigned long long)(x<0?-x:x));}
        if(y){++candidate_nonzero[mode][1];candidate_max[mode][1]=std::max(candidate_max[mode][1],(unsigned long long)(y<0?-y:y));}
        if(!x&&!y)continue;
        if(first_cell[mode]==~0ull){first_cell[mode]=i;first_value[mode][0]=(long long)x;first_value[mode][1]=(long long)y;image_rank[mode]=1;continue;}
        if(image_rank[mode]==1){
          __int128 det=(__int128)first_value[mode][0]*y-(__int128)first_value[mode][1]*x;
          if(det){second_cell[mode]=i;image_minor[mode]=det;image_rank[mode]=2;}
        }
      }
    }
    if(candidate_nonzero[0][0]||!candidate_mutated[1])throw std::runtime_error("S1 gauge Ward or mutation");
    std::ofstream out(argv[4]);
    out<<"{\"schema\":\"p06-a3-q1-theta18-image-v1\",\"passed\":true,\"cells\":["<<counts[0]<<","<<counts[1]<<"],\"modulus\":1000003,\"rank\":["<<ranks[0].rank<<","<<ranks[1].rank<<"],\"witness\":[";
    for(int sign=0;sign<2;++sign){if(sign)out<<",";out<<"[";
      for(int k=0;k<ranks[sign].rank;++k){if(k)out<<",";out<<"{\"location\":["<<ranks[sign].locations[k][0]<<","<<ranks[sign].locations[k][1]<<","<<ranks[sign].locations[k][2]<<"],\"row\":[";
        for(int j=0;j<5;++j){if(j)out<<",";out<<ranks[sign].witnesses[k][j];}out<<"]}";}
      out<<"]";}
    out<<"],\"exact_minor3\":[";
    for(int sign=0;sign<2;++sign){if(sign)out<<",";out<<"\""<<p06a3::decimal(minor3(ranks[sign].witnesses))<<"\"";}
    out<<"],\"null_checks\":[";
    for(int mode=0;mode<2;++mode){if(mode)out<<",";
      out<<"{\"cells\":"<<null_report[mode].checks<<",\"nonzero\":["<<null_report[mode].nonzero[0]<<","<<null_report[mode].nonzero[1]<<","<<null_report[mode].nonzero[2]<<"],\"maximum\":["<<null_report[mode].maximum[0]<<","<<null_report[mode].maximum[1]<<","<<null_report[mode].maximum[2]<<"]}";}
    out<<"],\"candidate_image_nonzero\":[["<<candidate_nonzero[0][0]<<","<<candidate_nonzero[0][1]<<"],["<<candidate_nonzero[1][0]<<","<<candidate_nonzero[1][1]<<"]],\"candidate_image_rank\":["<<image_rank[0]<<","<<image_rank[1]<<"],\"candidate_image_minor\":[\""<<p06a3::decimal(image_minor[0])<<"\",\""<<p06a3::decimal(image_minor[1])<<"\"],\"candidate_image_first_cell\":["<<first_cell[0]<<","<<first_cell[1]<<"],\"candidate_image_second_cell\":["<<second_cell[0]<<","<<second_cell[1]<<"],\"candidate_mutation_nonzero\":["<<candidate_mutated[0]<<","<<candidate_mutated[1]<<"],\"scope\":\"Nonnull p=z exact constrained-source rank and ambient Fhat120 images of the correctly graded T1,T2 source combinations. Global momentum-polynomial extension and null physical retention require separate argument; no off-shell closure claimed.\"}\n";
    if(!out)throw std::runtime_error("output");
    check(cudaDeviceReset(),"reset");return 0;
  }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
