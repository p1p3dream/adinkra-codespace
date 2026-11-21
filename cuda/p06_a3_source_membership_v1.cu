// Exact M_plus, M_minus and N_old tests on the two A3 source copies.
#include "primitive_scalar_pbw_rectangular_v1.cuh"
#define main p06_a3_previous_main
#include "p06_a3_rank120_gauge_highest_v1.cu"
#undef main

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
        }else{
          nold+=h*(B[ao[mid]+j]-(mid==col?960:0));
        }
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

int main(int argc,char**argv){
  using namespace scalar_constraint_probe;using namespace p06a3;using namespace p06membership;
  try{
    if(argc!=5)throw std::runtime_error("usage PBW B8 P06_DIRECTORY OUTPUT");
    check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"sync");
    std::ifstream pf(argv[1],std::ios::binary);char magic[8];pbw16::Stats prior{};
    pf.read(magic,8);pf.read((char*)&prior,sizeof prior);
    if(!pf||std::string(magic,8)!="OMEGAPB1"||prior.bad||prior.clifford_bad||prior.matrix_bad||prior.cells!=3140062)
      throw std::runtime_error("PBW prerequisite");
    auto*states=p06a3::read<unsigned>(pf,65536);
    auto*old_start=p06a3::read<unsigned>(pf,65536);
    auto*old_size=p06a3::read<unsigned>(pf,65536);
    auto*ao=p06a3::read<unsigned>(pf,65536);
    pf.seekg(65536*4,std::ios::cur);
    auto*A=p06a3::read<long long>(pf,prior.cells);
    auto*pre=allocate<p06a3::Stats>(1);check(cudaMemset(pre,0,sizeof(p06a3::Stats)),"preflight zero");
    p06a3::normalize_omega<<<(prior.cells+255)/256,256>>>(A,prior.cells,pre);
    std::ifstream bf(argv[2],std::ios::binary);B8Stats bs{};
    bf.read(magic,8);bf.read((char*)&bs,sizeof bs);
    if(!bf||std::string(magic,8)!="SCALP4B1"||bs.bad||bs.charge_bad||bs.eigen_bad||bs.polynomial_bad||bs.maximum>13440||bs.eigen[0]!=-5280||bs.eigen[1]!=-5280||bs.other[0]!=960||bs.other[1]!=960)
      throw std::runtime_error("B8 prerequisite");
    auto*B=p06a3::read<long long>(bf,prior.cells);
    auto*key=allocate<uint64_t>(65536);auto*inverse=allocate<unsigned>(65536);
    p06a3::keys<<<256,256>>>(states,key,inverse,pre);
    p06a3::Stats initial{};check(cudaMemcpy(&initial,pre,sizeof initial,cudaMemcpyDeviceToHost),"initial");
    if(initial.bad)throw std::runtime_error("PBW normalize");
    std::vector<std::vector<std::vector<long long>>> all(2,std::vector<std::vector<long long>>(2));
    std::vector<std::vector<p06membership::Stats>> stage(2,std::vector<p06membership::Stats>(2));
    for(int mode=0;mode<2;++mode){
      auto*target=allocate<unsigned>(65536);auto*size=allocate<unsigned>(65536);
      auto*offset=allocate<unsigned>(65536);
      p06a3::targets<<<256,256>>>(states,key,target,size,mode,pre);
      size_t temp_bytes=0;check(cub::DeviceScan::ExclusiveSum(nullptr,temp_bytes,size,offset,65536),"scan query");
      void*temp;check(cudaMalloc(&temp,temp_bytes),"temp");
      check(cub::DeviceScan::ExclusiveSum(temp,temp_bytes,size,offset,65536),"scan");
      unsigned last_offset,last_size;check(cudaMemcpy(&last_offset,offset+65535,4,cudaMemcpyDeviceToHost),"last offset");
      check(cudaMemcpy(&last_size,size+65535,4,cudaMemcpyDeviceToHost),"last size");
      unsigned cells=last_offset+last_size;
      if(!cells||cells>10000000)throw std::runtime_error("cells bound");
      std::vector<unsigned>sizes(65536);check(cudaMemcpy(sizes.data(),size,65536*4,cudaMemcpyDeviceToHost),"sizes");
      unsigned max_block=*std::max_element(sizes.begin(),sizes.end());
      auto*H=allocate<long long>(cells);auto*I=allocate<long long>(cells);
      auto*R=allocate<long long>(3ull*cells);
      std::string input=std::string(argv[3])+(mode?"/actual-image-a3-transverse-highest-two-copy.bin":"/actual-image-a3-gauge-highest-two-copy.bin");
      std::ifstream in(input,std::ios::binary);unsigned count;
      in.read(magic,8);in.read((char*)&count,4);
      if(!in||std::string(magic,8)!="P06A3GH1"||count!=2)throw std::runtime_error("source payload");
      for(int copy=0;copy<2;++copy){
        unsigned n;in.read((char*)&n,4);if(!in||n<1000||n>500000)throw std::runtime_error("source count");
        std::vector<unsigned>hm(n);std::vector<long long>hx(n);
        for(unsigned j=0;j<n;++j){in.read((char*)&hm[j],4);in.read((char*)&hx[j],8);}
        if(!in)throw std::runtime_error("source read");
        auto*m=allocate<unsigned>(n);auto*x=allocate<long long>(n);
        check(cudaMemcpy(m,hm.data(),n*4ull,cudaMemcpyHostToDevice),"masks");
        check(cudaMemcpy(x,hx.data(),n*8ull,cudaMemcpyHostToDevice),"values");
        check(cudaMemset(H,0,cells*8ull),"H zero");check(cudaMemset(I,0,cells*8ull),"I zero");
        auto*t=allocate<pbw16::Term>(n);auto*guard=allocate<pbw16::Stats>(1);
        check(cudaMemset(guard,0,sizeof(pbw16::Stats)),"guard zero");
        p06a3::theta_map<<<(n+255)/256,256>>>(m,x,n);
        pbw16::terms<<<(n+255)/256,256>>>(m,x,n,t,guard);
        pbw16::assemble<<<8192,256>>>(m,x,t,n,inverse,target,size,offset,H,I,guard);
        check(cudaMemset(pre,0,sizeof(p06a3::Stats)),"stage preflight zero");
        p06a3::compare<<<(cells+255)/256,256>>>(H,I,cells,pre);
        p06a3::Stats check_stage{};pbw16::Stats check_guard{};
        check(cudaMemcpy(&check_stage,pre,sizeof check_stage,cudaMemcpyDeviceToHost),"check stage");
        check(cudaMemcpy(&check_guard,guard,sizeof check_guard,cudaMemcpyDeviceToHost),"check guard");
        if(check_stage.bad||check_guard.bad||!check_stage.nonzero_h)throw std::runtime_error("assembly");
        unsigned __int128 bound=(unsigned __int128)check_stage.max_h*14400u*max_block;
        if(bound>=(unsigned __int128)(1ull<<63))throw std::runtime_error("i64 bound");
        auto*z=allocate<p06membership::Stats>(1);check(cudaMemset(z,0,sizeof(p06membership::Stats)),"residual stats zero");
        residuals<<<65536,128>>>(H,A,B,states,target,size,offset,ao,cells,R,z);
        check(cudaGetLastError(),"residual kernel");check(cudaDeviceSynchronize(),"residual sync");
        check(cudaMemcpy(&stage[mode][copy],z,sizeof(p06membership::Stats),cudaMemcpyDeviceToHost),"stats");
        for(int t0=0;t0<3;++t0)if(stage[mode][copy].checks[t0]!=cells||stage[mode][copy].bad)
          throw std::runtime_error("residual checks");
        all[mode][copy].resize(3ull*cells);
        check(cudaMemcpy(all[mode][copy].data(),R,3ull*cells*8ull,cudaMemcpyDeviceToHost),"residual values");
        cudaFree(m);cudaFree(x);cudaFree(t);cudaFree(guard);cudaFree(z);
      }
      cudaFree(target);cudaFree(size);cudaFree(offset);cudaFree(temp);cudaFree(H);cudaFree(I);cudaFree(R);
    }
    std::ofstream out(argv[4]);
    out<<"{\"schema\":\"p06-a3-source-membership-v1\",\"passed\":true,\"residuals\":[";
    for(int mode=0;mode<2;++mode){if(mode)out<<",";out<<"[";
      for(int copy=0;copy<2;++copy){if(copy)out<<",";out<<"[";
        for(int t=0;t<3;++t){if(t)out<<",";out<<stage[mode][copy].nonzero[t];}
        out<<"]";}out<<"]";}out<<"],\"maximum\":[";
    for(int mode=0;mode<2;++mode){if(mode)out<<",";out<<"[";
      for(int copy=0;copy<2;++copy){if(copy)out<<",";out<<"[";
        for(int t=0;t<3;++t){if(t)out<<",";out<<stage[mode][copy].maximum[t];}
        out<<"]";}out<<"]";}out<<"],\"operator_rank\":[";
    long long operator_witness[2][3][2]{};
    for(int mode=0;mode<2;++mode){if(mode)out<<",";out<<"[";
      size_t cells=all[mode][0].size()/3;
      for(int t=0;t<3;++t){if(t)out<<",";
        bool any=false;long long first_a=0,first_b=0;int rank=0;
        for(size_t i=0;i<cells;++i){
          long long a=all[mode][0][t*cells+i],b=all[mode][1][t*cells+i];
          if(!a&&!b)continue;
          if(!any){first_a=a;first_b=b;any=true;rank=1;}
          else if((__int128)first_a*b-(__int128)first_b*a){rank=2;break;}
        }
        operator_witness[mode][t][0]=first_a;
        operator_witness[mode][t][1]=first_b;
        out<<rank;
      }out<<"]";
    }
    out<<"],\"operator_first_witness\":[";
    for(int mode=0;mode<2;++mode){if(mode)out<<",";out<<"[";
      for(int t=0;t<3;++t){if(t)out<<",";
        out<<"["<<operator_witness[mode][t][0]<<","<<operator_witness[mode][t][1]<<"]";
      }out<<"]";
    }
    out<<"],\"combined_rank\":[";
    std::string minors[2];
    for(int sign=0;sign<2;++sign){if(sign)out<<",";
      bool any=false;long long a0=0,b0=0,a1=0,b1=0;int rank=0;
      for(int mode=0;mode<2;++mode){size_t cells=all[mode][0].size()/3;
        for(int t:{sign,2})for(size_t i=0;i<cells;++i){
          long long a=all[mode][0][t*cells+i],b=all[mode][1][t*cells+i];
          if(!a&&!b)continue;
          if(!any){a0=a;b0=b;any=true;rank=1;}
          else if((__int128)a0*b-(__int128)b0*a){a1=a;b1=b;rank=2;break;}
        }
        if(rank==2)break;
      }
      out<<rank;
      minors[sign]=p06a3::decimal(rank==2?(__int128)a0*b1-(__int128)b0*a1:0);
    }
    out<<"],\"combined_minor\":[\""<<minors[0]<<"\",\""<<minors[1]
       <<"\"],\"scope\":\"At unit nonnull p=z, exact M_plus/M_minus/N_old residuals on gauge and transverse highest A3 inputs. Rank tests common coefficient combinations across both source types; no momentum-dressed correction or null fiber.\"}\n";
    if(!out)throw std::runtime_error("output");
    check(cudaDeviceReset(),"reset");return 0;
  }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
