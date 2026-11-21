// Complete the left reducibility homotopies and check the central dual join.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace ghost_homotopy {
constexpr int P=528,B=231,F=352,G=66,NR=11*P*G*G,N2=P*11*G,N3=P*11;
struct BosonStats {unsigned bad,controls,max_c,max_h;unsigned long long checks;};
struct FermionStats {unsigned bad,controls,max_c,max_j,max_h,coverage_bad;unsigned long long checks,inverse_checks;};
struct Stats {unsigned bad,controls,j_symmetry_bad,max_r;unsigned long long checks[5];};
__device__ void charges(int n,int&a,int&b){a=0;while(n>=32-a){n-=32-a;++a;}b=a+n;}
__device__ void pair(int n,int&a,int&b){a=0;while(n>=10-a){n-=10-a;++a;}b=a+1+n;}
__device__ int pairindex(int a,int b){return a*(21-a)/2+b-a-1;}
__device__ int triple(int a,int b,int c,int&sign){sign=1;if(a==b||a==c||b==c){sign=0;return 0;}int v[3]={a,b,c};for(int i=0;i<3;++i)for(int j=i+1;j<3;++j)if(v[i]>v[j]){int t=v[i];v[i]=v[j];v[j]=t;sign=-sign;}int n=0;for(int i=0;i<11;++i)for(int j=i+1;j<11;++j)for(int k=j+1;k<11;++k){if(i==v[0]&&j==v[1]&&k==v[2])return n;++n;}return -1;}
__global__ void maps(const full_susy::Step*g,const int8_t*c,int*gb,int*gf,int*tr){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<32*G*32){int a=x/(G*32),r=(x/32)%G,t=x%32,z;if(r<11)z=defect::bilinear(g,c,&r,1,a,t);else{int u,v;pair(r-11,u,v);int axes[2]={u,v};z=-defect::bilinear(g,c,axes,2,a,t);}gb[x]=z;}
    if(x<11*32*32*G){int p=x/(32*32*G),y=x%(32*32*G),a=y/(32*G),r=(y/G)%32,k=y%G,z=0;if(k<11&&k!=p){int axes[2]={p,k};auto v=full_susy::word(g,axes,2,a);if(v.to==r)z=-3*v.sign;}gf[x]=z;}
    if(x<11*P){int p=x/P,a,b;charges(x%P,a,b);tr[x]=defect::bilinear(g,c,&p,1,a,b,false);}
}
__global__ void residual(const int*gb,const int*gf,const int*tr,const long long*hb,const int*hf,int*r,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<NR){int p=x/(P*G*G),pairid=(x/(G*G))%P,row=(x/G)%G,col=x%G,a,b,z=0;charges(pairid,a,b);
        for(int t=0;t<32;++t){z+=gb[(a*G+row)*32+t]*gf[((p*32+b)*32+t)*G+col];z+=gb[(b*G+row)*32+t]*gf[((p*32+a)*32+t)*G+col];}z-=12*tr[p*P+pairid]*int(row==col);
        int field,sign=1;if(col<11){field=null_arrow::symidx(p,col);if(p==col)sign=2;}else{int u,v;pair(col-11,u,v);field=66+triple(p,u,v,sign);}
        long long value=36ll*z-(sign?(row<11?3:4)*sign*hb[(pairid*G+row)*B+field]:0);if(llabs(value)>1000000)atomicAdd(&s->bad,1u);r[x]=int(value);atomicMax(&s->max_r,unsigned(llabs(value)));
    }
    if(x<11*P*32*32){int p=x/(P*32*32),pairid=(x/(32*32))%P,row=(x/32)%32,col=x%32,a,b,z=0;charges(pairid,a,b);
        for(int t=0;t<G;++t){z+=gf[((p*32+a)*32+row)*G+t]*gb[(b*G+t)*32+col];z+=gf[((p*32+b)*32+row)*G+t]*gb[(a*G+t)*32+col];}z-=12*tr[p*P+pairid]*int(row==col);
        if(36ll*z!=4ll*hf[(pairid*32+row)*F+p*32+col])atomicAdd(&s->bad,1u);atomicAdd(&s->checks[0],1ull);
    }
}
__global__ void recover2(const int*r,int*h){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=N2)return;int q=i/(11*G),v=(i/G)%11,col=i%G,z=0;for(int p=0;p<11;++p)if(p!=v){int a=p<v?p:v,b=p<v?v:p,sign=p<v?1:-1;z+=sign*r[((p*P+q)*G+11+pairindex(a,b))*G+col];}h[i]=z;}
__global__ void verify2(const int*r,const int*h,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=NR)return;int p=x/(P*G*G),q=(x/(G*G))%P,row=(x/G)%G,col=x%G;long long rhs=0;if(row>=11){int a,b;pair(row-11,a,b);if(p==a)rhs+=h[(q*11+b)*G+col];if(p==b)rhs-=h[(q*11+a)*G+col];}long long lhs=10ll*r[x];if(lhs!=rhs)atomicAdd(&s->bad,1u);if(lhs!=-rhs)atomicAdd(&s->controls,1u);atomicAdd(&s->checks[1],1ull);}
__device__ long long vector_residual(const int*h,const int*tr,int p,int q,int row,int col){long long z=-4320ll*tr[p*P+q]*int(row==col);if(p!=col){int a=p<col?p:col,b=p<col?col:p,sign=p<col?1:-1;z-=sign*h[(q*11+row)*G+11+pairindex(a,b)];}return z;}
__global__ void recover3(const int*h2,const int*tr,long long*h3){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=N3)return;int q=i/11,col=i%11;long long z=0;for(int p=0;p<11;++p)z+=vector_residual(h2,tr,p,q,p,col);h3[i]=z;}
__global__ void verify3(const int*h2,const long long*h3,const int*tr,Stats*s){int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<11*P*11*11){int p=i/(P*11*11),q=(i/(11*11))%P,row=(i/11)%11,col=i%11;long long z=11*vector_residual(h2,tr,p,q,row,col),rhs=row==p?h3[q*11+col]:0;if(z!=rhs)atomicAdd(&s->bad,1u);atomicAdd(&s->checks[2],1ull);}
    if(i<11*P){int p=i/P,q=i%P;if(-47520ll*tr[i]!=h3[q*11+p])atomicAdd(&s->bad,1u);atomicAdd(&s->checks[3],1ull);}
}
__global__ void symmetry(const short*j,Stats*s){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=P*F*F)return;int q=i/(F*F),row=(i/F)%F,col=i%F;if(j[i]!=j[(q*F+col)*F+row])atomicAdd(&s->j_symmetry_bad,1u);atomicAdd(&s->checks[4],1ull);}
}
int main(int argc,char**argv){using namespace ghost_homotopy;try{
    if(argc!=5)throw std::runtime_error("usage: ghost_closure BASIS BOSON_WITNESS FERMION_WITNESS OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));char magic[8];
    std::ifstream basis(argv[1],std::ios::binary);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    std::ifstream bin(argv[2],std::ios::binary);bin.read(magic,8);BosonStats bs{};bin.read((char*)&bs,sizeof(bs));if(std::string(magic,8)!="BOSGAUH1"||bs.bad||bs.checks!=309920688)throw std::runtime_error("boson witness");std::vector<long long>bh(P*G*B);bin.read((char*)bh.data(),bh.size()*8);if(!bin)throw std::runtime_error("boson lift");auto*hb=alloc<long long>(bh.size());ck(cudaMemcpy(hb,bh.data(),bh.size()*8,cudaMemcpyHostToDevice));
    std::ifstream fin(argv[3],std::ios::binary);fin.read(magic,8);FermionStats fs{};fin.read((char*)&fs,sizeof(fs));if(std::string(magic,8)!="FERMEUH1"||fs.bad||fs.coverage_bad||fs.checks!=719634432)throw std::runtime_error("fermion witness");fin.seekg(11*F*F*2,std::ios::cur);std::vector<short>jh(P*F*F);fin.read((char*)jh.data(),jh.size()*2);std::vector<int>fh(P*32*F);fin.read((char*)fh.data(),fh.size()*4);if(!fin)throw std::runtime_error("fermion lifts");auto*j=alloc<short>(jh.size());auto*hf=alloc<int>(fh.size());ck(cudaMemcpy(j,jh.data(),jh.size()*2,cudaMemcpyHostToDevice));ck(cudaMemcpy(hf,fh.data(),fh.size()*4,cudaMemcpyHostToDevice));
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*steps=alloc<full_susy::Step>(352);auto*guard=alloc<full_susy::Stats>(1);full_susy::steps<<<4,256>>>(g,g+11264,steps,guard);auto*s=alloc<Stats>(1);auto*gb=alloc<int>(32*G*32);auto*gf=alloc<int>(11*32*32*G);auto*tr=alloc<int>(11*P);auto*r=alloc<int>(NR);auto*h2=alloc<int>(N2);auto*h3=alloc<long long>(N3);
    maps<<<(11*32*32*G+255)/256,256>>>(steps,g+11264,gb,gf,tr);residual<<<(NR+255)/256,256>>>(gb,gf,tr,hb,hf,r,s);recover2<<<(N2+255)/256,256>>>(r,h2);verify2<<<(NR+255)/256,256>>>(r,h2,s);recover3<<<(N3+255)/256,256>>>(h2,tr,h3);verify3<<<(11*P*11*11+255)/256,256>>>(h2,h3,tr,s);symmetry<<<(P*F*F+255)/256,256>>>(j,s);ck(cudaGetLastError());Stats result{};full_susy::Stats gs{};ck(cudaMemcpy(&result,s,sizeof(result),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&gs,guard,sizeof(gs),cudaMemcpyDeviceToHost));
    bool passed=!result.bad&&!gs.bad&&!result.j_symmetry_bad&&result.controls&&result.checks[0]==11ull*P*32*32&&result.checks[1]==NR&&result.checks[2]==11ull*P*11*11&&result.checks[3]==11ull*P&&result.checks[4]==1ull*P*F*F;
    std::ofstream payload(std::string(argv[4])+".bin",std::ios::binary);payload.write("GHSTHOM1",8);payload.write((char*)&result,sizeof(result));std::vector<int>hh2(N2);std::vector<long long>hh3(N3);ck(cudaMemcpy(hh2.data(),h2,N2*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hh3.data(),h3,N3*8,cudaMemcpyDeviceToHost));payload.write((char*)hh2.data(),N2*4);payload.write((char*)hh3.data(),N3*8);payload.close();
    std::ofstream out(argv[4]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<result.bad<<",\"gamma_guard_bad\":"<<gs.bad<<",\"J_symmetry_bad\":"<<result.j_symmetry_bad<<",\"wrong_reducibility_sign_controls\":"<<result.controls<<",\"max_parameter_residual\":"<<result.max_r<<",\"coefficient_checks\":[";for(int i=0;i<5;++i)out<<(i?",":"")<<result.checks[i];out<<"],\"homotopy_denominators\":[2160,23760],\"dual_extension_by_transpose\":true,\"higher_charge_coherence_verified\":false,\"physical_BV_sign_convention_verified\":false,\"off_shell_closure_verified\":false,\"prototype_only\":true}\n";out.close();if(!out||!payload)throw std::runtime_error("write");ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
