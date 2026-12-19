// Complete three-fermion cubic Ward contraction with exact integer limbs.
#include "threepoint_h_a_shared_v1.cuh"
namespace ppp {
using namespace threepoint;
using mixed_ward::Parts; using mixed_ward::Row; using mixed_ward::Form;
constexpr int K=352, F=231, KP=232, STATES=128, VM=4096, NM=F*128;
constexpr unsigned INNER=128*NM, CELLS=128*128*128*32;
struct Limbs { Parts lo,hi; };
struct Result {
 unsigned bad, inner_bad, outer_bad, residuals, controls, max_n, max_t, max_bv, max_term, first;
 unsigned long long inner_checks, outer_checks, rows;
 int witness[8];
};
Limbs limbs(size_t n){return {mixed_ward::parts(n),mixed_ward::parts(n)};}
__device__ void put(Limbs p,size_t i,Z x,unsigned*maximum,Result*z){
 unsigned v=max(abs(x.r),abs(x.i));atomicMax(maximum,v);
 if(v>16383){atomicAdd(&z->bad,1u);return;}
 p.lo.r[i]=x.r%128;p.lo.i[i]=x.i%128;p.hi.r[i]=x.r/128;p.hi.i[i]=x.i/128;
}
__device__ Z get(Limbs p,size_t i){return mixed_ward::get(p.lo,i)+Z(128)*mixed_ward::get(p.hi,i);}
__global__ void copy_p(const int*R,Z*p){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i<K*128)p[i]=Z(R[(231+i/128)*256+128+i%128]);}
__global__ void psi_pack(const Z*p,Parts out,Result*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=128*K)return;Z x=p[(i%K)*128+i/K];unsigned v=max(abs(x.r),abs(x.i));if(v>8){atomicAdd(&z->bad,1u);return;}out.r[i]=x.r;out.i[i]=x.i;}
__device__ Form form(int field,int a,int leg){int t[3];tuple(field,3,t);Form f{};for(int j=0;j<3;++j)if(t[j]==a)return f;int v[4]={a,t[0],t[1],t[2]},sign=1;for(int j=0;j<4;++j)for(int k=j+1;k<4;++k)if(v[j]>v[k]){int x=v[j];v[j]=v[k];v[k]=x;sign=-sign;}for(int j=0;j<4;++j)f.axes[j]=v[j];f.coefficient=Z(sign)*momentum(leg,a);return f;}
__global__ void pauli(const Row*g,const Z*psi,int leg,Limbs out,Result*z){
 unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=165*128*K)return;
 int field=i/(128*K),state=(i/K)%128,e=(i%K)/32,alpha=i%32;Z x;
 for(int k=0;k<4;++k){Form f=form(field,k,leg);if(!nz(f.coefficient))continue;bool has=false;for(int j=0;j<4;++j)has|=f.axes[j]==e;
 if(!has){for(int v=0;v<11;++v){if(v==e)continue;bool repeat=false;for(int j=0;j<4;++j)repeat|=v==f.axes[j];if(repeat)continue;int axes[6]={e,v,f.axes[0],f.axes[1],f.axes[2],f.axes[3]};x=x+f.coefficient*mixed_ward::bilinear(g,psi,axes,6,alpha,v,state);}}
 else for(int j=0;j<4;++j){int v=f.axes[j];if(v==e)continue;int bc[2],n=0;for(int h=0;h<4;++h)if(f.axes[h]!=e&&f.axes[h]!=v)bc[n++]=f.axes[h];int order[4]={e,bc[0],bc[1],v};x=x+Z(eta(e)*eta(v)*mixed_ward::permutation4(order))*f.coefficient*mixed_ward::bilinear(g,psi,bc,2,alpha,v,state);}}
 put(out,(66*128*K)+i,Z(4)*x,&z->max_n,z);
}
constexpr unsigned RMAT=66*K*K;
__device__ void addword(const Row*g,Z*M,int part,int h,int mu,int rho,int alpha,const int*axes,int length,Z value){
 if(!nz(value)||axes[0]==axes[1]||axes[0]==axes[2]||axes[1]==axes[2]||(length==5&&axes[3]==axes[4]))return;
 Row c=g[352+alpha];int at=c.col,sign=c.sign;for(int j=0;j<length;++j){Row r=g[axes[j]*32+at];at=r.col;sign*=r.sign;}
 unsigned index=part*RMAT+(h*K+mu*32+alpha)*K+rho*32+at;atomicAdd(&M[index].r,sign*value.r);atomicAdd(&M[index].i,sign*value.i);
}
__global__ void rs(const Row*g,int leg,Z*M){
 unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=66*1331*32)return;
 int alpha=i%32,rho=(i/32)%11,nu=(i/352)%11,mu=(i/(352*11))%11,h=i/(1331*32),ha=0,hb=0,ix=0;
 for(int a=0;a<11;++a)for(int b=a;b<11;++b)if(ix++==h){ha=a;hb=b;}
 for(int part=0;part<2;++part){Z d=momentum((leg+(part?1:2))%3,nu);
 if(ha==hb){int v[3]={mu,nu,rho};addword(g,M,part,h,mu,rho,alpha,v,3,Z(4*eta(ha))*d);}
 for(int e=0;e<(ha==hb?1:2);++e){int a=e?hb:ha,b=e?ha:hb;
 if(mu==a){int v[3]={b,nu,rho};addword(g,M,part,h,mu,rho,alpha,v,3,Z(-4*eta(mu))*d);}
 if(nu==a){int v[3]={mu,b,rho};addword(g,M,part,h,mu,rho,alpha,v,3,Z(-4*eta(nu))*d);}
 if(rho==a){int v[3]={mu,nu,b};addword(g,M,part,h,mu,rho,alpha,v,3,Z(-4*eta(rho))*d);}
 if(nu==a)for(int c=0;c<4;++c){int v[5]={mu,nu,rho,b,c};addword(g,M,part,h,mu,rho,alpha,v,5,Z(2)*momentum(leg,c));}
 }}
}
__global__ void rs_pack(const Z*M,const Z*psi,Limbs out,Result*z){
 unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=66*128*K)return;int h=i/(128*K),state=(i/K)%128,left=i%K;Z x;
 for(int right=0;right<K;++right){Z p=psi[right*128+state];if(nz(p))x=x+(M[(h*K+left)*K+right]-M[RMAT+(h*K+right)*K+left])*p;}
 put(out,i,x,&z->max_n,z);
}
__global__ void bf_pack(const int*bf,const Z*psi,Parts out,Result*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=VM*KP)return;int row=i/KP,field=i%KP,alpha=row/128,state=row%128;Z x;if(field<F)for(int t=0;t<K;++t){int b=bf[(alpha*F+field)*K+t];if(b)x=x+Z(b)*psi[t*128+state];}unsigned v=max(abs(x.r),abs(x.i));atomicMax(&z->max_bv,v);if(v>16){atomicAdd(&z->bad,1u);return;}out.r[i]=x.r;out.i[i]=x.i;}
void product(cublasHandle_t h,const int8_t*A,const int8_t*B,int*C,int nm,int fm,int k,int beta=0){int alpha=1;mixed_ward::cb(cublasGemmEx(h,CUBLAS_OP_T,CUBLAS_OP_N,nm,fm,k,&alpha,A,CUDA_R_8I,k,B,CUDA_R_8I,k,&beta,C,CUDA_R_32I,nm,CUBLAS_COMPUTE_32I,CUBLAS_GEMM_DEFAULT_TENSOR_OP));}
__global__ void sub(int*a,const int*b,unsigned n){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i<n)a[i]-=b[i];}
__global__ void combine(const int*r,const int*v,Z*out,unsigned n,int factor){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i<n)out[i]=out[i]+Z(factor)*Z(r[i],v[i]);}
void complex_product(cublasHandle_t h,Limbs a,Parts b,Z*out,int nm,int fm,int k){unsigned n=unsigned(nm)*fm;auto*r=alloc<int>(n);auto*v=alloc<int>(n);auto*t=alloc<int>(n);for(int limb=0;limb<2;++limb){Parts p=limb?a.hi:a.lo;product(h,p.r,b.r,r,nm,fm,k);product(h,p.i,b.i,t,nm,fm,k);sub<<<(n+255)/256,256>>>(r,t,n);product(h,p.r,b.i,v,nm,fm,k);product(h,p.i,b.r,v,nm,fm,k,1);combine<<<(n+255)/256,256>>>(r,v,out,n,limb?128:1);}ck(cudaFree(r));ck(cudaFree(v));ck(cudaFree(t));}
__global__ void independent(Limbs a,Parts b,const Z*out,int nm,int fm,int k,int stage,Result*z){
 unsigned lane=threadIdx.x%32,warp=(blockIdx.x*blockDim.x+threadIdx.x)/32,stride=gridDim.x*blockDim.x/32,n=unsigned(nm)*fm;
 for(unsigned i=warp;i<n;i+=stride){int r=0,v=0,ar=(i%nm)*(k/4),br=(i/nm)*(k/4);for(int limb=0;limb<2;++limb){Parts p=limb?a.hi:a.lo;const int*pr=(int*)p.r,*pi=(int*)p.i,*qr=(int*)b.r,*qi=(int*)b.i;int lr=0,li=0;for(int j=lane;j<k/4;j+=32){lr=__dp4a(pr[ar+j],qr[br+j],lr)-__dp4a(pi[ar+j],qi[br+j],0);li=__dp4a(pr[ar+j],qi[br+j],li);li=__dp4a(pi[ar+j],qr[br+j],li);}r+=(limb?128:1)*lr;v+=(limb?128:1)*li;}
 for(int d=16;d;d/=2){r+=__shfl_down_sync(0xffffffff,r,d);v+=__shfl_down_sync(0xffffffff,v,d);}if(!lane){if(r!=out[i].r||v!=out[i].i)atomicAdd(stage?&z->outer_bad:&z->inner_bad,1u);atomicAdd(stage?&z->outer_checks:&z->inner_checks,1ull);}}
}
__global__ void tensor_pack(const Z*input,Limbs output,Result*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=128*128*KP)return;int row=i/KP,field=i%KP,j=row/128,k=row%128;Z x;if(field<F)x=input[j*NM+field*128+k];put(output,i,x,&z->max_t,z);}
__global__ void ward(const Z*a,const Z*b,const Z*c,Result*z){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=CELLS)return;int alpha=i/(128*128*128),p=(i/(128*128))%128,q=(i/128)%128,r=i%128;Z x=a[i],y=b[(alpha*128+q)*16384+r*128+p],v=c[(alpha*128+r)*16384+p*128+q],s=x+y+v;if(nz(s)){atomicAdd(&z->residuals,1u);atomicMin(&z->first,i);}if(nz(x)||nz(y)||nz(v))atomicAdd(&z->controls,1u);atomicMax(&z->max_term,unsigned(max(max(abs(x.r),abs(x.i)),max(max(abs(y.r),abs(y.i)),max(abs(v.r),abs(v.i))))));if(!threadIdx.x)atomicAdd(&z->rows,(unsigned long long)min(unsigned(blockDim.x),CELLS-blockIdx.x*blockDim.x));}
__global__ void witness(const Z*a,const Z*b,const Z*c,Result*z){if(threadIdx.x||blockIdx.x||z->first>=CELLS)return;unsigned i=z->first;int alpha=i/(128*128*128),p=(i/(128*128))%128,q=(i/128)%128,r=i%128;Z x=a[i],y=b[(alpha*128+q)*16384+r*128+p],v=c[(alpha*128+r)*16384+p*128+q];z->witness[0]=x.r;z->witness[1]=x.i;z->witness[2]=y.r;z->witness[3]=y.i;z->witness[4]=v.r;z->witness[5]=v.i;z->witness[6]=x.r+y.r+v.r;z->witness[7]=x.i+y.i+v.i;}
}
int main(int argc,char**argv){using namespace threepoint;try{
 if(argc!=7)throw std::runtime_error("GAMMA NULL_REPS FRAME_R FRAME_Q BF OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
 auto*g=load<int8_t>(argv[1],"H1760MJ1",16392,12288);auto*R=load<int>(argv[2],"NULLQH01",2120,583*256);
 Z*psi[3];psi[0]=alloc<Z>(352*128);ppp::copy_p<<<176,256>>>(R,psi[0]);psi[1]=load<Z>(argv[4],"PSIQFR01",8+48+2*1024*sizeof(Z),352*128);psi[2]=load<Z>(argv[3],"3PFRAME1",16448,352*128);
 auto*bf=load<int>(argv[5],"QGAUGEP1",32,32*231*352);auto*z=alloc<ppp::Result>(1);unsigned first=ppp::CELLS;ck(cudaMemcpy(&z->first,&first,4,cudaMemcpyHostToDevice));auto*guard=alloc<mixed_ward::Result>(1);auto*rows=alloc<mixed_ward::Row>(384);mixed_ward::row_maps<<<2,256>>>(g,rows,guard);
 cublasHandle_t handle;mixed_ward::cb(cublasCreate(&handle));Z*terms[3];ppp::Limbs tensors[3];mixed_ward::Parts bv[3];
 for(int leg=0;leg<3;++leg){int j=(leg+1)%3,k=(leg+2)%3;auto n=ppp::limbs(ppp::NM*ppp::K);auto*M=alloc<Z>(2*ppp::RMAT);ppp::rs<<<(66*1331*32+255)/256,256>>>(rows,leg,M);ppp::rs_pack<<<(66*128*352+255)/256,256>>>(M,psi[k],n,z);ppp::pauli<<<(165*128*352+255)/256,256>>>(rows,psi[k],leg,n,z);ck(cudaFree(M));auto pj=mixed_ward::parts(128*352);ppp::psi_pack<<<176,256>>>(psi[j],pj,z);bv[leg]=mixed_ward::parts(ppp::VM*ppp::KP);ppp::bf_pack<<<(ppp::VM*ppp::KP+255)/256,256>>>(bf,psi[leg],bv[leg],z);
 ppp::Result pre{};ck(cudaMemcpy(&pre,z,sizeof pre,cudaMemcpyDeviceToHost));if(pre.bad)throw std::runtime_error("coefficient packing guard: "+std::to_string(pre.bad));
 auto*inner=alloc<Z>(ppp::INNER);ppp::complex_product(handle,n,pj,inner,ppp::NM,128,352);ppp::independent<<<8192,256>>>(n,pj,inner,ppp::NM,128,352,0,z);tensors[leg]=ppp::limbs(16384*ppp::KP);ppp::tensor_pack<<<(16384*ppp::KP+255)/256,256>>>(inner,tensors[leg],z);ck(cudaFree(inner));for(auto p:{n.lo,n.hi,pj}){ck(cudaFree(p.r));ck(cudaFree(p.i));}
 ck(cudaMemcpy(&pre,z,sizeof pre,cudaMemcpyDeviceToHost));if(pre.bad||pre.inner_bad)throw std::runtime_error("inner contraction or tensor guard");terms[leg]=alloc<Z>(ppp::CELLS);ppp::complex_product(handle,tensors[leg],bv[leg],terms[leg],16384,4096,ppp::KP);ppp::independent<<<8192,256>>>(tensors[leg],bv[leg],terms[leg],16384,4096,ppp::KP,1,z);std::cout<<"cyclic_leg="<<leg<<" queued\n"<<std::flush;
 }
 mixed_ward::cb(cublasDestroy(handle));ppp::ward<<<(ppp::CELLS+255)/256,256>>>(terms[0],terms[1],terms[2],z);ppp::witness<<<1,1>>>(terms[0],terms[1],terms[2],z);ck(cudaGetLastError());ppp::Result h{};mixed_ward::Result gh{};ck(cudaMemcpy(&h,z,sizeof h,cudaMemcpyDeviceToHost));ck(cudaMemcpy(&gh,guard,sizeof gh,cudaMemcpyDeviceToHost));bool ok=!gh.bad&&!h.bad&&!h.inner_bad&&!h.outer_bad&&!h.residuals&&h.controls&&h.inner_checks==3ull*ppp::INNER&&h.outer_checks==3ull*ppp::CELLS&&h.rows==ppp::CELLS;
 std::ofstream bin(std::string(argv[6])+".bin",std::ios::binary);bin.write("PPPWARD1",8);bin.write((char*)&h,sizeof h);for(int leg=0;leg<3;++leg){for(auto p:{tensors[leg].lo,tensors[leg].hi}){emit(bin,p.r,16384*ppp::KP);emit(bin,p.i,16384*ppp::KP);}emit(bin,bv[leg].r,ppp::VM*ppp::KP);emit(bin,bv[leg].i,ppp::VM*ppp::KP);}bin.close();std::ofstream out(argv[6]);out<<"{\"passed\":"<<(ok?"true":"false")<<",\"bad\":"<<h.bad+gh.bad<<",\"complex_rows\":"<<h.rows<<",\"inner_independent_checks\":"<<h.inner_checks<<",\"outer_independent_checks\":"<<h.outer_checks<<",\"inner_mismatches\":"<<h.inner_bad<<",\"outer_mismatches\":"<<h.outer_bad<<",\"ward_residuals\":"<<h.residuals<<",\"nonzero_cyclic_controls\":"<<h.controls<<",\"max_N_T_BV_term\":["<<h.max_n<<","<<h.max_t<<","<<h.max_bv<<","<<h.max_term<<"],\"first_residual_row\":"<<h.first<<",\"first_residual_terms\":[";for(int i=0;i<8;++i){if(i)out<<",";out<<h.witness[i];}out<<"],\"nonlinear_completion_verified\":false,\"irreducibility_proved\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");std::cout<<"passed="<<ok<<" residuals="<<h.residuals<<"\n";return ok?0:1;
}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
