// Small exact super-sign benchmark, not an 11D coefficient replay.
#include <cuda_runtime.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
constexpr int L=7,P=3,MON=L*L*P*P*4*16,N=16*MON,PRIME=65521;
void ck(cudaError_t x){if(x!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(x));}
struct Stats{unsigned overflow,bad,nonzero_tail,chain_bad,source_bad,normalization_bad,square_bad,controls,homotopy_bad,transfer_bad,algebra_bad,homotopy_nonzero,transfer_nonzero,wrong_homotopy_controls;unsigned long long checks;};
struct M{int a,b,p,q,t,e,c;};
__device__ M unpack(int x){M m;m.e=x%16;x/=16;m.t=x%4;x/=4;m.q=x%P;x/=P;m.p=x%P;x/=P;m.b=x%L;x/=L;m.a=x%L;m.c=x/L;return m;}
__device__ int pack(M m){return (((((m.c*L+m.a)*L+m.b)*P+m.p)*P+m.q)*4+m.t)*16+m.e;}
__device__ int mod(long long x){int y=x%PRIME;return y<0?y+PRIME:y;}
__device__ int inv(int x){int r=1,n=PRIME-2;while(n){if(n&1)r=mod((long long)r*x);x=mod((long long)x*x);n>>=1;}return r;}
__device__ int sign(int mask,int a){return (__popc(mask&((1<<a)-1))&1)?-1:1;}
__device__ void emit(int*out,M m,long long z,Stats*s){if(!z)return;if(m.a>=L||m.b>=L||m.p>=P||m.q>=P){atomicAdd(&s->overflow,1u);return;}atomicAdd(out+pack(m),mod(z));}
__global__ void init(int*x){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<16){M m{0,0,0,0,0,j,j};x[pack(m)]=1;}}
__global__ void norm(int*x){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N)x[j]=mod(x[j]);}
// 0=V, 1=negative h, 2=delta, 3=d, 4=Q, 5=broken delta, 6/7=supercharges.
__global__ void apply(const int*x,int*y,int op,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=N||!x[j])return;M m=unpack(j);int z=x[j],st=(__popc(m.t)&1)?-1:1;
 for(int a=0;a<2;++a){int bit=1<<a;
  if(op==6||op==7){if(a!=op-6)continue;if(m.t&bit){M n=m;n.t^=bit;emit(y,n,(long long)z*sign(m.t,a),s);}else{M n=m;n.t|=bit;if(a)++n.q;else ++n.p;emit(y,n,(long long)z*sign(m.t,a),s);}continue;}
  if((op==0||op==2||op==5)&&(m.e&(1<<(a+2)))){M n=m;n.e^=1<<(a+2);if(a)++n.b;else ++n.a;emit(y,n,(long long)z*st*sign(m.e,a+2),s);}
  if(op==1){int degree=m.a+m.b+__popc(m.t),power=a?m.b:m.a;if(power&&!(m.t&bit)){M n=m;if(a)--n.b;else --n.a;n.t|=bit;emit(y,n,-(long long)z*power*sign(m.t,a)*inv(degree),s);}continue;}
  if((op==0||op==2||op==5)&&(m.e&bit)){M n=m;n.e^=bit;if(a)n.b+=2;else n.a+=2;emit(y,n,(long long)z*st*sign(m.e,a),s);}
  if((op==2||op==3||op==5)&&!(m.e&bit)){M n=m;n.e|=bit;if(a)++n.q;else ++n.p;emit(y,n,(long long)z*st*sign(m.e,a),s);}
  if((op==2||op==4||op==5)&&(m.t&bit)){M n=m;n.t^=bit;if(a)++n.b;else ++n.a;emit(y,n,(long long)z*sign(m.t,a),s);}
  if((op==0||op==2||op==4||op==5)&&!(m.t&bit)){M n=m;n.t|=bit;if(a){++n.b;++n.q;}else{++n.a;++n.p;}emit(y,n,(long long)z*sign(m.t,a)*(op==5?1:-1),s);}
 }
}
__global__ void add(int*x,const int*y){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N)x[j]=mod(x[j]+y[j]);}
__global__ void project(const int*x,int*y){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N){M m=unpack(j);y[j]=(m.e==0&&m.a<2&&m.b<2)?x[j]:0;}}
__global__ void compare(const int*x,const int*y,int mode,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=N)return;atomicAdd(&s->checks,1ull);bool bad=x[j]!=(y?y[j]:0);if(bad){if(mode==0)atomicAdd(&s->chain_bad,1u);if(mode==1)atomicAdd(&s->source_bad,1u);if(mode==2)atomicAdd(&s->nonzero_tail,1u);if(mode==3)atomicAdd(&s->square_bad,1u);if(mode==4)atomicAdd(&s->controls,1u);}}

__global__ void negate(int*x){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N)x[j]=mod(-x[j]);}
// Right composition acts on input columns, without a left theta sign.
__global__ void right(const int*x,int*y,int op,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=N||!x[j])return;M m=unpack(j);for(int a=0;a<2;++a){if(op<2){if(a!=op||m.c&(1<<(a+2)))continue;M n=m;n.c|=1<<(a+2);emit(y,n,-(long long)x[j]*sign(n.c,a+2),s);}else{if(!(m.c&(1<<a)))continue;M n=m;n.c^=1<<a;if(a)++n.q;else ++n.p;emit(y,n,(long long)x[j]*sign(n.c,a),s);}}}
__global__ void pi(const int*x,int*y){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N){M m=unpack(j);y[j]=!m.a&&!m.b&&!m.t?x[j]:0;}}
__global__ void difference(const int*a,const int*b,int*out){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N)out[j]=mod(a[j]-b[j]);}
__global__ void check(const int*a,const int*b,int mode,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=N)return;bool different=a[j]!=(b?b[j]:0);if(different){unsigned*counter=mode==0?&s->homotopy_bad:mode==1?&s->transfer_bad:mode==2?&s->algebra_bad:mode==3?&s->controls:&s->wrong_homotopy_controls;atomicAdd(counter,1u);}atomicAdd(&s->checks,1ull);}
__global__ void count(const int*x,int mode,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N&&x[j])atomicAdd(mode?&s->transfer_nonzero:&s->homotopy_nonzero,1u);}
__global__ void translation(const int*x,int*y,int a,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=N||!x[j])return;M m=unpack(j);if(a)++m.q;else ++m.p;emit(y,m,2ll*x[j],s);}
int main(int argc,char**argv){try{if(argc!=2)throw std::runtime_error("OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));std::vector<int*>v(22);for(auto&x:v){ck(cudaMalloc(&x,N*4));ck(cudaMemset(x,0,N*4));}Stats*s;ck(cudaMalloc(&s,sizeof(Stats)));ck(cudaMemset(s,0,sizeof(Stats)));int blocks=(N+255)/256;
 auto op=[&](const int*x,int*y,int kind){ck(cudaMemset(y,0,N*4));apply<<<blocks,256>>>(x,y,kind,s);norm<<<blocks,256>>>(y);};
 auto rightop=[&](const int*x,int*y,int kind){ck(cudaMemset(y,0,N*4));right<<<blocks,256>>>(x,y,kind,s);norm<<<blocks,256>>>(y);};
 auto series=[&](const int*seed,int*output,bool homotopy){if(homotopy){op(seed,v[19],1);negate<<<blocks,256>>>(v[19]);}else ck(cudaMemcpy(v[19],seed,N*4,cudaMemcpyDeviceToDevice));ck(cudaMemcpy(output,v[19],N*4,cudaMemcpyDeviceToDevice));for(int j=0;j<3;++j){op(v[19],v[20],0);op(v[20],v[21],1);add<<<blocks,256>>>(output,v[21]);ck(cudaMemcpy(v[19],v[21],N*4,cudaMemcpyDeviceToDevice));}compare<<<blocks,256>>>(v[19],nullptr,2,s);};
 init<<<1,32>>>(v[0]);series(v[0],v[1],false);rightop(v[1],v[2],2);op(v[1],v[3],2);compare<<<blocks,256>>>(v[2],v[3],0,s);op(v[0],v[2],2);op(v[2],v[3],2);compare<<<blocks,256>>>(v[3],nullptr,3,s);
 for(int a=0;a<2;++a){op(v[1],v[2],6+a);pi<<<blocks,256>>>(v[2],v[3]);rightop(v[0],v[4],a);check<<<blocks,256>>>(v[3],v[4],1,s);count<<<blocks,256>>>(v[4],1,s);
 series(v[2],v[5],true);count<<<blocks,256>>>(v[5],0,s);rightop(v[1],v[6],a);difference<<<blocks,256>>>(v[2],v[6],v[7]);op(v[5],v[8],2);rightop(v[5],v[9],2);difference<<<blocks,256>>>(v[8],v[9],v[10]);check<<<blocks,256>>>(v[7],v[10],0,s);
 // Wrong transferred charge sign and wrong homotopy sign are separate controls.
 add<<<blocks,256>>>(v[2],v[6]);check<<<blocks,256>>>(v[2],v[10],3,s);negate<<<blocks,256>>>(v[10]);check<<<blocks,256>>>(v[7],v[10],4,s);
 ck(cudaMemcpy(v[15+a],v[5],N*4,cudaMemcpyDeviceToDevice));
 for(int b=0;b<2;++b){op(v[1],v[11],6+a);op(v[11],v[12],6+b);op(v[1],v[11],6+b);op(v[11],v[13],6+a);add<<<blocks,256>>>(v[12],v[13]);ck(cudaMemset(v[14],0,N*4));if(a==b){translation<<<blocks,256>>>(v[1],v[14],a,s);norm<<<blocks,256>>>(v[14]);}check<<<blocks,256>>>(v[12],v[14],2,s);}}
 ck(cudaGetLastError());Stats r{};ck(cudaMemcpy(&r,s,sizeof r,cudaMemcpyDeviceToHost));bool ok=!r.overflow&&!r.bad&&!r.nonzero_tail&&!r.chain_bad&&!r.square_bad&&!r.homotopy_bad&&!r.transfer_bad&&!r.algebra_bad&&r.controls&&r.wrong_homotopy_controls&&r.homotopy_nonzero&&r.transfer_nonzero&&r.checks==17ull*N;
 std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);bin.write("SUSYHOM1",8);bin.write((char*)&r,sizeof r);std::vector<int>buffer(N);for(int index:{1,15,16}){ck(cudaMemcpy(buffer.data(),v[index],N*4,cudaMemcpyDeviceToHost));bin.write((char*)buffer.data(),N*4);}bin.close();std::ofstream out(argv[1]);out<<"{\"passed\":"<<(ok?"true":"false")<<",\"bad\":"<<r.bad<<",\"overflow\":"<<r.overflow<<",\"coefficient_checks\":"<<r.checks<<",\"expected_checks\":"<<17ull*N<<",\"tail_residuals\":"<<r.nonzero_tail<<",\"chain_residuals\":"<<r.chain_bad<<",\"square_residuals\":"<<r.square_bad<<",\"transfer_residuals\":"<<r.transfer_bad<<",\"homotopy_residuals\":"<<r.homotopy_bad<<",\"supercharge_algebra_residuals\":"<<r.algebra_bad<<",\"wrong_charge_sign_controls\":"<<r.controls<<",\"wrong_homotopy_sign_controls\":"<<r.wrong_homotopy_controls<<",\"nonzero_homotopy_coefficients\":"<<r.homotopy_nonzero<<",\"nonzero_transferred_charge_coefficients\":"<<r.transfer_nonzero<<",\"eleven_dimensional_coefficient_replay\":false,\"full_higher_coherence_verified\":false,\"irreducibility_proved\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");std::cout<<"passed="<<ok<<" homotopy_bad="<<r.homotopy_bad<<" transfer_bad="<<r.transfer_bad<<" overflow="<<r.overflow<<" checks="<<r.checks<<std::endl;return ok?0:1;}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
