// Small exact super-sign benchmark, not an 11D coefficient replay.
#include <cuda_runtime.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
constexpr int L=7,P=3,MON=L*L*P*P*4*4,N=4*MON,PRIME=65521;
void ck(cudaError_t x){if(x!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(x));}
struct Stats{unsigned overflow,bad,nonzero_tail,chain_bad,source_bad,normalization_bad,square_bad,controls;unsigned long long checks;};
struct M{int a,b,p,q,t,e,c;};
__device__ M unpack(int x){M m;m.e=x%4;x/=4;m.t=x%4;x/=4;m.q=x%P;x/=P;m.p=x%P;x/=P;m.b=x%L;x/=L;m.a=x%L;m.c=x/L;return m;}
__device__ int pack(M m){return (((((m.c*L+m.a)*L+m.b)*P+m.p)*P+m.q)*4+m.t)*4+m.e;}
__device__ int mod(long long x){int y=x%PRIME;return y<0?y+PRIME:y;}
__device__ int inv(int x){int r=1,n=PRIME-2;while(n){if(n&1)r=mod((long long)r*x);x=mod((long long)x*x);n>>=1;}return r;}
__device__ int sign(int mask,int a){return (__popc(mask&((1<<a)-1))&1)?-1:1;}
__device__ void emit(int*out,M m,long long z,Stats*s){if(!z)return;if(m.a>=L||m.b>=L||m.p>=P||m.q>=P){atomicAdd(&s->overflow,1u);return;}atomicAdd(out+pack(m),mod(z));}
__global__ void init(int*x){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<4){M m{0,0,0,0,0,j,j};x[pack(m)]=1;}}
__global__ void norm(int*x){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j<N)x[j]=mod(x[j]);}
// 0=V, 1=negative h, 2=delta, 3=d, 4=Q, 5=delta with wrong t sign.
__global__ void apply(const int*x,int*y,int op,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=N||!x[j])return;M m=unpack(j);int z=x[j],st=(__popc(m.t)&1)?-1:1;
 for(int a=0;a<2;++a){int bit=1<<a;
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
__global__ void expected(const int*x,Stats*s){int j=blockIdx.x*blockDim.x+threadIdx.x;if(j>=N)return;M m=unpack(j);int z=0;if(m.p==0&&m.q==0&&m.e==0&&m.t==m.c&&m.a==(m.c&1)&&m.b==((m.c>>1)&1))z=(m.c==1||m.c==2)?PRIME-1:1;if(x[j]!=z)atomicAdd(&s->normalization_bad,1u);atomicAdd(&s->checks,1ull);}
int main(int argc,char**argv){try{if(argc!=2)throw std::runtime_error("output path required");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));std::vector<int*>v(14);for(auto&x:v){ck(cudaMalloc(&x,N*sizeof(int)));ck(cudaMemset(x,0,N*sizeof(int)));}Stats*s;ck(cudaMalloc(&s,sizeof(Stats)));ck(cudaMemset(s,0,sizeof(Stats)));int blocks=(N+255)/256;
 auto op=[&](int*x,int*y,int kind){ck(cudaMemset(y,0,N*sizeof(int)));apply<<<blocks,256>>>(x,y,kind,s);norm<<<blocks,256>>>(y);};
 auto inclusion=[&](int*seed,int*output){ck(cudaMemcpy(output,seed,N*sizeof(int),cudaMemcpyDeviceToDevice));ck(cudaMemcpy(v[12],seed,N*sizeof(int),cudaMemcpyDeviceToDevice));for(int j=0;j<3;++j){op(v[12],v[13],0);op(v[13],v[11],1);add<<<blocks,256>>>(output,v[11]);ck(cudaMemcpy(v[12],v[11],N*sizeof(int),cudaMemcpyDeviceToDevice));}compare<<<blocks,256>>>(v[12],nullptr,2,s);};
 init<<<1,32>>>(v[0]);inclusion(v[0],v[1]);op(v[0],v[2],3);inclusion(v[2],v[3]);op(v[1],v[4],2);compare<<<blocks,256>>>(v[4],v[3],0,s);
 project<<<blocks,256>>>(v[1],v[5]);project<<<blocks,256>>>(v[3],v[6]);op(v[5],v[7],4);project<<<blocks,256>>>(v[7],v[8]);compare<<<blocks,256>>>(v[8],v[6],1,s);expected<<<blocks,256>>>(v[5],s);
 op(v[0],v[7],2);op(v[7],v[8],2);compare<<<blocks,256>>>(v[8],nullptr,3,s);op(v[0],v[7],5);op(v[7],v[8],5);compare<<<blocks,256>>>(v[8],nullptr,4,s);
 ck(cudaGetLastError());Stats r;ck(cudaMemcpy(&r,s,sizeof r,cudaMemcpyDeviceToHost));bool passed=!r.overflow&&!r.bad&&!r.nonzero_tail&&!r.chain_bad&&!r.source_bad&&!r.normalization_bad&&!r.square_bad&&r.controls==8&&r.checks==7ull*N;
 std::vector<int>payload(4*N);for(int a=0;a<4;++a)ck(cudaMemcpy(payload.data()+a*N,v[a==0?1:a==1?5:a==2?6:8],N*sizeof(int),cudaMemcpyDeviceToHost));std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);bin.write("KOSZTOY1",8);bin.write((char*)&r,sizeof r);bin.write((char*)payload.data(),payload.size()*sizeof(int));bin.close();std::ofstream out(argv[1]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"scope\":\"Two-generator complete-intersection sign and finite-circuit benchmark only\",\"prime\":"<<PRIME<<",\"coefficient_checks\":"<<r.checks<<",\"expected_checks\":"<<7ull*N<<",\"overflow\":"<<r.overflow<<",\"chain_bad\":"<<r.chain_bad<<",\"source_bad\":"<<r.source_bad<<",\"tail_bad\":"<<r.nonzero_tail<<",\"normalization_bad\":"<<r.normalization_bad<<",\"square_bad\":"<<r.square_bad<<",\"wrong_sign_controls\":"<<r.controls<<",\"eleven_dimensional_coefficient_replay\":false,\"source_pairing_transport\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");std::cout<<"passed="<<passed<<" checks="<<r.checks<<" controls="<<r.controls<<std::endl;for(auto x:v)ck(cudaFree(x));ck(cudaFree(s));return passed?0:1;}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
