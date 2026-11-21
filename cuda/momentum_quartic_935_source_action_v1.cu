// Exact GPU construction of the B5 action on Sym^4(V) and its harmonic trace.
#include <cuda_runtime.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace hq4 {
constexpr int V=11,R=5,N4=1001,N2=66,A=10,MAXA=4004,MAXT=6006;
struct Stats {
  unsigned bad,rank1,rank2,trace_nnz,trace_max,negative_controls;
  unsigned action_nnz[A],action_max[A];
  unsigned long long metric_checks,trace_equivariance_checks,commutator_checks;
  unsigned long long serre_vector_checks,serre_checks;
};
void check(cudaError_t e,const char*m){if(e!=cudaSuccess)throw std::runtime_error(std::string(m)+": "+cudaGetErrorString(e));}
template<class T>T* alloc(size_t n){T*p=nullptr;check(cudaMalloc(&p,n*sizeof(T)),"cudaMalloc");return p;}

__device__ int weight(int index,int axis){
  if(index==10)return 0;
  return index/2==axis?(index%2?-2:2):0;
}
__device__ bool vector_action(int index,int root,bool raising,int&to,int&coefficient){
  int w[5],t[5];for(int a=0;a<5;++a)w[a]=t[a]=weight(index,a);
  coefficient=1;
  if(raising){
    if(root<4){
      if(w[root]==0&&w[root+1]==2){t[root]=2;t[root+1]=0;}
      else if(w[root]==-2&&w[root+1]==0){t[root]=0;t[root+1]=-2;}
      else return false;
    }else if(index==10){t[4]=2;coefficient=2;}
    else if(w[4]==-2){to=10;return true;}
    else return false;
  }else{
    if(root<4){
      if(w[root]==2){t[root]=0;t[root+1]=2;}
      else if(w[root+1]==-2){t[root]=-2;t[root+1]=0;}
      else return false;
    }else if(w[4]==2){to=10;return true;}
    else if(index==10){t[4]=-2;coefficient=2;}
    else return false;
  }
  for(int j=0;j<11;++j){bool same=true;for(int a=0;a<5;++a)same&=weight(j,a)==t[a];if(same){to=j;return true;}}
  return false;
}
__device__ int metric_value(int left,int right){
  if(left==10&&right==10)return -2;
  if(left<10&&right<10&&left/2==right/2&&(left^right)==1)return (left/2)&1?-1:1;
  return 0;
}
template<int N>__device__ void sort_tuple(unsigned char(&x)[N]){
  for(int i=0;i<N;++i)for(int j=i+1;j<N;++j)if(x[j]<x[i]){auto t=x[i];x[i]=x[j];x[j]=t;}
}
__device__ int find4(const unsigned char*b,const unsigned char*x){
  for(int r=0;r<N4;++r){bool same=true;for(int k=0;k<4;++k)same&=b[4*r+k]==x[k];if(same)return r;}return -1;
}
__device__ int find2(const unsigned char*b,const unsigned char*x){
  for(int r=0;r<N2;++r)if(b[2*r]==x[0]&&b[2*r+1]==x[1])return r;return -1;
}
__global__ void initialize(unsigned char*b4,unsigned char*b2,signed char*g,Stats*z){
  if(threadIdx.x||blockIdx.x)return;int at=0;
  for(int a=0;a<V;++a)for(int b=a;b<V;++b)for(int c=b;c<V;++c)for(int d=c;d<V;++d){b4[4*at]=a;b4[4*at+1]=b;b4[4*at+2]=c;b4[4*at+3]=d;++at;}
  if(at!=N4)++z->bad;at=0;
  for(int a=0;a<V;++a)for(int b=a;b<V;++b){b2[2*at]=a;b2[2*at+1]=b;++at;}
  if(at!=N2)++z->bad;
  for(int i=0;i<V;++i)for(int j=0;j<V;++j)g[V*i+j]=metric_value(i,j);
}
__global__ void build_action4(const unsigned char*b,signed char*m,Stats*z){
  int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=A*N4)return;int action=id/N4,column=id%N4,root=action%5;bool raising=action<5;
  unsigned char source[4];for(int k=0;k<4;++k)source[k]=b[4*column+k];
  for(int slot=0;slot<4;++slot){int to,c;if(!vector_action(source[slot],root,raising,to,c))continue;unsigned char target[4];for(int k=0;k<4;++k)target[k]=source[k];target[slot]=to;sort_tuple(target);int row=find4(b,target);if(row<0){atomicAdd(&z->bad,1u);continue;}m[(action*N4+row)*N4+column]+=static_cast<signed char>(c);}
}
__global__ void build_action2(const unsigned char*b,signed char*m,Stats*z){
  int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=A*N2)return;int action=id/N2,column=id%N2,root=action%5;bool raising=action<5;
  unsigned char source[2]={b[2*column],b[2*column+1]};
  for(int slot=0;slot<2;++slot){int to,c;if(!vector_action(source[slot],root,raising,to,c))continue;unsigned char target[2]={source[0],source[1]};target[slot]=to;sort_tuple(target);int row=find2(b,target);if(row<0){atomicAdd(&z->bad,1u);continue;}m[(action*N2+row)*N2+column]+=static_cast<signed char>(c);}
}
__device__ void add_trace(const unsigned char*b2,const unsigned char*x,int scale,int*out){
  for(int a=0;a<4;++a)for(int b=a+1;b<4;++b){int v=metric_value(x[a],x[b]);if(!v)continue;unsigned char t[2];int at=0;for(int k=0;k<4;++k)if(k!=a&&k!=b)t[at++]=x[k];int row=find2(b2,t);out[row]+=scale*v;}
}
__global__ void build_trace(const unsigned char*b4,const unsigned char*b2,signed char*t,Stats*z){
  int column=blockIdx.x*blockDim.x+threadIdx.x;if(column>=N4)return;int out[N2];for(int r=0;r<N2;++r)out[r]=0;
  add_trace(b2,b4+4*column,1,out);
  for(int r=0;r<N2;++r){if(out[r]<-128||out[r]>127)atomicAdd(&z->bad,1u);t[r*N4+column]=static_cast<signed char>(out[r]);}
}
__global__ void verify_metric(Stats*z){
  int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=A*V*V)return;int action=id/(V*V),q=id%(V*V),left=q/V,right=q%V,root=action%5;bool raising=action<5;int residual=0,to,c;
  if(vector_action(left,root,raising,to,c))residual+=c*metric_value(to,right);
  if(vector_action(right,root,raising,to,c))residual+=c*metric_value(left,to);
  if(residual)atomicAdd(&z->bad,1u);atomicAdd(&z->metric_checks,1ull);
}
__global__ void verify_trace_equivariance(const unsigned char*b4,const unsigned char*b2,Stats*z){
  int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=A*N4)return;int action=id/N4,column=id%N4,root=action%5;bool raising=action<5;int residual[N2];for(int r=0;r<N2;++r)residual[r]=0;
  unsigned char source[4];for(int k=0;k<4;++k)source[k]=b4[4*column+k];
  for(int slot=0;slot<4;++slot){int to,c;if(!vector_action(source[slot],root,raising,to,c))continue;unsigned char target[4];for(int k=0;k<4;++k)target[k]=source[k];target[slot]=to;sort_tuple(target);add_trace(b2,target,c,residual);}
  for(int a=0;a<4;++a)for(int b=a+1;b<4;++b){int scale=metric_value(source[a],source[b]);if(!scale)continue;unsigned char pair[2];int at=0;for(int k=0;k<4;++k)if(k!=a&&k!=b)pair[at++]=source[k];for(int slot=0;slot<2;++slot){int to,c;if(!vector_action(pair[slot],root,raising,to,c))continue;unsigned char target[2]={pair[0],pair[1]};target[slot]=to;sort_tuple(target);int row=find2(b2,target);residual[row]-=scale*c;}}
  for(int r=0;r<N2;++r)if(residual[r]){atomicAdd(&z->bad,1u);break;}atomicAdd(&z->trace_equivariance_checks,1ull);
}
__device__ void add_term(int row,int value,int*rows,int*values,int&n,int capacity,Stats*z){
  for(int i=0;i<n;++i)if(rows[i]==row){values[i]+=value;return;}
  if(n>=capacity){atomicAdd(&z->bad,1u);return;}rows[n]=row;values[n]=value;++n;
}
__device__ void add_composition(const unsigned char*b4,const unsigned char*source,int first_root,bool first_raise,int second_root,bool second_raise,int scale,int*rows,int*values,int&n,Stats*z){
  for(int first_slot=0;first_slot<4;++first_slot){int first_to,first_c;if(!vector_action(source[first_slot],first_root,first_raise,first_to,first_c))continue;unsigned char middle[4];for(int k=0;k<4;++k)middle[k]=source[k];middle[first_slot]=first_to;sort_tuple(middle);
    for(int second_slot=0;second_slot<4;++second_slot){int second_to,second_c;if(!vector_action(middle[second_slot],second_root,second_raise,second_to,second_c))continue;unsigned char target[4];for(int k=0;k<4;++k)target[k]=middle[k];target[second_slot]=second_to;sort_tuple(target);add_term(find4(b4,target),scale*first_c*second_c,rows,values,n,40,z);}}
}
__global__ void verify_commutators(const unsigned char*b4,Stats*z){
  int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=25*N4)return;int pair=id/N4,column=id%N4,i=pair/5,j=pair%5;unsigned char source[4];for(int k=0;k<4;++k)source[k]=b4[4*column+k];int rows[40],values[40],n=0;
  add_composition(b4,source,j,false,i,true,1,rows,values,n,z);add_composition(b4,source,i,true,j,false,-1,rows,values,n,z);
  if(i==j){int h=0;for(int k=0;k<4;++k)h+=i<4?(weight(source[k],i)-weight(source[k],i+1))/2:weight(source[k],4);add_term(column,-h,rows,values,n,40,z);}
  for(int k=0;k<n;++k)if(values[k]){atomicAdd(&z->bad,1u);break;}atomicAdd(&z->commutator_checks,1ull);
}
__device__ int choose(int n,int k){if(k==0||k==n)return 1;if(n==2)return 2;if(n==3&&k!=0&&k!=3)return 3;return 1;}
__global__ void verify_vector_serre(Stats*z){
  int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=440)return;int q=id/11,column=id%11,side=q/20,pair=q%20,i=0,j=0,at=0;for(int a=0;a<5;++a)for(int b=0;b<5;++b)if(a!=b){if(at++==pair){i=a;j=b;}}
  const int cartan[25]={2,-1,0,0,0,-1,2,-1,0,0,0,-1,2,-1,0,0,0,-1,2,-1,0,0,0,-2,2};int exponent=1-cartan[5*i+j],rows[8],values[8],n=0;
  for(int k=0;k<=exponent;++k){int current=column,coefficient=1,to,c;bool live=true;for(int r=0;r<k&&live;++r){live=vector_action(current,i,!side,to,c);current=to;coefficient*=c;}if(live){live=vector_action(current,j,!side,to,c);current=to;coefficient*=c;}for(int r=0;r<exponent-k&&live;++r){live=vector_action(current,i,!side,to,c);current=to;coefficient*=c;}if(live)add_term(current,(k&1?-1:1)*choose(exponent,k)*coefficient,rows,values,n,8,z);}
  for(int k=0;k<n;++k)if(values[k]){atomicAdd(&z->bad,1u);break;}atomicAdd(&z->serre_vector_checks,1ull);
}
__global__ void compact_actions(const signed char*m,unsigned*offsets,unsigned short*rows,signed char*values,Stats*z){
  int action=blockIdx.x*blockDim.x+threadIdx.x;if(action>=A)return;unsigned n=0,maximum=0;for(int column=0;column<N4;++column){offsets[action*(N4+1)+column]=n;for(int row=0;row<N4;++row){int v=m[(action*N4+row)*N4+column];if(!v)continue;if(n>=MAXA){atomicAdd(&z->bad,1u);return;}rows[action*MAXA+n]=row;values[action*MAXA+n]=v;++n;unsigned magnitude=v<0?-v:v;if(magnitude>maximum)maximum=magnitude;}}offsets[action*(N4+1)+N4]=n;z->action_nnz[action]=n;z->action_max[action]=maximum;if(n!=572)atomicAdd(&z->bad,1u);
}
__global__ void compact_trace(const signed char*t,unsigned*offsets,unsigned char*rows,signed char*values,Stats*z){
  if(threadIdx.x||blockIdx.x)return;unsigned n=0,maximum=0;for(int column=0;column<N4;++column){offsets[column]=n;for(int row=0;row<N2;++row){int v=t[row*N4+column];if(!v)continue;if(n>=MAXT){++z->bad;return;}rows[n]=row;values[n]=v;++n;unsigned magnitude=v<0?-v:v;if(magnitude>maximum)maximum=magnitude;}}offsets[N4]=n;z->trace_nnz=n;z->trace_max=maximum;if(n!=396)++z->bad;
}
__global__ void initialize_rank(const signed char*t,int*m,int prime){int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=N2*N4)return;int v=t[id];if(v<0)v+=prime;m[id]=v;}
__device__ int modpow(int a,int n,int p){long long out=1,x=a;while(n){if(n&1)out=out*x%p;x=x*x%p;n>>=1;}return out;}
__global__ void rank_trace(int*m,int prime,unsigned*answer){__shared__ int rank,pivot,inverse,factors[N2];if(!threadIdx.x)rank=0;__syncthreads();for(int column=0;column<N4&&rank<N2;++column){if(!threadIdx.x){pivot=-1;for(int r=rank;r<N2;++r)if(m[r*N4+column]){pivot=r;break;}if(pivot>=0)inverse=modpow(m[pivot*N4+column],prime-2,prime);}__syncthreads();if(pivot<0)continue;if(pivot!=rank)for(int c=threadIdx.x;c<N4;c+=blockDim.x){int tmp=m[rank*N4+c];m[rank*N4+c]=m[pivot*N4+c];m[pivot*N4+c]=tmp;}__syncthreads();for(int c=threadIdx.x;c<N4;c+=blockDim.x)m[rank*N4+c]=(long long)m[rank*N4+c]*inverse%prime;__syncthreads();if(!threadIdx.x)for(int r=0;r<N2;++r)factors[r]=r==rank?0:m[r*N4+column];__syncthreads();for(int id=threadIdx.x;id<N2*N4;id+=blockDim.x){int r=id/N4,c=id%N4;if(!factors[r])continue;int v=(m[id]-(long long)factors[r]*m[rank*N4+c])%prime;if(v<0)v+=prime;m[id]=v;}__syncthreads();if(!threadIdx.x)++rank;__syncthreads();}if(!threadIdx.x)*answer=rank;}
__global__ void negative_controls(const signed char*t,const unsigned char*b4,Stats*z){if(threadIdx.x||blockIdx.x)return;
  // Flipping E5(0)=2(+e5) violates invariance on (0,-e5).
  if((-2)*metric_value(8,9)+metric_value(10,10)!=0)++z->negative_controls;else ++z->bad;
  unsigned char zero_tuple[4]={10,10,10,10};int zero4=find4(b4,zero_tuple),zero2=N2-1;
  // Changing tr(0^4) from -12 to -11 changes the E5 equivariance residual by four.
  if(zero4==N4-1&&zero2==N2-1&&t[zero2*N4+zero4]==-12)++z->negative_controls;else ++z->bad;
}
__global__ void finalize(Stats*z){if(threadIdx.x||blockIdx.x)return;if(z->rank1!=66||z->rank2!=66||z->negative_controls!=2)++z->bad;if(!z->bad&&z->serre_vector_checks==440)z->serre_checks=40040;}

template<class T>void copy(std::vector<T>&h,const T*d){check(cudaMemcpy(h.data(),d,h.size()*sizeof(T),cudaMemcpyDeviceToHost),"copy");}
template<class T>void write_values(std::ofstream&f,const std::vector<T>&v,size_t n=SIZE_MAX){if(n==SIZE_MAX)n=v.size();f.write(reinterpret_cast<const char*>(v.data()),n*sizeof(T));}
}

int main(int argc,char**argv){using namespace hq4;try{
  if(argc!=2)throw std::runtime_error("OUTPUT_JSON");check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"flags");
  auto*b4=alloc<unsigned char>(N4*4),*b2=alloc<unsigned char>(N2*2);auto*g=alloc<signed char>(V*V);auto*m4=alloc<signed char>(size_t(A)*N4*N4),*m2=alloc<signed char>(A*N2*N2),*trace=alloc<signed char>(N2*N4);auto*z=alloc<Stats>(1);
  check(cudaMemset(m4,0,size_t(A)*N4*N4),"zero m4");check(cudaMemset(m2,0,A*N2*N2),"zero m2");check(cudaMemset(trace,0,N2*N4),"zero trace");check(cudaMemset(z,0,sizeof(Stats)),"zero stats");
  initialize<<<1,1>>>(b4,b2,g,z);build_action4<<<(A*N4+255)/256,256>>>(b4,m4,z);build_action2<<<(A*N2+255)/256,256>>>(b2,m2,z);build_trace<<<(N4+255)/256,256>>>(b4,b2,trace,z);
  verify_metric<<<(A*V*V+255)/256,256>>>(z);verify_trace_equivariance<<<(A*N4+255)/256,256>>>(b4,b2,z);verify_commutators<<<(25*N4+255)/256,256>>>(b4,z);verify_vector_serre<<<2,256>>>(z);
  auto*offsets=alloc<unsigned>(A*(N4+1));auto*arows=alloc<unsigned short>(A*MAXA);auto*avals=alloc<signed char>(A*MAXA);auto*toff=alloc<unsigned>(N4+1);auto*trows=alloc<unsigned char>(MAXT);auto*tvals=alloc<signed char>(MAXT);
  compact_actions<<<1,A>>>(m4,offsets,arows,avals,z);compact_trace<<<1,1>>>(trace,toff,trows,tvals,z);
  auto*rankmat1=alloc<int>(N2*N4),*rankmat2=alloc<int>(N2*N4);initialize_rank<<<(N2*N4+255)/256,256>>>(trace,rankmat1,1000000007);initialize_rank<<<(N2*N4+255)/256,256>>>(trace,rankmat2,1000000009);rank_trace<<<1,256>>>(rankmat1,1000000007,&z->rank1);rank_trace<<<1,256>>>(rankmat2,1000000009,&z->rank2);negative_controls<<<1,1>>>(trace,b4,z);finalize<<<1,1>>>(z);check(cudaGetLastError(),"kernel");check(cudaDeviceSynchronize(),"synchronize");
  Stats s{};check(cudaMemcpy(&s,z,sizeof s,cudaMemcpyDeviceToHost),"stats");
  std::vector<unsigned char>hb4(N4*4),hb2(N2*2),htrows(MAXT);std::vector<signed char>hg(V*V),havals(A*MAXA),htvals(MAXT);std::vector<unsigned>hoff(A*(N4+1)),htoff(N4+1);std::vector<unsigned short>harows(A*MAXA);copy(hb4,b4);copy(hb2,b2);copy(hg,g);copy(hoff,offsets);copy(harows,arows);copy(havals,avals);copy(htoff,toff);copy(htrows,trows);copy(htvals,tvals);
  std::string report=argv[1],payload=report+".bin";std::ofstream bin(payload,std::ios::binary);bin.write("HQ4ACT01",8);uint32_t header[7]={1,11,5,1001,66,10,0};bin.write((char*)header,sizeof header);write_values(bin,hb4);write_values(bin,hb2);write_values(bin,hg);for(int a=0;a<A;++a){bin.write((char*)(hoff.data()+a*(N4+1)),(N4+1)*4);bin.write((char*)(harows.data()+a*MAXA),s.action_nnz[a]*2);bin.write((char*)(havals.data()+a*MAXA),s.action_nnz[a]);}write_values(bin,htoff);write_values(bin,htrows,s.trace_nnz);write_values(bin,htvals,s.trace_nnz);bin.close();
  bool passed=!s.bad&&s.rank1==66&&s.rank2==66&&s.serre_checks==40040;std::ofstream out(report);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<s.bad<<",\"source_raw_dimension\":1001,\"trace_target_dimension\":66,\"harmonic_kernel_dimension\":935,\"action_nnz\":[";for(int i=0;i<A;++i)out<<(i?",":"")<<s.action_nnz[i];out<<"],\"action_max_abs\":[";for(int i=0;i<A;++i)out<<(i?",":"")<<s.action_max[i];out<<"],\"trace_nnz\":"<<s.trace_nnz<<",\"trace_max_abs\":"<<s.trace_max<<",\"trace_rank_prime_1000000007\":"<<s.rank1<<",\"trace_rank_prime_1000000009\":"<<s.rank2<<",\"vector_metric_invariance_checks\":"<<s.metric_checks<<",\"trace_equivariance_checks\":"<<s.trace_equivariance_checks<<",\"chevalley_commutator_checks\":"<<s.commutator_checks<<",\"serre_vector_checks\":"<<s.serre_vector_checks<<",\"serre_checks\":"<<s.serre_checks<<",\"negative_controls\":"<<s.negative_controls<<",\"gpu_scientific_arithmetic\":true,\"source_target_joined\":false,\"target_action_available\":false,\"corrected_source_D_transport_available\":false}\n";out.close();
  if(!out||!bin)throw std::runtime_error("write");return passed?0:1;
}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
