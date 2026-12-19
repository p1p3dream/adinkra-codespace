// Falsification-only pilot: regroup existing component maps into the proposed
// pure-spinor free-resolution shape and test at explicit commuting spinors.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
#include <iostream>
namespace ps_pilot {
constexpr int N=40,P=528,B=231,F=352,G=66;
struct Stats {unsigned bad;unsigned long long nonzero[7],checks[7],maximum[7];};
__device__ int lambda(int sample,int a){if(sample<32)return sample==a;unsigned x=unsigned(a+1)*0x9e3779b9u+unsigned(sample)*0x85ebca6bu;x^=x>>16;x*=0x7feb352du;x^=x>>15;return (x&1)?1:-1;}
__device__ void pair(int q,int&a,int&b){a=0;while(q>=32-a){q-=32-a;++a;}b=a+q;}
__device__ void pair11(int q,int&a,int&b){a=0;while(q>=10-a){q-=10-a;++a;}b=a+q+1;}
__device__ int weight(int s,int q){int a,b;pair(q,a,b);return (a==b?1:2)*lambda(s,a)*lambda(s,b);}
__global__ void eval_linear(const int*bf,const full_susy::Step*g,const int8_t*c,long long*qb,long long*qg,Stats*s){int sample=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;
 if(x<B*F){long long z=0;for(int a=0;a<32;++a)z+=lambda(sample,a)*bf[a*B*F+x];qb[sample*B*F+x]=z;if(llabs(z)>(1ll<<26))atomicAdd(&s->bad,1u);}
 if(x<G*32){int r=x/32,col=x%32;long long z=0;for(int a=0;a<32;++a){if(r<11)z+=lambda(sample,a)*defect::bilinear(g,c,&r,1,a,col);else{int i,j;pair11(r-11,i,j);int axes[2]={i,j};z-=lambda(sample,a)*defect::bilinear(g,c,axes,2,a,col);}}qg[sample*G*32+x]=z;if(llabs(z)>(1ll<<26))atomicAdd(&s->bad,1u);}
}
template<class T>__global__ void eval_quadratic(const T*in,int rows,int cols,int family,long long*out,Stats*s){int sample=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=rows*cols)return;long long z=0;int bound=family==0?256:family==1?256:family==2?128:family==3?8192:65536;for(int q=0;q<P;++q){long long a=in[q*rows*cols+x];if(llabs(a)>bound){atomicAdd(&s->bad,1u);return;}int scale=family==0?(x/cols<11?3:4):(family==1||family==2?4:1);z+=weight(sample,q)*scale*a;}out[(sample*rows*cols)+x]=z;if(llabs(z)>(1ll<<26))atomicAdd(&s->bad,1u);}
__device__ void record(long long z,int family,Stats*s){atomicAdd(s->checks+family,1ull);if(z)atomicAdd(s->nonzero+family,1ull);atomicMax(s->maximum+family,(unsigned long long)llabs(z));}
__global__ void products(const long long*qb,const long long*qg,const long long*hb,const long long*hf,const long long*j,const long long*h2,const long long*h3,Stats*s){int sample=blockIdx.y,x=blockIdx.x*blockDim.x+threadIdx.x;qb+=sample*B*F;qg+=sample*G*32;hb+=sample*G*B;hf+=sample*32*F;j+=sample*F*F;h2+=sample*11*G;h3+=sample*11;
 if(x<G){long long z=0;for(int t=0;t<11;++t)z+=h3[t]*h2[t*G+x];record(z,0,s);}
 if(x<11*32){int r=x/32,c=x%32;long long z=0;for(int t=0;t<G;++t)z+=h2[r*G+t]*qg[t*32+c];record(z,1,s);}
 if(x<11*B){int r=x/B,c=x%B;long long z=0;for(int t=0;t<G;++t)z+=h2[r*G+t]*hb[t*B+c];record(z,2,s);}
 if(x<G*F){int r=x/F,c=x%F;long long a=0,b=0;for(int t=0;t<B;++t)a+=hb[r*B+t]*qb[t*F+c];for(int t=0;t<32;++t)b+=qg[r*32+t]*hf[t*F+c];record(a-b,3,s);record(a+b,4,s);}
 if(x<B*F){int r=x/F,c=x%F;long long z=0;for(int t=0;t<F;++t)z+=qb[r*F+t]*j[t*F+c];record(z,5,s);}
 if(x<32*F){int r=x/F,c=x%F;long long z=0;for(int t=0;t<F;++t)z+=hf[r*F+t]*j[t*F+c];record(z,6,s);}
}
template<class T>T*load(const char*path,const char*magic,size_t offset,size_t n){std::ifstream f(path,std::ios::binary);char h[8];f.read(h,8);if(!f||std::string(h,8)!=magic)throw std::runtime_error("input type");f.seekg(offset);std::vector<T>v(n);f.read((char*)v.data(),n*sizeof(T));if(!f)throw std::runtime_error("input truncated");auto*d=alloc<T>(n);ck(cudaMemcpy(d,v.data(),n*sizeof(T),cudaMemcpyHostToDevice));return d;}
}
int main(int argc,char**argv){using namespace ps_pilot;try{if(argc!=7)throw std::runtime_error("usage: PS_PILOT BASIS Q BOSON FERMION GHOST OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));auto*raw=load<int8_t>(argv[1],"H1760MJ1",16392,12288);auto*g=alloc<full_susy::Step>(352);auto*guard=alloc<full_susy::Stats>(1);full_susy::steps<<<4,256>>>(raw,raw+11264,g,guard);auto*bf=load<int>(argv[2],"QGAUGEP1",32,32*B*F);auto*hb0=load<long long>(argv[3],"BOSGAUH1",32,P*G*B);size_t jo=48+11*F*F*2;auto*j0=load<short>(argv[4],"FERMEUH1",jo,P*F*F);auto*hf0=load<int>(argv[4],"FERMEUH1",jo+size_t(P)*F*F*2,P*32*F);auto*h20=load<int>(argv[5],"GHSTHOM1",64,P*11*G);auto*h30=load<long long>(argv[5],"GHSTHOM1",64+P*11*G*4,P*11);auto*s=alloc<Stats>(1);auto*qb=alloc<long long>(N*B*F);auto*qg=alloc<long long>(N*G*32);auto*hb=alloc<long long>(N*G*B);auto*hf=alloc<long long>(N*32*F);auto*j=alloc<long long>(N*F*F);auto*h2=alloc<long long>(N*11*G);auto*h3=alloc<long long>(N*11);
 eval_linear<<<dim3((B*F+255)/256,N),256>>>(bf,g,raw+11264,qb,qg,s);
 eval_quadratic<<<dim3((G*B+255)/256,N),256>>>(hb0,G,B,0,hb,s);eval_quadratic<<<dim3((32*F+255)/256,N),256>>>(hf0,32,F,1,hf,s);eval_quadratic<<<dim3((F*F+255)/256,N),256>>>(j0,F,F,2,j,s);eval_quadratic<<<dim3((11*G+255)/256,N),256>>>(h20,11,G,3,h2,s);eval_quadratic<<<dim3(1,N),256>>>(h30,1,11,4,h3,s);Stats h{};ck(cudaMemcpy(&h,s,sizeof h,cudaMemcpyDeviceToHost));if(h.bad)throw std::runtime_error("evaluation arithmetic guard");products<<<dim3((B*F+255)/256,N),256>>>(qb,qg,hb,hf,j,h2,h3,s);ck(cudaGetLastError());ck(cudaMemcpy(&h,s,sizeof h,cudaMemcpyDeviceToHost));full_susy::Stats bg{};ck(cudaMemcpy(&bg,guard,sizeof bg,cudaMemcpyDeviceToHost));bool candidate=!h.nonzero[0]&&!h.nonzero[1]&&!h.nonzero[2]&&(!h.nonzero[3]||!h.nonzero[4])&&!h.nonzero[5]&&!h.nonzero[6];std::ofstream bin(std::string(argv[6])+".bin",std::ios::binary);bin.write("PSPILOT1",8);bin.write((char*)&h,sizeof h);bin.close();std::ofstream out(argv[6]);out<<"{\"passed\":"<<(!h.bad&&!bg.bad?"true":"false")<<",\"candidate_passed_samples\":"<<(candidate?"true":"false")<<",\"global_polynomial_identity_verified\":false,\"samples\":40,\"nonzero\":[";for(int i=0;i<7;++i)out<<(i?",":"")<<h.nonzero[i];out<<"],\"checks\":[";for(int i=0;i<7;++i)out<<(i?",":"")<<h.checks[i];out<<"],\"max_abs_residual\":[";for(int i=0;i<7;++i)out<<(i?",":"")<<h.maximum[i];out<<"]}\n";out.close();if(!bin||!out)throw std::runtime_error("write");return h.bad||bg.bad?1:0;}catch(const std::exception&e){std::cerr<<"PS_PILOT_FAIL "<<e.what()<<std::endl;return 1;}}
