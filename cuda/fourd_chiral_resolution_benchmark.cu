// Exact polynomial chirality conjugation and finite-rank homotopy benchmarks.
#include <cuda_runtime.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
namespace chiral {
constexpr int M=81,CELLS=M*16*16,GRADES=65,PAIRS=GRADES*(GRADES+1)/2;
struct Stats{unsigned bad,overflow,zero_denominator_inputs;unsigned long long conjugation_checks,inverse_checks,grade_checks,wrong_conjugation_controls,wrong_homotopy_controls;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T*alloc(size_t n){T*x;ck(cudaMalloc(&x,n*sizeof(T)));ck(cudaMemset(x,0,n*sizeof(T)));return x;}
__device__ int p3(int a){int x=1;while(a--)x*=3;return x;}
__device__ int sign(int mask,int bit){return (__popc(unsigned(mask&((1<<bit)-1)))&1)?-1:1;}
__device__ bool wedge(int&mask,int bit,int&z){if(mask&(1<<bit))return false;z*=sign(mask,bit);mask|=1<<bit;return true;}
__device__ bool deriv(int&mask,int bit,int&z){if(!(mask&(1<<bit)))return false;z*=sign(mask,bit);mask^=1<<bit;return true;}
__device__ bool momentum(int&m,int axis,Stats*s){int v=p3(axis);if((m/v)%3==2){atomicAdd(&s->overflow,1u);return false;}m+=v;return true;}
// One term of 2G or 2G^-1: 2I +/-2F + F^2.
__device__ bool gterm(int sg,int len,int word,int&mask,int&m,int&z,Stats*s){z*=len==2?1:2;if(len==1)z*=sg;for(int i=0;i<len;++i){int axis=word&3;word>>=2;if(!wedge(mask,2+axis%2,z)||!wedge(mask,axis/2,z))return false;if(!momentum(m,axis,s))return false;}return true;}
__device__ void add(long long*out,int b,int m,int row,int col,int z){atomicAdd((unsigned long long*)(out+(b*CELLS+(m*16+row)*16+col)),(unsigned long long)(long long)z);}
__global__ void conjugate(long long*out,long long*broken,Stats*s){int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=2*16*3*16)return;int word=id%16,len=(id/16)%3,col=(id/48)%16,b=id/(48*16);if(word>=(1<<(2*len)))return;
 for(int mode=0;mode<2;++mode){long long*dest=mode?broken:out;int sg=mode?-1:1,mask=col,m=0,z=1;if(gterm(sg,len,word,mask,m,z,s)){
  int row=mask,v=z;if(deriv(row,b+2,v))add(dest,b,m,row,col,v);
  for(int a=0;a<2;++a){row=mask;v=z;int mm=m;if(wedge(row,a,v)&&momentum(mm,2*a+b,s))add(dest,b,mm,row,col,v);}
 }
 mask=col;m=0;z=1;if(deriv(mask,b+2,z)&&gterm(sg,len,word,mask,m,z,s))add(dest,b,m,mask,col,-z);
 }
}
__global__ void inverse(long long*out,Stats*s){int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=16*3*3*16*16)return;int wb=id%16,wa=(id/16)%16,lb=(id/256)%3,la=(id/768)%3,col=id/(2304);if(wa>=(1<<(2*la))||wb>=(1<<(2*lb)))return;int row=col,m=0,z=1;if(gterm(-1,lb,wb,row,m,z,s)&&gterm(1,la,wa,row,m,z,s))add(out,0,m,row,col,z);}
__global__ void check(const long long*c,const long long*b,const long long*g,Stats*s){int i=blockIdx.x*blockDim.x+threadIdx.x;if(i<2*CELLS){atomicAdd(&s->conjugation_checks,1ull);if(c[i])atomicAdd(&s->bad,1u);if(b[i])atomicAdd(&s->wrong_conjugation_controls,1ull);}if(i<CELLS){int row=(i/16)%16,col=i%16,m=i/256;long long want=(!m&&row==col)?4:0;if(g[i]!=want)atomicAdd(&s->bad,1u);atomicAdd(&s->inverse_checks,1ull);}}
__global__ void grades(Stats*s){int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=PAIRS*16*12)return;int slot=id%12,mask=(id/12)%16,pair=id/(12*16),n=0;while(pair>=n+1){pair-=n+1;++n;}int a=pair,target_a=a+(slot/4)-1,target_mask=(mask&3)|((slot%4)<<2);long long dh=0,hd=0;
 for(int i=0;i<2;++i)for(int j=0;j<2;++j){int row=mask,z=1,aa=a+(i==0);if(wedge(row,i+2,z)){int power=j==0?aa:n+1-aa;if(power&&deriv(row,j+2,z)&&aa-(j==0)==target_a&&row==target_mask)dh+=(long long)z*power;}
 row=mask;z=1;aa=a-(j==0);int power=j==0?a:n-a;if(power&&deriv(row,j+2,z)&&wedge(row,i+2,z)&&aa+(i==0)==target_a&&row==target_mask)hd+=(long long)z*power;
 }
 int degree=n+2-__popc(unsigned(mask>>2));long long want=(target_a==a&&target_mask==mask)?degree:0;if(dh+hd!=want)atomicAdd(&s->bad,1u);if(dh-hd!=want)atomicAdd(&s->wrong_homotopy_controls,1ull);atomicAdd(&s->grade_checks,1ull);if(!slot&&!degree)atomicAdd(&s->zero_denominator_inputs,1u);
}
}
int main(int argc,char**argv){using namespace chiral;try{if(argc!=2)throw std::runtime_error("output path");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));auto*c=alloc<long long>(2*CELLS),*b=alloc<long long>(2*CELLS),*g=alloc<long long>(CELLS);auto*s=alloc<Stats>(1);conjugate<<<(2*16*3*16+255)/256,256>>>(c,b,s);inverse<<<(16*9*256+255)/256,256>>>(g,s);check<<<(2*CELLS+255)/256,256>>>(c,b,g,s);grades<<<(PAIRS*16*12+255)/256,256>>>(s);ck(cudaGetLastError());Stats h{};ck(cudaMemcpy(&h,s,sizeof h,cudaMemcpyDeviceToHost));bool ok=!h.bad&&!h.overflow&&h.conjugation_checks==2ull*CELLS&&h.inverse_checks==CELLS&&h.grade_checks==1ull*PAIRS*16*12&&h.zero_denominator_inputs==4&&h.wrong_conjugation_controls&&h.wrong_homotopy_controls;std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);bin.write("CHIRRES1",8);bin.write((char*)&h,sizeof h);std::vector<long long>x(2*CELLS);ck(cudaMemcpy(x.data(),b,x.size()*8,cudaMemcpyDeviceToHost));bin.write((char*)x.data(),x.size()*8);bin.close();std::ofstream out(argv[1]);out<<"{\"passed\":"<<(ok?"true":"false")<<",\"scope\":\"Global4D chirality conjugation and rank0..64 raw homotopy identity\",\"bad\":"<<h.bad<<",\"overflow\":"<<h.overflow<<",\"conjugation_coefficient_checks\":"<<h.conjugation_checks<<",\"inverse_coefficient_checks\":"<<h.inverse_checks<<",\"homotopy_coefficient_checks\":"<<h.grade_checks<<",\"zero_denominator_inputs\":"<<h.zero_denominator_inputs<<",\"wrong_conjugation_controls\":"<<h.wrong_conjugation_controls<<",\"wrong_homotopy_controls\":"<<h.wrong_homotopy_controls<<",\"all_rank_exactness_is_analytic_not_finite_sampling\":true,\"eleven_dimensional_reduction_proved\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");std::cout<<"passed="<<ok<<" bad="<<h.bad<<" overflow="<<h.overflow<<" controls="<<h.wrong_conjugation_controls<<","<<h.wrong_homotopy_controls<<std::endl;return ok?0:1;}catch(const std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
