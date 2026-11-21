// Exact global old-minimal Euler/gauge polynomial prototype.
// t_ab=(i/2)p_ab; export 3E and 3K in the monomial component basis.
// Source formulas: src/minimal_supergravity_curvatures.rs. No action claim.
#include <cuda_runtime.h>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace oldmin {
constexpr int MON=625,OUT=96,PARAM=64,CAP=192;
struct Term {int out,in,coefficient,word,length,momentum;};
struct Stats {unsigned bad,maximum_degree,quartic_entries,mutation_residuals;unsigned long long coefficient_checks,maximum;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T*alloc(size_t n){T*p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ int p5(int a){return a==0?1:a==1?5:a==2?25:125;}
__device__ int p3(int a){int v=1;for(int i=0;i<a;++i)v*=3;return v;}
__device__ int upper(int a){return a?1:-1;}
__device__ int eta(int a){return (a==0||a==3)?1:-1;}
__device__ int lower(int a,int b){return a==b?0:a?1:-1;}
__device__ int eps(int a,int b,int c,int d){
    return lower(a/2,d/2)*lower(b/2,c/2)*lower(a%2,b%2)*lower(c%2,d%2)
         - lower(a/2,b/2)*lower(c/2,d/2)*lower(a%2,d%2)*lower(b%2,c%2);
}
__device__ void add(Term* t,int& n,int out,int in,int coefficient,int word,int length,int momentum=0){
    if(coefficient)t[n++]={out,in,coefficient,word,length,momentum};
}
__global__ void construct(Term* e,Term* k,int* counts){
    if(threadIdx.x||blockIdx.x)return;int ne=0,nk=0;
    for(int a=0;a<4;++a){
        for(int beta=0;beta<2;++beta)add(e,ne,a,a,2*upper(beta),(((((1-beta)*4+3)*4+2)*4)+beta),4);
        for(int b=0;b<4;++b)for(int c=0;c<4;++c)for(int d=0;d<4;++d){
            int coefficient=-eps(a,b,c,d)*eta(b)*eta(d)*upper(c/2)*upper(c%2);
            int left=1-c/2,right=3-c%2;
            add(e,ne,a,3-d,coefficient,left*4+right,2,p5(3-b));
            add(e,ne,a,3-d,-coefficient,right*4+left,2,p5(3-b));
        }
        for(int c=0;c<4;++c)add(e,ne,a,c,4*eta(c),0,0,p5(a)+p5(3-c));
        add(e,ne,a,4,6,0,0,p5(a));add(e,ne,a,5,-6,0,0,p5(a));
    }
    add(e,ne,4,5,3,3*4+2,2);add(e,ne,5,4,3,1*4,2);
    for(int c=0;c<4;++c){add(e,ne,4,c,-2*eta(c),3*4+2,2,p5(3-c));add(e,ne,5,c,2*eta(c),1*4,2,p5(3-c));}
    for(int a=0;a<2;++a){
        for(int b=0;b<2;++b){add(k,nk,2*a+b,a,-3,2+b,1);add(k,nk,2*a+b,2+b,3,a,1);}
        add(k,nk,4,a,upper(a),(3*4+2)*4+1-a,3);
        add(k,nk,5,2+a,upper(a),4*4+3-a,3);
    }
    counts[0]=ne;counts[1]=nk;
}
__device__ int apply(int word,int length,int col,int path,int& momentum,Stats*stats){
    int sign=1;
    for(int j=0;j<length;++j){int op=word&3;word>>=2;int choice=path%3;path/=3;
        int bit=choice?op<2?choice+1:choice-1:op;
        if(choice){if(col&(1<<bit))return 0;int axis=op<2?2*op+choice-1:2*(choice-1)+op-2;
            if((momentum/p5(axis))%5==4){atomicAdd(&stats->bad,1u);return 0;}momentum+=p5(axis);
        }else if(!(col&(1<<bit)))return 0;
        if(__popc(unsigned(col&((1<<bit)-1)))&1)sign=-sign;col^=1<<bit;
    }
    return sign*(col+1);
}
__global__ void expand(const Term* terms,int n,int input_width,long long* output,Stats* stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*16*81)return;
    int path=x%81,col=(x/81)%16;Term t=terms[x/(81*16)];if(path>=p3(t.length))return;
    int m=t.momentum,z=apply(t.word,t.length,col,path,m,stats);if(!z)return;int row=(z<0?-z:z)-1;
    size_t at=(size_t(m)*OUT+t.out*16+row)*input_width+t.in*16+col;
    atomicAdd((unsigned long long*)(output+at),(unsigned long long)((z<0?-1ll:1ll)*t.coefficient));
}
__global__ void compose(const Term* e,int ne,const Term*k,int nk,long long* residual,long long* broken,Stats*stats){
    size_t x=size_t(blockIdx.x)*blockDim.x+threadIdx.x;if(x>=size_t(ne)*nk*16*2187)return;
    int path=x%2187,col=(x/2187)%16,pair=x/(2187*16);Term a=e[pair/nk],b=k[pair%nk];
    if(a.in!=b.out||path>=p3(a.length+b.length))return;
    int m=a.momentum+b.momentum,z=apply((a.word<<(2*b.length))|b.word,a.length+b.length,col,path,m,stats);
    if(!z)return;int row=(z<0?-z:z)-1;
    size_t at=(size_t(m)*OUT+a.out*16+row)*PARAM+b.in*16+col;
    long long value=(z<0?-1ll:1ll)*a.coefficient*b.coefficient;
    atomicAdd((unsigned long long*)(residual+at),(unsigned long long)value);
    if(b.out<4)atomicAdd((unsigned long long*)(broken+at),(unsigned long long)value);
}
__global__ void verify(const long long* e,const long long* residual,const long long* broken,Stats*stats){
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<MON*OUT*PARAM){if(residual[x])atomicAdd(&stats->bad,1u);if(broken[x])atomicAdd(&stats->mutation_residuals,1u);atomicAdd(&stats->coefficient_checks,1ull);}
    if(x<MON*OUT*OUT&&e[x]){int m=x/(OUT*OUT),degree=0;for(int i=0;i<4;++i){degree+=m%5;m/=5;}
        atomicMax(&stats->maximum_degree,unsigned(degree));if(degree==4)atomicAdd(&stats->quartic_entries,1u);
        long long v=e[x];atomicMax(&stats->maximum,(unsigned long long)(v<0?-v:v));}
}
}
int main(int argc,char**argv){using namespace oldmin;try{
    if(argc!=2)throw std::runtime_error("usage: old_minimal_polynomial OUTPUT");ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    auto*et=alloc<Term>(CAP);auto*kt=alloc<Term>(CAP);auto*counts=alloc<int>(2);construct<<<1,1>>>(et,kt,counts);
    int n[2];ck(cudaMemcpy(n,counts,sizeof(n),cudaMemcpyDeviceToHost));if(n[0]>CAP||n[1]>CAP)throw std::runtime_error("term capacity");
    auto*e=alloc<long long>(MON*OUT*OUT);auto*k=alloc<long long>(MON*OUT*PARAM);auto*r=alloc<long long>(MON*OUT*PARAM);auto*b=alloc<long long>(MON*OUT*PARAM);auto*s=alloc<Stats>(1);
    expand<<<(n[0]*16*81+255)/256,256>>>(et,n[0],OUT,e,s);expand<<<(n[1]*16*81+255)/256,256>>>(kt,n[1],PARAM,k,s);
    size_t paths=size_t(n[0])*n[1]*16*2187;compose<<<(paths+255)/256,256>>>(et,n[0],kt,n[1],r,b,s);
    verify<<<(MON*OUT*OUT+255)/256,256>>>(e,r,b,s);ck(cudaGetLastError());Stats value{};ck(cudaMemcpy(&value,s,sizeof(value),cudaMemcpyDeviceToHost));
    bool passed=!value.bad&&value.coefficient_checks==3840000&&value.mutation_residuals>0;
    std::ofstream bin(std::string(argv[1])+".bin",std::ios::binary);bin.write("OLDMPOL1",8);bin.write((char*)n,sizeof(n));bin.write((char*)&value,sizeof(value));
    std::vector<Term> terms(n[0]+n[1]);ck(cudaMemcpy(terms.data(),et,n[0]*sizeof(Term),cudaMemcpyDeviceToHost));ck(cudaMemcpy(terms.data()+n[0],kt,n[1]*sizeof(Term),cudaMemcpyDeviceToHost));bin.write((char*)terms.data(),terms.size()*sizeof(Term));
    std::vector<long long> data(MON*OUT*OUT);ck(cudaMemcpy(data.data(),e,data.size()*8,cudaMemcpyDeviceToHost));bin.write((char*)data.data(),data.size()*8);data.resize(MON*OUT*PARAM);ck(cudaMemcpy(data.data(),k,data.size()*8,cudaMemcpyDeviceToHost));bin.write((char*)data.data(),data.size()*8);bin.close();
    std::ofstream out(argv[1]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"bad\":"<<value.bad<<",\"Euler_terms\":"<<n[0]<<",\"gauge_terms\":"<<n[1]<<",\"EK_coefficient_checks\":"<<value.coefficient_checks<<",\"uncompensated_mutation_residuals\":"<<value.mutation_residuals<<",\"maximum_Euler_momentum_degree\":"<<value.maximum_degree<<",\"quartic_Euler_entries\":"<<value.quartic_entries<<",\"maximum_integer_coefficient\":"<<value.maximum<<",\"degree_two_Euler_bound_valid\":"<<(value.maximum_degree<=2?"true":"false")<<",\"prototype_only\":true,\"legacy_operator_join_verified\":false,\"action_variation_verified\":false}\n";out.close();if(!out||!bin)throw std::runtime_error("write");
    printf("passed=%d bad=%u checks=%llu uncompensated=%u degree=%u quartic=%u terms=%d,%d\n",passed,value.bad,value.coefficient_checks,value.mutation_residuals,value.maximum_degree,value.quartic_entries,n[0],n[1]);ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
