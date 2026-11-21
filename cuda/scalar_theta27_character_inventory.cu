// Exact bounded character probe for the next gamma-traceless fermionic curvature block.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace char27 {
constexpr int INPUTS=201376,WEIGHTS=100000;
struct Result {unsigned bad,weyl_bad,copies,totals[2];uint64_t dimension;int channels,trace_relations;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T* alloc(size_t n){T* p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ int choose(int n,int k){int value=1;for(int i=1;i<=k;++i)value=value*(n-i+1)/i;return value;}
__global__ void spin_weights(int8_t* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=INPUTS)return;int input=x,indices[5],start=0;
 for(int pos=0;pos<5;++pos)for(int i=start;i<32;++i){int count=choose(31-i,4-pos);if(input<count){indices[pos]=i;start=i+1;break;}input-=count;}
 for(int axis=0;axis<5;++axis){int value=0;for(int i=0;i<5;++i)value+=((indices[i]>>axis)&1)?1:-1;out[x*5+axis]=value;}}
__device__ int vector_weight(int item,int axis){return item==axis+1?2:item==axis+6?-2:0;}
__global__ void histograms(const int8_t* source,int* hist,int degree){int copies=degree?66:1,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=INPUTS*copies)return;
 int input=x/copies,item=x%copies,a=0,b=0;if(degree){while(item>=11-a){item-=11-a;++a;}b=a+item;}
 int key=0,base=1;for(int axis=0;axis<5;++axis){int w=source[input*5+axis];if(degree)w+=vector_weight(a,axis)+vector_weight(b,axis);key+=(w+9)/2*base;base*=10;}atomicAdd(hist+degree*WEIGHTS+key,1);}
__global__ void invariance(const int* hist,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=2*WEIGHTS)return;int degree=x/WEIGHTS,key=x%WEIGHTS,v[5],t=key;for(int i=0;i<5;++i){v[i]=t%10;t/=10;}atomicAdd(r->totals+degree,unsigned(hist[x]));
 for(int gen=0;gen<5;++gen){int w[5];for(int i=0;i<5;++i)w[i]=v[i];if(gen==4)w[4]=9-w[4];else{int t=w[gen];w[gen]=w[gen+1];w[gen+1]=t;}int other=0,base=1;for(int i=0;i<5;++i){other+=w[i]*base;base*=10;}if(hist[x]!=hist[degree*WEIGHTS+other])atomicAdd(&r->weyl_bad,1u);}}
__device__ bool highest(int code,int* lambda){for(int i=0;i<5;++i){lambda[i]=2*(code%3)+1;code/=3;}for(int i=0;i<4;++i)if(lambda[i]<lambda[i+1])return false;return true;}
__device__ int coefficient(const int* hist,const int* lambda,int index,bool unsigned_control=false){int perm=index/32,signs=index%32,avail[5]={0,1,2,3,4},fac[5]={24,6,2,1,1},parity=__popc(unsigned(signs))&1,key=0,base=1;
 for(int i=0;i<5;++i){int choice=perm/fac[i];perm%=fac[i];parity^=choice&1;int selected=avail[choice];for(int j=choice;j<4-i;++j)avail[j]=avail[j+1];int w=lambda[i]+9-2*i-((signs&(1<<i))?-1:1)*(9-2*selected);if(w< -9||w>9)return 0;key+=(w+9)/2*base;base*=10;}return (unsigned_control||!parity?1:-1)*hist[key];}
__global__ void multiplicities(const int* hist,int* out,int* mutation){int code=blockIdx.x,lambda[5],degree=code==243?1:0;if(!highest(code==243?4:code,lambda))return;int sum=0,changed=0;__shared__ int values[256],changes[256];
 for(int w=threadIdx.x;w<3840;w+=256){sum+=coefficient(hist+degree*WEIGHTS,lambda,w);changed+=coefficient(hist+degree*WEIGHTS,lambda,w,true);}values[threadIdx.x]=sum;changes[threadIdx.x]=changed;__syncthreads();
 for(int width=128;width;width/=2){if(threadIdx.x<width){values[threadIdx.x]+=values[threadIdx.x+width];changes[threadIdx.x]+=changes[threadIdx.x+width];}__syncthreads();}if(!threadIdx.x){out[code]=values[0];mutation[code]=changes[0];}}
__device__ unsigned gcd(unsigned a,unsigned b){while(b){unsigned t=a%b;a=b;b=t;}return a;}
__global__ void dimensions(uint64_t* out,int* labels,Result* result){int code=blockIdx.x*blockDim.x+threadIdx.x;if(code>=243)return;int lambda[5];if(!highest(code,lambda))return;unsigned num[25],den[25],r[5],rho[5];int n=0;
 for(int i=0;i<5;++i){rho[i]=9-2*i;r[i]=lambda[i]+rho[i];num[n]=r[i];den[n++]=rho[i];labels[code*5+i]=i==4?lambda[i]:(lambda[i]-lambda[i+1])/2;}
 for(int i=0;i<5;++i)for(int j=i+1;j<5;++j){num[n]=r[i]-r[j];den[n++]=rho[i]-rho[j];num[n]=r[i]+r[j];den[n++]=rho[i]+rho[j];}
 for(int i=0;i<25;++i)for(int j=0;j<25;++j){unsigned g=gcd(num[i],den[j]);num[i]/=g;den[j]/=g;}uint64_t value=1;for(int i=0;i<25;++i){if(den[i]!=1||value>UINT64_MAX/num[i])atomicAdd(&result->bad,1u);value*=num[i];}out[code]=value;}
__global__ void totals(const int* m,const int* mutation,const uint64_t* dims,Result* r){if(threadIdx.x||blockIdx.x)return;for(int i=0;i<243;++i){if(m[i]<0)++r->bad;if(m[i]>0){r->copies+=m[i];r->dimension+=uint64_t(m[i])*dims[i];}}r->trace_relations=m[4];r->channels=m[243]-m[4];if(mutation[243]==m[243]||dims[4]!=1408||r->channels<0||r->dimension!=201376||r->totals[0]!=201376||r->totals[1]!=13290816||r->weyl_bad)++r->bad;}
}
int main(int argc,char** argv){using namespace char27;try{if(argc!=2)throw std::runtime_error("usage: theta27_character OUTPUT.json");auto* w=alloc<int8_t>(INPUTS*5);auto* hist=alloc<int>(2*WEIGHTS);auto* m=alloc<int>(244);auto* mutation=alloc<int>(244);auto* dims=alloc<uint64_t>(243);auto* labels=alloc<int>(243*5);auto* r=alloc<Result>(1);
 spin_weights<<<(INPUTS+255)/256,256>>>(w);histograms<<<(INPUTS+255)/256,256>>>(w,hist,0);histograms<<<(INPUTS*66+255)/256,256>>>(w,hist,1);invariance<<<(2*WEIGHTS+255)/256,256>>>(hist,r);multiplicities<<<244,256>>>(hist,m,mutation);dimensions<<<1,256>>>(dims,labels,r);totals<<<1,1>>>(m,mutation,dims,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
 Result h{};int hm[244],hl[243*5];uint64_t hd[243];ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(hm,m,sizeof(hm),cudaMemcpyDeviceToHost));ck(cudaMemcpy(hl,labels,sizeof(hl),cudaMemcpyDeviceToHost));ck(cudaMemcpy(hd,dims,sizeof(hd),cudaMemcpyDeviceToHost));
 printf("bad=%u dimension=%llu copies=%u channels=%d trace_relations=%d\n",h.bad,(unsigned long long)h.dimension,h.copies,h.channels,h.trace_relations);for(int i=0;i<243;++i)if(hm[i])printf("%d%d%d%d%d dimension=%llu multiplicity=%d\n",hl[5*i],hl[5*i+1],hl[5*i+2],hl[5*i+3],hl[5*i+4],(unsigned long long)hd[i],hm[i]);
 std::ofstream out(argv[1]);out<<"{\"schema\":\"theta27-character-inventory-v1\",\"passed\":"<<(!h.bad&&h.channels==4&&h.trace_relations==1?"true":"false")<<",\"bad\":"<<h.bad<<",\"dimension\":"<<h.dimension<<",\"copies\":"<<h.copies<<",\"null_cone_channels\":"<<h.channels<<",\"trace_relations\":"<<h.trace_relations<<",\"irreps\":[";bool first=true;for(int i=0;i<243;++i)if(hm[i]){if(!first)out<<",";first=false;out<<"{\"dynkin\":[";for(int j=0;j<5;++j){if(j)out<<",";out<<hl[5*i+j];}out<<"],\"dimension\":"<<hd[i]<<",\"multiplicity\":"<<hm[i]<<"}";}out<<"]}\n";out.close();std::vector<int> hh(2*WEIGHTS),mut(244);ck(cudaMemcpy(hh.data(),hist,hh.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(mut.data(),mutation,mut.size()*4,cudaMemcpyDeviceToHost));std::ofstream payload(std::string(argv[1])+".bin",std::ios::binary);payload.write("TH27CHAR",8);payload.write((char*)hh.data(),hh.size()*4);payload.write((char*)hm,sizeof(hm));payload.write((char*)hd,sizeof(hd));payload.write((char*)hl,sizeof(hl));payload.write((char*)mut.data(),mut.size()*4);payload.close();if(!out||!payload)throw std::runtime_error("output write");ck(cudaDeviceReset());return h.bad||h.channels!=4||h.trace_relations!=1?1:0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
