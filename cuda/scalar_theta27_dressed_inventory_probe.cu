// Bounded character probe for one derivative of theta-27 fermionic curvature.
#define main theta27_previous_character_main
#include "scalar_theta27_character_inventory_probe.cu"
#undef main
namespace dressed27 {
constexpr int WEIGHTS=248832;
__global__ void momentum(int8_t* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=297)return;int v[3]={},degree=x<11?1:3;
 if(degree==1)v[0]=x;else{int index=x-11,start=0;for(int pos=0;pos<3;++pos)for(int i=start;i<13;++i){int count=char27::choose(12-i,2-pos);if(index<count){v[pos]=i-pos;start=i+1;break;}index-=count;}}
 for(int axis=0;axis<5;++axis){int sum=0;for(int j=0;j<degree;++j)sum+=char27::vector_weight(v[j],axis);out[x*5+axis]=sum;}}
__global__ void histograms(const int8_t* source,const int8_t* momentum,int* hist,int degree){int copies=degree?286:11,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=char27::INPUTS*copies)return;int input=x/copies,item=x%copies+(degree?11:0),key=0,base=1;
 for(int axis=0;axis<5;++axis){int value=source[input*5+axis]+momentum[item*5+axis];key+=(value+11)/2*base;base*=12;}atomicAdd(hist+degree*WEIGHTS+key,1);}
__device__ int coefficient(const int* hist,const int* lambda,int index){int perm=index/32,signs=index%32,avail[5]={0,1,2,3,4},fac[5]={24,6,2,1,1},parity=__popc(unsigned(signs))&1,key=0,base=1;
 for(int i=0;i<5;++i){int choice=perm/fac[i];perm%=fac[i];parity^=choice&1;int selected=avail[choice];for(int j=choice;j<4-i;++j)avail[j]=avail[j+1];int w=lambda[i]+9-2*i-((signs&(1<<i))?-1:1)*(9-2*selected);if(w< -11||w>11)return 0;key+=(w+11)/2*base;base*=12;}return (parity?-1:1)*hist[key];}
__global__ void multiplicities(const int* hist,int* out){int item=blockIdx.x,code=item%4==0?5:item%4==1?13:item%4==2?4:1,lambda[5];char27::highest(code,lambda);int value=0;__shared__ int sums[256];
 for(int w=threadIdx.x;w<3840;w+=256)value+=coefficient(hist+(item/4)*WEIGHTS,lambda,w);sums[threadIdx.x]=value;__syncthreads();for(int width=128;width;width/=2){if(threadIdx.x<width)sums[threadIdx.x]+=sums[threadIdx.x+width];__syncthreads();}if(!threadIdx.x)out[item]=sums[0];}
__global__ void totals(const int* values,int* out){if(threadIdx.x||blockIdx.x)return;for(int i=0;i<4;++i){out[i]=values[4+i]-values[i];out[4]+=out[i];}}
}
int main(int argc,char** argv){using namespace char27;try{if(argc!=2)throw std::runtime_error("usage: theta27_dressed_inventory OUTPUT.json");auto* source=alloc<int8_t>(INPUTS*5);auto* mom=alloc<int8_t>(297*5);auto* hist=alloc<int>(2*dressed27::WEIGHTS);auto* values=alloc<int>(8);auto* totals=alloc<int>(5);
 spin_weights<<<(INPUTS+255)/256,256>>>(source);dressed27::momentum<<<2,256>>>(mom);dressed27::histograms<<<(INPUTS*11+255)/256,256>>>(source,mom,hist,0);dressed27::histograms<<<(INPUTS*286+255)/256,256>>>(source,mom,hist,1);dressed27::multiplicities<<<8,256>>>(hist,values);dressed27::totals<<<1,1>>>(values,totals);ck(cudaGetLastError());ck(cudaDeviceSynchronize());int hv[8],ht[5];ck(cudaMemcpy(hv,values,sizeof(hv),cudaMemcpyDeviceToHost));ck(cudaMemcpy(ht,totals,sizeof(ht),cudaMemcpyDeviceToHost));for(int i=0;i<4;++i)printf("channel[%d] degree1=%d degree3=%d null=%d\n",i,hv[i],hv[4+i],ht[i]);printf("total_null_channels=%d\n",ht[4]);
 std::ofstream out(argv[1]);out<<"{\"schema\":\"theta27-dressed-character-probe-v1\",\"target_dimensions\":[10240,3520,1408,320],\"degree_one\":[";for(int i=0;i<4;++i){if(i)out<<",";out<<hv[i];}out<<"],\"degree_three\":[";for(int i=0;i<4;++i){if(i)out<<",";out<<hv[4+i];}out<<"],\"null_cone_channels\":[";for(int i=0;i<4;++i){if(i)out<<",";out<<ht[i];}out<<"],\"total\":"<<ht[4]<<"}\n";out.close();ck(cudaDeviceReset());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
