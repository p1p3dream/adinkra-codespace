// Bounded character inventory for one covariant derivative of the four-form target.
#define main theta28_character_inventory_main
#include "scalar_theta28_character_inventory.cu"
#undef main
namespace dressed28 {
__device__ void vector4(int item,int* v){int start=0;for(int pos=0;pos<4;++pos)for(int i=start;i<11;++i){int c=character28::choose(10-i,3-pos);if(item<c){v[pos]=i;start=i+1;break;}item-=c;}}
__global__ void reverse_hist(int* hist,int degree){int copies=degree?66:1,x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=330*11*copies)return;
 int sym=x%copies,rest=x/copies,vec=rest%11,form=rest/11,v[4];vector4(form,v);int a=0,b=0;if(degree){while(sym>=11-a){sym-=11-a;++a;}b=a+sym;}
 int key=0,base=1;for(int axis=0;axis<5;++axis){int w=character28::vector_weight(vec,axis);for(int j=0;j<4;++j)w+=character28::vector_weight(v[j],axis);if(degree)w+=character28::vector_weight(a,axis)+character28::vector_weight(b,axis);key+=(w+4)*base;base*=9;}atomicAdd(hist+degree*character28::WEIGHTS+key,1);
}
__global__ void source_channels(const int* hist,const int* source,int* out){int code=blockIdx.x;if(!source[code])return;int lambda[5];character28::highest(code,lambda);int z=0;__shared__ int sum[256];
 for(int w=threadIdx.x;w<3840;w+=256)z+=character28::coefficient(hist+character28::WEIGHTS,lambda,w)-character28::coefficient(hist,lambda,w);
 sum[threadIdx.x]=z;__syncthreads();for(int width=128;width;width/=2){if(threadIdx.x<width)sum[threadIdx.x]+=sum[threadIdx.x+width];__syncthreads();}if(!threadIdx.x)out[code]=sum[0];
}

__global__ void inventory(const int* hist,int* out){int item=blockIdx.x,code=item%3==0?13:item%3==1?121:41,lambda[5];character28::highest(code,lambda);
 int value=0;__shared__ int sum[256];for(int w=threadIdx.x;w<3840;w+=256)value+=character28::coefficient(hist+(item<3?2:0)*character28::WEIGHTS,lambda,w);
 sum[threadIdx.x]=value;__syncthreads();for(int width=128;width; width/=2){if(threadIdx.x<width)sum[threadIdx.x]+=sum[threadIdx.x+width];__syncthreads();}if(!threadIdx.x)out[item]=sum[0];
}
__global__ void gates(const int* values,const int* channels,const character28::Result* stats,unsigned* bad){if(threadIdx.x||blockIdx.x)return;
 const int expected[6]={2,1,3,1,0,0};for(int i=0;i<6;++i)if(values[i]!=expected[i])++*bad;
 for(int i=0;i<243;++i){int expected=i==13?2:(i==17||i==122||i==125)?1:0;if(channels[i]!=expected)++*bad;}
 if(stats->weyl_invariance_bad||stats->histogram_totals[0]!=3630||stats->histogram_totals[1]!=239580||stats->histogram_totals[2])++*bad;
}

}
int main(int argc,char** argv){using namespace character28;try{if(argc!=3)throw std::runtime_error("usage: dressed_inventory CHAR.bin OUTPUT.json");
 std::ifstream in(argv[1],std::ios::binary);char magic[8];in.read(magic,8);if(std::string(magic,8)!="TH28CHAR")throw std::runtime_error("header");std::vector<int> h(3*WEIGHTS);in.read(reinterpret_cast<char*>(h.data()),h.size()*4);if(!in)throw std::runtime_error("read");
 std::vector<int> source(245);in.read(reinterpret_cast<char*>(source.data()),source.size()*4);if(!in)throw std::runtime_error("source read");auto* sm=alloc<int>(245);ck(cudaMemcpy(sm,source.data(),source.size()*4,cudaMemcpyHostToDevice));auto* rh=alloc<int>(3*WEIGHTS);auto* stats=alloc<Result>(1);auto* bad=alloc<unsigned>(1);auto* ch=alloc<int>(243);dressed28::reverse_hist<<<(330*11+255)/256,256>>>(rh,0);dressed28::reverse_hist<<<(330*11*66+255)/256,256>>>(rh,1);dressed28::source_channels<<<243,256>>>(rh,sm,ch);auto* hist=alloc<int>(h.size());auto* out=alloc<int>(6);ck(cudaMemcpy(hist,h.data(),h.size()*4,cudaMemcpyHostToDevice));dressed28::inventory<<<6,256>>>(hist,out);invariance<<<(3*WEIGHTS+255)/256,256>>>(rh,stats);dressed28::gates<<<1,1>>>(out,ch,stats,bad);ck(cudaGetLastError());ck(cudaDeviceSynchronize());int values[6];ck(cudaMemcpy(values,out,sizeof(values),cudaMemcpyDeviceToHost));
 unsigned errors;ck(cudaMemcpy(&errors,bad,sizeof(errors),cudaMemcpyDeviceToHost));if(errors)throw std::runtime_error("inventory gate");int channel[243];ck(cudaMemcpy(channel,ch,sizeof(channel),cudaMemcpyDeviceToHost));for(int i=0;i<243;++i)if(source[i])printf("source_code[%d]=%d\n",i,channel[i]);std::ofstream report(argv[2]);report<<"{\"schema\":\"theta28-one-derivative-inventory-v1\",\"passed\":true,\"null_cone_channels\":5,\"weyl_invariance_residuals\":0,\"degree_two\":["<<values[0]<<","<<values[1]<<","<<values[2]<<"],\"trace_relations\":["<<values[3]<<","<<values[4]<<","<<values[5]<<"],\"source_channels\":[";bool first=true;for(int i=0;i<243;++i)if(source[i]){if(!first)report<<",";first=false;report<<"{\"highest_code\":"<<i<<",\"count\":"<<channel[i]<<"}";}report<<"]}\n";report.close();std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("TH28DRCH",8);payload.write((char*)values,sizeof(values));payload.write((char*)channel,sizeof(channel));payload.close();if(!report||!payload)throw std::runtime_error("output write");for(int i=0;i<6;++i)printf("channel[%d]=%d\n",i,values[i]);ck(cudaDeviceReset());return 0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
