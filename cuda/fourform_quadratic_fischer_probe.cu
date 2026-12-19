// Bounded diagnostic of the quadratic four-form Fischer operator.
#include "physical_section_generator_types.cuh"
namespace fischer_probe {
constexpr int MAX=39,P=65521;
__device__ int sg(int m,int a){return __popc(unsigned(m&((1<<a)-1)))%2?-1:1;}
__device__ int eta(int a){return a?1:-1;}
__device__ int degree(int x){return __popc(unsigned(x));}
__device__ int inverse(int a){int value=1,b=P-2;for(;b;b>>=1,a=(int)((long long)a*a%P))if(b&1)value=(int)((long long)value*a%P);return value;}
__global__ void build(int* matrices,int* masks,int* axis1,int* axis2,int* sizes,unsigned* bad){
    int parity=blockIdx.x;if(threadIdx.x)return;int r=degree(parity);if(r!=2&&r!=4&&r!=6)return;
    int count=0;
    for(int a=0;a<11;++a)for(int b=a;b<11;++b){int m=parity^(1<<a)^(1<<b);if(degree(m)==4){int k=parity*MAX+count++;masks[k]=m;axis1[k]=a;axis2[k]=b;}}
    sizes[parity]=count;if(count>MAX){atomicAdd(bad,1u);return;}
    for(int j=0;j<count;++j){int J=masks[parity*MAX+j],a=axis1[parity*MAX+j],b=axis2[parity*MAX+j];
        for(int which=0;which<2;++which){int c=which?b:a,rem=which?a:b;bool inside=J&(1<<c);int middle=J^(1<<c);
            for(int d=0;d<11;++d)if(inside?!(middle&(1<<d)):(middle&(1<<d))){
                int out=middle^(1<<d),x=rem<d?rem:d,y=rem<d?d:rem;
                int coefficient=sg(J,c)*sg(middle,d)*(inside?1:eta(c)*eta(d));int target=-1;
                for(int i=0;i<count;++i)if(masks[parity*MAX+i]==out&&axis1[parity*MAX+i]==x&&axis2[parity*MAX+i]==y){target=i;break;}
                if(target<0)atomicAdd(bad,1u);else matrices[(parity*MAX+target)*MAX+j]+=coefficient;
            }
        }
    }
}
__global__ void ranks(const int* matrices,const int* sizes,int* nullities){
    int representative=blockIdx.x==0?6:blockIdx.x==1?30:126,lambda=threadIdx.x;if(lambda>40)return;
    int n=sizes[representative],m[MAX*MAX];for(int i=0;i<n;++i)for(int j=0;j<n;++j){int v=matrices[(representative*MAX+i)*MAX+j]-(i==j?lambda:0);m[i*n+j]=(v%P+P)%P;}
    int rank=0;for(int j=0;j<n;++j){int pivot=rank;while(pivot<n&&!m[pivot*n+j])++pivot;if(pivot==n)continue;
        for(int k=j;k<n;++k){int temp=m[rank*n+k];m[rank*n+k]=m[pivot*n+k];m[pivot*n+k]=temp;}
        int inv=inverse(m[rank*n+j]);for(int k=j;k<n;++k)m[rank*n+k]=(long long)m[rank*n+k]*inv%P;
        for(int i=rank+1;i<n;++i){int factor=m[i*n+j];for(int k=j;k<n;++k)m[i*n+k]=(m[i*n+k]-(long long)factor*m[rank*n+k]%P+P)%P;}++rank;
    }nullities[blockIdx.x*41+lambda]=n-rank;
}
}
int main(){using namespace fischer_probe;try{ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));auto* m=alloc<int>(2048*MAX*MAX);auto* masks=alloc<int>(2048*MAX);auto* a=alloc<int>(2048*MAX);auto* b=alloc<int>(2048*MAX);auto* n=alloc<int>(2048);auto* bad=alloc<unsigned>(1);auto* result=alloc<int>(3*41);
    build<<<2048,1>>>(m,masks,a,b,n,bad);ranks<<<3,64>>>(m,n,result);ck(cudaGetLastError());ck(cudaDeviceSynchronize());int values[123];unsigned errors;ck(cudaMemcpy(values,result,sizeof(values),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&errors,bad,4,cudaMemcpyDeviceToHost));printf("bad=%u\n",errors);for(int i=0;i<3;++i)for(int k=0;k<41;++k)if(values[i*41+k])printf("class=%d eigen=%d nullity=%d\n",i,k,values[i*41+k]);ck(cudaDeviceReset());return errors?1:0;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
