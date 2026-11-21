// Exact parity blocks for the quadratic four-form Fischer operator.
#include "physical_section_generator_types.cuh"
namespace fischer_blocks {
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
}
