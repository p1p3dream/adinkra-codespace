// Reused exact projector and checks from scalar_gravitino_polynomial_lift.cu.
namespace gravitino_lift {
using Step=full_susy::Step;
constexpr int P_CELLS=55*55*32, PHI_CELLS=55*330*32, COEFFICIENTS=330*32*11*66;
struct Result {
    unsigned bad, projector_bad, gamma_trace_bad, phi_trace_bad, inverse_bad,
        polynomial_bad, polynomial_mutation, projector_trace;
};
__device__ void pair(int x,int& a,int& b) {a=0;while(x>=10-a){x-=10-a;++a;}b=a+1+x;}
__device__ void sympair(int x,int& a,int& b) {a=0;while(x>=11-a){x-=11-a;++a;}b=a+x;}
__device__ int pair_index(int a,int b) {return a*(21-a)/2+b-a-1;}
__device__ int eta(int a) {return a==0?-1:1;}
__device__ void quad(int x,int* a) {
    for(a[0]=0;a[0]<11;++a[0])for(a[1]=a[0]+1;a[1]<11;++a[1])
    for(a[2]=a[1]+1;a[2]<11;++a[2])for(a[3]=a[2]+1;a[3]<11;++a[3])if(x--==0)return;
}
__device__ int choose(int n,int k) {int v=1;for(int j=1;j<=k;++j)v=v*(n-j+1)/j;return v;}
__device__ int sort_quad(int* a,int& sign) {
    sign=1;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j) {
        if(a[i]==a[j]){sign=0;return 0;}
        if(a[i]>a[j]){int t=a[i];a[i]=a[j];a[j]=t;sign=-sign;}
    }
    int index=0,start=0;
    for(int pos=0;pos<4;++pos){for(int v=start;v<a[pos];++v)index+=choose(10-v,3-pos);start=a[pos]+1;}
    return index;
}
__device__ Step left(const Step* gamma,int a,Step v,bool lower=false) {
    auto w=gamma[a*32+v.to];return {w.to,v.sign*w.sign*(lower?eta(a):1)};
}
__device__ void add(Step& sum,Step term,int scale,Result* result) {
    if(!term.sign||!scale)return;
    if(!sum.sign){sum={term.to,scale*term.sign};return;}
    if(sum.to!=term.to){atomicAdd(&result->bad,1u);return;}
    sum.sign+=scale*term.sign;
}
__device__ Step contract(const Step* gamma,const int* axes,int a,int b,int alpha) {
    int rest[4],n=0,sign=1;
    for(int i=0;i<4;++i)rest[i]=axes[i];n=4;
    int wanted[2]={a,b};
    for(int j=0;j<(b<0?1:2);++j) {
        int pos=-1;for(int i=0;i<n;++i)if(rest[i]==wanted[j])pos=i;
        if(pos<0)return {alpha,0};
        if(pos%2)sign=-sign;
        for(int i=pos;i<n-1;++i)rest[i]=rest[i+1];--n;
    }
    auto v=full_susy::word(gamma,rest,n,alpha);v.sign*=sign;return v;
}
__device__ Step antisymmetric_block(const Step* matrix,int a,int b,int input,int alpha,int inputs) {
    if(a==b)return {alpha,0};
    int sign=1;if(a>b){int t=a;a=b;b=t;sign=-1;}
    auto v=matrix[(pair_index(a,b)*inputs+input)*32+alpha];v.sign*=sign;return v;
}

__global__ void projector(const Step* gamma,Step* out,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=P_CELLS)return;
    int output=x/(55*32),input=(x/32)%55,alpha=x%32,a,b,c,d;
    pair(output,a,b);pair(input,c,d);Step z{alpha,0};
    if(output==input)add(z,{alpha,1},90,result);
    // -10 (Gamma_a t_b - Gamma_b t_a), t_d=Gamma^c, t_c=-Gamma^d.
    if(b==d)add(z,left(gamma,a,left(gamma,c,{alpha,1}),true),-10,result);
    if(b==c)add(z,left(gamma,a,left(gamma,d,{alpha,1}),true),10,result);
    if(a==d)add(z,left(gamma,b,left(gamma,c,{alpha,1}),true),10,result);
    if(a==c)add(z,left(gamma,b,left(gamma,d,{alpha,1}),true),-10,result);
    auto t=left(gamma,a,left(gamma,b,left(gamma,c,left(gamma,d,{alpha,1})),true),true);
    add(z,t,-2,result);out[x]=z;
    if(output==input&&z.to==alpha)atomicAdd(&result->projector_trace,unsigned(z.sign));
}

__global__ void projector_square(const Step* p,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=P_CELLS)return;
    int output=x/(55*32),input=(x/32)%55,alpha=x%32;Step sum{alpha,0};
    for(int k=0;k<55;++k) {
        auto right=p[(k*55+input)*32+alpha];
        auto left=p[(output*55+k)*32+right.to];
        add(sum,left,right.sign,result);
    }
    add(sum,p[x],-90,result);
    if(sum.sign)atomicAdd(&result->projector_bad,1u);
}

__global__ void gamma_trace(const Step* gamma,const Step* tensor,int inputs,
                            unsigned* bad,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*inputs*32)return;
    int b=x/(inputs*32),input=(x/32)%inputs,alpha=x%32;Step sum{alpha,0};
    for(int a=0;a<11;++a)
        add(sum,left(gamma,a,antisymmetric_block(tensor,a,b,input,alpha,inputs)),1,result);
    if(sum.sign)atomicAdd(bad,1u);
}


}
