// Exact ambient theta-29 curvature extension on the constrained scalar source.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace theta29 {
using Step=full_susy::Step;
constexpr int TRIPLES=4960,CELLS=55*TRIPLES,JOINS=55*32*120;
struct Result {unsigned bad,radical_bad,pivot,candidate_nonzeros,target_nonzeros,
    cross_residuals,mutation_residuals,second_pivot,combined_residuals,trace3_residuals,fixed_residuals,wrong_first,wrong_second;int candidate_scale,target_scale;int64_t denominator,numerator1,numerator2;};
__device__ int choose(int n,int k){int z=1;for(int i=1;i<=k;++i)z=z*(n-i+1)/i;return z;}
__device__ void tuple(int x,int n,int d,int* a){int start=0;for(int pos=0;pos<d;++pos){for(int i=start;i<n;++i){int c=choose(n-i-1,d-pos-1);if(x<c){a[pos]=i;start=i+1;break;}x-=c;}}}
__device__ int index3(int a,int b,int c,int& sign){int v[3]={a,b,c};sign=1;
    for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){if(v[i]==v[j]){sign=0;return 0;}if(v[i]>v[j]){int t=v[i];v[i]=v[j];v[j]=t;sign=-sign;}}
    int z=0,start=0;for(int i=0;i<3;++i){for(int j=start;j<v[i];++j)z+=choose(31-j,2-i);start=v[i]+1;}return z;
}
__device__ void pair16(int x,int& a,int& b){a=0;while(x>=15-a){x-=15-a;++a;}b=a+1+x;}
__device__ void pair11(int x,int& a,int& b){a=0;while(x>=10-a){x-=10-a;++a;}b=a+1+x;}
__device__ void add(Step& z,Step v,int scale,Result* r){if(!v.sign||!scale)return;
    if(!z.sign){z={v.to,v.sign*scale};return;}if(z.to!=v.to){atomicAdd(&r->bad,1u);return;}z.sign+=v.sign*scale;
}
__global__ void bilinears(const Step* g,const int8_t* c,Step* h){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=330*32)return;
    int axes[4];tuple(x/32,11,4,axes);auto v=full_susy::word(g,axes,4,x%32);if(axes[0]==0)v.sign=-v.sign;
    for(int row=0;row<32;++row)if(c[row*32+v.to]){h[x]={row,v.sign*c[row*32+v.to]};return;}
}
__device__ int bilinear(const Step* h,int form,int a,int b){auto v=h[form*32+b];return v.to==a?v.sign:0;}
__global__ void cubic(const Step* h,const Step* phi,Step* out,Step* mutation,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CELLS)return;
    int pair=x/TRIPLES,triple=x%TRIPLES,v[3];tuple(triple,32,3,v);Step z{},w{};
    for(int form=0;form<330;++form){int coeff[3]={bilinear(h,form,v[1],v[2]),-bilinear(h,form,v[0],v[2]),bilinear(h,form,v[0],v[1])};
        for(int j=0;j<3;++j){auto term=phi[(pair*330+form)*32+v[j]];add(z,term,coeff[j],r);add(w,term,(j==2?-1:1)*coeff[j],r);}}
    out[x]=z;mutation[x]=w;
}
__device__ int index_triple11(int a,int b,int c,int& sign){int v[3]={a,b,c};sign=1;
    for(int i=0;i<3;++i)for(int j=i+1;j<3;++j){if(v[i]==v[j]){sign=0;return 0;}if(v[i]>v[j]){int t=v[i];v[i]=v[j];v[j]=t;sign=-sign;}}
    int z=0,start=0;for(int i=0;i<3;++i){for(int j=start;j<v[i];++j)z+=choose(10-j,2-i);start=v[i]+1;}return z;
}
__device__ Step zget(const Step* z,int a,int b,int c,int input){int sign;int index=index_triple11(a,b,c,sign);auto v=z[index*TRIPLES+input];v.sign*=sign;return v;}
__device__ Step yget(const Step* z,int a,int b,int input){if(a==b)return {0,0};int sign=a<b?1:-1;
    if(a>b){int t=a;a=b;b=t;}auto v=z[(a*(21-a)/2+b-a-1)*TRIPLES+input];v.sign*=sign;return v;}
__device__ Step gamma(const Step* g,int axis,Step v,bool lower=false){auto w=g[axis*32+v.to];return {w.to,v.sign*w.sign*(lower&&axis==0?-1:1)};}
__global__ void raw_three(const Step* g,const int8_t* c,Step* z,Result* result){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=165*TRIPLES)return;
    int form=x/TRIPLES,input=x%TRIPLES,axes[3],v[3];tuple(form,11,3,axes);tuple(input,32,3,v);Step sum{};
    int lower=axes[0]==0?-1:1;
    for(int j=0;j<3;++j){int a=j==0?1:0,b=j==2?1:2;auto w=full_susy::word(g,axes,3,v[b]);
        int coefficient=c[v[a]*32+w.to]*w.sign*lower*(j==1?-1:1);add(sum,{v[j],1},coefficient,result);}
    z[x]=sum;
}
__global__ void traces(const Step* g,const Step* z,const Step* trace2,const Step* trace1,Step* out,int degree,Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x,n=degree==2?55:degree==1?11:1;if(x>=n*TRIPLES)return;
    int row=x/TRIPLES,input=x%TRIPLES;Step sum{};
    for(int a=0;a<11;++a){Step v{};if(degree==2){int b,c;pair11(row,b,c);v=zget(z,a,b,c,input);}
        else if(degree==1)v=yget(trace2,a,row,input);else v=trace1[a*TRIPLES+input];
        if(v.sign)add(sum,gamma(g,a,v),1,result);}
    out[x]=sum;
}
__global__ void project_three(const Step* g,const Step* z,const Step* tr2,const Step* tr1,const Step* tr0,Step* out,Result* result){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=165*TRIPLES)return;int axes[3],input=x%TRIPLES;tuple(x/TRIPLES,11,3,axes);
    int a=axes[0],b=axes[1],c=axes[2];Step sum{};add(sum,z[x],504,result);
    add(sum,gamma(g,a,yget(tr2,b,c,input),true),-72,result);
    add(sum,gamma(g,b,yget(tr2,a,c,input),true),72,result);
    add(sum,gamma(g,c,yget(tr2,a,b,input),true),-72,result);
    add(sum,gamma(g,a,gamma(g,b,tr1[c*TRIPLES+input],true),true),9,result);
    add(sum,gamma(g,a,gamma(g,c,tr1[b*TRIPLES+input],true),true),-9,result);
    add(sum,gamma(g,b,gamma(g,c,tr1[a*TRIPLES+input],true),true),9,result);
    add(sum,gamma(g,a,gamma(g,b,gamma(g,c,tr0[input],true),true),true),-1,result);out[x]=sum;
}
__global__ void check_trace3(const Step* tr,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<55*TRIPLES&&tr[x].sign)atomicAdd(&r->trace3_residuals,1u);}
__global__ void radical(const int* n,Step* basis,int* counts,Result* r){int col=threadIdx.x;if(col>=16)return;int count=0;
    for(int row=0;row<32;++row)if(n[row*16+col]){if(count<2)basis[col*2+count]={row,n[row*16+col]};++count;}
    counts[col]=count;if(count<1||count>2)atomicAdd(&r->radical_bad,1u);
}
__global__ void seed(const Step* h,const Step* basis,const int* counts,int* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=330*120)return;
    int form=x/120,r,s;pair16(x%120,r,s);int z=0;
    for(int i=0;i<counts[r];++i)for(int j=0;j<counts[s];++j){auto a=basis[2*r+i],b=basis[2*s+j];z+=a.sign*b.sign*bilinear(h,form,a.to,b.to);}out[x]=z;
}
__device__ Step evaluate(const Step* y,const Step* g,const Step* basis,const int* counts,int pair,int alpha,int r,int s,Result* result){Step sum{};
    for(int i=0;i<counts[r];++i)for(int j=0;j<counts[s];++j){auto a=basis[r*2+i],b=basis[s*2+j];int sign;int input=index3(alpha,a.to,b.to,sign);
        if(!sign)continue;auto v=y[pair*TRIPLES+input];if(!v.sign)continue;
        for(int axis=0;axis<2;++axis){auto w=g[axis*32+v.to];add(sum,w,sign*a.sign*b.sign*v.sign,result);}}
    return sum;
}
__device__ Step raw(const Step* y,const Step* basis,const int* counts,int pair,int alpha,int r,int s,Result* result){Step sum{};
    for(int i=0;i<counts[r];++i)for(int j=0;j<counts[s];++j){auto a=basis[r*2+i],b=basis[s*2+j];int sign;int input=index3(alpha,a.to,b.to,sign);
        if(sign)add(sum,y[pair*TRIPLES+input],sign*a.sign*b.sign,result);}return sum;
}
__device__ Step projected(const Step* y,const Step* g,const Step* basis,const int* counts,int pair,int alpha,int r,int s,Result* result){
    Step sum{};add(sum,evaluate(y,g,basis,counts,pair,alpha,r,s,result),9,result);int a,b;pair11(pair,a,b);
    for(int c=0;c<2;++c)for(int part=0;part<2;++part){int index=part==0?b:a,axis=part==0?a:b;if(c==index)continue;
        int u=c<index?c:index,v=c<index?index:c,sign=c<index?1:-1,pair2=u*(21-u)/2+v-u-1;
        auto t=raw(y,basis,counts,pair2,alpha,r,s,result);if(!t.sign)continue;auto w=g[axis*32+t.to];
        add(sum,w,t.sign*sign*(axis==0?-1:1)*(c==0?-1:1)*(part==0?-2:2),result);}
    return sum;
}
__global__ void joined(const Step* y,const Step* mutation,const Step* g,const Step* basis,const int* counts,const int* seed,const Step* flux,
                       Step* candidate,Step* target,Step* wrong,Result* result){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=JOINS)return;
    int pair=x/(32*120),alpha=(x/120)%32,r,s,a,b;pair16(x%120,r,s);pair11(pair,a,b);
    auto v=projected(y,g,basis,counts,pair,alpha,r,s,result),w=projected(mutation,g,basis,counts,pair,alpha,r,s,result);Step t{};
    if(a<2||b<2)for(int form=0;form<330;++form){int z=seed[form*120+x%120];if(!z)continue;
        if(a<2)add(t,flux[(b*330+form)*32+alpha],z,result);
        if(b<2)add(t,flux[(a*330+form)*32+alpha],-z,result);}
    candidate[x]=v;target[x]=t;wrong[x]=w;
    if(v.sign)atomicAdd(&result->candidate_nonzeros,1u);if(t.sign)atomicAdd(&result->target_nonzeros,1u);
    if(v.sign&&t.sign&&v.to==t.to)atomicMin(&result->pivot,unsigned(x));
}
__global__ void second_channel(const Step* z,const Step* basis,const int* counts,Step* out,Result* result){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=JOINS)return;
    int pair=x/(32*120),alpha=(x/120)%32,r,s,a,b;pair16(x%120,r,s);pair11(pair,a,b);Step sum{};
    for(int i=0;i<counts[r];++i)for(int j=0;j<counts[s];++j){auto u=basis[2*r+i],v=basis[2*s+j];int sign;int input=index3(alpha,u.to,v.to,sign);if(!sign)continue;
        for(int c=0;c<2;++c)add(sum,zget(z,c,a,b,input),sign*u.sign*v.sign*(c==0?-1:1),result);}
    out[x]=sum;
}
__global__ void find_second(const Step* a,const Step* b,const Step* t,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=JOINS||r->pivot>=JOINS)return;
    if(a[x].sign&&b[x].sign&&a[x].to!=b[x].to)atomicAdd(&r->bad,1u);
    if(a[x].sign&&t[x].sign&&a[x].to!=t[x].to)atomicAdd(&r->bad,1u);
    if(b[x].sign&&t[x].sign&&b[x].to!=t[x].to)atomicAdd(&r->bad,1u);
    int64_t determinant=int64_t(a[r->pivot].sign)*b[x].sign-int64_t(b[r->pivot].sign)*a[x].sign;
    if(determinant)atomicMin(&r->second_pivot,unsigned(x));
}
__global__ void solve_two(const Step* a,const Step* b,const Step* t,Result* r){if(threadIdx.x||blockIdx.x)return;
    if(r->second_pivot>=JOINS){++r->bad;return;}int i=r->pivot,j=r->second_pivot;
    r->denominator=int64_t(a[i].sign)*b[j].sign-int64_t(b[i].sign)*a[j].sign;
    r->numerator1=int64_t(t[i].sign)*b[j].sign-int64_t(t[j].sign)*b[i].sign;
    r->numerator2=int64_t(a[i].sign)*t[j].sign-int64_t(a[j].sign)*t[i].sign;
}
__global__ void verify_two(const Step* a,const Step* b,const Step* t,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=JOINS)return;
    for(int spin=0;spin<32;++spin){int64_t z=(a[x].to==spin?r->numerator1*a[x].sign:0)+(b[x].to==spin?r->numerator2*b[x].sign:0)-(t[x].to==spin?r->denominator*t[x].sign:0);
        if(z)atomicAdd(&r->combined_residuals,1u);}
}
__global__ void fixed_identity(const Step* a,const Step* b,const Step* t,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=JOINS)return;
    for(int spin=0;spin<32;++spin){int64_t av=a[x].to==spin?a[x].sign:0,bv=b[x].to==spin?b[x].sign:0,tv=t[x].to==spin?t[x].sign:0;
        int64_t z=4*av+25*bv-420*tv;
        if(z)atomicAdd(&r->fixed_residuals,1u);if(z+av)atomicAdd(&r->wrong_first,1u);if(z-bv)atomicAdd(&r->wrong_second,1u);}
}
__global__ void scales(const Step* candidate,const Step* target,Result* r){if(threadIdx.x||blockIdx.x)return;
    if(r->pivot>=JOINS){++r->bad;return;}r->candidate_scale=candidate[r->pivot].sign;r->target_scale=target[r->pivot].sign;
}
__device__ unsigned residual(Step a,int ca,Step b,int cb){int x=a.sign*ca,y=b.sign*cb;if(!x&&!y)return 0;
    return a.to==b.to?unsigned(x!=y):unsigned(x!=0)+unsigned(y!=0);}
__global__ void verify(const Step* candidate,const Step* target,const Step* wrong,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=JOINS)return;
    unsigned bad=residual(candidate[x],r->target_scale,target[x],r->candidate_scale),mutation=residual(wrong[x],r->target_scale,target[x],r->candidate_scale);
    if(bad)atomicAdd(&r->cross_residuals,bad);if(mutation)atomicAdd(&r->mutation_residuals,mutation);
}
}
