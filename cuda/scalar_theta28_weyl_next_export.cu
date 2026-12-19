// Sparse-support probe for the next ambient scalar curvature block.
#include "scalar_theta29_operator_library.cuh"
namespace theta28 {
using theta29::Step;
constexpr int QUADS=35960,CAP=2048,ROWS=3355,COUNT=ROWS*CAP;
struct Domain {int alpha,beta,pair,sign;};
struct Result {unsigned bad,eligible,counts[32],pivot[2],cross[2],mutation[2],nonzero[2],second_pivot[2],combined[2];int cref[2],tref[2];int64_t denominator[2],numerator1[2],numerator2[2];};
__device__ int pair(int a,int b){return a*(21-a)/2+b-a-1;}
__global__ void identity_basis(Step* basis,int* counts){int x=threadIdx.x;if(x<32){basis[2*x]={x,1};counts[x]=1;}}
__global__ void build_f3(const Step* y,const Step* z,const Step* g,const Step* basis,const int* counts,Step* out,theta29::Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=theta29::CELLS)return;int row=x/theta29::TRIPLES,input=x%theta29::TRIPLES,v[3];theta29::tuple(input,32,3,v);
    auto a=theta29::projected(y,g,basis,counts,row,v[0],v[1],v[2],r);int i,j;theta29::pair11(row,i,j);Step b{},sum{};
    for(int c=0;c<2;++c)theta29::add(b,theta29::zget(z,c,i,j,input),c==0?-1:1,r);
    theta29::add(sum,a,4,r);theta29::add(sum,b,25,r);out[x]=sum;
}
__global__ void cg(const Step* g,const int8_t* c,Step* out,int degree){int x=blockIdx.x*blockDim.x+threadIdx.x,forms=degree==1?11:55;if(x>=forms*32)return;
    int axes[2];if(degree==1)axes[0]=x/32;else theta29::pair11(x/32,axes[0],axes[1]);auto v=full_susy::word(g,axes,degree,x%32);
    if(axes[0]==0)v.sign=-v.sign;for(int row=0;row<32;++row)if(c[row*32+v.to]){out[x]={row,v.sign*c[row*32+v.to]};return;}
}
__global__ void radical_map(const int* n,int* lookup,Step* cols,Result* r){int col=threadIdx.x;if(col>=16)return;int count=0;Step v{};
    for(int row=0;row<32;++row)if(n[row*16+col]){++count;v={row,n[row*16+col]};}
    if(count!=1||abs(v.sign)!=1){atomicAdd(&r->bad,1u);return;}cols[col]=v;
    if(atomicCAS(lookup+v.to,-1,col)!=-1)atomicAdd(&r->bad,1u);
}
__global__ void domains(const int* lookup,const Step* radial,Domain* domain,int* quad_values,int* buckets,Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=QUADS)return;int v[4];theta29::tuple(x,32,4,v);for(int j=0;j<4;++j)quad_values[x*4+j]=v[j];
    int bucket=v[0]^v[1]^v[2]^v[3],slot=atomicAdd(r->counts+bucket,1u);if(slot>=CAP){atomicAdd(&r->bad,1u);return;}buckets[bucket*CAP+slot]=x;
    int positions[2],number=0;for(int i=0;i<4;++i)if(lookup[v[i]]>=0&&number<2)positions[number++]=i;
    if(number<2){domain[x]={0,0,0,0};return;}
    int rest[2],k=0;for(int i=0;i<4;++i)if(i!=positions[0]&&i!=positions[1])rest[k++]=i;
    int order[4]={rest[0],rest[1],positions[0],positions[1]},sign=1;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)if(order[i]>order[j])sign=-sign;
    int a=lookup[v[positions[0]]],b=lookup[v[positions[1]]];sign*=radial[a].sign*radial[b].sign;
    if(a>b){int t=a;a=b;b=t;sign=-sign;}
    domain[x]={v[rest[0]],v[rest[1]],a*(31-a)/2+b-a-1,sign};atomicAdd(&r->eligible,1u);
}
__global__ void sort_buckets(int* data,const Result* r){__shared__ int values[CAP];int bucket=blockIdx.x;
    for(int i=threadIdx.x;i<CAP;i+=1024)values[i]=i<int(r->counts[bucket])?data[bucket*CAP+i]:2147483647;__syncthreads();
    for(int k=2;k<=CAP;k*=2)for(int j=k/2;j;j/=2){for(int i=threadIdx.x;i<CAP;i+=1024){int other=i^j;
        if(other>i&&((values[i]>values[other])==((i&k)==0))){int t=values[i];values[i]=values[other];values[other]=t;}}__syncthreads();}
    for(int i=threadIdx.x;i<CAP;i+=1024)data[bucket*CAP+i]=values[i];
}
__global__ void f3_masks(const Step* f3,int* mask,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=theta29::CELLS||!f3[x].sign)return;
    int v[3];theta29::tuple(x%theta29::TRIPLES,32,3,v);int value=f3[x].to^v[0]^v[1]^v[2];int old=atomicCAS(mask+x/theta29::TRIPLES,-1,value);
    if(old!=-1&&old!=value)atomicAdd(&r->bad,1u);
}
__global__ void target_masks(const Step* target,const Step* radial,const int* mask,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=theta29::JOINS||!target[x].sign)return;
    int row=x/(32*120),alpha=(x/120)%32,a,b;theta29::pair16(x%120,a,b);
    if((target[x].to^alpha^radial[a].to^radial[b].to)!=mask[row])atomicAdd(&r->bad,1u);
}
__global__ void cg_masks(const Step* cg,int* mask,int forms,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=forms*32)return;
    int value=cg[x].to^(x%32);if(!(x%32))mask[x/32]=cg[(x/32)*32].to;if(value!=cg[(x/32)*32].to||abs(cg[x].sign)!=1)atomicAdd(&r->bad,1u);
}
__device__ int terms(int row,int* curls,int* gammas,int* signs){
    if(row<330){int v[4];theta29::tuple(row,11,4,v);int a=v[0],b=v[1],c=v[2],d=v[3];
        int cp[6]={pair(c,d),pair(b,d),pair(b,c),pair(a,d),pair(a,c),pair(a,b)};
        int gp[6]={pair(a,b),pair(a,c),pair(a,d),pair(b,c),pair(b,d),pair(c,d)},sg[6]={-1,1,-1,-1,1,-1};
        for(int i=0;i<6;++i){curls[i]=cp[i];gammas[i]=gp[i];signs[i]=sg[i];}return 6;}
    int a,b,c,d,r=row-330;theta29::pair11(r/55,a,b);theta29::pair11(r%55,c,d);int count=0;
    if(c<2){curls[count]=r/55;gammas[count]=d;signs[count++]=1;}
    if(d<2){curls[count]=r/55;gammas[count]=c;signs[count++]=-1;}
    if(a<2){curls[count]=r%55;gammas[count]=b;signs[count++]=1;}
    if(b<2){curls[count]=r%55;gammas[count]=a;signs[count++]=-1;}return count;
}
__global__ void row_masks(const int* f3mask,const int* cg1mask,const int* cg2mask,int* mask,Result* r){int row=blockIdx.x*blockDim.x+threadIdx.x;if(row>=ROWS)return;
    int curls[6],gammas[6],signs[6],n=terms(row,curls,gammas,signs),value=-1;
    for(int i=0;i<n;++i){int next=f3mask[curls[i]]^(row<330?cg2mask[gammas[i]]:cg1mask[gammas[i]]);
        if(value!=-1&&value!=next)atomicAdd(&r->bad,1u);value=next;}if(row>=330){int actual=cg2mask[(row-330)/55]^cg2mask[(row-330)%55];if(value!=-1&&actual!=value)atomicAdd(&r->bad,1u);value=actual;}mask[row]=value;
}
__device__ int action(int row,int alpha,const Step* data,int stride,int input,const Step* cg1,const Step* cg2){
    int curls[6],gammas[6],signs[6],n=terms(row,curls,gammas,signs),z=0;const Step* cg=row<330?cg2:cg1;
    for(int i=0;i<n;++i){auto v=data[curls[i]*stride+input];if(!v.sign)continue;auto w=cg[gammas[i]*32+v.to];if(w.to==alpha)z+=signs[i]*v.sign*w.sign;}return z;
}
__global__ void compare(const Step* f3,const Step* target,const Step* cg1,const Step* cg2,const Domain* domain,const int* quads,const int* buckets,const int* masks,
                        int* candidates,int* targets,int* mutations,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;
    int row=x/CAP,slot=x%CAP,mask=masks[row];if(mask<0)return;int input=buckets[mask*CAP+slot];if(input>=QUADS)return;
    const int* v=quads+4*input;int candidate=0,mutation=0;
    for(int omit=0;omit<4;++omit){int rest[3],n=0;for(int i=0;i<4;++i)if(i!=omit)rest[n++]=v[i];int sign;int triple=theta29::index3(rest[0],rest[1],rest[2],sign);
        int term=action(row,v[omit],f3,theta29::TRIPLES,triple,cg1,cg2)*(omit%2?-1:1);candidate+=term;mutation+=(omit==3?-1:1)*term;}
    candidates[x]=candidate;mutations[x]=mutation;auto d=domain[input];if(!d.sign)return;
    int actual=d.sign*(action(row,d.alpha,target,32*120,d.beta*120+d.pair,cg1,cg2)-action(row,d.beta,target,32*120,d.alpha*120+d.pair,cg1,cg2));targets[x]=actual;
    int sector=row<330?0:1;if(candidate||actual)atomicAdd(r->nonzero+sector,1u);
    if(candidate&&actual)atomicMin(r->pivot+sector,unsigned(x));
}
__device__ Step signed_y(const Step* y,int a,int b,int input){return theta29::yget(y,a,b,input);}
__device__ int bilinear2(const Step* cg2,int a,int b,int alpha,Step v){if(a==b||!v.sign)return 0;int sign=a<b?1:-1;if(a>b){int t=a;a=b;b=t;}
    auto w=cg2[pair(a,b)*32+v.to];return w.to==alpha?sign*v.sign*w.sign:0;
}
__device__ int sym_t(const Step* y,const Step* cg2,int a,int b,int c,int d,int alpha,int input){
    return bilinear2(cg2,a,b,alpha,signed_y(y,c,d,input))+bilinear2(cg2,c,d,alpha,signed_y(y,a,b,input));
}
__global__ void omega_masks(const int* ym,const int* gm,const int* masks,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025)return;
    if((ym[x/55]^gm[x%55])!=masks[330+x]||(ym[x%55]^gm[x/55])!=masks[330+x])atomicAdd(&r->bad,1u);
}
__global__ void omega_four(const Step* y,const Step* cg2,const int* quads,const int* buckets,const int* masks,int* w){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025*CAP)return;
    int row=x/CAP,slot=x%CAP,input=buckets[masks[row+330]*CAP+slot];if(input>=QUADS)return;const int* v=quads+input*4;
    int a,b,c,d;theta29::pair11(row/55,a,b);theta29::pair11(row%55,c,d);int z=0;
    for(int omit=0;omit<4;++omit){int rest[3],n=0;for(int j=0;j<4;++j)if(j!=omit)rest[n++]=v[j];int sign;int t=theta29::index3(rest[0],rest[1],rest[2],sign);
        int term=2*sym_t(y,cg2,a,b,c,d,v[omit],t)+sym_t(y,cg2,a,c,b,d,v[omit],t)-sym_t(y,cg2,a,d,b,c,v[omit],t);z+=(omit%2?-1:1)*term;}
    w[x]=z;
}
__device__ int wget(const int* w,int a,int b,int c,int d,int slot,int mask,const int* masks,Result* r){if(a==b||c==d)return 0;
    int sign=1;if(a>b){int t=a;a=b;b=t;sign=-sign;}if(c>d){int t=c;c=d;d=t;sign=-sign;}int row=pair(a,b)*55+pair(c,d);
    if(masks[row+330]!=mask){atomicAdd(&r->bad,1u);return 0;}return sign*w[row*CAP+slot];
}
__device__ int contracted(const int* w,int b,int d,int slot,int mask,const int* masks,Result* r){int z=0;
    for(int e=0;e<2;++e)for(int f=0;f<2;++f)z+=(e==f?1:-1)*wget(w,e,b,f,d,slot,mask,masks,r);return z;
}
__device__ int cb(const int8_t* c,int a,int b){return c[a*32+b];}
__device__ int hb(const Step* h,int form,int a,int b){auto v=h[form*32+b];return v.to==a?v.sign:0;}
__device__ int potential(const int8_t* c,const Step* h,int form,const int* v){return
    cb(c,v[0],v[1])*hb(h,form,v[2],v[3])-cb(c,v[0],v[2])*hb(h,form,v[1],v[3])+cb(c,v[0],v[3])*hb(h,form,v[1],v[2])
   +cb(c,v[1],v[2])*hb(h,form,v[0],v[3])-cb(c,v[1],v[3])*hb(h,form,v[0],v[2])+cb(c,v[2],v[3])*hb(h,form,v[0],v[1]);}
__global__ void new_channels(const int8_t* c,const Step* cg3,const int* w,const int* quads,const int* buckets,const int* masks,int* out,Result* r){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;int row=x/CAP,slot=x%CAP,mask=masks[row];int input=buckets[mask*CAP+slot];if(input>=QUADS)return;
    int value=0;if(row<330){int axes[4];theta29::tuple(row,11,4,axes);for(int omit=0;omit<4;++omit)if(axes[omit]<2){int rest[3],n=0,sign;for(int j=0;j<4;++j)if(j!=omit)rest[n++]=axes[j];int form=theta29::index_triple11(rest[0],rest[1],rest[2],sign);value+=(omit%2?-1:1)*potential(c,cg3,form,quads+input*4);}}
    else{int a,b,c,d;theta29::pair11((row-330)/55,a,b);theta29::pair11((row-330)%55,c,d);int z=0;
        for(int e=0;e<2;++e){int sign=e==0?-1:1;
            if(a<2)z+=sign*wget(w,e,b,c,d,slot,mask,masks,r);if(b<2)z-=sign*wget(w,e,a,c,d,slot,mask,masks,r);
            if(c<2)z+=sign*wget(w,a,b,e,d,slot,mask,masks,r);if(d<2)z-=sign*wget(w,a,b,e,c,slot,mask,masks,r);}
        value=9*z;
        if(a==c)value-=2*(a==0?-1:1)*contracted(w,b,d,slot,mask,masks,r);
        if(a==d)value+=2*(a==0?-1:1)*contracted(w,b,c,slot,mask,masks,r);
        if(b==c)value+=2*(b==0?-1:1)*contracted(w,a,d,slot,mask,masks,r);
        if(b==d)value-=2*(b==0?-1:1)*contracted(w,a,c,slot,mask,masks,r);}
    out[x]=value;
}
__global__ void cg3_build(const Step* g,const int8_t* c,Step* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=165*32)return;
    int axes[3];theta29::tuple(x/32,11,3,axes);auto v=full_susy::word(g,axes,3,x%32);if(axes[0]==0)v.sign=-v.sign;
    for(int row=0;row<32;++row)if(c[row*32+v.to]){out[x]={row,v.sign*c[row*32+v.to]};return;}
}
__global__ void second_pivot(const int* a,const int* b,const Domain* domain,const int* buckets,const int* masks,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;
    int row=x/CAP,mask=masks[row],input=buckets[mask*CAP+x%CAP];if(input>=QUADS||!domain[input].sign)return;int sector=row<330?0:1,i=r->pivot[sector];if(i>=COUNT)return;
    if(int64_t(a[i])*b[x]-int64_t(b[i])*a[x])atomicMin(r->second_pivot+sector,unsigned(x));
}
__global__ void solve_two(const int* a,const int* b,const int* t,Result* r){int sector=threadIdx.x;if(sector>=2)return;int i=r->pivot[sector],j=r->second_pivot[sector];if(i>=COUNT||j>=COUNT){atomicAdd(&r->bad,1u);return;}
    r->denominator[sector]=int64_t(a[i])*b[j]-int64_t(b[i])*a[j];r->numerator1[sector]=int64_t(t[i])*b[j]-int64_t(t[j])*b[i];r->numerator2[sector]=int64_t(a[i])*t[j]-int64_t(a[j])*t[i];
}
__global__ void verify_two(const int* a,const int* b,const int* t,const Domain* domain,const int* buckets,const int* masks,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;
    int row=x/CAP,input=buckets[masks[row]*CAP+x%CAP];if(input>=QUADS||!domain[input].sign)return;int sector=row<330?0:1;
    if(r->numerator1[sector]*a[x]+r->numerator2[sector]*b[x]-r->denominator[sector]*t[x])atomicAdd(r->combined+sector,1u);
}
__global__ void scale(const int* candidates,const int* targets,Result* r){int sector=threadIdx.x;if(sector>=2)return;
    if(r->pivot[sector]>=COUNT){atomicAdd(&r->bad,1u);return;}r->cref[sector]=candidates[r->pivot[sector]];r->tref[sector]=targets[r->pivot[sector]];
}
__global__ void verify(const int* candidates,const int* targets,const int* mutations,const Domain* domain,const int* buckets,const int* masks,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;
    int row=x/CAP,mask=masks[row];if(mask<0)return;int input=buckets[mask*CAP+x%CAP];if(input>=QUADS||!domain[input].sign)return;int sector=row<330?0:1;
    if(int64_t(r->tref[sector])*candidates[x]!=int64_t(r->cref[sector])*targets[x])atomicAdd(r->cross+sector,1u);
    if(int64_t(r->tref[sector])*mutations[x]!=int64_t(r->cref[sector])*targets[x])atomicAdd(r->mutation+sector,1u);
}
}

namespace weyl28 {
constexpr int MAXROW=256;
struct Result {unsigned bad,target_bad,max_row,max_abs,fixed_residuals,wrong_first,wrong_second;int pivot_values[6];int64_t raw_determinant;};

__global__ void ipthree(const theta29::Step* h,theta29::Step* out,theta29::Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*32)return;int a,b;theta29::pair11(x/32,a,b);theta29::Step z{};
 for(int q=0;q<2;++q){int sign,index=theta29::index_triple11(q,a,b,sign);auto v=h[index*32+x%32];theta29::add(z,v,sign*(q?1:-1),r);}out[x]=z;}
__device__ int bil(const theta29::Step* h,int a,int b){auto v=h[b];return v.to==a?v.sign:0;}
__device__ int wedge(const theta29::Step* a,const theta29::Step* b,const int* v){return
 bil(a,v[0],v[1])*bil(b,v[2],v[3])-bil(a,v[0],v[2])*bil(b,v[1],v[3])+bil(a,v[0],v[3])*bil(b,v[1],v[2])
 +bil(a,v[1],v[2])*bil(b,v[0],v[3])-bil(a,v[1],v[3])*bil(b,v[0],v[2])+bil(a,v[2],v[3])*bil(b,v[0],v[1]);}
__global__ void third(const theta29::Step* h,const int* masks,const int* buckets,const int* quads,int* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025*theta28::CAP)return;int row=x/theta28::CAP,slot=x%theta28::CAP,input=buckets[masks[row+330]*theta28::CAP+slot];if(input>=theta28::QUADS)return;
 out[x+330*theta28::CAP]=wedge(h+(row/55)*32,h+(row%55)*32,quads+input*4);}
__global__ void csr(const int16_t* p,const int* masks,int* counts,int* columns,int16_t* values,Result* r){int row=blockIdx.x*blockDim.x+threadIdx.x;if(row>=3025)return;int n=0;
 for(int col=0;col<3025;++col)if(p[row*3025+col]){if(masks[row+330]!=masks[col+330])atomicAdd(&r->bad,1u);if(n>=MAXROW){atomicAdd(&r->bad,1u);return;}columns[row*MAXROW+n]=col;values[row*MAXROW+n]=p[row*3025+col];++n;}counts[row]=n;atomicMax(&r->max_row,unsigned(n));}
__global__ void project(const int* counts,const int* columns,const int16_t* values,const int* a,const int* b,const int* t,const int* masks,const int* buckets,int* pa,int* pb,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025*theta28::CAP)return;int row=x/theta28::CAP,slot=x%theta28::CAP,output=(row+330)*theta28::CAP+slot;
 if(buckets[masks[row+330]*theta28::CAP+slot]>=theta28::QUADS)return;int64_t av=0,bv=0,tv=0;for(int i=0;i<counts[row];++i){int col=columns[row*MAXROW+i],k=(col+330)*theta28::CAP+slot,coef=values[row*MAXROW+i];av+=int64_t(coef)*a[k];bv+=int64_t(coef)*b[k];tv+=int64_t(coef)*t[k];}
 if(av>INT32_MAX||av<INT32_MIN||bv>INT32_MAX||bv<INT32_MIN){atomicAdd(&r->bad,1u);return;}pa[output]=av;pb[output]=bv;atomicMax(&r->max_abs,unsigned(av<0?-av:av));atomicMax(&r->max_abs,unsigned(bv<0?-bv:bv));if(tv!=540LL*t[output])atomicAdd(&r->target_bad,1u);}
__global__ void pivot(const int* a,const theta28::Domain* domain,const int* masks,const int* buckets,theta28::Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025*theta28::CAP)return;x+=330*theta28::CAP;int row=x/theta28::CAP,input=buckets[masks[row]*theta28::CAP+x%theta28::CAP];if(input>=theta28::QUADS||!domain[input].sign)return;if(a[x])atomicMin(r->pivot+1,unsigned(x));}
__device__ int64_t gcd(int64_t a,int64_t b){if(a<0)a=-a;if(b<0)b=-b;while(b){int64_t t=a%b;a=b;b=t;}return a;}
__global__ void solve(const int* a,const int* b,const int* t,theta28::Result* r,Result* wr){int i=r->pivot[1],j=r->second_pivot[1];if(i>=theta28::COUNT||j>=theta28::COUNT){++r->bad;return;}
 int64_t d=int64_t(a[i])*b[j]-int64_t(b[i])*a[j],n1=int64_t(t[i])*b[j]-int64_t(t[j])*b[i],n2=int64_t(a[i])*t[j]-int64_t(a[j])*t[i];wr->raw_determinant=d;wr->pivot_values[0]=a[i];wr->pivot_values[1]=b[i];wr->pivot_values[2]=t[i];wr->pivot_values[3]=a[j];wr->pivot_values[4]=b[j];wr->pivot_values[5]=t[j];int64_t g=gcd(gcd(d,n1),n2);if(d<0)g=-g;r->denominator[1]=d/g;r->numerator1[1]=n1/g;r->numerator2[1]=n2/g;}
__global__ void fixed(const int* a,const int* b,const int* t,const theta28::Domain* domain,const int* masks,const int* buckets,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025*theta28::CAP)return;x+=330*theta28::CAP;
 int row=x/theta28::CAP,input=buckets[masks[row]*theta28::CAP+x%theta28::CAP];if(input>=theta28::QUADS||!domain[input].sign)return;
 int64_t residual=-int64_t(a[x])+8400LL*b[x]-75600LL*t[x];if(residual)atomicAdd(&r->fixed_residuals,1u);if(residual-a[x])atomicAdd(&r->wrong_first,1u);if(residual-b[x])atomicAdd(&r->wrong_second,1u);}

}
int main(int argc,char** argv){using namespace theta28;try{
    if(argc!=7)throw std::runtime_error("usage: theta28 BASIS.bin THETA29.bin NULL_BASIS.bin WEYL.bin OUTPUT.json EXPORT.bin");
    auto read=[&](const char* path,const char* header,size_t offset,size_t bytes){std::ifstream in(path,std::ios::binary);char magic[8];in.read(magic,8);if(!in||std::string(magic,8)!=header)throw std::runtime_error("input header");std::vector<char> data(bytes);in.seekg(offset);in.read(data.data(),bytes);if(!in)throw std::runtime_error("input read");return data;};
    auto hg=read(argv[1],"H1760MJ1",16392,12288),hy=read(argv[2],"TH29EXT1",8,theta29::CELLS*8),
         hz=read(argv[2],"TH29EXT1",8+theta29::CELLS*8,165*theta29::TRIPLES*8),
         ht=read(argv[2],"TH29EXT1",8+(theta29::CELLS+165*theta29::TRIPLES+2*theta29::JOINS)*8,theta29::JOINS*8),
         hn=read(argv[3],"NULLQH01",8,512*4),hp=read(argv[4],"GRAVW114",8,3025*3025*2);
    auto* g=alloc<int8_t>(12288);auto* y=alloc<Step>(theta29::CELLS);auto* z=alloc<Step>(165*theta29::TRIPLES);auto* target=alloc<Step>(theta29::JOINS);auto* n=alloc<int>(512);
    ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(y,hy.data(),hy.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(z,hz.data(),hz.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(target,ht.data(),ht.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(n,hn.data(),hn.size(),cudaMemcpyHostToDevice));
    auto* steps=alloc<Step>(352);auto* stats=alloc<full_susy::Stats>(1);auto* tr=alloc<theta29::Result>(1);auto* r=alloc<Result>(1);
    Result initial{};initial.pivot[0]=initial.pivot[1]=COUNT;initial.second_pivot[0]=initial.second_pivot[1]=COUNT;ck(cudaMemcpy(r,&initial,sizeof(initial),cudaMemcpyHostToDevice));
    auto* id=alloc<Step>(64);auto* idcounts=alloc<int>(32);auto* f3=alloc<Step>(theta29::CELLS);auto* cg1=alloc<Step>(352);auto* cg2=alloc<Step>(55*32);
    auto* lookup=alloc<int>(32);ck(cudaMemset(lookup,255,128));auto* radial=alloc<Step>(16);auto* domain=alloc<Domain>(QUADS);auto* quads=alloc<int>(4*QUADS);auto* buckets=alloc<int>(32*CAP);
    auto* f3mask=alloc<int>(55);ck(cudaMemset(f3mask,255,55*4));auto* cg1mask=alloc<int>(11);auto* cg2mask=alloc<int>(55);auto* masks=alloc<int>(ROWS);
    auto* ymask=alloc<int>(55);ck(cudaMemset(ymask,255,55*4));auto* w4=alloc<int>(3025*CAP);auto* cg3=alloc<Step>(165*32);auto* second=alloc<int>(COUNT);
    auto* candidates=alloc<int>(COUNT);auto* targets=alloc<int>(COUNT);auto* mutations=alloc<int>(COUNT);
    full_susy::steps<<<4,256>>>(g,g+11264,steps,stats);identity_basis<<<1,32>>>(id,idcounts);
    build_f3<<<(theta29::CELLS+255)/256,256>>>(y,z,steps,id,idcounts,f3,tr);cg<<<2,256>>>(steps,g+11264,cg1,1);cg<<<7,256>>>(steps,g+11264,cg2,2);
    radical_map<<<1,32>>>(n,lookup,radial,r);domains<<<(QUADS+255)/256,256>>>(lookup,radial,domain,quads,buckets,r);sort_buckets<<<32,1024>>>(buckets,r);
    f3_masks<<<(theta29::CELLS+255)/256,256>>>(f3,f3mask,r);target_masks<<<(theta29::JOINS+255)/256,256>>>(target,radial,f3mask,r);
    cg_masks<<<2,256>>>(cg1,cg1mask,11,r);cg_masks<<<7,256>>>(cg2,cg2mask,55,r);row_masks<<<(ROWS+255)/256,256>>>(f3mask,cg1mask,cg2mask,masks,r);
    f3_masks<<<(theta29::CELLS+255)/256,256>>>(y,ymask,r);omega_masks<<<12,256>>>(ymask,cg2mask,masks,r);
    omega_four<<<(3025*CAP+255)/256,256>>>(y,cg2,quads,buckets,masks,w4);cg3_build<<<21,256>>>(steps,g+11264,cg3);
    new_channels<<<(COUNT+255)/256,256>>>(g+11264,cg3,w4,quads,buckets,masks,second,r);
    compare<<<(COUNT+255)/256,256>>>(f3,target,cg1,cg2,domain,quads,buckets,masks,candidates,targets,mutations,r);scale<<<1,2>>>(candidates,targets,r);
    verify<<<(COUNT+255)/256,256>>>(candidates,targets,mutations,domain,buckets,masks,r);

    auto* p=alloc<int16_t>(3025*3025);ck(cudaMemcpy(p,hp.data(),hp.size(),cudaMemcpyHostToDevice));auto* counts=alloc<int>(3025);auto* columns=alloc<int>(3025*weyl28::MAXROW);auto* weights=alloc<int16_t>(3025*weyl28::MAXROW);auto* wr=alloc<weyl28::Result>(1);auto* pa=alloc<int>(COUNT);auto* pb=alloc<int>(COUNT);auto* fit=alloc<Result>(1);ck(cudaMemcpy(fit,&initial,sizeof(initial),cudaMemcpyHostToDevice));
    auto* ip3=alloc<Step>(55*32);auto* third=alloc<int>(COUNT);weyl28::ipthree<<<7,256>>>(cg3,ip3,tr);weyl28::third<<<(3025*CAP+255)/256,256>>>(ip3,masks,buckets,quads,third);
    weyl28::csr<<<12,256>>>(p,masks,counts,columns,weights,wr);weyl28::project<<<(3025*CAP+255)/256,256>>>(counts,columns,weights,candidates,third,targets,masks,buckets,pa,pb,wr);
    weyl28::pivot<<<(3025*CAP+255)/256,256>>>(pa,domain,masks,buckets,fit);second_pivot<<<(COUNT+255)/256,256>>>(pa,pb,domain,buckets,masks,fit);weyl28::solve<<<1,1>>>(pa,pb,targets,fit,wr);weyl28::fixed<<<(3025*CAP+255)/256,256>>>(pa,pb,targets,domain,masks,buckets,wr);verify_two<<<(COUNT+255)/256,256>>>(pa,pb,targets,domain,buckets,masks,fit);

    ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};theta29::Result htr{};full_susy::Stats hs{};
    ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&htr,tr,sizeof(htr),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&hs,stats,sizeof(hs),cudaMemcpyDeviceToHost));
    printf("basis=%u cubic_support=%u support=%u eligible=%u bucket0=%u bucket1=%u\n",hs.bad,htr.bad,h.bad,h.eligible,h.counts[0],h.counts[1]);
    for(int i=0;i<2;++i)printf("sector=%d candidate=%d target=%d nonzero=%u cross=%u mutation=%u\n",i,h.cref[i],h.tref[i],h.nonzero[i],h.cross[i],h.mutation[i]);
    for(int i=0;i<2;++i)printf("combined[%d]=%u denominator=%lld numerator1=%lld numerator2=%lld\n",i,h.combined[i],(long long)h.denominator[i],(long long)h.numerator1[i],(long long)h.numerator2[i]);

    weyl28::Result wh{};Result fh{};ck(cudaMemcpy(&wh,wr,sizeof(wh),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&fh,fit,sizeof(fh),cudaMemcpyDeviceToHost));
    printf("Weyl structural=%u target_projection=%u max_row=%u max_abs=%u fit_bad=%u fit_residual=%u denominator=%lld n1=%lld n2=%lld\n",wh.bad,wh.target_bad,wh.max_row,wh.max_abs,fh.bad,fh.combined[1],(long long)fh.denominator[1],(long long)fh.numerator1[1],(long long)fh.numerator2[1]);
    bool pass=!hs.bad&&!htr.bad&&!h.bad&&!wh.bad&&!wh.target_bad&&!fh.bad&&!fh.combined[1]&&!wh.fixed_residuals&&wh.wrong_first&&wh.wrong_second&&wh.raw_determinant&&h.eligible==25180&&fh.denominator[1]==75600&&fh.numerator1[1]==-1&&fh.numerator2[1]==8400;
    std::ofstream report(argv[5]);report<<"{\"schema\":\"theta28-weyl-extension-v1\",\"passed\":"<<(pass?"true":"false")<<",\"fixed_residuals\":"<<wh.fixed_residuals<<",\"mutations\":["<<wh.wrong_first<<","<<wh.wrong_second<<"],\"raw_determinant\":"<<wh.raw_determinant<<",\"bad\":"<<wh.bad<<",\"target_projection_residuals\":"<<wh.target_bad<<",\"fit_bad\":"<<fh.bad<<",\"fit_residuals\":"<<fh.combined[1]<<",\"denominator\":"<<fh.denominator[1]<<",\"numerators\":["<<fh.numerator1[1]<<","<<fh.numerator2[1]<<"]}\n";report.close();
    std::ofstream payload(std::string(argv[5])+".bin",std::ios::binary);payload.write("TH28WEY1",8);payload.write((char*)&wh,sizeof(wh));payload.write((char*)&fh,sizeof(fh));payload.close();if(!report||!payload)throw std::runtime_error("output write");
 if(!pass)throw std::runtime_error("upstream fixed formula failed");std::ofstream next(argv[6],std::ios::binary);next.write("RDATA001",8);auto dump=[&](const void* ptr,size_t bytes){std::vector<char> data(bytes);ck(cudaMemcpy(data.data(),ptr,bytes,cudaMemcpyDeviceToHost));next.write(data.data(),bytes);};dump(quads,4*QUADS*4);dump(buckets,32*CAP*4);dump(domain,QUADS*sizeof(Domain));dump(masks,ROWS*4);dump(pa+330*CAP,3025*CAP*4);dump(pb+330*CAP,3025*CAP*4);dump(targets,COUNT*4);next.close();if(!next)throw std::runtime_error("export write");ck(cudaDeviceReset());return 0;

}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
