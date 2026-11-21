// Complete-span probe for one derivative of the theta-28 four-form curvature.
#include "scalar_theta28_ambient_operator_library.cuh"
namespace dress28 {
using theta29::Step;
constexpr int QUADS=35960,CAP=2048,ROWS=3630,COUNT=ROWS*CAP;
struct Domain {int alpha,beta,pair,sign;};
struct Result {unsigned bad,eligible,counts[32],max_coeff,rank[3][3],exact_residuals,target_support_bad,fixed_residuals,mutations[3],form_support_bad;int64_t coefficients[6],denominator;};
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

__device__ int pair(int a,int b){return a*(21-a)/2+b-a-1;}
__device__ int h3index(int a,int b,int c){return (a*11+b)*11+c;}
__device__ int h4index(int a,int b,int c,int d){return ((a*11+b)*11+c)*11+d;}
__device__ int bil(const Step* h,int a,int b){auto v=h[b];return v.to==a?v.sign:0;}
__device__ int wedge(const Step* a,const Step* b,const int* v){return
 bil(a,v[0],v[1])*bil(b,v[2],v[3])-bil(a,v[0],v[2])*bil(b,v[1],v[3])+bil(a,v[0],v[3])*bil(b,v[1],v[2])
 +bil(a,v[1],v[2])*bil(b,v[0],v[3])-bil(a,v[1],v[3])*bil(b,v[0],v[2])+bil(a,v[2],v[3])*bil(b,v[0],v[1]);}
__device__ void add(Step& a,Step b,int coeff,Result* r){if(!b.sign)return;if(!a.sign)a={b.to,b.sign*coeff};else if(a.to==b.to)a.sign+=b.sign*coeff;else atomicAdd(&r->bad,1u);}
__global__ void forms(const Step* g,const int8_t* c,Step* out,int degree){int x=blockIdx.x*blockDim.x+threadIdx.x,total=(degree==3?1331:14641)*32;if(x>=total)return;
 int axes[4],f=x/32;for(int i=degree-1;i>=0;--i){axes[i]=f%11;f/=11;}
 for(int i=0;i<degree;++i)for(int j=i+1;j<degree;++j)if(axes[i]==axes[j])return;
 auto w=full_susy::word(g,axes,degree,x%32);for(int i=0;i<degree;++i)if(axes[i]==0)w.sign=-w.sign;
 for(int row=0;row<32;++row)if(c[row*32+w.to]){out[x]={row,c[row*32+w.to]*w.sign};return;}
}
__global__ void contracted_forms(const Step* h3,const Step* h4,Step* ip2,Step* ip3,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=1331*32)return;int f=x/32,c=f%11,b=(f/11)%11,a=f/121,col=x%32;Step z{};
 for(int q=0;q<2;++q)add(z,h4[h4index(q,a,b,c)*32+col],q?1:-1,r);ip3[x]=z;
 if(x<121*32){a=f/11;b=f%11;z={};for(int q=0;q<2;++q)add(z,h3[h3index(q,a,b)*32+col],q?1:-1,r);ip2[x]=z;}
}
__global__ void gamma_masks(const Step* g,int* masks,Result* r){int a=threadIdx.x;if(a>=11)return;int mask=g[a*32].to;masks[a]=mask;
 for(int j=0;j<32;++j)if((g[a*32+j].to^j)!=mask)atomicAdd(&r->bad,1u);if(a==0&&g[0].to!=g[32].to)atomicAdd(&r->bad,1u);
}
__device__ int mask4(const int* gm,const int* a){return gm[a[0]]^gm[a[1]]^gm[a[2]]^gm[a[3]];}
__global__ void contracted_wedges(const Step* h3,const Step* h4,const int* gm,const int* buckets,const int* quads,int16_t* r1,int16_t* r2,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=3025*CAP)return;int row=x/CAP,slot=x%CAP;
 int a,b,c,d;theta29::pair11(row/55,a,b);theta29::pair11(row%55,c,d);int mask=gm[a]^gm[b]^gm[c]^gm[d]^gm[0],input=buckets[mask*CAP+slot];
 if(input<QUADS){int sum=0;const int* v=quads+4*input;for(int t=0;t<11;++t)for(int q=0;q<2;++q)sum+=(t==0?-1:1)*(q==0?-1:1)*wedge(h3+h3index(t,a,b)*32,h4+h4index(t,q,c,d)*32,v);
 if(abs(sum)>32767)atomicAdd(&r->bad,1u);r2[x]=sum;}
 if(row>=1815)return;a=row/165;int axes[3];theta29::tuple(row%165,11,3,axes);b=axes[0];c=axes[1];d=axes[2];mask=gm[a]^gm[b]^gm[c]^gm[d]^gm[0];input=buckets[mask*CAP+slot];
 if(input<QUADS){int sum=0;const int* v=quads+4*input;for(int t=0;t<11;++t)for(int q=0;q<2;++q)sum+=(t==0?-1:1)*(q==0?-1:1)*wedge(h3+h3index(t,q,a)*32,h4+h4index(t,b,c,d)*32,v);
 if(abs(sum)>32767)atomicAdd(&r->bad,1u);r1[x]=sum;}
}
__device__ int get_r1(const int16_t* r,int a,int b,int c,int d,int slot){int sign,index=theta29::index_triple11(b,c,d,sign);return sign*r[(a*165+index)*CAP+slot];}
__device__ int get_r2(const int16_t* r,int a,int b,int c,int d,int slot){if(a==b||c==d)return 0;int sign=1;if(a>b){int t=a;a=b;b=t;sign=-sign;}if(c>d){int t=c;c=d;d=t;sign=-sign;}return sign*r[(pair(a,b)*55+pair(c,d))*CAP+slot];}
__device__ int potential(const Step* cs,const Step* h3,int a,int b,int c,const int* v){return wedge(cs,h3+h3index(a,b,c)*32,v);}
__global__ void charge_steps(const int8_t* c,Step* out){int col=threadIdx.x;for(int row=0;row<32;++row)if(c[row*32+col]){out[col]={row,c[row*32+col]};return;}}
__device__ void candidates(int e,const int* axes,const int* v,int slot,const Step* cs,const Step* h3,const Step* ip2,const Step* ip3,const int16_t* r1,const int16_t* r2,int* values){
 for(int omit=0;omit<4;++omit){int rest[3],n=0;for(int j=0;j<4;++j)if(j!=omit)rest[n++]=axes[j];int s=omit%2?-1:1,a=axes[omit],b=rest[0],c=rest[1],d=rest[2];
 if(e<2&&a<2)values[0]+=s*potential(cs,h3,b,c,d,v);
 if(e==a){int sg=s*(e==0?-1:1);int tri[3]={b,c,d};for(int j=0;j<3;++j)if(tri[j]<2){int rem[2],z=0;for(int k=0;k<3;++k)if(k!=j)rem[z++]=tri[k];for(int q=0;q<2;++q)values[1]+=sg*(j%2?-1:1)*(q?1:-1)*potential(cs,h3,q,rem[0],rem[1],v);}}
 values[2]+=s*wedge(ip2+(e*11+a)*32,ip3+h3index(b,c,d)*32,v);
 if(a<2){int tri[3]={b,c,d};for(int j=0;j<3;++j){int rem[2],z=0;for(int k=0;k<3;++k)if(k!=j)rem[z++]=tri[k];int sg=s*(j%2?-1:1);
 values[4]+=sg*get_r2(r2,e,tri[j],rem[0],rem[1],slot);
 values[5]+=sg*get_r1(r1,tri[j],e,rem[0],rem[1],slot);}}
 }
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){int rem[2],n=0;for(int k=0;k<4;++k)if(k!=i&&k!=j)rem[n++]=k;int order[4]={i,j,rem[0],rem[1]},sign=1;
 for(int a=0;a<4;++a)for(int b=a+1;b<4;++b)if(order[a]>order[b])sign=-sign;
 values[3]+=sign*wedge(ip2+(axes[i]*11+axes[j])*32,ip3+h3index(e,axes[rem[0]],axes[rem[1]])*32,v);}
}
__global__ void gram(const Step* cs,const Step* h3,const Step* ip2,const Step* ip3,const int16_t* r1,const int16_t* r2,const int* gm,const int* buckets,const int* quads,const Domain* domain,const Step* target,const Step* cg2,int64_t* full,int64_t* restricted,Result* r){
 int x=blockIdx.x*blockDim.x+threadIdx.x;int value[7]={},valid=0;if(x<COUNT){int row=x/CAP,slot=x%CAP,e=row/330,form=row%330,axes[4];theta29::tuple(form,11,4,axes);int mask=gm[e]^mask4(gm,axes),input=buckets[mask*CAP+slot];
 if(input<QUADS){candidates(e,axes,quads+4*input,slot,cs,h3,ip2,ip3,r1,r2,value);auto d=domain[input];valid=d.sign!=0;
 if(valid&&e<2)value[6]=d.sign*(th28cert::action(form,d.alpha,target,32*120,d.beta*120+d.pair,nullptr,cg2)-th28cert::action(form,d.beta,target,32*120,d.alpha*120+d.pair,nullptr,cg2));
 for(int j=0;j<7;++j)atomicMax(&r->max_coeff,unsigned(abs(value[j])));}}
 for(int i=0;i<7;++i)for(int j=0;j<=i;++j){int64_t a=i<6?int64_t(value[i])*value[j]:0,b=valid?int64_t(value[i])*value[j]:0;
 for(int width=16;width;width/=2){a+=__shfl_down_sync(0xffffffffu,a,width);b+=__shfl_down_sync(0xffffffffu,b,width);}if(!(threadIdx.x%32)){if(i<6)atomicAdd(reinterpret_cast<unsigned long long*>(full+i*6+j),(unsigned long long)a);atomicAdd(reinterpret_cast<unsigned long long*>(restricted+i*7+j),(unsigned long long)b);}}
}
__device__ int64_t mod(int64_t x,int64_t p){x%=p;return x<0?x+p:x;}
__device__ int64_t power(int64_t x,int64_t n,int64_t p){int64_t z=1;while(n){if(n&1)z=z*x%p;x=x*x%p;n>>=1;}return z;}
__global__ void ranks(const int64_t* full,const int64_t* restricted,Result* r){int prime=blockIdx.x,item=threadIdx.x;if(item>=3)return;int p=prime==0?1000003:prime==1?1000033:1000037,n=item==2?7:6;int64_t a[49]={};
 const int64_t* data=item?restricted:full;int stride=item?7:6;for(int i=0;i<n;++i)for(int j=0;j<n;++j)a[i*n+j]=mod(data[(i>j?i:j)*stride+(i>j?j:i)],p);
 int rank=0;for(int col=0;col<n;++col){int pivot=rank;while(pivot<n&&!a[pivot*n+col])++pivot;if(pivot==n)continue;
 for(int j=0;j<n;++j){auto t=a[rank*n+j];a[rank*n+j]=a[pivot*n+j];a[pivot*n+j]=t;}auto inverse=power(a[rank*n+col],p-2,p);
 for(int j=col;j<n;++j)a[rank*n+j]=a[rank*n+j]*inverse%p;
 for(int i=rank+1;i<n;++i){auto c=a[i*n+col];for(int j=col;j<n;++j)a[i*n+j]=mod(a[i*n+j]-c*a[rank*n+j],p);}++rank;}
 r->rank[prime][item]=rank;
}
__device__ int64_t gcd(int64_t a,int64_t b){while(b){int64_t t=a%b;a=b;b=t;}return a;}
__global__ void solve(const int64_t* gram,Result* result){if(blockIdx.x||threadIdx.x)return;constexpr int p=1000003;int64_t a[6][7]={};int pivots[6],rank=0;
 for(int i=0;i<6;++i){for(int j=0;j<6;++j)a[i][j]=mod(gram[(i>j?i:j)*7+(i>j?j:i)],p);a[i][6]=mod(gram[6*7+i],p);}
 for(int col=0;col<6;++col){int row=rank;while(row<6&&!a[row][col])++row;if(row==6)continue;
 for(int j=0;j<7;++j){auto t=a[row][j];a[row][j]=a[rank][j];a[rank][j]=t;}auto inverse=power(a[rank][col],p-2,p);for(int j=0;j<7;++j)a[rank][j]=a[rank][j]*inverse%p;
 for(int i=0;i<6;++i)if(i!=rank){auto factor=a[i][col];for(int j=0;j<7;++j)a[i][j]=mod(a[i][j]-factor*a[rank][j],p);}pivots[rank++]=col;}
 int64_t nums[6]={},dens[6]={1,1,1,1,1,1};
 for(int i=0;i<rank;++i){int64_t r0=p,r1=a[i][6],t0=0,t1=1;while(r1>707||r1< -707){int64_t q=r0/r1,tmp=r0-q*r1;r0=r1;r1=tmp;tmp=t0-q*t1;t0=t1;t1=tmp;}
 if(t1<0){t1=-t1;r1=-r1;}if(!t1||t1>707){++result->bad;return;}nums[pivots[i]]=r1;dens[pivots[i]]=t1;}
 int64_t denominator=1;for(int j=0;j<6;++j){int64_t factor=dens[j]/gcd(denominator,dens[j]);if(denominator>INT64_MAX/factor){++result->bad;return;}denominator*=factor;}
 result->denominator=denominator;for(int j=0;j<6;++j)result->coefficients[j]=nums[j]*(denominator/dens[j]);
}
__global__ void verify(const Step* cs,const Step* h3,const Step* ip2,const Step* ip3,const int16_t* r1,const int16_t* r2,const int* gm,const int* buckets,const int* quads,const Domain* domain,const Step* target,const Step* cg2,Result* r){
 int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;int row=x/CAP,slot=x%CAP,e=row/330,form=row%330,axes[4];theta29::tuple(form,11,4,axes);int mask=gm[e]^mask4(gm,axes),input=buckets[mask*CAP+slot];if(input>=QUADS)return;auto d=domain[input];if(!d.sign)return;
 int value[7]={};candidates(e,axes,quads+4*input,slot,cs,h3,ip2,ip3,r1,r2,value);int actual=e<2?d.sign*(th28cert::action(form,d.alpha,target,32*120,d.beta*120+d.pair,nullptr,cg2)-th28cert::action(form,d.beta,target,32*120,d.alpha*120+d.pair,nullptr,cg2)):0;
 int64_t residual=-r->denominator*actual;for(int j=0;j<6;++j)residual+=r->coefficients[j]*value[j];if(residual)atomicAdd(&r->exact_residuals,1u);
 int64_t fixed=-24LL*value[0]+18LL*value[2]+6LL*value[4]-actual;if(fixed)atomicAdd(&r->fixed_residuals,1u);
 if(fixed+value[0])atomicAdd(r->mutations,1u);if(fixed-value[2])atomicAdd(r->mutations+1,1u);if(fixed+value[4])atomicAdd(r->mutations+2,1u);
}
__global__ void target_support(const Step* target,const Step* cg2,const Domain* domain,const int* quads,const int* gm,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=330*QUADS)return;
 int form=x/QUADS,input=x%QUADS;auto d=domain[input];if(!d.sign)return;int actual=d.sign*(th28cert::action(form,d.alpha,target,32*120,d.beta*120+d.pair,nullptr,cg2)-th28cert::action(form,d.beta,target,32*120,d.alpha*120+d.pair,nullptr,cg2));if(!actual)return;
 int axes[4];theta29::tuple(form,11,4,axes);const int* v=quads+4*input;if((v[0]^v[1]^v[2]^v[3])!=(gm[0]^mask4(gm,axes)))atomicAdd(&r->target_support_bad,1u);
}

__global__ void form_support(const Step* h3,const Step* h4,const Step* cs,const int* gm,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=14641*32)return;int col=x%32;
 if(x<32&&(cs[x].to^x)!=cs[0].to)atomicAdd(&r->form_support_bad,1u);
 if(h4[x].sign){int f=x/32,mask=cs[0].to;for(int j=0;j<4;++j){mask^=gm[f%11];f/=11;}if((h4[x].to^col)!=mask)atomicAdd(&r->form_support_bad,1u);}
 if(x<1331*32&&h3[x].sign){int f=x/32,mask=cs[0].to;for(int j=0;j<3;++j){mask^=gm[f%11];f/=11;}if((h3[x].to^col)!=mask)atomicAdd(&r->form_support_bad,1u);}
}

__global__ void export_candidates(const Step* cs,const Step* h3,const Step* ip2,const Step* ip3,const int16_t* r1,const int16_t* r2,const int* gm,const int* buckets,const int* quads,int16_t* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;int row=x/CAP,slot=x%CAP,e=row/330,axes[4];theta29::tuple(row%330,11,4,axes);int input=buckets[(gm[e]^mask4(gm,axes))*CAP+slot];if(input>=QUADS)return;int values[7]={};candidates(e,axes,quads+4*input,slot,cs,h3,ip2,ip3,r1,r2,values);out[x]=values[0];out[COUNT+x]=values[2];out[2*COUNT+x]=values[4];}

}
int main(int argc,char** argv){using namespace dress28;try{
 if(argc!=6)throw std::runtime_error("usage: dressed_probe BASIS.bin THETA29.bin NULL.bin OUTPUT.json");
 auto read=[&](const char* path,const char* header,size_t offset,size_t bytes){std::ifstream in(path,std::ios::binary);char magic[8];in.read(magic,8);if(!in||std::string(magic,8)!=header)throw std::runtime_error("input header");std::vector<char> data(bytes);in.seekg(offset);in.read(data.data(),bytes);if(!in)throw std::runtime_error("input read");return data;};
 auto hg=read(argv[1],"H1760MJ1",16392,12288),ht=read(argv[2],"TH29EXT1",8+(theta29::CELLS+165*theta29::TRIPLES+2*theta29::JOINS)*8,theta29::JOINS*8),hn=read(argv[3],"NULLQH01",8,512*4);
 auto* g=alloc<int8_t>(12288);auto* target=alloc<Step>(theta29::JOINS);auto* n=alloc<int>(512);ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(target,ht.data(),ht.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(n,hn.data(),hn.size(),cudaMemcpyHostToDevice));
 auto* steps=alloc<Step>(352);auto* stats=alloc<full_susy::Stats>(1);auto* r=alloc<Result>(1);auto* lookup=alloc<int>(32);ck(cudaMemset(lookup,255,128));auto* radial=alloc<Step>(16);auto* domain=alloc<Domain>(QUADS);auto* quads=alloc<int>(4*QUADS);auto* buckets=alloc<int>(32*CAP);
 auto* gm=alloc<int>(11);auto* cs=alloc<Step>(32);auto* cg2=alloc<Step>(55*32);auto* h3=alloc<Step>(1331*32);auto* h4=alloc<Step>(14641*32);auto* ip2=alloc<Step>(121*32);auto* ip3=alloc<Step>(1331*32);auto* r1=alloc<int16_t>(1815*CAP);auto* r2=alloc<int16_t>(3025*CAP);auto* full=alloc<int64_t>(36);auto* restricted=alloc<int64_t>(49);
 full_susy::steps<<<4,256>>>(g,g+11264,steps,stats);gamma_masks<<<1,32>>>(steps,gm,r);charge_steps<<<1,32>>>(g+11264,cs);th28cert::cg<<<7,256>>>(steps,g+11264,cg2,2);
 radical_map<<<1,32>>>(n,lookup,radial,r);domains<<<(QUADS+255)/256,256>>>(lookup,radial,domain,quads,buckets,r);sort_buckets<<<32,1024>>>(buckets,r);
 forms<<<(1331*32+255)/256,256>>>(steps,g+11264,h3,3);forms<<<(14641*32+255)/256,256>>>(steps,g+11264,h4,4);form_support<<<(14641*32+255)/256,256>>>(h3,h4,cs,gm,r);contracted_forms<<<(1331*32+255)/256,256>>>(h3,h4,ip2,ip3,r);
 contracted_wedges<<<(3025*CAP+255)/256,256>>>(h3,h4,gm,buckets,quads,r1,r2,r);
 gram<<<(COUNT+255)/256,256>>>(cs,h3,ip2,ip3,r1,r2,gm,buckets,quads,domain,target,cg2,full,restricted,r);ranks<<<3,3>>>(full,restricted,r);solve<<<1,1>>>(restricted,r);verify<<<(COUNT+255)/256,256>>>(cs,h3,ip2,ip3,r1,r2,gm,buckets,quads,domain,target,cg2,r);target_support<<<(330*QUADS+255)/256,256>>>(target,cg2,domain,quads,gm,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};full_susy::Stats hs{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&hs,stats,sizeof(hs),cudaMemcpyDeviceToHost));
 printf("bad=%u gamma=%u eligible=%u max=%u\n",h.bad,hs.bad,h.eligible,h.max_coeff);for(int p=0;p<3;++p)printf("ranks[%d] ambient=%u restricted=%u augmented=%u\n",p,h.rank[p][0],h.rank[p][1],h.rank[p][2]);
 printf("exact_residuals=%u target_support_bad=%u denominator=%lld coefficients=",h.exact_residuals,h.target_support_bad,(long long)h.denominator);for(int j=0;j<6;++j)printf(" %lld",(long long)h.coefficients[j]);printf("\n");bool pass=!h.bad&&!hs.bad&&!h.exact_residuals&&!h.target_support_bad&&!h.fixed_residuals&&!h.form_support_bad&&h.eligible==25180&&h.max_coeff<=48&&h.denominator==1;
 for(int p=0;p<3;++p)pass=pass&&h.rank[p][0]==5&&h.rank[p][1]==3&&h.rank[p][2]==3&&h.mutations[p]>0;
 std::ofstream report(argv[4]);report<<"{\"schema\":\"theta28-dressed-fourform-v1\",\"passed\":"<<(pass?"true":"false")<<",\"fixed_residuals\":"<<h.fixed_residuals<<",\"form_support_bad\":"<<h.form_support_bad<<",\"mutations\":["<<h.mutations[0]<<","<<h.mutations[1]<<","<<h.mutations[2]<<"],\"bad\":"<<h.bad<<",\"gamma_bad\":"<<hs.bad<<",\"eligible\":"<<h.eligible<<",\"max_coefficient\":"<<h.max_coeff<<",\"ranks\":[";for(int p=0;p<3;++p){if(p)report<<",";report<<"["<<h.rank[p][0]<<","<<h.rank[p][1]<<","<<h.rank[p][2]<<"]";}report<<"],\"exact_residuals\":"<<h.exact_residuals<<",\"target_support_bad\":"<<h.target_support_bad<<",\"denominator\":"<<h.denominator<<",\"coefficients\":[";for(int j=0;j<6;++j){if(j)report<<",";report<<h.coefficients[j];}report<<"]}\n";report.close();int64_t hf[36],hr[49];ck(cudaMemcpy(hf,full,sizeof(hf),cudaMemcpyDeviceToHost));ck(cudaMemcpy(hr,restricted,sizeof(hr),cudaMemcpyDeviceToHost));std::ofstream payload(std::string(argv[4])+".bin",std::ios::binary);payload.write("TH28DRG1",8);payload.write((char*)&h,sizeof(h));payload.write((char*)hf,sizeof(hf));payload.write((char*)hr,sizeof(hr));payload.close();if(!report||!payload)throw std::runtime_error("output write");
 if(!pass)throw std::runtime_error("upstream fixed formula failed");auto* exported=alloc<int16_t>(3*COUNT);export_candidates<<<(COUNT+255)/256,256>>>(cs,h3,ip2,ip3,r1,r2,gm,buckets,quads,exported);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
 std::ofstream next(argv[5],std::ios::binary);next.write("GDATA001",8);auto dump=[&](const void* ptr,size_t bytes){std::vector<char> data(bytes);ck(cudaMemcpy(data.data(),ptr,bytes,cudaMemcpyDeviceToHost));next.write(data.data(),bytes);};dump(quads,4*QUADS*4);dump(buckets,32*CAP*4);dump(exported,3*COUNT*2);next.close();if(!next)throw std::runtime_error("export write");ck(cudaDeviceReset());return 0;

 }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
