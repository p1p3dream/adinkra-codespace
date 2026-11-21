// Matrix-free complete-span probe for the theta-27 fermionic curvature block.
#include "scalar_theta29_operator_library.cuh"
namespace next27 {
using theta29::Step;
constexpr int QUADS=35960,QUINTS=201376,CAP=2048,CELLS=55*QUINTS,GCOUNT=3630*CAP;
struct Result {unsigned bad,eligible,quad_count,projection_target_bad,rank[3][4],residuals;unsigned long long divisors[5],maxima[6];int64_t coefficients[5],denominator,bound;};
__device__ int pair(int a,int b){return a*(21-a)/2+b-a-1;}
__device__ int index4(const int* v){int value=0,start=0;for(int i=0;i<4;++i){for(int j=start;j<v[i];++j)value+=theta29::choose(31-j,3-i);start=v[i]+1;}return value;}
__global__ void radical_lookup(const int* n,int* lookup,Result* r){int col=threadIdx.x;if(col>=16)return;int count=0;for(int row=0;row<32;++row)if(n[row*16+col]){++count;if(abs(n[row*16+col])!=1)atomicAdd(&r->bad,1u);if(atomicCAS(lookup+row,-1,col)!=-1)atomicAdd(&r->bad,1u);}if(count!=1)atomicAdd(&r->bad,1u);}
__global__ void source_catalog(const int* lookup,int* quints,int* omissions,int* keys,int* active,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=QUINTS)return;int v[5];theta29::tuple(x,32,5,v);int mask=31,radical=0,key=0;
 for(int i=0;i<5;++i){quints[x*5+i]=v[i];key^=v[i];if(lookup[v[i]]>=0&&radical<2){mask^=1<<i;++radical;}int q[4],count=0;for(int j=0;j<5;++j)if(j!=i)q[count++]=v[j];omissions[x*5+i]=index4(q);}keys[x]=key;active[x]=radical==2?mask:0;if(radical==2)atomicAdd(&r->eligible,1u);}
__global__ void inverse_catalog(const int* buckets,const int* quads,int* inverse,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*CAP)return;int input=buckets[x];if(input>=QUADS)return;int* slot=inverse+input;if(atomicCAS(slot,-1,x%CAP)!=-1)atomicAdd(&r->bad,1u);const int* v=quads+4*input;if((v[0]^v[1]^v[2]^v[3])!=x/CAP)atomicAdd(&r->bad,1u);atomicAdd(&r->quad_count,1u);}
__global__ void gamma_masks(const Step* g,int* gm,Result* r){int a=threadIdx.x;if(a>=11)return;gm[a]=g[a*32].to;for(int col=0;col<32;++col)if((g[a*32+col].to^col)!=g[a*32].to)atomicAdd(&r->bad,1u);if(a==0&&g[0].to!=g[32].to)atomicAdd(&r->bad,1u);}
__global__ void form_catalog(const Step* g,const int* gm,int* pair_masks,Step* gamma2,int* count2,int* list2,int* count4,int* list4){int form=blockIdx.x*blockDim.x+threadIdx.x;if(form>=330)return;int axes[4];theta29::tuple(form,11,4,axes);int mask=gm[axes[0]]^gm[axes[1]]^gm[axes[2]]^gm[axes[3]],slot=atomicAdd(count4+mask,1);if(slot<64)list4[mask*64+slot]=form;
 if(form<55){int a,b;theta29::pair11(form,a,b);mask=gm[a]^gm[b];pair_masks[form]=mask;slot=atomicAdd(count2+mask,1);if(slot<64)list2[mask*64+slot]=form;int v[2]={a,b};for(int col=0;col<32;++col)gamma2[form*32+col]=full_susy::word(g,v,2,col);}}
__global__ void check_catalog(const int* count2,const int* count4,const int* gm,const int* pair_masks,const int* masks,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<32&&(count2[x]>64||count4[x]>64))atomicAdd(&r->bad,1u);if(x>=3355)return;int expected;
 if(x<330){int axes[4];theta29::tuple(x,11,4,axes);expected=gm[0]^gm[axes[0]]^gm[axes[1]]^gm[axes[2]]^gm[axes[3]];}else expected=pair_masks[(x-330)/55]^pair_masks[(x-330)%55];if(masks[x]!=expected)atomicAdd(&r->bad,1u);}
__device__ void add(int64_t& z,Step w,int64_t value,int output,Result* r){if(!value||!w.sign)return;if(w.to!=output){atomicAdd(&r->bad,1u);return;}z+=value*w.sign;}
__global__ void assemble(const int* quints,const int* omissions,const int* keys,const int* active,const int* inverse,const int* gm,const int* pair_masks,const Step* gamma2,const int* count2,const int* list2,const int* count4,const int* list4,const Step* flux,const int* pa,const int* pb,const int* target,const int16_t* gdata,int64_t* out,Result* r){
 int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CELLS)return;int row=x/QUINTS,input=x%QUINTS,a,b;theta29::pair11(row,a,b);int output=keys[input]^pair_masks[row];int64_t total[6]={};
 for(int omit=0;omit<5;++omit){int epsilon=quints[input*5+omit],quad=omissions[input*5+omit],slot=inverse[quad],key=keys[input]^epsilon,sg=omit%2?-1:1;bool physical=(active[input]&(1<<omit))!=0;
 int desired=key^pair_masks[row];for(int j=0;j<count2[desired];++j){int form=list2[desired*64+j],index=(row*55+form)*CAP+slot;auto w=gamma2[form*32+epsilon];add(total[0],w,-3LL*sg*pa[index],output,r);add(total[1],w,-3LL*sg*pb[index],output,r);if(physical)add(total[5],w,-3LL*sg*target[330*CAP+index],output,r);}
 for(int branch=0;branch<2;++branch){int e=branch?b:a,other=branch?a:b,sign=sg*(branch?-1:1);desired=key^gm[e];
 for(int j=0;j<count4[desired];++j){int form=list4[desired*64+j],index=(e*330+form)*CAP+slot;auto w=flux[(other*330+form)*32+epsilon];
 for(int channel=0;channel<3;++channel)add(total[channel+2],w,int64_t(sign)*gdata[channel*GCOUNT+index],output,r);
 if(physical&&e<2)add(total[5],w,int64_t(sign)*target[form*CAP+slot],output,r);}}
 }
 for(int channel=0;channel<6;++channel)out[channel*CELLS+x]=total[channel];
}
__global__ void project(const Step* p90,const int* pair_masks,const int* keys,const int64_t* input,int64_t* output,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CELLS)return;int row=x/QUINTS,source=x%QUINTS,spin=keys[source]^pair_masks[row];int64_t sum[6]={};
 for(int col=0;col<55;++col){int input_spin=keys[source]^pair_masks[col];auto w=p90[(row*55+col)*32+input_spin];if(!w.sign)continue;if(w.to!=spin){atomicAdd(&r->bad,1u);return;}for(int c=0;c<6;++c)sum[c]+=int64_t(w.sign)*input[c*CELLS+col*QUINTS+source];}
 for(int c=0;c<5;++c)output[c*CELLS+x]=sum[c];if(sum[5]!=90LL*input[5*CELLS+x])atomicAdd(&r->projection_target_bad,1u);
}
__device__ unsigned long long gcd(unsigned long long a,unsigned long long b){while(b){auto t=a%b;a=b;b=t;}return a;}
__device__ void atomic_gcd(unsigned long long* ptr,unsigned long long value){auto old=atomicAdd(ptr,0ULL);while(true){auto next=gcd(old,value);if(next==old)return;auto seen=atomicCAS(ptr,old,next);if(seen==old)return;old=seen;}}
__global__ void divisors(const int64_t* values,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x,channel=blockIdx.y;unsigned long long value=x<CELLS?(values[channel*CELLS+x]<0?-values[channel*CELLS+x]:values[channel*CELLS+x]):0;
 for(int width=16;width;width/=2)value=gcd(value,__shfl_down_sync(0xffffffffu,value,width));if(!(threadIdx.x%32)&&value)atomic_gcd(r->divisors+channel,value);}
__device__ int64_t mod(int64_t value,int64_t p){value%=p;return value<0?value+p:value;}
__device__ int64_t prime(int index){return index==0?1000000007:index==1?1000000009:998244353;}
__device__ int64_t power(int64_t a,int64_t n,int64_t p){int64_t z=1;while(n){if(n&1)z=z*a%p;a=a*a%p;n>>=1;}return z;}

__global__ void grams(const int64_t* projected,const int64_t* raw,const int* active,int64_t* full,int64_t* restricted,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;int64_t v[6]={};bool valid=x<CELLS&&active[x%QUINTS];
 if(x<CELLS){for(int c=0;c<5;++c){if(!r->divisors[c]){atomicAdd(&r->bad,1u);v[c]=0;}else v[c]=projected[c*CELLS+x]/int64_t(r->divisors[c]);}v[5]=raw[5*CELLS+x];for(int c=0;c<6;++c){if(v[c]>65536||v[c]< -65536){atomicAdd(&r->bad,1u);v[c]=0;}atomicMax(r->maxima+c,(unsigned long long)(v[c]<0?-v[c]:v[c]));}}
 for(int i=0;i<6;++i)for(int j=0;j<=i;++j){int64_t a=i<5?v[i]*v[j]:0,b=valid?v[i]*v[j]:0;for(int width=16;width;width/=2){a+=__shfl_down_sync(0xffffffffu,a,width);b+=__shfl_down_sync(0xffffffffu,b,width);}if(!(threadIdx.x%32)){if(i<5)atomicAdd(reinterpret_cast<unsigned long long*>(full+i*5+j),(unsigned long long)a);atomicAdd(reinterpret_cast<unsigned long long*>(restricted+i*6+j),(unsigned long long)b);}}
}
__global__ void ranks(const int64_t* full,const int64_t* restricted,Result* r){int pi=blockIdx.x,item=threadIdx.x;if(item>=4)return;int n=item>=2?6:5,stride=item?6:5;int64_t p=prime(pi),a[36]={};const auto* data=item?restricted:full;
 for(int i=0;i<n;++i)for(int j=0;j<n;++j)a[i*n+j]=mod(data[((item==3&&i==5?0:i)>(item==3&&j==5?0:j)?(item==3&&i==5?0:i):(item==3&&j==5?0:j))*stride+((item==3&&i==5?0:i)>(item==3&&j==5?0:j)?(item==3&&j==5?0:j):(item==3&&i==5?0:i))],p);int rank=0;
 for(int col=0;col<n;++col){int row=rank;while(row<n&&!a[row*n+col])++row;if(row==n)continue;for(int j=0;j<n;++j){auto t=a[row*n+j];a[row*n+j]=a[rank*n+j];a[rank*n+j]=t;}auto inv=power(a[rank*n+col],p-2,p);for(int j=col;j<n;++j)a[rank*n+j]=a[rank*n+j]*inv%p;
 for(int i=rank+1;i<n;++i){auto factor=a[i*n+col];for(int j=col;j<n;++j)a[i*n+j]=mod(a[i*n+j]-factor*a[rank*n+j],p);}++rank;}r->rank[pi][item]=rank;
}
__global__ void solve(const unsigned long long* gram,Result* r){if(blockIdx.x||threadIdx.x)return;int64_t p=prime(0),a[5][6]={};int pivots[5],rank=0;
 for(int i=0;i<5;++i){for(int j=0;j<5;++j)a[i][j]=gram[(i>j?i:j)*6+(i>j?j:i)]%p;a[i][5]=gram[5*6+i]%p;}
 for(int col=0;col<5;++col){int row=rank;while(row<5&&!a[row][col])++row;if(row==5)continue;for(int j=0;j<6;++j){auto t=a[row][j];a[row][j]=a[rank][j];a[rank][j]=t;}auto inv=power(a[rank][col],p-2,p);for(int j=0;j<6;++j)a[rank][j]=a[rank][j]*inv%p;
 for(int i=0;i<5;++i)if(i!=rank){auto factor=a[i][col];for(int j=0;j<6;++j)a[i][j]=mod(a[i][j]-factor*a[rank][j],p);}pivots[rank++]=col;}
 int64_t numerator[5]={},den[5]={1,1,1,1,1};for(int i=0;i<rank;++i){int64_t r0=p,r1=a[i][5],t0=0,t1=1;while(r1>22360||r1< -22360){auto q=r0/r1,tmp=r0-q*r1;r0=r1;r1=tmp;tmp=t0-q*t1;t0=t1;t1=tmp;}if(t1<0){r1=-r1;t1=-t1;}if(!t1||t1>22360){++r->bad;return;}numerator[pivots[i]]=r1;den[pivots[i]]=t1;}
 int64_t common=1;for(int i=0;i<5;++i){auto factor=den[i]/int64_t(gcd(common,den[i]));if(common>INT64_MAX/factor){++r->bad;return;}common*=factor;}r->denominator=common;
 unsigned long long bound=0;for(int i=0;i<6;++i){int64_t coefficient=i<5?numerator[i]*(common/den[i]):common;if(i<5)r->coefficients[i]=coefficient;unsigned long long av=coefficient<0?-coefficient:coefficient;
 if(av&&r->maxima[i]>(INT64_MAX-bound)/av){++r->bad;return;}bound+=av*r->maxima[i];}r->bound=bound;
}
__global__ void verify(const int64_t* projected,const int64_t* raw,const int* active,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CELLS||!active[x%QUINTS]||r->bad)return;int64_t value=-r->denominator*raw[5*CELLS+x];for(int c=0;c<5;++c)value+=r->coefficients[c]*(projected[c*CELLS+x]/int64_t(r->divisors[c]));if(value)atomicAdd(&r->residuals,1u);}
struct Minor {int omitted,indices[5];int64_t modulus,determinant,entries[25];};
__global__ void minor(const int64_t* gram,Minor* out,Result* r){if(threadIdx.x||blockIdx.x)return;int64_t p=prime(0);out->modulus=p;out->omitted=-1;
 for(int omitted=0;omitted<6;++omitted){int indices[5],n=0;for(int i=0;i<6;++i)if(i!=omitted)indices[n++]=i;int64_t a[25],det=1;
 for(int i=0;i<5;++i)for(int j=0;j<5;++j){int u=indices[i],v=indices[j];a[i*5+j]=mod(gram[(u>v?u:v)*6+(u>v?v:u)],p);}
 for(int col=0;col<5;++col){int row=col;while(row<5&&!a[row*5+col])++row;if(row==5){det=0;break;}if(row!=col){det=mod(-det,p);for(int j=0;j<5;++j){auto t=a[row*5+j];a[row*5+j]=a[col*5+j];a[col*5+j]=t;}}
 det=det*a[col*5+col]%p;auto inv=power(a[col*5+col],p-2,p);for(int i=col+1;i<5;++i){auto factor=a[i*5+col]*inv%p;for(int j=col;j<5;++j)a[i*5+j]=mod(a[i*5+j]-factor*a[col*5+j],p);}}
 if(det){out->omitted=omitted;out->determinant=det;for(int i=0;i<5;++i){out->indices[i]=indices[i];for(int j=0;j<5;++j){int u=indices[i],v=indices[j];out->entries[i*5+j]=mod(gram[(u>v?u:v)*6+(u>v?v:u)],p);}}return;}}
 ++r->bad;
}
__global__ void tensor_support(const Step* flux,const Step* p90,const int* gm,const int* pm,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<11*330*32&&flux[x].sign){int row=x/(330*32),form=(x/32)%330,v[4];theta29::tuple(form,11,4,v);int mask=gm[row]^gm[v[0]]^gm[v[1]]^gm[v[2]]^gm[v[3]];if((flux[x].to^(x%32))!=mask)atomicAdd(&r->bad,1u);}
 if(x<55*55*32&&p90[x].sign){int row=x/(55*32),col=(x/32)%55;if((p90[x].to^(x%32))!=(pm[row]^pm[col]))atomicAdd(&r->bad,1u);}}

__global__ void export_basis(const int64_t* projected,const int64_t* raw,int16_t* out,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=CELLS)return;for(int c=0;c<6;++c){int64_t value=c<5?projected[c*CELLS+x]/int64_t(r->divisors[c]):raw[5*CELLS+x];if(value< -32768||value>32767){atomicAdd(&r->bad,1u);return;}out[c*CELLS+x]=value;}}

}
int main(int argc,char** argv){using namespace next27;try{if(argc!=9)throw std::runtime_error("usage: theta27 BASIS.bin FLUX.bin P90.bin RDATA.bin GDATA.bin NULL.bin OUTPUT.json EXPORT.bin");
 auto file=[&](const char* path,const char* header){std::ifstream in(path,std::ios::binary|std::ios::ate);if(!in)throw std::runtime_error("input open");size_t size=in.tellg();std::vector<char> data(size);in.seekg(0);in.read(data.data(),size);if(!in||size<8||std::string(data.data(),8)!=header)throw std::runtime_error("input header/read");return data;};
 auto hg=file(argv[1],"H1760MJ1"),hf=file(argv[2],"CURVCH01"),hp=file(argv[3],"GRAVPOL1"),hr=file(argv[4],"RDATA001"),hd=file(argv[5],"GDATA001"),hn=file(argv[6],"NULLQH01");
 size_t metadata=(4*QUADS+32*CAP)*4;if(!std::equal(hr.begin()+8,hr.begin()+8+metadata,hd.begin()+8))throw std::runtime_error("source metadata mismatch");
 auto copy=[&](const std::vector<char>& source,size_t offset,void* out,size_t bytes){if(offset+bytes>source.size())throw std::runtime_error("input size");ck(cudaMemcpy(out,source.data()+offset,bytes,cudaMemcpyHostToDevice));};
 auto* g=alloc<int8_t>(12288);copy(hg,16392,g,12288);auto* flux=alloc<Step>(11*330*32);copy(hf,8,flux,11*330*32*8);auto* p90=alloc<Step>(55*55*32);copy(hp,8,p90,55*55*32*8);auto* null=alloc<int>(512);copy(hn,8,null,512*4);
 auto* quads=alloc<int>(4*QUADS);auto* buckets=alloc<int>(32*CAP);copy(hr,8,quads,4*QUADS*4);copy(hr,8+4*QUADS*4,buckets,32*CAP*4);auto* masks=alloc<int>(3355);size_t offset=8+metadata+QUADS*16;copy(hr,offset,masks,3355*4);offset+=3355*4;
 auto* pa=alloc<int>(3025*CAP);auto* pb=alloc<int>(3025*CAP);auto* target=alloc<int>(3355*CAP);copy(hr,offset,pa,3025*CAP*4);offset+=3025*CAP*4;copy(hr,offset,pb,3025*CAP*4);offset+=3025*CAP*4;copy(hr,offset,target,3355*CAP*4);
 auto* gd=alloc<int16_t>(3*GCOUNT);copy(hd,8+metadata,gd,3*GCOUNT*2);
 auto* steps=alloc<Step>(352);auto* basis=alloc<full_susy::Stats>(1);auto* r=alloc<Result>(1);auto* lookup=alloc<int>(32);ck(cudaMemset(lookup,255,128));auto* inverse=alloc<int>(QUADS);ck(cudaMemset(inverse,255,QUADS*4));auto* quints=alloc<int>(5*QUINTS);auto* omissions=alloc<int>(5*QUINTS);auto* keys=alloc<int>(QUINTS);auto* active=alloc<int>(QUINTS);
 auto* gm=alloc<int>(11);auto* pm=alloc<int>(55);auto* gamma2=alloc<Step>(55*32);auto* c2=alloc<int>(32);auto* c4=alloc<int>(32);auto* l2=alloc<int>(32*64);auto* l4=alloc<int>(32*64);auto* raw=alloc<int64_t>(6*CELLS);auto* projected=alloc<int64_t>(5*CELLS);auto* full=alloc<int64_t>(25);auto* restricted=alloc<int64_t>(36);
 full_susy::steps<<<4,256>>>(g,g+11264,steps,basis);radical_lookup<<<1,32>>>(null,lookup,r);source_catalog<<<(QUINTS+255)/256,256>>>(lookup,quints,omissions,keys,active,r);inverse_catalog<<<(32*CAP+255)/256,256>>>(buckets,quads,inverse,r);gamma_masks<<<1,32>>>(steps,gm,r);form_catalog<<<2,256>>>(steps,gm,pm,gamma2,c2,l2,c4,l4);check_catalog<<<14,256>>>(c2,c4,gm,pm,masks,r);
 tensor_support<<<(11*330*32+255)/256,256>>>(flux,p90,gm,pm,r);
 assemble<<<(CELLS+255)/256,256>>>(quints,omissions,keys,active,inverse,gm,pm,gamma2,c2,l2,c4,l4,flux,pa,pb,target,gd,raw,r);project<<<(CELLS+255)/256,256>>>(p90,pm,keys,raw,projected,r);divisors<<<dim3((CELLS+255)/256,5),256>>>(projected,r);grams<<<(CELLS+255)/256,256>>>(projected,raw,active,full,restricted,r);ranks<<<3,4>>>(full,restricted,r);auto* mc=alloc<Minor>(1);minor<<<1,1>>>(restricted,mc,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
 Result h{};full_susy::Stats hb{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&hb,basis,sizeof(hb),cudaMemcpyDeviceToHost));printf("bad=%u basis=%u eligible=%u quads=%u target_projection=%u residuals=%u\n",h.bad,hb.bad,h.eligible,h.quad_count,h.projection_target_bad,h.residuals);for(int i=0;i<3;++i)printf("ranks[%d] ambient=%u restricted=%u augmented=%u\n",i,h.rank[i][0],h.rank[i][1],h.rank[i][2]);printf("denominator=%lld bound=%lld\n",(long long)h.denominator,(long long)h.bound);for(int i=0;i<5;++i)printf("column[%d] gcd=%llu max=%llu coefficient=%lld\n",i,h.divisors[i],h.maxima[i],(long long)h.coefficients[i]);

 Minor hm{};ck(cudaMemcpy(&hm,mc,sizeof(hm),cudaMemcpyDeviceToHost));bool pass=!h.bad&&!hb.bad&&!h.projection_target_bad&&h.eligible==167888&&h.quad_count==35960&&hm.determinant;
 const unsigned long long expected[5]={27216000,32400,60,60,60};for(int i=0;i<5;++i)pass=pass&&h.divisors[i]==expected[i];for(int p=0;p<3;++p)pass=pass&&h.rank[p][0]==4&&h.rank[p][1]==4&&h.rank[p][2]==5&&h.rank[p][3]==4;
 printf("passed=%d minor=%lld modulo=%lld omitted=%d controls=%u,%u,%u\n",pass,(long long)hm.determinant,(long long)hm.modulus,hm.omitted,h.rank[0][3],h.rank[1][3],h.rank[2][3]);
 std::ofstream report(argv[7]);report<<"{\"schema\":\"theta27-ambient-obstruction-v1\",\"passed\":"<<(pass?"true":"false")<<",\"bad\":"<<h.bad<<",\"basis_bad\":"<<hb.bad<<",\"eligible\":"<<h.eligible<<",\"target_projection_residuals\":"<<h.projection_target_bad<<",\"ranks\":[";for(int i=0;i<3;++i){if(i)report<<",";report<<"["<<h.rank[i][0]<<","<<h.rank[i][1]<<","<<h.rank[i][2]<<","<<h.rank[i][3]<<"]";}report<<"],\"minor_modulus\":"<<hm.modulus<<",\"minor_determinant\":"<<hm.determinant<<",\"minor_omitted_column\":"<<hm.omitted<<",\"columns\":[";for(int i=0;i<5;++i){if(i)report<<",";report<<"{\"gcd\":"<<h.divisors[i]<<",\"maximum\":"<<h.maxima[i]<<"}";}report<<"]}\n";report.close();
 int64_t full_host[25],restricted_host[36];ck(cudaMemcpy(full_host,full,sizeof(full_host),cudaMemcpyDeviceToHost));ck(cudaMemcpy(restricted_host,restricted,sizeof(restricted_host),cudaMemcpyDeviceToHost));std::ofstream payload(std::string(argv[7])+".bin",std::ios::binary);payload.write("TH27OBS1",8);payload.write((char*)&h,sizeof(h));payload.write((char*)&hm,sizeof(hm));payload.write((char*)full_host,sizeof(full_host));payload.write((char*)restricted_host,sizeof(restricted_host));payload.close();if(!payload||!report)throw std::runtime_error("output write");
 if(!pass)throw std::runtime_error("basis certificate failed");auto* packed=alloc<int16_t>(6*CELLS);export_basis<<<(CELLS+255)/256,256>>>(projected,raw,packed,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));if(h.bad)throw std::runtime_error("operator packing bound");std::ofstream next(argv[8],std::ios::binary);next.write("TH27BASE",8);next.write((char*)h.divisors,sizeof(h.divisors));auto dump=[&](const void* ptr,size_t bytes){std::vector<char> data(bytes);ck(cudaMemcpy(data.data(),ptr,bytes,cudaMemcpyDeviceToHost));next.write(data.data(),bytes);};dump(quints,5*QUINTS*4);dump(keys,QUINTS*4);dump(active,QUINTS*4);dump(packed,6*CELLS*2);next.close();if(!next)throw std::runtime_error("export write");printf("exported theta27 basis, target_max=%llu\n",h.maxima[5]);ck(cudaDeviceReset());return 0;


}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
