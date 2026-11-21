#pragma once
// Bounded diagnostic for the eleven expanded four-form terms of the printed vertex.
#include "first_momentum_bosonic_source_shared_v4.cuh"
#include "metric_tensor_independent_minor_guard_shared_v1.cuh"
namespace printed_threeform {
using namespace threepoint;using mixed_ward::Row;using first_momentum::md;using first_momentum::v;using first_momentum::cg;
constexpr int N=330,SCALE=1327104;
struct Graph {int ranks[5],edges[10],sign,factor,coefficient;};
struct PList {int n,mask[64],value[64];};
struct Sample {int axes[4],theta[4];};
struct Query {int axes[4],theta[5],valid;};
struct Result {unsigned bad,closure_bad,nonzero_rhs,nonzero_shapes[11],max_list,mutations;unsigned long long checks,graph_checks;};
__device__ int edge(int a,int b){if(a>b){int t=a;a=b;b=t;}return a*(9-a)/2+b-a-1;}
__global__ void graphs(Graph*G,Result*z){int id=threadIdx.x;if(id>=11)return;
const int ranks[11][5]={{1,2,2,3,4},{1,2,6,3,4},{1,1,2,4,4},{1,1,6,0,4},{1,1,2,4,4},{1,1,2,4,4},{1,1,1,7,4},{1,1,1,3,4},{1,1,2,4,4},{1,1,2,0,4},{1,1,6,4,4}};
const int labels[11][5][8]={
{{0},{0,1},{2,3},{1,4,5},{2,3,4,5}},
{{0},{0,1},{2,3,4,5,6,7},{1,2,3},{4,5,6,7}},
{{0},{1},{0,1},{2,3,4,5},{2,3,4,5}},
{{0},{1},{0,1,2,3,4,5},{0},{2,3,4,5}},
{{0},{1},{0,2},{1,3,4,5},{2,3,4,5}},
{{0},{1},{0,2},{2,3,4,5},{1,3,4,5}},
{{0},{1},{2},{0,1,2,3,4,5,6},{3,4,5,6}},
{{0},{1},{2},{0,3,4},{1,2,3,4}},
{{0},{1},{2,3},{0,1,4,5},{2,3,4,5}},
{{0},{1},{2,3},{0},{0,1,2,3}},
{{0},{1},{2,3,4,5,6,7},{0,1,2,3},{4,5,6,7}}};
const int nums[11]={1,1,-11,-1,11,11,-11,-11,1,-1,1},dens[11]={18432,442368,55296,221184,13824,6912,55296,1536,18432,9216,442368};
Graph g{};int neighbors[5][8]={},inversions=0,odd=0;for(int a=0;a<5;++a){g.ranks[a]=ranks[id][a];if(a<4)odd+=g.ranks[a]&1;for(int j=0;j<g.ranks[a];++j){int found=0,b=-1;for(int v=0;v<5;++v)for(int k=0;k<ranks[id][v];++k)if(labels[id][a][j]==labels[id][v][k]&&(a!=v||j!=k)){++found;b=v;}if(found!=1||b==a){atomicAdd(&z->bad,1u);return;}neighbors[a][j]=b;if(a<b)++g.edges[edge(a,b)];atomicAdd(&z->graph_checks,1ull);}}
for(int a=0;a<5;++a)for(int j=0;j<g.ranks[a];++j)for(int k=j+1;k<g.ranks[a];++k)inversions+=neighbors[a][j]>neighbors[a][k];g.sign=inversions&1?-1:1;g.factor=1;for(int j=0;j<10;++j)for(int k=2;k<=g.edges[j];++k)g.factor*=k;if(442368%dens[id]||(odd!=2&&odd!=4))atomicAdd(&z->bad,1u);g.coefficient=nums[id]*(442368/dens[id])*8*((odd/2)&1?-1:1);G[id]=g;}
__global__ void lists(const Row*BW,const first_momentum::Result*seed,PList*L,Result*z){int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=32*7)return;int theta=id/7,n=id%7;PList s{};for(int mask=0;mask<2048;++mask)if(__popc(unsigned(mask))==n){int value=v(BW,mask,theta,seed);if(value){if(s.n==64){atomicAdd(&z->bad,1u);return;}s.mask[s.n]=mask;s.value[s.n++]=value;}}L[id]=s;atomicMax(&z->max_list,unsigned(s.n));}
__global__ void orders(int*Out){int id=threadIdx.x;if(id>=60)return;int seen=0;for(int a=0;a<5;++a)for(int b=0;b<5;++b)if(b!=a)for(int c=0;c<5;++c)if(c!=a&&c!=b){if(seen++!=id)continue;int mask=31^((1<<a)|(1<<b)|(1<<c)),d=__ffs(mask)-1,e=__ffs(mask^(1<<d))-1,p[5]={a,b,c,d,e},inv=0;for(int j=0;j<5;++j){Out[id*6+j]=p[j];for(int k=j+1;k<5;++k)inv+=p[j]>p[k];}Out[id*6+5]=inv&1?-1:1;}}
__device__ int rhs(const Row*BW,const int*axes,const int*theta,const first_momentum::Result*seed){long long sum=0;for(int code=0;code<24;++code){int p[4];global_compare::perm(code,4,p);int sign=1,value=1;for(int j=0;j<4;++j){value=md(1ll*value*v(BW,1<<axes[j],theta[p[j]],seed));for(int k=j+1;k<4;++k)if(p[j]>p[k])sign=-sign;}sum-=sign*value;}return md(sum);}
__global__ void samples(const Row*R,const Row*BW,const first_momentum::Result*seed,Sample*S,Result*z){int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=N)return;Sample s{};int seen=0;for(int a=0;a<11;++a)for(int b=a+1;b<11;++b)for(int c=b+1;c<11;++c)for(int d=c+1;d<11;++d)if(seen++==id){s.axes[0]=a;s.axes[1]=b;s.axes[2]=c;s.axes[3]=d;}
for(int choice=0;choice<16;++choice){int t[4];for(int j=0;j<4;++j)t[j]=BW[(1<<s.axes[j])*32+((choice&(1<<j))?seed->seed:0)].col;bool repeat=false;for(int j=0;j<4;++j)for(int k=j+1;k<4;++k){repeat|=t[j]==t[k];if(t[j]>t[k]){int x=t[j];t[j]=t[k];t[k]=x;}}if(repeat||!rhs(BW,s.axes,t,seed))continue;for(int j=0;j<4;++j)s.theta[j]=t[j];S[id]=s;return;}
unsigned state=metric_gauge::hash(id+2801);int wanted=(id&1)?seed->seed:0;for(int j=0;j<4;++j)wanted^=R[s.axes[j]*32].col;for(int attempt=0;attempt<1000;++attempt){unsigned mask=0;while(__popc(mask)<3){state=metric_gauge::hash(state+13);mask|=1u<<(state%32);}int last=wanted;for(int a=0;a<32;++a)if(mask&(1u<<a))last^=a;if(mask&(1u<<last))continue;mask|=1u<<last;int at=0;for(int a=0;a<32;++a)if(mask&(1u<<a))s.theta[at++]=a;S[id]=s;return;}atomicAdd(&z->bad,1u);}
__global__ void queries(const Sample*S,const first_momentum::Result*seed,Query*Q,int*Signs,int*Weights){int id=blockIdx.x*blockDim.x+threadIdx.x;if(id>=N*2)return;int r=id/2,x=id%2?seed->seed:0;auto s=S[r];Query q{};for(int j=0;j<4;++j)q.axes[j]=s.axes[j];for(int j=0;j<4;++j)if(s.theta[j]==x){Q[id]=q;return;}int pos=0;while(pos<4&&s.theta[pos]<x)++pos;for(int j=0;j<5;++j)q.theta[j]=j<pos?s.theta[j]:j==pos?x:s.theta[j-1];q.valid=1;Q[id]=q;Signs[id]=pos&1?-1:1;Weights[id]=id%2?seed->imaginary:1;}
__global__ void evaluate(const Query*Q,const Graph*Graphs,const PList*L,const Row*BW,const int*Orders,unsigned long long*Out,Result*z){int row=blockIdx.x,term=blockIdx.y/60,part=blockIdx.y%60;auto s=Q[row];if(!s.valid)return;Graph g=Graphs[term];int t[5];for(int j=0;j<5;++j)t[j]=s.theta[Orders[part*6+j]];int sign=Orders[part*6+5],fmask=0;for(int j=0;j<4;++j)fmask|=1<<s.axes[j];const PList&a=L[t[0]*7+g.ranks[0]],&b=L[t[1]*7+g.ranks[1]],&c=L[t[2]*7+g.ranks[2]];int i=threadIdx.x;if(i>=a.n)return;for(int j=0;j<b.n;++j)for(int k=0;k<c.n;++k){int masks[5]={a.mask[i],b.mask[j],c.mask[k],a.mask[i]^b.mask[j]^c.mask[k]^fmask,fmask};if(__popc(unsigned(masks[3]))!=g.ranks[3])continue;int last=cg(BW,masks[3],t[3],t[4]);if(!last)continue;int occupants[11]={},assignments=1;for(int axis=0;axis<11;++axis){for(int v=0;v<5;++v)if(masks[v]&(1<<axis))occupants[axis]|=1<<v;int n=__popc(unsigned(occupants[axis]));if(n&&n!=2&&n!=4){atomicAdd(&z->bad,1u);return;}if(n==4)assignments*=3;}int metric_sign=((__popc(unsigned(occupants[0]))/2+((fmask&1)!=0))&1)?-1:1;int value=md(1ll*md(1ll*a.value[i]*b.value[j])*c.value[k]);for(int assignment=0;assignment<assignments;++assignment){int choice=assignment,neighbors[5][11],edges[10]={},inversions=0;for(int v=0;v<5;++v)for(int axis=0;axis<11;++axis)neighbors[v][axis]=-1;for(int axis=0;axis<11;++axis){int bits=occupants[axis];if(!bits)continue;int n=__popc(unsigned(bits)),ways=n==4?3:1,partners[7]={};metric_gauge::match(bits,choice%ways,partners);choice/=ways;for(int v=0;v<5;++v)if(bits&(1<<v)){neighbors[v][axis]=partners[v];if(v<partners[v])++edges[edge(v,partners[v])];}}
bool same=true;for(int e=0;e<10;++e)same&=edges[e]==g.edges[e];if(!same)continue;for(int v=0;v<5;++v)for(int axis=0;axis<11;++axis)if(masks[v]&(1<<axis))for(int other=axis+1;other<11;++other)if(masks[v]&(1<<other))inversions+=neighbors[v][axis]>neighbors[v][other];long long coefficient=2ll*sign*metric_sign*g.sign*(inversions&1?-1:1)*last*g.factor*value;atomicAdd(Out+row*11+term,(unsigned long long)md(coefficient));}}}
__global__ void closure(const Sample*S,const Graph*G,const int*Sign,const int*Weight,const unsigned long long*Shape,const Row*BW,const first_momentum::Result*seed,int*Residual,Result*z){int row=blockIdx.x*blockDim.x+threadIdx.x;if(row>=N)return;long long lhs=0;for(int insert=0;insert<2;++insert){int q=row*2+insert;long long sum=0;for(int j=0;j<11;++j){int x=Shape[q*11+j]%65521;if(x)atomicAdd(&z->nonzero_shapes[j],1u);sum+=1ll*x*G[j].coefficient;}lhs+=1ll*Sign[q]*Weight[q]*md(sum);}auto s=S[row];int r=rhs(BW,s.axes,s.theta,seed),res=md(md(lhs)-1ll*SCALE*r);Residual[row]=res;if(res)atomicAdd(&z->closure_bad,1u);if(r)atomicAdd(&z->nonzero_rhs,1u);atomicAdd(&z->checks,1ull);}
}
