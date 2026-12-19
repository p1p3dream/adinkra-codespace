// Exact dense restriction obstruction for the ambient theta-28 four-form block.
#include "scalar_theta29_operator_library.cuh"
namespace th28cert {
using theta29::Step;
constexpr int QUADS=35960,ROWS=330,COUNT=ROWS*QUADS;
struct Domain {int alpha,beta,pair,sign;};
struct Witness {int axes[4],spinors[4],domain[4],candidate,target,direct_candidate,direct_target;};
struct Result {unsigned bad,eligible,pivot,second,checked,nonzero,cross,max_candidate,max_target;int64_t determinant;Witness witness[2];};
__device__ int pair(int a,int b){return a*(21-a)/2+b-a-1;}
__global__ void cg(const Step* g,const int8_t* c,Step* out,int degree){int x=blockIdx.x*blockDim.x+threadIdx.x,forms=degree==1?11:55;if(x>=forms*32)return;
    int axes[2];if(degree==1)axes[0]=x/32;else theta29::pair11(x/32,axes[0],axes[1]);auto v=full_susy::word(g,axes,degree,x%32);
    if(axes[0]==0)v.sign=-v.sign;for(int row=0;row<32;++row)if(c[row*32+v.to]){out[x]={row,v.sign*c[row*32+v.to]};return;}
}
__global__ void radical_map(const int* n,int* lookup,Step* cols,Result* r){int col=threadIdx.x;if(col>=16)return;int count=0;Step v{};
    for(int row=0;row<32;++row)if(n[row*16+col]){++count;v={row,n[row*16+col]};}
    if(count!=1||abs(v.sign)!=1){atomicAdd(&r->bad,1u);return;}cols[col]=v;
    if(atomicCAS(lookup+v.to,-1,col)!=-1)atomicAdd(&r->bad,1u);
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
__device__ int action(int row,int alpha,const Step* data,int stride,int input,const Step* cg1,const Step* cg2){
    int curls[6],gammas[6],signs[6],n=terms(row,curls,gammas,signs),z=0;const Step* cg=row<330?cg2:cg1;
    for(int i=0;i<n;++i){auto v=data[curls[i]*stride+input];if(!v.sign)continue;auto w=cg[gammas[i]*32+v.to];if(w.to==alpha)z+=signs[i]*v.sign*w.sign;}return z;
}
__device__ int cb(const int8_t* c,int a,int b){return c[a*32+b];}
__device__ int hb(const Step* h,int form,int a,int b){auto v=h[form*32+b];return v.to==a?v.sign:0;}
__device__ int potential(const int8_t* c,const Step* h,int form,const int* v){return
    cb(c,v[0],v[1])*hb(h,form,v[2],v[3])-cb(c,v[0],v[2])*hb(h,form,v[1],v[3])+cb(c,v[0],v[3])*hb(h,form,v[1],v[2])
   +cb(c,v[1],v[2])*hb(h,form,v[0],v[3])-cb(c,v[1],v[3])*hb(h,form,v[0],v[2])+cb(c,v[2],v[3])*hb(h,form,v[0],v[1]);}
__global__ void cg3_build(const Step* g,const int8_t* c,Step* out){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=165*32)return;
    int axes[3];theta29::tuple(x/32,11,3,axes);auto v=full_susy::word(g,axes,3,x%32);if(axes[0]==0)v.sign=-v.sign;
    for(int row=0;row<32;++row)if(c[row*32+v.to]){out[x]={row,v.sign*c[row*32+v.to]};return;}
}

__global__ void domains(const int* lookup,const Step* radial,Domain* domain,int* quads,int* axes,Result* r){
 int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<ROWS)theta29::tuple(x,11,4,axes+4*x);if(x>=QUADS)return;
 int* v=quads+4*x;theta29::tuple(x,32,4,v);int pos[2],number=0;
 for(int j=0;j<4;++j)if(lookup[v[j]]>=0&&number<2)pos[number++]=j;
 if(number<2)return;int rest[2],n=0;for(int j=0;j<4;++j)if(j!=pos[0]&&j!=pos[1])rest[n++]=j;
 int order[4]={rest[0],rest[1],pos[0],pos[1]},sign=1;
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)if(order[i]>order[j])sign=-sign;
 int a=lookup[v[pos[0]]],b=lookup[v[pos[1]]];sign*=radial[a].sign*radial[b].sign;
 if(a>b){int t=a;a=b;b=t;sign=-sign;}
 domain[x]={v[rest[0]],v[rest[1]],a*(31-a)/2+b-a-1,sign};atomicAdd(&r->eligible,1u);
}
__device__ int canonical(const int8_t* c,const Step* h,const int* axes,const int* v){int z=0;
 for(int omit=0;omit<4;++omit)if(axes[omit]<2){int rest[3],n=0,sign;for(int j=0;j<4;++j)if(j!=omit)rest[n++]=axes[j];
 int form=theta29::index_triple11(rest[0],rest[1],rest[2],sign);z+=(omit%2?-1:1)*potential(c,h,form,v);}return z;
}
__global__ void dense(const int8_t* c,const Step* h,const Step* cg2,const Step* target,const Domain* domain,const int* quads,const int* axes,int* a,int* t,Result* r){
 int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT)return;int row=x/QUADS,input=x%QUADS;auto d=domain[input];if(!d.sign)return;
 int av=canonical(c,h,axes+4*row,quads+4*input);
 int tv=d.sign*(action(row,d.alpha,target,32*120,d.beta*120+d.pair,nullptr,cg2)-action(row,d.beta,target,32*120,d.alpha*120+d.pair,nullptr,cg2));
 a[x]=av;t[x]=tv;atomicAdd(&r->checked,1u);if(av||tv)atomicAdd(&r->nonzero,1u);
 atomicMax(&r->max_candidate,unsigned(abs(av)));atomicMax(&r->max_target,unsigned(abs(tv)));if(av)atomicMin(&r->pivot,unsigned(x));
}
__global__ void residual(const int* a,const int* t,const Domain* domain,Result* r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COUNT||!domain[x%QUADS].sign)return;
 if(r->pivot>=COUNT){atomicAdd(&r->bad,1u);return;}int i=r->pivot;
 if(int64_t(a[i])*t[x]-int64_t(t[i])*a[x]){atomicAdd(&r->cross,1u);atomicMin(&r->second,unsigned(x));}
}
// Independent raw dense gamma contraction, without signed-permutation lookup tables.
__device__ int raw_bilinear(const int8_t* raw,const int* axes,int degree,int a,int b){int spin=b,sign=1;
 for(int j=degree-1;j>=0;--j){int next=-1,sg=0;for(int row=0;row<32;++row)if(raw[axes[j]*1024+row*32+spin]){next=row;sg=raw[axes[j]*1024+row*32+spin];}
 if(next<0)return 0;spin=next;sign*=sg*(axes[j]==0?-1:1);}
 return sign*raw[11264+a*32+spin];
}
__device__ int direct_canonical(const int8_t* raw,const int* axes,const int* v){int z=0;
 for(int omit=0;omit<4;++omit)if(axes[omit]<2){int forms[3],n=0;for(int j=0;j<4;++j)if(j!=omit)forms[n++]=axes[j];int sum=0;
 for(int a=0;a<4;++a)for(int b=0;b<4;++b)for(int c=0;c<4;++c)for(int d=0;d<4;++d){if(a==b||a==c||a==d||b==c||b==d||c==d)continue;
 int order[4]={a,b,c,d},sign=1;for(int j=0;j<4;++j)for(int k=j+1;k<4;++k)if(order[j]>order[k])sign=-sign;
 sum+=sign*raw[11264+v[a]*32+v[b]]*raw_bilinear(raw,forms,3,v[c],v[d]);}
 z+=(omit%2?-1:1)*(sum/4);}return z;
}
__device__ int direct_action(const int8_t* raw,const Step* target,const int* axes,int alpha,int input){int z=0;
 for(int i=0;i<4;++i)for(int j=i+1;j<4;++j){int rest[2],n=0;for(int k=0;k<4;++k)if(k!=i&&k!=j)rest[n++]=k;
 int order[4]={i,j,rest[0],rest[1]},sign=-1;for(int k=0;k<4;++k)for(int l=k+1;l<4;++l)if(order[k]>order[l])sign=-sign;
 int gam[2]={axes[i],axes[j]};auto v=target[pair(axes[rest[0]],axes[rest[1]])*32*120+input];
 if(v.sign)z+=sign*v.sign*raw_bilinear(raw,gam,2,alpha,v.to);}return z;
}
__global__ void witnesses(const int8_t* raw,const Step* target,const int* a,const int* t,const Domain* domain,const int* quads,const int* axes,Result* r){
 int k=threadIdx.x;if(k>=2)return;unsigned index=k?r->second:r->pivot;if(index>=COUNT){atomicAdd(&r->bad,1u);return;}
 auto& w=r->witness[k];int row=index/QUADS,input=index%QUADS;auto d=domain[input];
 for(int j=0;j<4;++j){w.axes[j]=axes[4*row+j];w.spinors[j]=quads[4*input+j];}
 w.domain[0]=d.alpha;w.domain[1]=d.beta;w.domain[2]=d.pair;w.domain[3]=d.sign;w.candidate=a[index];w.target=t[index];
 w.direct_candidate=direct_canonical(raw,w.axes,w.spinors);
 w.direct_target=d.sign*(direct_action(raw,target,w.axes,d.alpha,d.beta*120+d.pair)-direct_action(raw,target,w.axes,d.beta,d.alpha*120+d.pair));
 if(w.candidate!=w.direct_candidate||w.target!=w.direct_target)atomicAdd(&r->bad,1u);
}
__global__ void finish(Result* r){auto a=r->witness[0],b=r->witness[1];r->determinant=int64_t(a.candidate)*b.target-int64_t(a.target)*b.candidate;
 if(!r->determinant||r->eligible!=25180||r->checked!=330*25180||!r->cross)++r->bad;
}
}
int main(int argc,char** argv){using namespace th28cert;try{
 if(argc!=5)throw std::runtime_error("usage: theta28 BASIS.bin THETA29.bin NULL_BASIS.bin OUTPUT.json");
 auto read=[&](const char* path,const char* header,size_t offset,size_t bytes){std::ifstream in(path,std::ios::binary);char magic[8];in.read(magic,8);if(!in||std::string(magic,8)!=header)throw std::runtime_error("input header");std::vector<char> data(bytes);in.seekg(offset);in.read(data.data(),bytes);if(!in)throw std::runtime_error("input read");return data;};
 auto hg=read(argv[1],"H1760MJ1",16392,12288),ht=read(argv[2],"TH29EXT1",8+(theta29::CELLS+165*theta29::TRIPLES+2*theta29::JOINS)*8,theta29::JOINS*8),hn=read(argv[3],"NULLQH01",8,512*4);
 auto* g=alloc<int8_t>(12288);auto* target=alloc<Step>(theta29::JOINS);auto* n=alloc<int>(512);
 ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(target,ht.data(),ht.size(),cudaMemcpyHostToDevice));ck(cudaMemcpy(n,hn.data(),hn.size(),cudaMemcpyHostToDevice));
 auto* steps=alloc<Step>(352);auto* stats=alloc<full_susy::Stats>(1);auto* r=alloc<Result>(1);Result initial{};initial.pivot=initial.second=COUNT;ck(cudaMemcpy(r,&initial,sizeof(initial),cudaMemcpyHostToDevice));
 auto* lookup=alloc<int>(32);ck(cudaMemset(lookup,255,128));auto* radial=alloc<Step>(16);auto* domain=alloc<Domain>(QUADS);auto* quads=alloc<int>(4*QUADS);auto* axes=alloc<int>(4*ROWS);
 auto* cg2=alloc<Step>(55*32);auto* cg3=alloc<Step>(165*32);auto* a=alloc<int>(COUNT);auto* t=alloc<int>(COUNT);
 full_susy::steps<<<4,256>>>(g,g+11264,steps,stats);cg<<<7,256>>>(steps,g+11264,cg2,2);cg3_build<<<21,256>>>(steps,g+11264,cg3);
 radical_map<<<1,32>>>(n,lookup,radial,r);domains<<<(QUADS+255)/256,256>>>(lookup,radial,domain,quads,axes,r);
 dense<<<(COUNT+255)/256,256>>>(g+11264,cg3,cg2,target,domain,quads,axes,a,t,r);residual<<<(COUNT+255)/256,256>>>(a,t,domain,r);
 witnesses<<<1,2>>>(g,target,a,t,domain,quads,axes,r);finish<<<1,1>>>(r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
 Result h{};full_susy::Stats hs{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&hs,stats,sizeof(hs),cudaMemcpyDeviceToHost));
 bool pass=!h.bad&&!hs.bad;printf("passed=%d bad=%u basis=%u checked=%u residuals=%u determinant=%lld\n",pass,h.bad,hs.bad,h.checked,h.cross,(long long)h.determinant);
 std::ofstream report(argv[4]);report<<"{\"schema\":\"scalar-theta28-ambient-obstruction-v1\",\"passed\":"<<(pass?"true":"false")<<",\"checked\":"<<h.checked<<",\"eligible\":"<<h.eligible<<",\"cross_residuals\":"<<h.cross<<",\"max_candidate\":"<<h.max_candidate<<",\"max_target\":"<<h.max_target<<",\"determinant\":"<<h.determinant<<",\"witnesses\":[";
 for(int k=0;k<2;++k){auto& w=h.witness[k];if(k)report<<",";report<<"{\"axes\":[";for(int j=0;j<4;++j){if(j)report<<",";report<<w.axes[j];}report<<"],\"spinors\":[";for(int j=0;j<4;++j){if(j)report<<",";report<<w.spinors[j];}report<<"],\"domain\":[";for(int j=0;j<4;++j){if(j)report<<",";report<<w.domain[j];}report<<"],\"candidate\":"<<w.candidate<<",\"target\":"<<w.target<<",\"direct_candidate\":"<<w.direct_candidate<<",\"direct_target\":"<<w.direct_target<<"}";}
 report<<"]}\n";report.close();std::ofstream payload(std::string(argv[4])+".bin",std::ios::binary);payload.write("TH28OBS1",8);payload.write(reinterpret_cast<const char*>(&h),sizeof(h));payload.close();if(!report||!payload)throw std::runtime_error("output write");ck(cudaDeviceReset());return pass?0:1;
 }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
