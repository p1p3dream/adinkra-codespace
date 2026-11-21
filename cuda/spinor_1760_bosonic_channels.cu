// Exact minuscule inventory and nonzero tensor-map witnesses for 429 and 4290.
#define main embedded_null_arrow_main
#include "physical_null_graviton_arrow.cu"
#undef main
namespace channels {
struct Step {int to,sign;};
struct Data {unsigned bad,count,dimension_sum,z_bad,z_nonzeros,trace_bad[2],hook_bad[2],map_nonzeros[2];
    unsigned dimensions[32];int weights[32][5];Step g[352];int z[2112];};
__device__ uint64_t gcd(uint64_t a,uint64_t b){while(b){auto t=a%b;a=b;b=t;}return a;}
__device__ void fraction(uint64_t a,uint64_t b,uint64_t&n,uint64_t&d,unsigned&bad){auto t=gcd(a,b);a/=t;b/=t;t=gcd(a,d);a/=t;d/=t;t=gcd(b,n);b/=t;n/=t;
    if(n>UINT64_MAX/a||d>UINT64_MAX/b){++bad;return;}n*=a;d*=b;}
__global__ void inventory(Data*r){int k=threadIdx.x;if(k>=32)return;int w[5],rho[5]={9,7,5,3,1},l[5];
    for(int a=0;a<5;++a)w[a]=(a?1:5)+((k&(1<<a))?-1:1);
    for(int a=0;a<4;++a)if(w[a]<w[a+1])return;if(w[4]<0)return;uint64_t n=1,d=1;unsigned bad=0;
    for(int a=0;a<5;++a){r->weights[k][a]=w[a];l[a]=w[a]+rho[a];fraction(l[a],rho[a],n,d,bad);}
    for(int a=0;a<5;++a)for(int b=a+1;b<5;++b)fraction(l[a]*l[a]-l[b]*l[b],rho[a]*rho[a]-rho[b]*rho[b],n,d,bad);
    if(d!=1||bad)atomicAdd(&r->bad,1u);r->dimensions[k]=n;atomicAdd(&r->dimension_sum,unsigned(n));atomicAdd(&r->count,1u);
}
__global__ void steps(const int8_t*g,Data*d){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=352)return;int a=x/32,col=x%32,count=0;
    for(int row=0;row<32;++row)if(g[a*1024+row*32+col]){d->g[x]={row,g[a*1024+row*32+col]};++count;}if(count!=1)atomicAdd(&d->bad,1u);}
__device__ Step word(const Data*d,const int*axes,int n,int f,bool lower=true){Step z{f,1};
    for(int i=n-1;i>=0;--i){auto v=d->g[axes[i]*32+z.to];z.to=v.to;z.sign*=v.sign*(lower&&axes[i]==0?-1:1);}return z;}
// Z_num = 13 P_1760 applied to the symmetric (0,0), spinor-0 column.
__global__ void source(Data*d){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=2112)return;int u,v;null_arrow::sympair(x/32,u,v);int t=x%32;
    int z=13*int(u==0&&v==0&&t==0)+int(u==v&&t==0)*(u?1:-1);
    if(v==0){int axes[2]={u,0};auto a=word(d,axes,2,0,false);if(a.to==t)z-=(u?1:-1)*a.sign;}
    if(u==0){int axes[2]={v,0};auto a=word(d,axes,2,0,false);if(a.to==t)z-=(v?1:-1)*a.sign;}
    d->z[x]=z;if(z)atomicAdd(&d->z_nonzeros,1u);
}
__global__ void source_checks(Data*d){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=352)return;int b=x/32,t=x%32,z=0;
    for(int a=0;a<11;++a)for(int f=0;f<32;++f){auto g=d->g[a*32+f];if(g.to==t)z+=g.sign*d->z[null_arrow::symidx(a,b)*32+f];}
    if(z)atomicAdd(&d->z_bad,1u);if(x<32){int tr=0;for(int a=0;a<11;++a)tr+=(a?1:-1)*d->z[null_arrow::symidx(a,a)*32+x];if(tr)atomicAdd(&d->z_bad,1u);}
}
__device__ int choose(int n,int k){int z=1;for(int j=1;j<=k;++j)z=z*(n-j+1)/j;return z;}
__device__ void combination(int index,int p,int*b){int next=0;for(int j=0;j<p;++j){while(index>=choose(10-next,p-j-1)){index-=choose(10-next,p-j-1);++next;}b[j]=next++;}}
__device__ int map(const Data*d,const int8_t*c,int a,const int*b,int p,int alpha){
    for(int i=0;i<p;++i)for(int j=i+1;j<p;++j)if(b[i]==b[j])return 0;int z=0;
    for(int i=0;i<p;++i){int axes[5],n=0;for(int j=0;j<p;++j)if(i!=j)axes[n++]=b[j];
        for(int f=0;f<32;++f){int value=d->z[null_arrow::symidx(a,b[i])*32+f];if(value){auto w=word(d,axes,n,f);z+=(i&1?-1:1)*c[alpha*32+w.to]*w.sign*value;}}}return z;
}
__global__ void evaluate(Data*d,const int8_t*c,int*out,int p,int id){int x=blockIdx.x*blockDim.x+threadIdx.x,n=choose(11,p);
    if(x>=32*11*n)return;int alpha=x/(11*n),a=(x/n)%11,b[6];combination(x%n,p,b);int z=map(d,c,a,b,p,alpha);out[x]=z;if(z)atomicAdd(d->map_nonzeros+id,1u);
}
__global__ void identities(Data*d,const int8_t*c,int p,int id){int x=blockIdx.x*blockDim.x+threadIdx.x,n=choose(11,p-1),m=choose(11,p+1);
    if(x<32*n){int alpha=x/n,tail[5],b[6],z=0;combination(x%n,p-1,tail);for(int j=1;j<p;++j)b[j]=tail[j-1];
        for(int a=0;a<11;++a){b[0]=a;z+=(a?1:-1)*map(d,c,a,b,p,alpha);}if(z)atomicAdd(d->trace_bad+id,1u);}
    if(x<32*m){int alpha=x/m,all[6],b[5],z=0;combination(x%m,p+1,all);for(int i=0;i<=p;++i){int n=0;for(int j=0;j<=p;++j)if(j!=i)b[n++]=all[j];
        z+=(i&1?-1:1)*map(d,c,all[i],b,p,alpha);}if(z)atomicAdd(d->hook_bad+id,1u);}
}
}
int main(int argc,char**argv){using namespace channels;try{if(argc!=3)throw std::runtime_error("usage: bosonic_channels BASIS.bin OUTPUT.json");
    std::ifstream in(argv[1],std::ios::binary);in.seekg(16392);std::vector<int8_t>hg(12288);in.read((char*)hg.data(),hg.size());if(!in)throw std::runtime_error("basis read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*d=alloc<Data>(1);auto*m2=alloc<int>(32*605),*m5=alloc<int>(32*5082);
    inventory<<<1,32>>>(d);steps<<<2,256>>>(g,d);source<<<9,256>>>(d);source_checks<<<2,256>>>(d);
    evaluate<<<(32*605+255)/256,256>>>(d,g+11264,m2,2,0);evaluate<<<(32*5082+255)/256,256>>>(d,g+11264,m5,5,1);
    identities<<<(32*165+255)/256,256>>>(d,g+11264,2,0);identities<<<(32*462+255)/256,256>>>(d,g+11264,5,1);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
    Data h{};ck(cudaMemcpy(&h,d,sizeof(h),cudaMemcpyDeviceToHost));printf("count=%u sum=%u Zbad=%u traces=%u,%u hooks=%u,%u nonzeros=%u,%u\n",h.count,h.dimension_sum,h.z_bad,h.trace_bad[0],h.trace_bad[1],h.hook_bad[0],h.hook_bad[1],h.map_nonzeros[0],h.map_nonzeros[1]);
    if(h.bad||h.count!=10||h.dimension_sum!=56320||h.z_bad||!h.z_nonzeros||h.trace_bad[0]||h.trace_bad[1]||h.hook_bad[0]||h.hook_bad[1]||!h.map_nonzeros[0]||!h.map_nonzeros[1])throw std::runtime_error("channel gate");
    std::vector<int>a(32*605),b(32*5082);ck(cudaMemcpy(a.data(),m2,a.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(b.data(),m5,b.size()*4,cudaMemcpyDeviceToHost));
    std::ofstream data(std::string(argv[2])+".bin",std::ios::binary);data.write("Z1760CG1",8);data.write((char*)h.z,sizeof(h.z));data.write((char*)a.data(),a.size()*4);data.write((char*)b.data(),b.size()*4);data.close();
    std::ofstream out(std::string(argv[2])+".tmp");out<<"{\"schema\":\"spinor-1760-bosonic-channels-v1\",\"passed\":true,\"tensor_dimension\":56320,\"summands\":[";bool first=true;
    for(int k=0;k<32;++k)if(h.dimensions[k]){out<<(first?"":",")<<"{\"highest_doubled\":[";first=false;for(int j=0;j<5;++j)out<<(j?",":"")<<h.weights[k][j];out<<"],\"dimension\":"<<h.dimensions[k]<<",\"multiplicity\":1}";}
    out<<"],\"source_projector_column\":[0,0,0],\"source_gamma_and_trace_residuals\":0,\"hook_and_trace_residuals\":[0,0],\"nonzero_map_entries\":["<<h.map_nonzeros[0]<<","<<h.map_nonzeros[1]<<"],"
      "\"boundary\":\"Complete minuscule tensor-product inventory plus explicit nonzero 429/4290 Lorentz-map witnesses. Not SUSY closure, auxiliary-field dynamics, or an off-shell construction.\"}\n";
    out.close();if(!data||!out||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("output write");ck(cudaFree(g));ck(cudaFree(d));ck(cudaFree(m2));ck(cudaFree(m5));return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
