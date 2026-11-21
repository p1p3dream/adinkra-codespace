// Replay the known light-cone transformations in the pinned component basis.
#define main embedded_null_arrow_main
#include "physical_null_graviton_arrow.cu"
#undef main
namespace full_susy {
constexpr int CELLS=16384, MAPS=32*CELLS;
struct Step {int to,sign;};
struct Stats {unsigned bad,reconstruction_bad,metric_join_bad,bf_nonzero,fb_nonzero,
    closure_bad[2],mutation_bad[2],max_bf,max_fb,translation_rank[3];int translation[1024];};
__device__ unsigned powmod(unsigned a,unsigned e,unsigned p){unsigned v=1;
    while(e){if(e&1)v=uint64_t(v)*a%p;a=uint64_t(a)*a%p;e>>=1;}return v;}
__global__ void translation_rank(Stats*r){unsigned lane=threadIdx.x,prime=blockIdx.x==0?1073741783u:blockIdx.x==1?1073741723u:1073741719u;
    __shared__ unsigned a[1024],rank,pivot,inv,factor[32];int value=r->translation[lane];a[lane]=value<0?prime+value:value;
    if(!lane)rank=0;__syncthreads();unsigned row=lane/32,col=lane%32;
    for(unsigned j=0;j<32;++j){if(!lane){pivot=rank;while(pivot<32&&!a[pivot*32+j])++pivot;}__syncthreads();
        if(pivot==32){__syncthreads();continue;}
        if(row==0){unsigned t=a[rank*32+col];a[rank*32+col]=a[pivot*32+col];a[pivot*32+col]=t;}__syncthreads();
        if(!lane)inv=powmod(a[rank*32+j],prime-2,prime);__syncthreads();
        if(!col)factor[row]=uint64_t(a[row*32+j])*inv%prime;__syncthreads();
        if(row>rank&&col>=j)a[lane]=(uint64_t(a[lane])+prime-uint64_t(factor[row])*a[rank*32+col]%prime)%prime;
        __syncthreads();if(!lane)++rank;__syncthreads();}
    if(!lane)r->translation_rank[blockIdx.x]=rank;
}
__device__ Step word(const Step*g,const int*axes,int length,int col){Step out{col,1};
    for(int i=length-1;i>=0;--i){auto z=g[axes[i]*32+out.to];out.to=z.to;out.sign*=z.sign;}return out;}
__global__ void steps(const int8_t*g,const int8_t*c,Step*s,Stats*r){int x=threadIdx.x+blockIdx.x*blockDim.x;
    if(x<352){int a=x/32,col=x%32,count=0;Step v{};for(int i=0;i<32;++i)if(g[a*1024+i*32+col]){v={i,g[a*1024+i*32+col]};++count;}
        if(count!=1)atomicAdd(&r->bad,1u);s[x]=v;}
    if(x<1024){int row=x/32,col=x%32,z=0;for(int i=0;i<32;++i)z+=c[row*32+i]*(g[i*32+col]+g[1024+i*32+col]);r->translation[x]=z;}
}
__device__ int pair_bilinear(const Step*g,const int8_t*c,const int*r,int a,int b,int vector,int alpha,int col){
    int z=0,axes[2]={a,b};for(int s=0;s<32;++s){int v=r[(231+vector*32+s)*256+128+col];
        if(v){auto t=word(g,axes,2,s);z+=t.sign*c[alpha*32+t.to]*v;}}return z;}
__global__ void boson_maps(const Step*g,const int8_t*c,const int*r,const int*hmap,int*bf,Stats*s){
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=MAPS)return;int alpha=x/CELLS,row=(x%CELLS)/128,col=x%128,z;
    if(row<44)z=hmap[row*4096+alpha*128+col];
    else{int a,b,d;null_arrow::triple(row-44,a,b,d,2);
        z=-pair_bilinear(g,c,r,a,b,d,alpha,col)+pair_bilinear(g,c,r,a,d,b,alpha,col)-pair_bilinear(g,c,r,b,d,a,alpha,col);}
    bf[x]=z;if(z)atomicAdd(&s->bf_nonzero,1u);atomicMax(&s->max_bf,unsigned(abs(z)));
}
// Ambient six-times fermion-from-boson map, only transverse output vectors.
__global__ void fermion_ambient(const Step*g,const int*r,int*ambient){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=32*288*128)return;int col=x%128,row=(x/128)%288,alpha=x/(288*128),axis=row/32+2,spin=row%32,z=0;
    if(col<44){for(int j=2;j<11;++j){int value=r[null_arrow::symidx(axis,j)*256+col];if(!value)continue;
        for(int t=0;t<2;++t){int axes[2]={t,j};auto v=word(g,axes,2,alpha);if(v.to==spin)z-=3*value*v.sign;}}}
    else{int a,b,c;null_arrow::triple(col-44,a,b,c,2);
        for(int t=0;t<2;++t){int axes[5]={axis,t,a,b,c};auto v=word(g,axes,5,alpha);if(v.to==spin)z+=v.sign;
            int quad[4]={t,a,b,c},pos=-1;for(int k=1;k<4;++k)if(quad[k]==axis)pos=k;
            if(pos>=0){int rest[3],n=0;for(int k=0;k<4;++k)if(k!=pos)rest[n++]=quad[k];auto w=word(g,rest,3,alpha);
                if(w.to==spin)z+=(pos&1?3:-3)*w.sign;}}}
    ambient[x]=z;
}
__global__ void reduce_fermions(const int*ambient,const int*selector,int*fb,Stats*r){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=MAPS)return;int alpha=x/CELLS,row=(x%CELLS)/128,col=x%128;
    int ambient_row=(row/16)*32+selector[row%16];int z=ambient[(alpha*288+ambient_row)*128+col];fb[x]=z;
    if(z)atomicAdd(&r->fb_nonzero,1u);atomicMax(&r->max_fb,unsigned(abs(z)));
}
__global__ void reconstruct(const int*ambient,const int*fb,const int*r,Stats*s){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=32*288*128)return;int col=x%128,row=(x/128)%288,alpha=x/(288*128),z=0;
    for(int j=0;j<128;++j){int value=r[(231+64+row)*256+128+j];if(value)z+=value*fb[alpha*CELLS+j*128+col];}
    if(z!=ambient[x])atomicAdd(&s->reconstruction_bad,1u);
}
// Integer tiled GEMM for every charge pair and both parity blocks.
__global__ void closure(const int*bf,const int*fb,const Stats*s,unsigned*bad,int pair_offset=0){
    int pair=blockIdx.y+pair_offset,a=0;while(pair>=32-a){pair-=32-a;++a;}int b=a+pair;
    int tx=threadIdx.x,ty=threadIdx.y,row=(blockIdx.x/8)*16+ty,col=(blockIdx.x%8)*16+tx;
    const int*l=blockIdx.z?fb:bf,*r=blockIdx.z?bf:fb;
    __shared__ int la[16][16],lb[16][16],ra[16][16],rb[16][16];long long z=0;
    for(int k=0;k<128;k+=16){la[ty][tx]=l[a*CELLS+row*128+k+tx];lb[ty][tx]=l[b*CELLS+row*128+k+tx];
        ra[ty][tx]=r[a*CELLS+(k+ty)*128+col];rb[ty][tx]=r[b*CELLS+(k+ty)*128+col];__syncthreads();
        for(int j=0;j<16;++j)z+=int64_t(la[ty][j])*rb[j][tx]+int64_t(lb[ty][j])*ra[j][tx];__syncthreads();}
    if(z!=12*s->translation[a*32+b]*int(row==col))atomicAdd(bad+blockIdx.z,1u);
}
__global__ void flip_flux(int*fb){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<MAPS&&x%128>=44)fb[x]=-fb[x];}
}
#ifndef PHYSICAL_NULL_SUSY_LIBRARY
int main(int argc,char**argv){using namespace full_susy;try{
    bool smoke=argc==5&&std::string(argv[4])=="--race-smoke";
    if(argc!=4&&!smoke)throw std::runtime_error("usage: physical_null_susy BASIS.bin NULL_REPS.bin OUTPUT.json [--race-smoke]");
    std::ifstream basis(argv[1],std::ios::binary|std::ios::ate);if(!basis||basis.tellg()!=28680)throw std::runtime_error("basis size");
    char magic[8];basis.seekg(0);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis magic");
    basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    std::ifstream reps(argv[2],std::ios::binary);reps.read(magic,8);if(std::string(magic,8)!="NULLQH01")throw std::runtime_error("representative header");
    reps.seekg(8+512*4);int selector[16];reps.read((char*)selector,sizeof(selector));std::vector<int>hr(583*256),hh(44*4096);
    reps.read((char*)hr.data(),hr.size()*4);reps.read((char*)hh.data(),hh.size()*4);if(!reps)throw std::runtime_error("representative read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*c=g+11264;
    auto*r=alloc<int>(hr.size());ck(cudaMemcpy(r,hr.data(),hr.size()*4,cudaMemcpyHostToDevice));
    auto*hmap=alloc<int>(hh.size());ck(cudaMemcpy(hmap,hh.data(),hh.size()*4,cudaMemcpyHostToDevice));auto*sel=alloc<int>(16);
    ck(cudaMemcpy(sel,selector,sizeof(selector),cudaMemcpyHostToDevice));auto*s=alloc<Stats>(1);auto*st=alloc<Step>(352);
    auto*bf=alloc<int>(MAPS),*fb=alloc<int>(MAPS),*ambient=alloc<int>(32*288*128),*mutated=alloc<int>(MAPS);
    steps<<<4,256>>>(g,c,st,s);translation_rank<<<3,1024>>>(s);boson_maps<<<MAPS/256,256>>>(st,c,r,hmap,bf,s);
    fermion_ambient<<<32*288*128/256,256>>>(st,r,ambient);reduce_fermions<<<MAPS/256,256>>>(ambient,sel,fb,s);
    reconstruct<<<32*288*128/256,256>>>(ambient,fb,r,s);
    closure<<<dim3(64,smoke?2:528,2),dim3(16,16)>>>(bf,fb,s,s->closure_bad);
    if(smoke)closure<<<dim3(64,1,2),dim3(16,16)>>>(bf,fb,s,s->closure_bad,527);
    ck(cudaMemcpy(mutated,fb,MAPS*4,cudaMemcpyDeviceToDevice));flip_flux<<<MAPS/256,256>>>(mutated);
    closure<<<dim3(64,smoke?2:528,2),dim3(16,16)>>>(bf,mutated,s,s->mutation_bad);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
    Stats result{};ck(cudaMemcpy(&result,s,sizeof(result),cudaMemcpyDeviceToHost));
    printf("reconstruction_bad=%u closure_bad=%u,%u mutation=%u,%u\n",result.reconstruction_bad,result.closure_bad[0],result.closure_bad[1],result.mutation_bad[0],result.mutation_bad[1]);
    if(result.bad||result.reconstruction_bad||result.closure_bad[0]||result.closure_bad[1]||!result.mutation_bad[0]||!result.mutation_bad[1])throw std::runtime_error("closure gate failed");
    for(int j=0;j<3;++j)if(result.translation_rank[j]!=16)throw std::runtime_error("translation rank gate");
    std::vector<int>hb(MAPS),hf(MAPS);ck(cudaMemcpy(hb.data(),bf,MAPS*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hf.data(),fb,MAPS*4,cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[3])+".bin",std::ios::binary);payload.write("NULLSUS1",8);payload.write((char*)hb.data(),MAPS*4);payload.write((char*)hf.data(),MAPS*4);
    payload.write((char*)result.translation,4096);payload.close();if(!payload)throw std::runtime_error("payload write");
    std::ofstream out(std::string(argv[3])+".tmp");out<<"{\"schema\":\"physical-null-susy-closure-v1\",\"passed\":true,\"supercharges\":32,"
      "\"boson_dimension\":128,\"fermion_dimension\":128,\"racecheck_smoke\":"<<(smoke?"true":"false")<<",\"unordered_charge_pairs\":"<<(smoke?3:528)<<",\"closure_entries_per_parity\":"<<(smoke?49152:8650752)<<","
      "\"closure_residuals\":[0,0],\"translation_rank_three_primes\":[16,16,16],\"reverse_ambient_reconstruction_residuals\":0,\"BF_nonzeros\":"<<result.bf_nonzero<<",\"six_FB_nonzeros\":"<<result.fb_nonzero<<","
      "\"max_abs_BF\":"<<result.max_bf<<",\"max_abs_six_FB\":"<<result.max_fb<<",\"wrong_flux_sign_residuals\":["<<result.mutation_bad[0]<<","<<result.mutation_bad[1]<<"],"
      "\"closure_identity\":\"BF_a FB_b+BF_b FB_a=FB_a BF_b+FB_b BF_a=2(C slash(p))_ab I\","
      "\"coefficient_arithmetic\":\"CUDA exact integers, reverse maps stored with denominator 6\","
      "\"scope\":\"All physical reduced supercharge maps at the pinned nonzero null momentum in the explicit component representative basis. This replays known on-shell formulas, not off-shell closure.\",\"off_shell_irreducibility_proven\":false}\n";
    out.close();if(!out||std::rename((std::string(argv[3])+".tmp").c_str(),argv[3]))throw std::runtime_error("report write");
    ck(cudaFree(g));ck(cudaFree(r));ck(cudaFree(hmap));ck(cudaFree(sel));ck(cudaFree(s));ck(cudaFree(st));ck(cudaFree(bf));ck(cudaFree(fb));ck(cudaFree(ambient));ck(cudaFree(mutated));return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
#endif
