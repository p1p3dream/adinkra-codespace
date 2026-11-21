// Gauge quotient before imposing Euler equations. No auxiliary completion assumed.
#define PHYSICAL_NULL_SUSY_LIBRARY
#include "physical_null_susy_closure.cu"
namespace defect {
constexpr int NB=175,NF=320;
struct Result {unsigned join_bad[2],boson_closure_bad,fermion_diagonal_nonzeros,
    max_diagonal,max_membership,rank_ferm[3],rank_bos[3],diagonal_ranks[32][3];};
__device__ void qp(int col,int&a,int&b){a=1;while(col>=11-a){col-=11-a;++a;}b=a+col;}
__device__ int hvalue(int col,int a,int b){if(a<1||b<1||col>=55)return 0;if(a>b){int t=a;a=b;b=t;}int i,j;qp(col,i,j);return i==a&&j==b;}
__device__ int bilinear(const full_susy::Step*g,const int8_t*c,const int*axes,int n,int alpha,int s,bool lower=true){
    auto v=full_susy::word(g,axes,n,s);int sign=v.sign;if(lower)for(int i=0;i<n;++i)if(axes[i]==0)sign=-sign;return sign*c[alpha*32+v.to];}
__device__ int bh(const full_susy::Step*g,const int8_t*c,int a,int b,int alpha,int v,int spin){
    int z=0;if(v==a)z+=bilinear(g,c,&b,1,alpha,spin);if(v==b)z+=bilinear(g,c,&a,1,alpha,spin);return z;}
__device__ int ba(const full_susy::Step*g,const int8_t*c,int a,int b,int d,int alpha,int v,int spin){
    int z=0,ab[2]={a,b},ad[2]={a,d},bd[2]={b,d};
    if(v==d)z-=bilinear(g,c,ab,2,alpha,spin);if(v==b)z+=bilinear(g,c,ad,2,alpha,spin);if(v==a)z-=bilinear(g,c,bd,2,alpha,spin);return z;}
__global__ void maps_bf(const full_susy::Step*g,const int8_t*c,int*bf){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*NB*NF)return;
    int alpha=x/(NB*NF),row=(x/NF)%NB,col=x%NF,v=col/32+1,spin=col%32,z=0;
    if(row<55){int a,b;qp(row,a,b);z=bh(g,c,a,b,alpha,v,spin)-(a==1)*bh(g,c,0,b,alpha,v,spin)-(b==1)*bh(g,c,a,0,alpha,v,spin);}
    else{int a,b,d;null_arrow::triple(row-55,a,b,d,1);z=ba(g,c,a,b,d,alpha,v,spin);
        if(a==1)z-=ba(g,c,0,b,d,alpha,v,spin);if(b==1)z+=ba(g,c,0,a,d,alpha,v,spin);if(d==1)z-=ba(g,c,0,a,b,alpha,v,spin);}
    bf[x]=z;
}
__device__ int reverse(const full_susy::Step*g,int axis,int spin,int col,int alpha){int z=0;
    if(col<55){for(int a=0;a<2;++a)for(int b=a+1;b<11;++b){int d=hvalue(col,axis,b)-(b<2)*hvalue(col,axis,a);if(!d)continue;
        int axes[2]={a,b};auto v=full_susy::word(g,axes,2,alpha);if(v.to==spin)z-=3*d*v.sign;}}
    else{int a,b,c;null_arrow::triple(col-55,a,b,c,1);for(int t=0;t<2;++t){if(a==t)continue;
        int axes[5]={axis,t,a,b,c};auto v=full_susy::word(g,axes,5,alpha);if(v.to==spin)z+=(axis?1:-1)*v.sign;
        int quad[4]={t,a,b,c},pos=-1;for(int j=0;j<4;++j)if(quad[j]==axis)pos=j;
        if(pos>=0){int rest[3],n=0;for(int j=0;j<4;++j)if(j!=pos)rest[n++]=quad[j];auto w=full_susy::word(g,rest,3,alpha);if(w.to==spin)z+=(pos&1?3:-3)*w.sign;}}}
    return z;
}
__global__ void maps_fb(const full_susy::Step*g,int*fb){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*NB*NF)return;
    int alpha=x/(NB*NF),row=(x/NB)%NF,col=x%NB,v=row/32+1,spin=row%32;
    fb[x]=reverse(g,v,spin,col,alpha)-(v==1)*reverse(g,0,spin,col,alpha);
}
__global__ void embeddings(const int*r,int*rb,int*rf){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<NB*128){int row=x/128,col=x%128,original;
        if(row<55){int a,b;qp(row,a,b);original=null_arrow::symidx(a,b);}
        else{int a,b,c;null_arrow::triple(row-55,a,b,c,1);original=66;bool found=false;
            for(int i=0;i<11&&!found;++i)for(int j=i+1;j<11&&!found;++j)for(int k=j+1;k<11;++k){if(i==a&&j==b&&k==c){found=true;break;}++original;}}
        rb[x]=r[original*256+col];}
    if(x<NF*128){int row=x/128,col=x%128;rf[x]=r[(231+32+row)*256+128+col];}
}
__global__ void join(const int*bf,const int*fb,const int*rb,const int*rf,const int*oldbf,const int*oldfb,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<32*NF*128){int alpha=x/(NF*128),row=(x/128)%NF,col=x%128,z=0,w=0;
        for(int k=0;k<NB;++k)if(rb[k*128+col])z+=fb[(alpha*NF+row)*NB+k]*rb[k*128+col];
        for(int k=0;k<128;++k)if(rf[row*128+k])w+=rf[row*128+k]*oldfb[(alpha*128+k)*128+col];if(z!=w)atomicAdd(r->join_bad+1,1u);}
    if(x<32*NB*128){int alpha=x/(NB*128),row=(x/128)%NB,col=x%128,z=0,w=0;
        for(int k=0;k<NF;++k)if(rf[k*128+col])z+=bf[(alpha*NB+row)*NF+k]*rf[k*128+col];
        for(int k=0;k<128;++k)if(rb[row*128+k])w+=rb[row*128+k]*oldbf[(alpha*128+k)*128+col];if(z!=w)atomicAdd(r->join_bad,1u);}
}
__global__ void membership(const int*fb,const int*rf,const int*sel,int*m,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=32*NF*NB)return;
    int alpha=x/(NF*NB),row=(x/NB)%NF,col=x%NB,z=fb[x];for(int k=0;k<128;++k)if(rf[row*128+k]){
        int selected=(k/16+1)*32+sel[k%16];z-=rf[row*128+k]*fb[(alpha*NF+selected)*NB+col];}
    m[x]=z;atomicMax(&r->max_membership,unsigned(abs(z)));
}
__global__ void boson_closure(const int*bf,const int*fb,const full_susy::Stats*s,Result*r){int pair=blockIdx.y,a=0;while(pair>=32-a){pair-=32-a;++a;}int b=a+pair;
    int tx=threadIdx.x,ty=threadIdx.y,row=(blockIdx.x/11)*16+ty,col=(blockIdx.x%11)*16+tx;
    __shared__ int la[16][16],lb[16][16],ra[16][16],rb[16][16];int64_t z=0;
    for(int k=0;k<NF;k+=16){la[ty][tx]=row<NB?bf[(a*NB+row)*NF+k+tx]:0;lb[ty][tx]=row<NB?bf[(b*NB+row)*NF+k+tx]:0;
        ra[ty][tx]=col<NB?fb[(a*NF+k+ty)*NB+col]:0;rb[ty][tx]=col<NB?fb[(b*NF+k+ty)*NB+col]:0;__syncthreads();
        for(int j=0;j<16;++j)z+=int64_t(la[ty][j])*rb[j][tx]+int64_t(lb[ty][j])*ra[j][tx];__syncthreads();}
    if(row<NB&&col<NB&&z!=12*s->translation[a*32+b]*int(row==col))atomicAdd(&r->boson_closure_bad,1u);
}
__global__ void diagonal_closure(const int*bf,const int*fb,const full_susy::Stats*s,int*d,Result*r){int a=blockIdx.y;
    int tx=threadIdx.x,ty=threadIdx.y,row=(blockIdx.x/20)*16+ty,col=(blockIdx.x%20)*16+tx;
    __shared__ int left[16][16],right[16][16];int z=0;
    for(int k=0;k<NB;k+=16){left[ty][tx]=k+tx<NB?fb[(a*NF+row)*NB+k+tx]:0;right[ty][tx]=k+ty<NB?bf[(a*NB+k+ty)*NF+col]:0;__syncthreads();
        for(int j=0;j<16;++j)z+=2*left[ty][j]*right[j][tx];__syncthreads();}
    z-=12*s->translation[a*32+a]*int(row==col);d[(a*NF+row)*NF+col]=z;
    if(z)atomicAdd(&r->fermion_diagonal_nonzeros,1u);atomicMax(&r->max_diagonal,unsigned(abs(z)));
}
__global__ void gram(const int*a,int64_t*g,int rows,int cols){int tx=threadIdx.x,ty=threadIdx.y;
    int row=blockIdx.y*16+ty,col=blockIdx.x*16+tx;__shared__ int left[16][16],right[16][16];int64_t z=0;
    for(int k=0;k<rows;k+=16){left[ty][tx]=k+tx<rows&&row<cols?a[(k+tx)*cols+row]:0;
        right[ty][tx]=k+ty<rows&&col<cols?a[(k+ty)*cols+col]:0;__syncthreads();
        for(int j=0;j<16;++j)z+=int64_t(left[ty][j])*right[j][tx];__syncthreads();}
    if(row<cols&&col<cols)g[row*cols+col]=z;
}
__global__ void rank(const int64_t*g,unsigned*workspace,unsigned*out,int n){unsigned lane=threadIdx.x,p=blockIdx.x==0?1073741783u:blockIdx.x==1?1073741723u:1073741719u;
    auto*a=workspace+blockIdx.x*n*n;__shared__ unsigned count,pivot,inv,factors[320];
    for(int x=lane;x<n*n;x+=blockDim.x){int64_t v=g[x]%int64_t(p);a[x]=v<0?v+p:v;}if(!lane)count=0;__syncthreads();
    for(int j=0;j<n;++j){if(!lane){pivot=count;while(pivot<unsigned(n)&&!a[pivot*n+j])++pivot;}__syncthreads();if(pivot==unsigned(n)){__syncthreads();continue;}
        for(int k=lane;k<n;k+=blockDim.x){unsigned v=a[count*n+k];a[count*n+k]=a[pivot*n+k];a[pivot*n+k]=v;}__syncthreads();
        if(!lane)inv=full_susy::powmod(a[count*n+j],p-2,p);__syncthreads();
        for(int row=lane;row<n;row+=blockDim.x)factors[row]=uint64_t(a[row*n+j])*inv%p;__syncthreads();
        for(int x=lane;x<n*n;x+=blockDim.x){int row=x/n,col=x%n;if(row>int(count)&&col>=j&&factors[row])a[x]=(uint64_t(a[x])+p-uint64_t(factors[row])*a[count*n+col]%p)%p;}
        __syncthreads();if(!lane)++count;__syncthreads();}if(!lane)out[blockIdx.x]=count;
}
__global__ void rank_diagonals(const int*g,unsigned*workspace,Result*r){unsigned lane=threadIdx.x,which=blockIdx.x/3,pi=blockIdx.x%3;
    unsigned p=pi==0?1073741783u:pi==1?1073741723u:1073741719u;auto*a=workspace+blockIdx.x*NF*NF;
    __shared__ unsigned count,pivot,inv,factors[NF];
    for(int x=lane;x<NF*NF;x+=blockDim.x){int v=g[which*NF*NF+x];a[x]=v<0?int64_t(v)+p:v;}if(!lane)count=0;__syncthreads();
    for(int j=0;j<NF;++j){if(!lane){pivot=count;while(pivot<NF&&!a[pivot*NF+j])++pivot;}__syncthreads();if(pivot==NF){__syncthreads();continue;}
        for(int k=lane;k<NF;k+=blockDim.x){unsigned v=a[count*NF+k];a[count*NF+k]=a[pivot*NF+k];a[pivot*NF+k]=v;}__syncthreads();
        if(!lane)inv=full_susy::powmod(a[count*NF+j],p-2,p);__syncthreads();
        for(int row=lane;row<NF;row+=blockDim.x)factors[row]=uint64_t(a[row*NF+j])*inv%p;__syncthreads();
        for(int x=lane;x<NF*NF;x+=blockDim.x){int row=x/NF,col=x%NF;if(row>int(count)&&col>=j&&factors[row])a[x]=(uint64_t(a[x])+p-uint64_t(factors[row])*a[count*NF+col]%p)%p;}
        __syncthreads();if(!lane)++count;__syncthreads();}if(!lane)r->diagonal_ranks[which][pi]=count;
}
}
#ifndef NULL_OFFSHELL_DEFECT_LIBRARY
int main(int argc,char**argv){using namespace defect;try{if(argc!=5)throw std::runtime_error("usage: null_offshell BASIS.bin REPS.bin SUSY.bin OUTPUT.json");
    std::ifstream in(argv[1],std::ios::binary);in.seekg(16392);std::vector<int8_t>hg(12288);in.read((char*)hg.data(),hg.size());if(!in)throw std::runtime_error("basis read");
    std::ifstream ri(argv[2],std::ios::binary);ri.seekg(2056);int selector[16];ri.read((char*)selector,64);std::vector<int>hr(583*256);ri.read((char*)hr.data(),hr.size()*4);if(!ri)throw std::runtime_error("representatives read");
    std::ifstream si(argv[3],std::ios::binary);char magic[8];si.read(magic,8);if(std::string(magic,8)!="NULLSUS1")throw std::runtime_error("SUSY header");
    std::vector<int>hb(32*16384),hf(hb.size());si.read((char*)hb.data(),hb.size()*4);si.read((char*)hf.data(),hf.size()*4);if(!si)throw std::runtime_error("SUSY read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*pr=alloc<int>(hr.size());ck(cudaMemcpy(pr,hr.data(),hr.size()*4,cudaMemcpyHostToDevice));
    auto*sel=alloc<int>(16);ck(cudaMemcpy(sel,selector,64,cudaMemcpyHostToDevice));auto*ob=alloc<int>(hb.size()),*of=alloc<int>(hf.size());
    ck(cudaMemcpy(ob,hb.data(),hb.size()*4,cudaMemcpyHostToDevice));ck(cudaMemcpy(of,hf.data(),hf.size()*4,cudaMemcpyHostToDevice));
    auto*st=alloc<full_susy::Step>(352);auto*s=alloc<full_susy::Stats>(1);auto*r=alloc<Result>(1);
    auto*bf=alloc<int>(32*NB*NF),*fb=alloc<int>(32*NB*NF),*rb=alloc<int>(NB*128),*rf=alloc<int>(NF*128);
    auto*m=alloc<int>(32*NF*NB),*d=alloc<int>(32*NF*NF);auto*gf=alloc<int64_t>(NF*NF),*gb=alloc<int64_t>(NB*NB);auto*w=alloc<unsigned>(96*NF*NF);
    full_susy::steps<<<4,256>>>(g,g+11264,st,s);maps_bf<<<(32*NB*NF+255)/256,256>>>(st,g+11264,bf);maps_fb<<<(32*NB*NF+255)/256,256>>>(st,fb);
    embeddings<<<NF*128/256,256>>>(pr,rb,rf);join<<<32*NF*128/256,256>>>(bf,fb,rb,rf,ob,of,r);membership<<<(32*NF*NB+255)/256,256>>>(fb,rf,sel,m,r);
    boson_closure<<<dim3(121,528),dim3(16,16)>>>(bf,fb,s,r);diagonal_closure<<<dim3(400,32),dim3(16,16)>>>(bf,fb,s,d,r);
    gram<<<dim3(20,20),dim3(16,16)>>>(d,gf,32*NF,NF);gram<<<dim3(11,11),dim3(16,16)>>>(m,gb,32*NF,NB);
    rank<<<3,256>>>(gf,w,r->rank_ferm,NF);rank<<<3,256>>>(gb,w,r->rank_bos,NB);rank_diagonals<<<96,256>>>(d,w,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
    Result h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));printf("join=%u,%u boson_closure=%u fermion_defect_nonzeros=%u ranks_ferm=%u,%u,%u ranks_bos=%u,%u,%u\n",h.join_bad[0],h.join_bad[1],h.boson_closure_bad,h.fermion_diagonal_nonzeros,h.rank_ferm[0],h.rank_ferm[1],h.rank_ferm[2],h.rank_bos[0],h.rank_bos[1],h.rank_bos[2]);
    if(h.join_bad[0]||h.join_bad[1]||h.boson_closure_bad)throw std::runtime_error("quotient/restriction gate");
    for(int i=0;i<3;++i)if(h.rank_ferm[i]!=192||h.rank_bos[i]!=47)throw std::runtime_error("defect rank gate");
    std::vector<int64_t>hgf(NF*NF),hgb(NB*NB);ck(cudaMemcpy(hgf.data(),gf,hgf.size()*8,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hgb.data(),gb,hgb.size()*8,cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[4])+".bin",std::ios::binary);payload.write("NULLDEF1",8);payload.write((char*)hgf.data(),hgf.size()*8);payload.write((char*)hgb.data(),hgb.size()*8);payload.close();
    std::ofstream out(std::string(argv[4])+".tmp");out<<"{\"schema\":\"null-offshell-closure-defect-v1\",\"passed\":true,\"raw_gauge_quotient_dimensions\":[175,320],"
      "\"physical_restriction_residuals\":[0,0],\"all_bosonic_charge_pair_residuals\":0,\"fermion_diagonal_defect_rank\":[192,192,192],"
      "\"bosonic_preservation_constraint_rank\":[47,47,47],\"fermion_diagonal_defect_nonzeros\":"<<h.fermion_diagonal_nonzeros<<",\"max_abs_diagonal_defect\":"<<h.max_diagonal<<",\"max_abs_preservation_constraint\":"<<h.max_membership<<",\"diagonal_rank_lower_bounds\":[";
    for(int a=0;a<32;++a)out<<(a?",":"")<<"["<<h.diagonal_ranks[a][0]<<","<<h.diagonal_ranks[a][1]<<","<<h.diagonal_ranks[a][2]<<"]";
    out<<"],"
      "\"boundary\":\"Fixed null momentum and the stated unextended component transformation laws. Gram rank lower bounds plus the joined 128-state kernels give exact kernel dimensions. No arbitrary auxiliary-field no-go or off-shell completion.\"}\n";
    out.close();if(!payload||!out||std::rename((std::string(argv[4])+".tmp").c_str(),argv[4]))throw std::runtime_error("output write");
    ck(cudaFree(g));ck(cudaFree(pr));ck(cudaFree(sel));ck(cudaFree(ob));ck(cudaFree(of));ck(cudaFree(st));ck(cudaFree(s));ck(cudaFree(r));
    ck(cudaFree(bf));ck(cudaFree(fb));ck(cudaFree(rb));ck(cudaFree(rf));ck(cudaFree(m));ck(cudaFree(d));ck(cudaFree(gf));ck(cudaFree(gb));ck(cudaFree(w));return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
#endif
