// Explicit null representatives and the pinned gravitino-to-metric SUSY arrow.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T>T*alloc(size_t n){T*p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
namespace null_arrow {
constexpr int FIELDS=583, STATES=256, H=44, PSI=128, INPUTS=32*PSI;
struct Data {int n[32*16],selector[16];uint32_t ncols,bad,slash_bad,trace_bad,
    left_bad,arrow_bad,arrow_nonzeros,mutation_bad;};
__device__ int g(const int8_t*gamma,int a,int row,int col){return gamma[a*1024+row*32+col];}
__device__ int product(const int8_t*gamma,int a,int b,int row,int col){int z=0;
    for(int k=0;k<32;++k)z+=g(gamma,a,row,k)*g(gamma,b,k,col);return z;}
__device__ int cg(const int8_t*gamma,const int8_t*c,int a,int alpha,int s){int z=0;
    for(int k=0;k<32;++k)z+=c[alpha*32+k]*g(gamma,a,k,s);return a?z:-z;}
__device__ void sympair(int index,int&a,int&b){a=0;while(index>=11-a){index-=11-a;++a;}b=a+index;}
__device__ int symidx(int a,int b){if(a>b){int t=a;a=b;b=t;}return a*11-a*(a-1)/2+b-a;}
__device__ void hp(int col,int&a,int&b){if(col<8){a=b=col+2;return;}col-=8;a=2;
    while(col>=10-a){col-=10-a;++a;}b=a+1+col;}
__device__ int rh(int a,int b,int col){int i,j;hp(col,i,j);return int(a==i&&b==j)-int(col<8&&a==10&&b==10);}
__device__ void triple(int index,int&a,int&b,int&c,int start){
    for(a=start;a<11;++a)for(b=a+1;b<11;++b)for(c=b+1;c<11;++c)if(index--==0)return;}
__global__ void spinor_basis(const int8_t*gamma,Data*d){if(blockIdx.x||threadIdx.x)return;
    bool used[32]{};int count=0;
    for(int f=0;f<32;++f)if(!used[f]){int to=-1,value=0,nonzero=0;
        for(int row=0;row<32;++row){int z=product(gamma,0,1,row,f);if(z){to=row;value=z;++nonzero;}}
        if(nonzero!=1||abs(value)!=1){++d->bad;return;}used[f]=true;
        if(to==f){if(value==1){if(count>=16){++d->bad;return;}d->selector[count]=f;d->n[f*16+count++]=1;}}
        else{if(to<f||used[to]||product(gamma,0,1,f,to)!=value||count>=16){++d->bad;return;}
            used[to]=true;d->selector[count]=f;d->n[f*16+count]=1;d->n[to*16+count]=value;++count;}
    }d->ncols=count;if(count!=16)++d->bad;
}
__global__ void reps(const int8_t*gamma,const Data*d,int*r){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=FIELDS*STATES)return;int row=x/STATES,col=x%STATES,z=0;
    if(row<66&&col<44){int a,b;sympair(row,a,b);z=rh(a,b,col);}
    if(row>=66&&row<231&&col>=44&&col<128){int a,b,c,i,j,k;triple(row-66,a,b,c,0);triple(col-44,i,j,k,2);z=a==i&&b==j&&c==k;}
    if(row>=231&&col>=128){int a=(row-231)/32,s=(row-231)%32,c=col-128,i=c/16+2,t=c%16;
        if(a==i)z=d->n[s*16+t];
        if(a==10)for(int k=0;k<32;++k)z-=product(gamma,10,i,s,k)*d->n[k*16+t];}
    r[x]=z;
}
__global__ void constraints(const int8_t*gamma,const Data*d,const int*r,Data*out){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<32*16){int s=x/16,t=x%16,z=0;for(int k=0;k<32;++k)z+=(g(gamma,0,s,k)+g(gamma,1,s,k))*d->n[k*16+t];if(z)atomicAdd(&out->slash_bad,1u);}
    if(x<STATES*STATES){int i=x/STATES,j=x%STATES,row;
        if(i<44){int a,b;hp(i,a,b);row=symidx(a,b);}
        else if(i<128){int a,b,c;triple(i-44,a,b,c,2);row=66;bool found=false;
            for(int u=0;u<11&&!found;++u)for(int v=u+1;v<11&&!found;++v)for(int w=v+1;w<11;++w){if(u==a&&v==b&&w==c){found=true;break;}++row;}}
        else{int q=i-128;row=231+(q/16+2)*32+d->selector[q%16];}
        if(r[row*STATES+j]!=int(i==j))atomicAdd(&out->left_bad,1u);
    }
    if(x<PSI*32){int col=x/32+128,s=x%32,z=0;
        for(int a=0;a<11;++a)for(int k=0;k<32;++k)z+=g(gamma,a,s,k)*r[(231+a*32+k)*STATES+col];
        if(z)atomicAdd(&out->trace_bad,1u);
        for(int a=0;a<11;++a){int value=0;for(int k=0;k<32;++k)value+=(g(gamma,0,s,k)+g(gamma,1,s,k))*r[(231+a*32+k)*STATES+col];
            if(value)atomicAdd(&out->slash_bad,1u);}
    }
    if(x<44){int trace=0;for(int a=0;a<11;++a)trace+=(a?1:-1)*r[symidx(a,a)*STATES+x];if(trace)atomicAdd(&out->trace_bad,1u);}
    // Every representative has only transverse vector indices, so p contraction
    // vanishes. Together with the checked traces/slashes these imply Euler R=0.
    if(x<STATES){for(int row=0;row<FIELDS;++row){bool longitudinal=false;
        if(row<66){int a,b;sympair(row,a,b);longitudinal=a<2||b<2;}
        else if(row<231){int a,b,c;triple(row-66,a,b,c,0);longitudinal=a<2;}
        else longitudinal=(row-231)/32<2;
        if(longitudinal&&r[row*STATES+x])atomicAdd(&out->bad,1u);}
    }
}
__device__ int variation(const int8_t*gamma,const int8_t*c,const int*r,int a,int b,int alpha,int col){int z=0;
    for(int s=0;s<32;++s)z+=cg(gamma,c,b,alpha,s)*r[(231+a*32+s)*STATES+128+col]
        +cg(gamma,c,a,alpha,s)*r[(231+b*32+s)*STATES+128+col];return z;}
__global__ void arrow(const int8_t*gamma,const int8_t*c,const int*r,int*q,int*xi,Data*d){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<H*INPUTS){int row=x/INPUTS,col=x%INPUTS,alpha=col/PSI,psi=col%PSI,a,b;hp(row,a,b);
        int z=variation(gamma,c,r,a,b,alpha,psi);q[x]=z;if(z)atomicAdd(&d->arrow_nonzeros,1u);}
    if(x<11*INPUTS){int a=x/INPUTS,col=x%INPUTS;xi[x]=a<2?0:variation(gamma,c,r,0,a,col/PSI,col%PSI);}
}
__global__ void arrow_check(const int8_t*gamma,const int8_t*c,const int*r,const int*q,const int*xi,Data*d){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=66*INPUTS)return;int row=x/INPUTS,col=x%INPUTS,a,b;sympair(row,a,b);int expected=0;
    for(int k=0;k<H;++k)expected+=r[row*STATES+k]*q[k*INPUTS+col];
    expected+=(a<2)*xi[b*INPUTS+col]+(b<2)*xi[a*INPUTS+col];
    int observed=variation(gamma,c,r,a,b,col/PSI,col%PSI);
    if(expected!=observed)atomicAdd(&d->arrow_bad,1u);
    // Bare Gamma is a deliberately incorrect replacement for C-Gamma.
    int wrong=0;for(int s=0;s<32;++s)wrong+=(b?1:-1)*g(gamma,b,col/PSI,s)*r[(231+a*32+s)*STATES+128+col%PSI]
      +(a?1:-1)*g(gamma,a,col/PSI,s)*r[(231+b*32+s)*STATES+128+col%PSI];
    if(wrong!=observed)atomicAdd(&d->mutation_bad,1u);
}
}
int main(int argc,char**argv){using namespace null_arrow;try{if(argc!=3)throw std::runtime_error("usage: physical_null_arrow BASIS.bin OUTPUT.json");
    std::ifstream in(argv[1],std::ios::binary|std::ios::ate);if(!in||in.tellg()!=28680)throw std::runtime_error("basis size");in.seekg(0);
    char magic[8];in.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");in.seekg(8+2*1024*8);
    std::vector<int8_t>hg(12*1024);in.read((char*)hg.data(),hg.size());if(!in)throw std::runtime_error("basis read");
    auto*gamma=alloc<int8_t>(hg.size());ck(cudaMemcpy(gamma,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*c=gamma+11*1024;
    auto*d=alloc<Data>(1);auto*r=alloc<int>(FIELDS*STATES);auto*q=alloc<int>(H*INPUTS);auto*xi=alloc<int>(11*INPUTS);
    spinor_basis<<<1,1>>>(gamma,d);reps<<<(FIELDS*STATES+255)/256,256>>>(gamma,d,r);
    constraints<<<256,256>>>(gamma,d,r,d);arrow<<<(H*INPUTS+255)/256,256>>>(gamma,c,r,q,xi,d);
    arrow_check<<<(66*INPUTS+255)/256,256>>>(gamma,c,r,q,xi,d);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
    Data h{};ck(cudaMemcpy(&h,d,sizeof(h),cudaMemcpyDeviceToHost));
    if(h.bad||h.slash_bad||h.trace_bad||h.left_bad||h.arrow_bad||!h.arrow_nonzeros||!h.mutation_bad||h.ncols!=16)
        throw std::runtime_error("physical null representative/arrow gate failed");
    std::vector<int>hr(FIELDS*STATES),hq(H*INPUTS),hx(11*INPUTS);
    ck(cudaMemcpy(hr.data(),r,hr.size()*sizeof(int),cudaMemcpyDeviceToHost));ck(cudaMemcpy(hq.data(),q,hq.size()*sizeof(int),cudaMemcpyDeviceToHost));
    ck(cudaMemcpy(hx.data(),xi,hx.size()*sizeof(int),cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("NULLQH01",8);
    payload.write((char*)h.n,sizeof(h.n));payload.write((char*)h.selector,sizeof(h.selector));payload.write((char*)hr.data(),hr.size()*4);
    payload.write((char*)hq.data(),hq.size()*4);payload.write((char*)hx.data(),hx.size()*4);payload.close();if(!payload)throw std::runtime_error("payload write");
    std::ofstream out(std::string(argv[2])+".tmp");out<<"{\"schema\":\"physical-null-graviton-arrow-v1\",\"passed\":true,"
      "\"momentum_covector\":[1,1,0,0,0,0,0,0,0,0,0],\"physical_representatives\":[44,84,128],"
      "\"representative_matrix_dimensions\":[583,256],\"null_spinor_basis_dimension\":16,\"left_inverse_residuals\":0,"
      "\"longitudinal_trace_and_slash_residuals\":0,\"metric_variation_modulo_gauge_checks\":270336,"
      "\"metric_variation_modulo_gauge_residuals\":0,\"reduced_metric_arrow_dimensions\":[44,4096],"
      "\"reduced_metric_arrow_nonzeros\":"<<h.arrow_nonzeros<<",\"bare_gamma_mutation_differences\":"<<h.mutation_bad<<","
      "\"normalization\":\"Q_hpsi=i M; exported M uses pinned lower C-Gamma and unnormalized symmetric sum. Gauge compensator has the same overall i.\","
      "\"full_SUSY_closure_tested\":false,\"boundary\":\"Exact physical representatives and one induced metric arrow at the declared null momentum. Completeness uses the separately bound component Euler/gauge dimensions. No full Cl16 intertwiner or off-shell theorem.\"}\n";
    out.close();if(!out||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("report write");
    printf("passed=true null_representatives=44+84|128 metric_arrow_mod_gauge=270336\n");
    ck(cudaFree(gamma));ck(cudaFree(d));ck(cudaFree(r));ck(cudaFree(q));ck(cudaFree(xi));return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
