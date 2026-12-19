// Finite polynomial covariant operator algebra on the vector-spinor gauge quotient.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace vsalg {
constexpr int A=352,Q=320,AC=A*A,QC=Q*Q;
struct Result {unsigned bad,ambient_bad,quotient_bad,gauge_bad,euler_gauge_bad,euler_transverse_bad;
    unsigned ambient_basis_rank[3],gauge_preservation_rank[3],basis_rank[3],j_rank[3],euler_full_rank[3],euler_quotient_rank[3],mutation_nonzeros;int trace_j,nonzero_j;};
__device__ int val(const full_susy::Step*g,const int*axes,int n,int spin,int input){auto w=full_susy::word(g,axes,n,input);return w.to==spin?w.sign:0;}
__device__ int gen(const full_susy::Step*g,int kind,int a,int spin,int b,int input,int k){int pa=a==0?1:a==1?k:0,pb=b==0?-1:b==1?k:0,low=a?1:-1,z=0;
    if(kind==0)return int(a==b&&spin==input);
    if(kind==1){int w[2]={a,b};return low*val(g,w,2,spin,input);}
    if(kind==4)return pa*val(g,&b,1,spin,input);
    if(kind==5)return pb*low*val(g,&a,1,spin,input);
    if(kind==8)return pa*pb*int(spin==input);
    for(int t=0;t<2;++t){int p=t?k:1;if(!p)continue;
        if(kind==2&&a==b)z+=p*val(g,&t,1,spin,input);
        if(kind==3){int w[3]={a,b,t};z+=p*low*val(g,w,3,spin,input);}
        if(kind==6){int w[2]={b,t};z+=p*pa*val(g,w,2,spin,input);}
        if(kind==7){int w[2]={a,t};z+=p*pb*low*val(g,w,2,spin,input);}
        if(kind==9)z+=p*pa*pb*val(g,&t,1,spin,input);
    }return z;
}
__global__ void build(const full_susy::Step*g,int*ambient,int*ops,int*q,int*e,int*full,int k){unsigned x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<10*AC){int kind=x/AC,row=(x%AC)/A,col=x%A;ambient[x]=gen(g,kind,row/32,row%32,col/32,col%32,k);}
    if(x<4*AC){int kind=x/AC,row=(x%AC)/A,col=x%A,a=row/32,b=col/32,spin=row%32,input=col%32,z=0,s=k*k-1;
        if(kind==0)z=gen(g,0,a,spin,b,input,k);if(kind==1)z=gen(g,2,a,spin,b,input,k);
        if(kind==2)z=gen(g,3,a,spin,b,input,k)-gen(g,5,a,spin,b,input,k);
        if(kind==3)z=gen(g,7,a,spin,b,input,k)-s*gen(g,1,a,spin,b,input,k);ops[x]=z;}
    if(x<4*QC){int kind=x/QC,row=(x%QC)/Q,col=x%Q,i=row/32+1,j=col/32+1,spin=row%32,input=col%32,z=0,s=k*k-1;
        for(int a=0;a<11;++a){int scale=(a==i)-(i==1&&a==0)*k;if(!scale)continue;
            if(kind==0)z+=scale*gen(g,0,a,spin,j,input,k);if(kind==1)z+=scale*gen(g,2,a,spin,j,input,k);
            if(kind==2)z+=scale*(gen(g,3,a,spin,j,input,k)-gen(g,5,a,spin,j,input,k));
            if(kind==3)z+=scale*(gen(g,7,a,spin,j,input,k)-s*gen(g,1,a,spin,j,input,k));}q[x]=z;}
    if(x<A*Q){int a=x/Q/32,spin=(x/Q)%32,j=(x%Q)/32+1,input=x%32;
        full[x]=gen(g,2,a,spin,j,input,k)-gen(g,3,a,spin,j,input,k)+gen(g,5,a,spin,j,input,k)-gen(g,4,a,spin,j,input,k);}
    if(x<QC){int i=x/Q/32+1,spin=(x/Q)%32,j=(x%Q)/32+1,input=x%32,z=0;
        for(int a=0;a<11;++a){int scale=(a==i)-(i==1&&a==0)*k;if(scale)z+=scale*(gen(g,2,a,spin,j,input,k)-gen(g,3,a,spin,j,input,k)+gen(g,5,a,spin,j,input,k)-gen(g,4,a,spin,j,input,k));}e[x]=z;}
}
__global__ void gauge(const full_susy::Step*g,const int*ops,const int*ambient,int k,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<4*A*32){int kind=x/(A*32),row=(x/32)%A,input=x%32,z=ops[kind*AC+row*A+input]+k*ops[kind*AC+row*A+32+input];int a=row/32,spin=row%32,pa=a==0?1:a==1?k:0,w=0;
        if(kind==0)w=pa*int(spin==input);if(kind==1){int zero=0,one=1;w=pa*(val(g,&zero,1,spin,input)+k*val(g,&one,1,spin,input));}if(z!=w)atomicAdd(&r->gauge_bad,1u);}
    if(x<A*32){int row=x/32,input=x%32,z=0,w=0;for(int a=0;a<2;++a){int p=a?k:1,pup=a?k:-1;
            int at=row*A+a*32+input;z+=p*(ambient[2*AC+at]-ambient[3*AC+at]+ambient[5*AC+at]-ambient[4*AC+at]);
            at=(a*32+input)*A+row;w+=pup*(ambient[2*AC+at]-ambient[3*AC+at]+ambient[5*AC+at]-ambient[4*AC+at]);}
        if(z)atomicAdd(&r->euler_gauge_bad,1u);if(w)atomicAdd(&r->euler_transverse_bad,1u);}
}
__device__ int expected(const int*q,int pair,int at,int cells,int s){int a=pair/4,b=pair%4;if(!a)return q[b*cells+at];if(!b)return q[a*cells+at];
    if(a==1&&b==1)return s*q[at];if(a+b==3)return -q[3*cells+at];
    if((a==1&&b==3)||(a==3&&b==1))return -s*q[2*cells+at];
    if(a==2&&b==2)return -10*q[3*cells+at];if(a+b==5)return -10*s*q[2*cells+at];return -10*s*q[3*cells+at];
}
__global__ void quotient_products(const int*q,int s,Result*r){int pair=blockIdx.z,tx=threadIdx.x,ty=threadIdx.y,row=blockIdx.y*16+ty,col=blockIdx.x*16+tx;
    __shared__ int l[16][16],rr[16][16];int64_t z=0;for(int k=0;k<Q;k+=16){l[ty][tx]=q[(pair/4)*QC+row*Q+k+tx];rr[ty][tx]=q[(pair%4)*QC+(k+ty)*Q+col];__syncthreads();for(int j=0;j<16;++j)z+=int64_t(l[ty][j])*rr[j][tx];__syncthreads();}
    if(z!=expected(q,pair,row*Q+col,QC,s))atomicAdd(&r->quotient_bad,1u);
    if(pair==15&&z!=(-10*s+1)*q[3*QC+row*Q+col])atomicAdd(&r->mutation_nonzeros,1u);
}
__global__ void ambient_products(const int*ops,const int*g,int s,Result*r){int pair=blockIdx.z,tx=threadIdx.x,ty=threadIdx.y,row=blockIdx.y*16+ty,col=blockIdx.x*16+tx;
    // S*S, H*S, S*H, H*H, J*S, S*J, H*J, J*H, J*J.
    int aa[9]={1,2,1,2,3,1,2,3,3},bb[9]={1,1,2,2,1,3,3,2,3};
    __shared__ int l[16][16],rr[16][16];int64_t z=0;for(int k=0;k<A;k+=16){l[ty][tx]=ops[aa[pair]*AC+row*A+k+tx];rr[ty][tx]=ops[bb[pair]*AC+(k+ty)*A+col];__syncthreads();for(int j=0;j<16;++j)z+=int64_t(l[ty][j])*rr[j][tx];__syncthreads();}
    int at=row*A+col,w=expected(ops,aa[pair]*4+bb[pair],at,AC,s);
    if(pair==2)w+=2*g[6*AC+at]-2*g[8*AC+at];if(pair==5)w+=2*g[9*AC+at]-2*s*g[4*AC+at];if(z!=w)atomicAdd(&r->ambient_bad,1u);
}
__global__ void ambient_basis_gram(const int*ambient,int64_t*out){int pair=blockIdx.x,a=pair/10,b=pair%10;__shared__ int64_t part[256];int64_t z=0;
    for(int x=threadIdx.x;x<AC;x+=blockDim.x)z+=int64_t(ambient[a*AC+x])*ambient[b*AC+x];part[threadIdx.x]=z;__syncthreads();for(int step=128;step;step/=2){if(threadIdx.x<step)part[threadIdx.x]+=part[threadIdx.x+step];__syncthreads();}if(!threadIdx.x)out[pair]=part[0];}
__global__ void gauge_columns(const int*ambient,int*out,int k){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=Q*32*10)return;int kind=x%10,row=x/10/32,input=(x/10)%32,arow=row+32;
    int z=ambient[kind*AC+arow*A+input]+k*ambient[kind*AC+arow*A+32+input];if(row/32==0)z-=k*(ambient[kind*AC+(row%32)*A+input]+k*ambient[kind*AC+(row%32)*A+32+input]);out[x]=z;}
__global__ void basis_gram(const int*q,int64_t*out){int pair=blockIdx.x,a=pair/4,b=pair%4;__shared__ int64_t part[256];int64_t z=0;
    for(int x=threadIdx.x;x<QC;x+=blockDim.x)z+=int64_t(q[a*QC+x])*q[b*QC+x];part[threadIdx.x]=z;__syncthreads();for(int step=128;step;step/=2){if(threadIdx.x<step)part[threadIdx.x]+=part[threadIdx.x+step];__syncthreads();}if(!threadIdx.x)out[pair]=part[0];}
__global__ void trace(const int*q,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<QC&&q[3*QC+x])atomicAdd(&r->nonzero_j,1);if(x<Q)atomicAdd(&r->trace_j,q[3*QC+x*Q+x]);}
}
int main(int argc,char**argv){using namespace vsalg;try{if(argc!=3)throw std::runtime_error("usage: vsalg BASIS.bin OUTPUT.json");
    std::ifstream basis(argv[1],std::ios::binary|std::ios::ate);if(!basis||basis.tellg()!=28680)throw std::runtime_error("basis size");char magic[8];basis.seekg(0);basis.read(magic,8);if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");basis.seekg(16392);std::vector<int8_t>hg(12288);basis.read((char*)hg.data(),hg.size());if(!basis)throw std::runtime_error("basis read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*st=alloc<full_susy::Step>(352);auto*ss=alloc<full_susy::Stats>(1);full_susy::steps<<<4,256>>>(g,g+11264,st,ss);
    auto*ambient=alloc<int>(10*AC),*ops=alloc<int>(4*AC),*q=alloc<int>(4*QC),*e=alloc<int>(QC),*full=alloc<int>(A*Q);auto*bg=alloc<int64_t>(100),*gram=alloc<int64_t>(QC);auto*gc=alloc<int>(Q*32*10);auto*w=alloc<unsigned>(3*QC);auto*r=alloc<Result>(1);
    Result h[3]{};std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);payload.write("VSALG001",8);
    for(int k=0;k<3;++k){ck(cudaMemset(r,0,sizeof(Result)));build<<<(10*AC+255)/256,256>>>(st,ambient,ops,q,e,full,k);gauge<<<(4*A*32+255)/256,256>>>(st,ops,ambient,k,r);
        quotient_products<<<dim3(20,20,16),dim3(16,16)>>>(q,k*k-1,r);ambient_products<<<dim3(22,22,9),dim3(16,16)>>>(ops,ambient,k*k-1,r);ambient_basis_gram<<<100,256>>>(ambient,bg);defect::rank<<<3,256>>>(bg,w,r->ambient_basis_rank,10);gauge_columns<<<Q*32*10/256,256>>>(ambient,gc,k);defect::gram<<<dim3(1,1),dim3(16,16)>>>(gc,bg,Q*32,10);defect::rank<<<3,256>>>(bg,w,r->gauge_preservation_rank,10);basis_gram<<<16,256>>>(q,bg);defect::rank<<<3,256>>>(bg,w,r->basis_rank,4);
        defect::gram<<<dim3(20,20),dim3(16,16)>>>(q+3*QC,gram,Q,Q);defect::rank<<<3,256>>>(gram,w,r->j_rank,Q);
        defect::gram<<<dim3(20,20),dim3(16,16)>>>(e,gram,Q,Q);defect::rank<<<3,256>>>(gram,w,r->euler_quotient_rank,Q);
        defect::gram<<<dim3(20,20),dim3(16,16)>>>(full,gram,A,Q);defect::rank<<<3,256>>>(gram,w,r->euler_full_rank,Q);trace<<<QC/256,256>>>(q,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());ck(cudaMemcpy(&h[k],r,sizeof(Result),cudaMemcpyDeviceToHost));
        auto&v=h[k];printf("p=(1,%d) ambient=%u quotient=%u gauge=%u EulerK=%u divergence=%u ranks basis/J/Efull/Equot=%u/%u/%u/%u traceJ=%d\n",k,v.ambient_bad,v.quotient_bad,v.gauge_bad,v.euler_gauge_bad,v.euler_transverse_bad,v.basis_rank[0],v.j_rank[0],v.euler_full_rank[0],v.euler_quotient_rank[0],v.trace_j);fflush(stdout);
        if(v.bad||v.ambient_bad||v.quotient_bad||v.gauge_bad||v.euler_gauge_bad||v.euler_transverse_bad||!v.mutation_nonzeros)throw std::runtime_error("algebra identity gate");
        for(int pi=0;pi<3;++pi)if(v.ambient_basis_rank[pi]!=10||v.gauge_preservation_rank[pi]!=(k==1?1:2)||v.basis_rank[pi]!=4||v.j_rank[pi]!=(k==1?16:32)||v.euler_full_rank[pi]!=(k==1?192:320)||v.euler_quotient_rank[pi]!=(k==1?160:320))throw std::runtime_error("algebra rank gate");
        std::vector<int>hq(4*QC),he(QC),hf(A*Q);ck(cudaMemcpy(hq.data(),q,hq.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(he.data(),e,he.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hf.data(),full,hf.size()*4,cudaMemcpyDeviceToHost));
        payload.write((char*)hq.data(),hq.size()*4);payload.write((char*)he.data(),he.size()*4);payload.write((char*)hf.data(),hf.size()*4);
    }full_susy::Stats sh{};ck(cudaMemcpy(&sh,ss,sizeof(sh),cudaMemcpyDeviceToHost));if(sh.bad)throw std::runtime_error("basis gate");payload.close();
    std::ofstream out(std::string(argv[2])+".tmp");out<<"{\"schema\":\"vector-spinor-covariant-algebra-v1\",\"passed\":true,\"polynomial_quotient_basis_rank\":4,\"momenta\":[";
    for(int k=0;k<3;++k){auto&v=h[k];out<<(k?",":"")<<"{\"p\":[1,"<<k<<"],\"s\":"<<k*k-1<<",\"ambient_basis_rank\":10,\"gauge_preservation_rank\":"<<v.gauge_preservation_rank[0]<<",\"ambient_relation_residuals\":0,\"quotient_product_residuals\":0,\"gauge_residuals\":0,\"Euler_K_residuals\":0,\"Euler_divergence_residuals\":0,\"J_rank_three_primes\":["<<v.j_rank[0]<<","<<v.j_rank[1]<<","<<v.j_rank[2]<<"],\"full_Euler_rank_three_primes\":["<<v.euler_full_rank[0]<<","<<v.euler_full_rank[1]<<","<<v.euler_full_rank[2]<<"],\"quotient_Euler_rank_three_primes\":["<<v.euler_quotient_rank[0]<<","<<v.euler_quotient_rank[1]<<","<<v.euler_quotient_rank[2]<<"],\"trace_J\":"<<v.trace_j<<",\"J_nonzeros\":"<<v.nonzero_j<<",\"wrong_relation_nonzeros\":"<<v.mutation_nonzeros<<"}";}
    out<<"],\"scope\":\"Explicit composition and gauge-boundary checks for the Lorentz-covariant polynomial vector-spinor quotient algebra. Quotient Euler kernel is not the physical Euler kernel at null momentum. No SUSY or universal parent irreducibility claim.\"}\n";out.close();if(!payload||!out||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2]))throw std::runtime_error("report write");ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
