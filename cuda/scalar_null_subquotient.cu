// A factorized constrained scalar-source comparison at fixed null momentum.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace scalar_null {
constexpr int PAIRS=120, WORDS=137, ROWS=WORDS*PAIRS;
struct Result {unsigned bad,gamma_bad,forms_bad,spin9_bad,radical_bad,translation_bad,seed_covariance_bad,
    exterior_bad,wrong_constraint_masks,mutation_forms_bad,j2_masks,j3_masks,layer2_masks,max_image,rank[3][3];int seed_scale;};
__device__ void pair16(int x,int&a,int&b){a=0;while(x>=15-a){x-=15-a;++a;}b=a+1+x;}
__device__ void pair9(int x,int&a,int&b){a=2;while(x>=10-a){x-=10-a;++a;}b=a+1+x;}
__device__ int triple_index(int a,int b,int c){int index=0;for(int i=2;i<11;++i)for(int j=i+1;j<11;++j)for(int k=j+1;k<11;++k){if(i==a&&j==b&&k==c)return index;++index;}return -1;}
__device__ int rword(const full_susy::Step*g,const int*n,const int*sel,const int*axes,int len,int row,int col){int z=0;for(int t=0;t<32;++t)if(n[t*16+col]){auto v=full_susy::word(g,axes,len,t);if(v.to==sel[row])z+=v.sign*n[t*16+col];}return z;}
__global__ void build(const full_susy::Step*g,const int*n,const int*sel,int*gamma,int*m2,int*m3){int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<9*256){int a=x/256+2;gamma[x]=rword(g,n,sel,&a,1,(x%256)/16,x%16);}
    if(x<36*120){int a,b,r,s;pair9(x/120,a,b);pair16(x%120,r,s);int axes[2]={a,b};m2[x]=rword(g,n,sel,axes,2,r,s);}
    if(x<84*120){int a,b,c,r,s;null_arrow::triple(x/120,a,b,c,2);pair16(x%120,r,s);int axes[3]={a,b,c};m3[x]=rword(g,n,sel,axes,3,r,s);}
}
__global__ void gamma_check(const int*gamma,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=81*256)return;int a=x/(9*256),b=(x/256)%9,row=(x%256)/16,col=x%16,z=0;
    for(int k=0;k<16;++k)z+=gamma[a*256+row*16+k]*gamma[b*256+k*16+col]+gamma[b*256+row*16+k]*gamma[a*256+k*16+col];if(z!=2*int(a==b&&row==col))atomicAdd(&r->gamma_bad,1u);
    if(a==b&&gamma[a*256+row*16+col]!=gamma[a*256+col*16+row])atomicAdd(&r->gamma_bad,1u);
}
__global__ void forms_check(const int*m2,const int*m3,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=120*120)return;int row=x/120,col=x%120,z=0;
    for(int k=0;k<36;++k)z+=m2[k*120+row]*m2[k*120+col];for(int k=0;k<84;++k)z+=m3[k*120+row]*m3[k*120+col];if(z!=8*int(row==col))atomicAdd(&r->forms_bad,1u);
    if(row<84&&col<84){z=0;for(int k=0;k<120;++k)z+=m3[row*120+k]*m3[col*120+k];if(z!=8*int(row==col))atomicAdd(&r->forms_bad,1u);}
}
__device__ int mentry(const int*m,int triple,int r,int s){if(r==s)return 0;int sign=1;if(r>s){int t=r;r=s;s=t;sign=-1;}int index=r*(31-r)/2+s-r-1;return sign*m[triple*120+index];}
__global__ void spin9(const full_susy::Step*g,const int*n,const int*sel,const int*m,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=36*84*120)return;
    int rot=x/(84*120),tri=(x/120)%84,col=x%120,i,j,u,v;pair9(rot,i,j);pair16(col,u,v);int axes[2]={i,j},z=0;
    for(int k=0;k<16;++k)z+=mentry(m,tri,k,v)*rword(g,n,sel,axes,2,k,u)+mentry(m,tri,u,k)*rword(g,n,sel,axes,2,k,v);
    int a,b,c;null_arrow::triple(tri,a,b,c,2);int base[3]={a,b,c},w=0;
    for(int pos=0;pos<3;++pos){int sign=base[pos]==i?2:base[pos]==j?-2:0;if(!sign)continue;int t[3]={a,b,c};t[pos]=base[pos]==i?j:i;
        if(t[0]==t[1]||t[0]==t[2]||t[1]==t[2])continue;for(int p=0;p<3;++p)for(int q=p+1;q<3;++q)if(t[p]>t[q]){int h=t[p];t[p]=t[q];t[q]=h;sign=-sign;}w+=sign*m[triple_index(t[0],t[1],t[2])*120+col];}
    if(z!=w)atomicAdd(&r->spin9_bad,1u);
}
__global__ void radical(const int*n,const int*bf,const int*fb,const int*translation,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=16*16384)return;int ri=x/16384,entry=x%16384,a=0,b=0;
    for(int alpha=0;alpha<32;++alpha){if(!ri&&(abs(bf[alpha*16384+entry])>2||abs(fb[alpha*16384+entry])>6))atomicAdd(&r->bad,1u);a+=n[alpha*16+ri]*bf[alpha*16384+entry];b+=n[alpha*16+ri]*fb[alpha*16384+entry];}if(a||b)atomicAdd(&r->radical_bad,1u);
    if(x<1024){int row=x/32,col=x%32;if(translation[x]!=2*int(row==col&&row<16))atomicAdd(&r->translation_bad,1u);}
}
__device__ void quad(int index,int*out){int count=0;for(int a=0;a<11;++a)for(int b=a+1;b<11;++b)for(int c=b+1;c<11;++c)for(int d=c+1;d<11;++d){if(count++==index){out[0]=a;out[1]=b;out[2]=c;out[3]=d;return;}}}
__global__ void covariant_seed(const full_susy::Step*g,const int8_t*c,const int*n,int*seed){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=330*120)return;int axes[4],r,s;quad(x/120,axes);pair16(x%120,r,s);int z=0;
    for(int t=0;t<32;++t)if(n[t*16+s]){auto v=full_susy::word(g,axes,4,t);for(int a=0;a<32;++a)if(n[a*16+r])z+=n[a*16+r]*c[a*32+v.to]*v.sign*n[t*16+s];}if(axes[0]==0)z=-z;seed[x]=z;
}
__global__ void seed_check(const int*seed,const int*m,Result*r){if(threadIdx.x||blockIdx.x)return;int scale=0;
    for(int row=0;row<330;++row){int axes[4];quad(row,axes);int tri=(axes[0]<2&&axes[1]>=2)?triple_index(axes[1],axes[2],axes[3]):-1;
        for(int col=0;col<120;++col){int value=tri<0?0:m[tri*120+col],actual=seed[row*120+col];if(value&&!scale)scale=actual/value;if(actual!=scale*value)++r->seed_covariance_bad;}}
    r->seed_scale=scale;if(!scale)++r->seed_covariance_bad;
}
__global__ void image0(const int*m,int*out,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<120*84){int col=x/84,tri=x%84;out[col*256+44+tri]=6*m[tri*120+col];}}
__global__ void image1(const int*m,const int*fb,int*out,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=16*120*128)return;int alpha=x/(120*128),col=(x/128)%120,row=x%128,z=0;
    for(int a=0;a<84;++a)z+=fb[alpha*16384+row*128+44+a]*m[a*120+col];out[((1+alpha)*120+col)*256+128+row]=z;atomicMax(&r->max_image,unsigned(abs(z)));
}
__global__ void image2(const int*bf,int*out,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=120*120*128)return;int word=x/(120*128),col=(x/128)%120,row=x%128,a,b;pair16(word,a,b);int z=0;
    for(int k=0;k<128;++k)z+=bf[a*16384+row*128+k]*out[((1+b)*120+col)*256+128+k];out[((17+word)*120+col)*256+row]=z;atomicMax(&r->max_image,unsigned(abs(z)));
}
__global__ void break_seed(int*m){if(threadIdx.x||blockIdx.x)return;for(int x=0;x<84*120;++x)if(m[x]){m[x]=0;return;}}
__global__ void exterior(Result*r){unsigned mask=blockIdx.x*blockDim.x+threadIdx.x;if(mask>=65536)return;bool annihilated=true;for(int omit=0;omit<16;++omit)if(!(mask&(65535u^(1u<<omit))))annihilated=false;
    bool wrong=true;for(int a=0;a<16;++a)for(int b=a+1;b<16;++b)if(!(mask&(65535u^(1u<<a)^(1u<<b))))wrong=false;
    int degree=__popc(mask);if(wrong!=(degree>=2))atomicAdd(&r->wrong_constraint_masks,1u);if(annihilated!=(degree>=2))atomicAdd(&r->exterior_bad,1u);if(degree>=2)atomicAdd(&r->j2_masks,1u);if(degree>=3)atomicAdd(&r->j3_masks,1u);if(degree==2)atomicAdd(&r->layer2_masks,1u);
}
}
int main(int argc,char**argv){using namespace scalar_null;try{if(argc!=5)throw std::runtime_error("usage: scalar_null BASIS.bin REPS.bin SUSY.bin OUTPUT.json");
    std::ifstream bi(argv[1],std::ios::binary);bi.seekg(16392);std::vector<int8_t>hg(12288);bi.read((char*)hg.data(),hg.size());if(!bi)throw std::runtime_error("basis read");
    std::ifstream ri(argv[2],std::ios::binary);char magic[8];ri.read(magic,8);if(std::string(magic,8)!="NULLQH01")throw std::runtime_error("representative header");int hn[512],hs[16];ri.read((char*)hn,sizeof(hn));ri.read((char*)hs,sizeof(hs));if(!ri)throw std::runtime_error("radical basis read");
    std::ifstream si(argv[3],std::ios::binary);si.read(magic,8);if(std::string(magic,8)!="NULLSUS1")throw std::runtime_error("SUSY header");std::vector<int>hb(32*16384),hf(hb.size());int ht[1024];si.read((char*)hb.data(),hb.size()*4);si.read((char*)hf.data(),hf.size()*4);si.read((char*)ht,sizeof(ht));if(!si)throw std::runtime_error("SUSY read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*n=alloc<int>(512),*sel=alloc<int>(16);ck(cudaMemcpy(n,hn,sizeof(hn),cudaMemcpyHostToDevice));ck(cudaMemcpy(sel,hs,sizeof(hs),cudaMemcpyHostToDevice));
    auto*bf=alloc<int>(hb.size()),*fb=alloc<int>(hf.size()),*tr=alloc<int>(1024);ck(cudaMemcpy(bf,hb.data(),hb.size()*4,cudaMemcpyHostToDevice));ck(cudaMemcpy(fb,hf.data(),hf.size()*4,cudaMemcpyHostToDevice));ck(cudaMemcpy(tr,ht,sizeof(ht),cudaMemcpyHostToDevice));
    auto*st=alloc<full_susy::Step>(352);auto*ss=alloc<full_susy::Stats>(1);auto*r=alloc<Result>(1);auto*gamma=alloc<int>(9*256),*m2=alloc<int>(36*120),*m3=alloc<int>(84*120),*seed=alloc<int>(330*120),*out=alloc<int>(ROWS*256);auto*gram=alloc<int64_t>(256*256);auto*w=alloc<unsigned>(3*256*256);
    full_susy::steps<<<4,256>>>(g,g+11264,st,ss);build<<<(84*120+255)/256,256>>>(st,n,sel,gamma,m2,m3);gamma_check<<<81,256>>>(gamma,r);forms_check<<<(120*120+255)/256,256>>>(m2,m3,r);
    spin9<<<(36*84*120+255)/256,256>>>(st,n,sel,m3,r);radical<<<16*16384/256,256>>>(n,bf,fb,tr,r);covariant_seed<<<(330*120+255)/256,256>>>(st,g+11264,n,seed);seed_check<<<1,1>>>(seed,m3,r);
    Result before{};ck(cudaMemcpy(&before,r,sizeof(before),cudaMemcpyDeviceToHost));if(before.bad||before.gamma_bad||before.forms_bad||before.spin9_bad||before.radical_bad||before.translation_bad||before.seed_covariance_bad)throw std::runtime_error("pre-arithmetic coefficient gate");
    image0<<<(120*84+255)/256,256>>>(m3,out,r);image1<<<16*120*128/256,256>>>(m3,fb,out,r);image2<<<120*120*128/256,256>>>(bf,out,r);exterior<<<256,256>>>(r);
    int rows[3]={120,17*120,ROWS};std::ofstream payload(std::string(argv[4])+".bin",std::ios::binary);payload.write("SCALNULL",8);
    for(int k=0;k<3;++k){defect::gram<<<dim3(16,16),dim3(16,16)>>>(out,gram,rows[k],256);defect::rank<<<3,256>>>(gram,w,r->rank[k],256);ck(cudaGetLastError());ck(cudaDeviceSynchronize());std::vector<int64_t>h(256*256);ck(cudaMemcpy(h.data(),gram,h.size()*8,cudaMemcpyDeviceToHost));payload.write((char*)h.data(),h.size()*8);}
    Result h{};full_susy::Stats sh{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&sh,ss,sizeof(sh),cudaMemcpyDeviceToHost));
    printf("gamma=%u forms=%u Spin9=%u radical=%u translation=%u covariant_seed=%u scale=%d exterior=%u max_image=%u\n",h.gamma_bad,h.forms_bad,h.spin9_bad,h.radical_bad,h.translation_bad,h.seed_covariance_bad,h.seed_scale,h.exterior_bad,h.max_image);
    for(int k=0;k<3;++k)printf("word degree <=%d image rank=%u,%u,%u\n",k,h.rank[k][0],h.rank[k][1],h.rank[k][2]);fflush(stdout);
    if(sh.bad||h.bad||h.gamma_bad||h.forms_bad||h.spin9_bad||h.radical_bad||h.translation_bad||h.seed_covariance_bad||h.exterior_bad||h.max_image>129024||h.j2_masks!=65519||h.j3_masks!=65399||h.layer2_masks!=120||h.wrong_constraint_masks!=120)throw std::runtime_error("scalar source comparison gate");
    for(int k=0;k<3;++k)for(int pi=0;pi<3;++pi)if(h.rank[k][pi]!=(k==0?84:k==1?212:256))throw std::runtime_error("physical image rank gate");
    auto*mutated=alloc<int>(84*120);auto*mr=alloc<Result>(1);ck(cudaMemcpy(mutated,m3,84*120*4,cudaMemcpyDeviceToDevice));break_seed<<<1,1>>>(mutated);forms_check<<<(120*120+255)/256,256>>>(m2,mutated,mr);Result mutation{};ck(cudaMemcpy(&mutation,mr,sizeof(mutation),cudaMemcpyDeviceToHost));if(!mutation.forms_bad)throw std::runtime_error("seed mutation gate");h.mutation_forms_bad=mutation.forms_bad;
    std::vector<int>hm(84*120),hseed(330*120);ck(cudaMemcpy(hm.data(),m3,hm.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hseed.data(),seed,hseed.size()*4,cudaMemcpyDeviceToHost));payload.write((char*)hm.data(),hm.size()*4);payload.write((char*)hseed.data(),hseed.size()*4);payload.close();
    std::ofstream report(std::string(argv[4])+".tmp");report<<"{\"schema\":\"scalar-null-subquotient-v1\",\"passed\":true,\"radical_dimension\":16,\"radical_layer\":2,\"layer_dimension\":7864320,\"physical_quotient_dimension\":256,\"image_ranks_three_primes\":[[84,84,84],[212,212,212],[256,256,256]],\"Spin9_intertwiner_residuals\":0,\"radical_action_residuals\":0,\"covariant_four_form_seed_residuals\":0,\"covariant_seed_scale\":"<<h.seed_scale<<",\"mutated_seed_gram_residuals\":"<<h.mutation_forms_bad<<",\"wrong_fourteenfold_constraint_masks\":120,\"exterior_constraint_residuals\":0,\"J2_radical_masks\":65519,\"J3_radical_masks\":65399,\"layer2_radical_masks\":120,\"max_abs_image_coefficient\":"<<h.max_image<<",\"scope\":\"Explicit fixed-null-fibre constrained scalar-source subquotient comparison. Full spacetime-local prepotential and source-gauge resolution not yet constructed.\"}\n";report.close();if(!payload||!report||std::rename((std::string(argv[4])+".tmp").c_str(),argv[4]))throw std::runtime_error("output write");ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
