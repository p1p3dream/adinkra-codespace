// Full little-group covariance of the joined physical supercharge matrices.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace physical_spin9 {
struct Result {unsigned bad,covariance_bad[2],mutation_bad[2],null_spin_bad;};
__device__ void pair(int x,int&a,int&b){a=2;while(x>=10-a){x-=10-a;++a;}b=a+x+1;}
__device__ int triple_index(int a,int b,int c){int n=0;for(int i=2;i<11;++i)for(int j=i+1;j<11;++j)for(int k=j+1;k<11;++k){if(a==i&&b==j&&c==k)return n;++n;}return -1;}
__global__ void rotations(const full_susy::Step*g,const int*reps,const int*sel,int*jb,int*jf){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=36*16384)return;
    int rot=x/16384,row=(x%16384)/128,col=x%128,i,j;pair(rot,i,j);int z=0;
    if(row<44&&col<44){int a,b;null_arrow::hp(row,a,b);if(a==i)z+=2*reps[null_arrow::symidx(j,b)*256+col];if(a==j)z-=2*reps[null_arrow::symidx(i,b)*256+col];
        if(b==i)z+=2*reps[null_arrow::symidx(a,j)*256+col];if(b==j)z-=2*reps[null_arrow::symidx(a,i)*256+col];}
    if(row>=44&&col>=44){int a,b,c;null_arrow::triple(row-44,a,b,c,2);int base[3]={a,b,c};for(int pos=0;pos<3;++pos){int sign=base[pos]==i?2:base[pos]==j?-2:0;if(!sign)continue;
            int t[3]={a,b,c};t[pos]=base[pos]==i?j:i;if(t[0]==t[1]||t[0]==t[2]||t[1]==t[2])continue;for(int p=0;p<3;++p)for(int q=p+1;q<3;++q)if(t[p]>t[q]){int h=t[p];t[p]=t[q];t[q]=h;sign=-sign;}
            if(triple_index(t[0],t[1],t[2])==col-44)z+=sign;}}jb[x]=z;
    int a=row/16+2,spin=sel[row%16];z=0;if(a==i)z+=2*reps[(231+j*32+spin)*256+128+col];if(a==j)z-=2*reps[(231+i*32+spin)*256+128+col];
    int axes[2]={i,j};for(int t=0;t<32;++t){auto v=full_susy::word(g,axes,2,t);if(v.to==spin)z+=v.sign*reps[(231+a*32+t)*256+128+col];}jf[x]=z;
}
__device__ void covariance_body(const full_susy::Step*g,const int*jb,const int*jf,const int*bf,const int*fb,Result*r,bool mutation=false){int rot=blockIdx.z/2,parity=blockIdx.z%2,alpha=blockIdx.y;
    int tx=threadIdx.x,ty=threadIdx.y,row=(blockIdx.x/8)*16+ty,col=(blockIdx.x%8)*16+tx;const int*jl=parity?jf:jb,*jr=parity?jb:jf,*q=parity?fb:bf;
    __shared__ int a[16][16],b[16][16],c[16][16],d[16][16];int z=0;for(int k=0;k<128;k+=16){a[ty][tx]=jl[rot*16384+row*128+k+tx];b[ty][tx]=q[alpha*16384+(k+ty)*128+col];
        c[ty][tx]=q[alpha*16384+row*128+k+tx];d[ty][tx]=jr[rot*16384+(k+ty)*128+col];__syncthreads();for(int j=0;j<16;++j)z+=a[ty][j]*b[j][tx]-c[ty][j]*d[j][tx];__syncthreads();}
    int i,j;pair(rot,i,j);int axes[2]={i,j};auto v=full_susy::word(g,axes,2,alpha);int expected=v.sign*q[v.to*16384+row*128+col];if(mutation)expected=-expected;
    if(z!=expected)atomicAdd((mutation?r->mutation_bad:r->covariance_bad)+parity,1u);
}
__global__ void covariance(const full_susy::Step*g,const int*jb,const int*jf,const int*bf,const int*fb,Result*r,bool mutation=false){covariance_body(g,jb,jf,bf,fb,r,mutation);}
__global__ void covariance_race_probe(const full_susy::Step*g,const int*jb,const int*jf,const int*bf,const int*fb,Result*r){covariance_body(g,jb,jf,bf,fb,r,false);}
__global__ void null_spin(const full_susy::Step*g,const int*reps,Result*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=9*352*128)return;
    int i=x/(352*128)+2,vector=(x/128)%352/32,spin=(x/128)%32,col=x%128,z=0;for(int t=0;t<32;++t){int value=reps[(231+vector*32+t)*256+128+col];if(!value)continue;
        int axes[2]={0,i};auto a=full_susy::word(g,axes,2,t);axes[0]=1;auto b=full_susy::word(g,axes,2,t);if(a.to==spin)z+=a.sign*value;if(b.to==spin)z+=b.sign*value;}if(z)atomicAdd(&r->null_spin_bad,1u);
}
}
int main(int argc,char**argv){using namespace physical_spin9;try{if(argc!=5)throw std::runtime_error("usage: spin9_covariance BASIS.bin REPS.bin SUSY.bin OUTPUT.json");
    std::ifstream bi(argv[1],std::ios::binary);bi.seekg(16392);std::vector<int8_t>hg(12288);bi.read((char*)hg.data(),hg.size());if(!bi)throw std::runtime_error("basis read");
    std::ifstream ri(argv[2],std::ios::binary);char magic[8];ri.read(magic,8);if(std::string(magic,8)!="NULLQH01")throw std::runtime_error("representative header");ri.seekg(2056);int hs[16];ri.read((char*)hs,sizeof(hs));std::vector<int>hr(583*256);ri.read((char*)hr.data(),hr.size()*4);if(!ri)throw std::runtime_error("representative read");
    std::ifstream si(argv[3],std::ios::binary);si.read(magic,8);if(std::string(magic,8)!="NULLSUS1")throw std::runtime_error("SUSY header");std::vector<int>hb(32*16384),hf(hb.size());si.read((char*)hb.data(),hb.size()*4);si.read((char*)hf.data(),hf.size()*4);if(!si)throw std::runtime_error("SUSY read");
    auto*g=alloc<int8_t>(hg.size());ck(cudaMemcpy(g,hg.data(),hg.size(),cudaMemcpyHostToDevice));auto*reps=alloc<int>(hr.size()),*sel=alloc<int>(16);ck(cudaMemcpy(reps,hr.data(),hr.size()*4,cudaMemcpyHostToDevice));ck(cudaMemcpy(sel,hs,sizeof(hs),cudaMemcpyHostToDevice));
    auto*bf=alloc<int>(hb.size()),*fb=alloc<int>(hf.size());ck(cudaMemcpy(bf,hb.data(),hb.size()*4,cudaMemcpyHostToDevice));ck(cudaMemcpy(fb,hf.data(),hf.size()*4,cudaMemcpyHostToDevice));auto*st=alloc<full_susy::Step>(352);auto*ss=alloc<full_susy::Stats>(1);auto*r=alloc<Result>(1);auto*jb=alloc<int>(36*16384),*jf=alloc<int>(36*16384);
    full_susy::steps<<<4,256>>>(g,g+11264,st,ss);rotations<<<36*16384/256,256>>>(st,reps,sel,jb,jf);covariance<<<dim3(64,32,72),dim3(16,16)>>>(st,jb,jf,bf,fb,r);
    covariance<<<dim3(64,32,2),dim3(16,16)>>>(st,jb,jf,bf,fb,r,true);covariance_race_probe<<<dim3(64,1,2),dim3(16,16)>>>(st,jb,jf,bf,fb,r);null_spin<<<9*352*128/256,256>>>(st,reps,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};full_susy::Stats sh{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&sh,ss,sizeof(sh),cudaMemcpyDeviceToHost));
    printf("Spin9 covariance=%u,%u mutation=%u,%u null_rotation_spin=%u\n",h.covariance_bad[0],h.covariance_bad[1],h.mutation_bad[0],h.mutation_bad[1],h.null_spin_bad);if(sh.bad||h.bad||h.covariance_bad[0]||h.covariance_bad[1]||!h.mutation_bad[0]||!h.mutation_bad[1]||h.null_spin_bad)throw std::runtime_error("physical Spin9 gate");
    std::vector<int>hjb(36*16384),hjf(hjb.size());ck(cudaMemcpy(hjb.data(),jb,hjb.size()*4,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hjf.data(),jf,hjf.size()*4,cudaMemcpyDeviceToHost));std::ofstream payload(std::string(argv[4])+".bin",std::ios::binary);payload.write("PHYSSP09",8);payload.write((char*)hjb.data(),hjb.size()*4);payload.write((char*)hjf.data(),hjf.size()*4);payload.close();
    std::ofstream out(std::string(argv[4])+".tmp");out<<"{\"schema\":\"physical-spin9-covariance-v1\",\"passed\":true,\"rotations\":36,\"supercharges\":32,\"checked_covariance_entries\":37748736,\"extra_race_probe_entries\":32768,\"covariance_residuals\":[0,0],\"wrong_parameter_sign_residuals\":["<<h.mutation_bad[0]<<","<<h.mutation_bad[1]<<"],\"null_rotation_spin_residuals\":0,\"scope\":\"Full Spin9 covariance of the joined physical SUSY matrices and vanishing null-rotation spin action on physical representatives.\"}\n";out.close();if(!payload||!out||std::rename((std::string(argv[4])+".tmp").c_str(),argv[4]))throw std::runtime_error("report write");ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
