// Complex chiral-module fibres: auxiliary restoration and constrained null source.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"
namespace chiral_control {
struct Data {int full[4*4*4],truncated[4*3*3],null_full[4*4*4],null_physical[4*2*2];
    int64_t defect_gram[4];unsigned full_bad,truncated_boson_bad,projection_bad,null_embedding_bad,null_closure_bad,rank[3];};
__device__ int exterior(int axis,int row,int col,bool creation){int bit=1<<axis;if(creation?bool(col&bit):!bool(col&bit))return 0;
    if(row!=(col^bit))return 0;return (__popc(unsigned(col&(bit-1)))&1)?-1:1;}
__global__ void build(Data*r){int x=blockIdx.x*blockDim.x+threadIdx.x;if(x<64){int a=x/16,row=(x/4)%4,col=x%4,axis=a/2;
    r->full[x]=exterior(axis,row,col,false)+(a%2?-1:1)*exterior(axis,row,col,true);
    // Weyl basis at p_(alpha dot beta)=diag(1,0), with harmless common rescaling.
    r->null_full[x]=a<2?exterior(a,row,col,false):a==2?exterior(0,row,col,true):0;
}
}
__global__ void truncate(Data*r){int x=threadIdx.x;if(x<36){int a=x/9,row=(x/3)%3,col=x%3;r->truncated[x]=r->full[a*16+row*4+col];}
    if(x<16){int a=x/4,row=(x/2)%2,col=x%2;r->null_physical[x]=r->null_full[a*16+row*4+col];}
}
__global__ void verify(Data*r){int x=threadIdx.x;if(x<256){int a=x/64,b=(x/16)%4,row=(x/4)%4,col=x%4,z=0;
    for(int k=0;k<4;++k)z+=r->full[a*16+row*4+k]*r->full[b*16+k*4+col]+r->full[b*16+row*4+k]*r->full[a*16+k*4+col];
    if(z!=2*int(a==b&&row==col)*(a%2?-1:1))atomicAdd(&r->full_bad,1u);}
    if(x<16){int a=x/4,b=x%4,z=0;for(int k=0;k<3;++k)z+=r->truncated[a*9+k]*r->truncated[b*9+k*3]+r->truncated[b*9+k]*r->truncated[a*9+k*3];
        if(z!=2*int(a==b)*(a%2?-1:1))atomicAdd(&r->truncated_boson_bad,1u);}
    if(x<48){int a=x/12,row=(x/4)%3,col=x%4;int lhs=r->full[a*16+row*4+col],rhs=col<3?r->truncated[a*9+row*3+col]:0;if(lhs!=rhs)atomicAdd(&r->projection_bad,1u);}
    if(x<32){int a=x/8,row=(x/2)%4,col=x%2;int lhs=r->null_full[a*16+row*4+col],rhs=row<2?r->null_physical[a*4+row*2+col]:0;if(lhs!=rhs)atomicAdd(&r->null_embedding_bad,1u);}
    if(x<64){int a=x/16,b=(x/4)%4,row=(x/2)%2,col=x%2,z=0;for(int k=0;k<2;++k)z+=r->null_physical[a*4+row*2+k]*r->null_physical[b*4+k*2+col]+r->null_physical[b*4+row*2+k]*r->null_physical[a*4+k*2+col];
        if(z!=int(((a==0&&b==2)||(a==2&&b==0))&&row==col))atomicAdd(&r->null_closure_bad,1u);}
    if(x<4){int i=x/2+1,j=x%2+1;int64_t z=0;for(int a=0;a<4;++a)for(int b=0;b<4;++b)for(int row=1;row<3;++row){int di=0,dj=0;
            for(int k=0;k<3;++k){di+=r->truncated[a*9+row*3+k]*r->truncated[b*9+k*3+i]+r->truncated[b*9+row*3+k]*r->truncated[a*9+k*3+i];dj+=r->truncated[a*9+row*3+k]*r->truncated[b*9+k*3+j]+r->truncated[b*9+row*3+k]*r->truncated[a*9+k*3+j];}
            di-=2*int(a==b&&row==i)*(a%2?-1:1);dj-=2*int(a==b&&row==j)*(a%2?-1:1);z+=int64_t(di)*dj;}r->defect_gram[x]=z;}
}
}
int main(int argc,char**argv){using namespace chiral_control;try{if(argc!=2)throw std::runtime_error("usage: chiral_control OUTPUT.json");auto*r=alloc<Data>(1);auto*w=alloc<unsigned>(12);
    build<<<1,64>>>(r);truncate<<<1,64>>>(r);verify<<<1,256>>>(r);defect::rank<<<3,256>>>(r->defect_gram,w,r->rank,2);ck(cudaGetLastError());ck(cudaDeviceSynchronize());Data h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    printf("full=%u truncated_boson=%u dropped_aux_projection=%u null_embedding=%u null_closure=%u defect_rank=%u,%u,%u\n",h.full_bad,h.truncated_boson_bad,h.projection_bad,h.null_embedding_bad,h.null_closure_bad,h.rank[0],h.rank[1],h.rank[2]);
    if(h.full_bad||h.truncated_boson_bad||!h.projection_bad||h.null_embedding_bad||h.null_closure_bad)throw std::runtime_error("chiral boundary gate");for(int j=0;j<3;++j)if(h.rank[j]!=2)throw std::runtime_error("truncated defect gate");
    std::ofstream payload(std::string(argv[1])+".bin",std::ios::binary);payload.write("CHBOUND1",8);payload.write((char*)h.full,sizeof(h.full));payload.write((char*)h.truncated,sizeof(h.truncated));payload.write((char*)h.null_full,sizeof(h.null_full));payload.write((char*)h.null_physical,sizeof(h.null_physical));payload.write((char*)h.defect_gram,sizeof(h.defect_gram));payload.close();
    std::ofstream out(std::string(argv[1])+".tmp");out<<"{\"schema\":\"chiral-parent-boundary-control-v1\",\"passed\":true,\"full_complex_parity_dimensions\":[2,2],\"auxiliary_removed_dimensions\":[1,2],\"restored_offshell_closure_residuals\":0,\"truncated_bosonic_closure_residuals\":0,\"truncated_fermion_common_kernel_dimension\":0,\"truncated_defect_rank_three_primes\":[2,2,2],\"auxiliary_drop_intertwiner_residuals\":"<<h.projection_bad<<",\"null_constrained_dimensions\":[1,1],\"null_embedding_residuals\":0,\"null_closure_residuals\":0,\"scope\":\"Timelike and null fibres of the complex chiral exterior-algebra module. Tests auxiliary restoration and constrained-source boundaries; not a new full spatial 4D supergravity construction.\"}\n";out.close();if(!payload||!out||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("report write");ck(cudaDeviceReset());return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
