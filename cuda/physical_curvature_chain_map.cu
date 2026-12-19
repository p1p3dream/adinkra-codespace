// Complete polynomial coefficient checks for F Q_field = Q_curvature F.
// Clifford-valued coefficients are checked as formal independent symbols.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"

namespace curvature_chain {
constexpr int RIEMANN_CHECKS=3025*11*11*66;
constexpr int FOURFORM_CHECKS=330*55*11*11;
constexpr int CURL_H_CHECKS=55*55*66*66;
constexpr int FLUX_CHECKS=330*165*11;
constexpr int JOIN_CHECKS=32*320*175;
struct Result { unsigned bad, residuals[4], mutations[4], joined_bad, joined_mutation; };

__device__ void pair(int index,int& a,int& b) {
    a=0; while(index>=10-a) {index-=10-a;++a;} b=a+1+index;
}
__device__ void symmetric(int index,int& a,int& b) {
    a=0; while(index>=11-a) {index-=11-a;++a;} b=a+index;
}
__device__ int pp(int a,int b,int u,int v) {
    return (a==u&&b==v)||(a==v&&b==u);
}
__device__ int h(int a,int b,int i,int j) {
    return (a==i&&b==j)||(a==j&&b==i);
}
__device__ int bh_symbol(int a,int b,int gamma,int vector) {
    return int(gamma==b&&vector==a)+int(gamma==a&&vector==b);
}
__device__ int cg2(int a,int b,int i,int j) {
    return int(a==i&&b==j)-int(a==j&&b==i);
}
__device__ int ba_symbol(int a,int b,int c,int i,int j,int vector) {
    return -cg2(a,b,i,j)*int(vector==c)+cg2(a,c,i,j)*int(vector==b)
           -cg2(b,c,i,j)*int(vector==a);
}
__device__ void quad(int index,int* a) {
    for(a[0]=0;a[0]<11;++a[0]) for(a[1]=a[0]+1;a[1]<11;++a[1])
    for(a[2]=a[1]+1;a[2]<11;++a[2]) for(a[3]=a[2]+1;a[3]<11;++a[3])
        if(index--==0) return;
}
__device__ int choose(int n,int k) {
    int value=1; for(int j=1;j<=k;++j) value=value*(n-j+1)/j; return value;
}
__device__ int sorted_quad(int* a,int& sign) {
    sign=1;
    for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
        if(a[i]==a[j]) {sign=0;return 0;}
        if(a[i]>a[j]) {int t=a[i];a[i]=a[j];a[j]=t;sign=-sign;}
    }
    int index=0,start=0;
    for(int i=0;i<4;++i) {
        for(int v=start;v<a[i];++v) index+=choose(10-v,3-i);
        start=a[i]+1;
    }
    return index;
}

__global__ void riemann(Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=RIEMANN_CHECKS) return;
    int monomial=x%66, vector=(x/66)%11, gamma=(x/(66*11))%11;
    int row=x/(66*121), a,b,c,d,u,v;
    pair(row/55,a,b);pair(row%55,c,d);symmetric(monomial,u,v);
    int lhs=pp(a,c,u,v)*bh_symbol(b,d,gamma,vector)
           -pp(a,d,u,v)*bh_symbol(b,c,gamma,vector)
           -pp(b,c,u,v)*bh_symbol(a,d,gamma,vector)
           +pp(b,d,u,v)*bh_symbol(a,c,gamma,vector);
    int first=int(gamma==d)*(pp(c,a,u,v)*int(vector==b)-pp(c,b,u,v)*int(vector==a))
             -int(gamma==c)*(pp(d,a,u,v)*int(vector==b)-pp(d,b,u,v)*int(vector==a));
    int second=int(gamma==b)*(pp(a,c,u,v)*int(vector==d)-pp(a,d,u,v)*int(vector==c))
              -int(gamma==a)*(pp(b,c,u,v)*int(vector==d)-pp(b,d,u,v)*int(vector==c));
    if(lhs!=first+second) atomicAdd(result->residuals,1u);
    if(lhs!=first-second) atomicAdd(result->mutations,1u);
}

__device__ int curl_coeff(int a,int b,int vector,int momentum) {
    return int(momentum==a&&vector==b)-int(momentum==b&&vector==a);
}
__global__ void fourform(Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=FOURFORM_CHECKS) return;
    int momentum=x%11,vector=(x/11)%11,form=(x/121)%55,row=x/(121*55);
    int axes[4],i,j;quad(row,axes);pair(form,i,j);
    int lhs=0;
    for(int omit=0;omit<4;++omit) {
        int rest[3],n=0;for(int k=0;k<4;++k) if(k!=omit) rest[n++]=axes[k];
        lhs+=(omit%2?-1:1)*int(momentum==axes[omit])*ba_symbol(rest[0],rest[1],rest[2],i,j,vector);
    }
    int a=axes[0],b=axes[1],c=axes[2],d=axes[3];
    int term=cg2(a,b,i,j)*curl_coeff(c,d,vector,momentum);
    int rhs=-term+cg2(a,c,i,j)*curl_coeff(b,d,vector,momentum)
            -cg2(a,d,i,j)*curl_coeff(b,c,vector,momentum)
            -cg2(b,c,i,j)*curl_coeff(a,d,vector,momentum)
            +cg2(b,d,i,j)*curl_coeff(a,c,vector,momentum)
            -cg2(c,d,i,j)*curl_coeff(a,b,vector,momentum);
    if(lhs!=rhs) atomicAdd(result->residuals+1,1u);
    if(lhs!=rhs+2*term) atomicAdd(result->mutations+1,1u);
}

__global__ void curl_h(Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=CURL_H_CHECKS) return;
    int monomial=x%66,field=(x/66)%66,form=(x/(66*66))%55,row=x/(66*66*55);
    int a,b,c,d,i,j,u,v;pair(row,a,b);pair(form,c,d);symmetric(field,i,j);symmetric(monomial,u,v);
    int derivative_first=pp(a,c,u,v)*h(b,d,i,j)-pp(a,d,u,v)*h(b,c,i,j);
    int derivative_second=pp(b,c,u,v)*h(a,d,i,j)-pp(b,d,u,v)*h(a,c,i,j);
    int lhs=-3*(derivative_first-derivative_second);
    int curvature=pp(a,c,u,v)*h(b,d,i,j)-pp(b,c,u,v)*h(a,d,i,j)
                 -pp(a,d,u,v)*h(b,c,i,j)+pp(b,d,u,v)*h(a,c,i,j);
    if(lhs!=-3*curvature) atomicAdd(result->residuals+2,1u);
    if(lhs!=3*curvature) atomicAdd(result->mutations+2,1u);
}

__global__ void flux_exterior(Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=FLUX_CHECKS) return;
    int momentum=x%11,field=(x/11)%165,row=x/(11*165);
    int a,b,c;null_arrow::triple(field,a,b,c,0);
    int axes[4]={momentum,a,b,c},sign;
    int inserted=sorted_quad(axes,sign);
    int lhs=sign*int(inserted==row);
    quad(row,axes);int rhs=0;
    for(int omit=0;omit<4;++omit) {
        int rest[3],n=0;for(int k=0;k<4;++k) if(k!=omit) rest[n++]=axes[k];
        rhs+=(omit%2?-1:1)*int(momentum==axes[omit]&&rest[0]==a&&rest[1]==b&&rest[2]==c);
    }
    if(lhs!=rhs) atomicAdd(result->residuals+3,1u);
    if(lhs!=-rhs) atomicAdd(result->mutations+3,1u);
}

// Six-times gravitino flux map T_m,I, exported as signed-permutation columns.
__global__ void flux_tensor(const full_susy::Step* gamma,full_susy::Step* tensor,
                            Result* result,bool mutation=false) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=11*330*32) return;
    int axis=x/(330*32),form=(x/32)%330,alpha=x%32,axes[4];quad(form,axes);
    auto word=full_susy::word(gamma,axes,4,alpha);
    auto v=gamma[axis*32+word.to];v.sign*=word.sign*(axis==0?-1:1);
    for(int pos=0;pos<4;++pos) if(axes[pos]==axis) {
        int rest[3],n=0;for(int k=0;k<4;++k) if(k!=pos) rest[n++]=axes[k];
        auto correction=full_susy::word(gamma,rest,3,alpha);
        if(correction.to!=v.to) atomicAdd(&result->bad,1u);
        v.sign-=(mutation?2:3)*(pos%2?-1:1)*correction.sign;
    }
    tensor[x]=v;
}

__device__ int psi_map(const full_susy::Step* gamma,const full_susy::Step* tensor,
                       int axis,int spin,int field,int alpha) {
    int value=0;
    if(field<55) {
        // Old canonical gauge source h has both indices in 1..10.
        int i,j;defect::qp(field,i,j);
        for(int c=0;c<11;++c) for(int d=c+1;d<11;++d) {
            int coefficient=int(c<2)*h(axis,d,i,j)-int(d<2)*h(axis,c,i,j);
            if(!coefficient) continue;
            int axes[2]={c,d};auto v=full_susy::word(gamma,axes,2,alpha);
            if(v.to==spin) value-=3*coefficient*v.sign;
        }
    } else {
        int a,b,c;null_arrow::triple(field-55,a,b,c,1);
        for(int t=0;t<2;++t) {
            int axes[4]={t,a,b,c},sign;int form=sorted_quad(axes,sign);
            if(!sign) continue;
            auto v=tensor[(axis*330+form)*32+alpha];
            if(v.to==spin) value+=sign*v.sign;
        }
    }
    return value;
}

__global__ void join(const full_susy::Step* gamma,const full_susy::Step* tensor,
                     Result* result,bool mutation=false) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x>=JOIN_CHECKS) return;
    int alpha=x/(320*175),row=(x/175)%320,field=x%175,axis=row/32+1,spin=row%32;
    int old=defect::reverse(gamma,axis,spin,field,alpha)
            -int(axis==1)*defect::reverse(gamma,0,spin,field,alpha);
    int current=psi_map(gamma,tensor,axis,spin,field,alpha)
                -int(axis==1)*psi_map(gamma,tensor,0,spin,field,alpha);
    if(old!=current) atomicAdd(mutation?&result->joined_mutation:&result->joined_bad,1u);
}
}

int main(int argc,char** argv) {
    using namespace curvature_chain;
    try {
        if(argc!=3) throw std::runtime_error("usage: curvature_chain BASIS.bin OUTPUT.json");
        std::ifstream input(argv[1],std::ios::binary|std::ios::ate);
        if(!input||input.tellg()!=28680) throw std::runtime_error("basis size");
        char magic[8];input.seekg(0);input.read(magic,8);
        if(std::string(magic,8)!="H1760MJ1") throw std::runtime_error("basis header");
        std::vector<int8_t> host_gamma(12288);input.seekg(16392);
        input.read((char*)host_gamma.data(),host_gamma.size());
        if(!input) throw std::runtime_error("basis read");
        auto* gamma=alloc<int8_t>(12288);ck(cudaMemcpy(gamma,host_gamma.data(),12288,cudaMemcpyHostToDevice));
        auto* steps=alloc<full_susy::Step>(352);auto* stats=alloc<full_susy::Stats>(1);
        auto* result=alloc<Result>(1);auto* tensor=alloc<full_susy::Step>(11*330*32);
        auto* wrong=alloc<full_susy::Step>(11*330*32);
        full_susy::steps<<<4,256>>>(gamma,gamma+11264,steps,stats);
        riemann<<<(RIEMANN_CHECKS+255)/256,256>>>(result);
        fourform<<<(FOURFORM_CHECKS+255)/256,256>>>(result);
        curl_h<<<(CURL_H_CHECKS+255)/256,256>>>(result);
        flux_exterior<<<(FLUX_CHECKS+255)/256,256>>>(result);
        flux_tensor<<<(11*330*32+255)/256,256>>>(steps,tensor,result);
        flux_tensor<<<(11*330*32+255)/256,256>>>(steps,wrong,result,true);
        join<<<(JOIN_CHECKS+255)/256,256>>>(steps,tensor,result);
        join<<<(JOIN_CHECKS+255)/256,256>>>(steps,wrong,result,true);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());
        Result h{};full_susy::Stats basis{};
        ck(cudaMemcpy(&h,result,sizeof(h),cudaMemcpyDeviceToHost));
        ck(cudaMemcpy(&basis,stats,sizeof(basis),cudaMemcpyDeviceToHost));
        printf("polynomial residuals=%u,%u,%u,%u mutation=%u,%u,%u,%u null_join=%u mutation_join=%u\n",
               h.residuals[0],h.residuals[1],h.residuals[2],h.residuals[3],
               h.mutations[0],h.mutations[1],h.mutations[2],h.mutations[3],h.joined_bad,h.joined_mutation);
        if(h.bad||basis.bad||h.joined_bad||!h.joined_mutation) throw std::runtime_error("basis or component join gate");
        for(int i=0;i<4;++i) if(h.residuals[i]||!h.mutations[i]) throw std::runtime_error("polynomial chain-map gate");
        std::vector<full_susy::Step> host_tensor(11*330*32);
        ck(cudaMemcpy(host_tensor.data(),tensor,host_tensor.size()*sizeof(full_susy::Step),cudaMemcpyDeviceToHost));
        static_assert(sizeof(full_susy::Step)==8,"payload step layout");
        std::ofstream payload(std::string(argv[2])+".bin",std::ios::binary);
        payload.write("CURVCH01",8);payload.write((char*)host_tensor.data(),host_tensor.size()*8);payload.close();
        std::ofstream report(std::string(argv[2])+".tmp");
        report << "{\"schema\":\"physical-curvature-chain-map-v1\",\"passed\":true,"
                  "\"field_dimension\":583,\"curvature_dimension\":5115,"
                  "\"formal_symbol_coefficient_checks\":[" << RIEMANN_CHECKS << ',' << FOURFORM_CHECKS << ',' << CURL_H_CHECKS << ',' << FLUX_CHECKS
               << "],\"polynomial_residuals\":[0,0,0,0],\"negative_control_residuals\":[";
        for(int i=0;i<4;++i) report << (i?",":"") << h.mutations[i];
        report << "],\"pinned_null_component_join_entries\":" << JOIN_CHECKS
               << ",\"pinned_null_component_join_residuals\":0,\"wrong_flux_join_residuals\":" << h.joined_mutation
               << ",\"scope\":\"Complete polynomial component-to-curvature chain identity using formal Clifford symbols, with flux normalization joined to pinned null quotient laws. Does not establish off-shell closure, Euler preservation, or the scalar source gauge resolution.\"}\n";
        report.close();
        if(!payload||!report||std::rename((std::string(argv[2])+".tmp").c_str(),argv[2])) throw std::runtime_error("output write");
        ck(cudaDeviceReset());return 0;
    } catch(const std::exception& e) {fprintf(stderr,"%s\n",e.what());return 1;}
}
