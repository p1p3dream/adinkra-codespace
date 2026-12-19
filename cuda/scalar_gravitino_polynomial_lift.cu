// Polynomial first descendant, with an explicit gravitino gauge witness.
#define NULL_OFFSHELL_DEFECT_LIBRARY
#include "null_offshell_closure_defect.cu"

namespace gravitino_lift {
using Step=full_susy::Step;
constexpr int P_CELLS=55*55*32, PHI_CELLS=55*330*32, COEFFICIENTS=330*32*11*66;
struct Result {
    unsigned bad, projector_bad, gamma_trace_bad, phi_trace_bad, inverse_bad,
        polynomial_bad, polynomial_mutation, projector_trace;
};
__device__ void pair(int x,int& a,int& b) {a=0;while(x>=10-a){x-=10-a;++a;}b=a+1+x;}
__device__ void sympair(int x,int& a,int& b) {a=0;while(x>=11-a){x-=11-a;++a;}b=a+x;}
__device__ int pair_index(int a,int b) {return a*(21-a)/2+b-a-1;}
__device__ int eta(int a) {return a==0?-1:1;}
__device__ void quad(int x,int* a) {
    for(a[0]=0;a[0]<11;++a[0])for(a[1]=a[0]+1;a[1]<11;++a[1])
    for(a[2]=a[1]+1;a[2]<11;++a[2])for(a[3]=a[2]+1;a[3]<11;++a[3])if(x--==0)return;
}
__device__ int choose(int n,int k) {int v=1;for(int j=1;j<=k;++j)v=v*(n-j+1)/j;return v;}
__device__ int sort_quad(int* a,int& sign) {
    sign=1;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j) {
        if(a[i]==a[j]){sign=0;return 0;}
        if(a[i]>a[j]){int t=a[i];a[i]=a[j];a[j]=t;sign=-sign;}
    }
    int index=0,start=0;
    for(int pos=0;pos<4;++pos){for(int v=start;v<a[pos];++v)index+=choose(10-v,3-pos);start=a[pos]+1;}
    return index;
}
__device__ Step left(const Step* gamma,int a,Step v,bool lower=false) {
    auto w=gamma[a*32+v.to];return {w.to,v.sign*w.sign*(lower?eta(a):1)};
}
__device__ void add(Step& sum,Step term,int scale,Result* result) {
    if(!term.sign||!scale)return;
    if(!sum.sign){sum={term.to,scale*term.sign};return;}
    if(sum.to!=term.to){atomicAdd(&result->bad,1u);return;}
    sum.sign+=scale*term.sign;
}
__device__ Step contract(const Step* gamma,const int* axes,int a,int b,int alpha) {
    int rest[4],n=0,sign=1;
    for(int i=0;i<4;++i)rest[i]=axes[i];n=4;
    int wanted[2]={a,b};
    for(int j=0;j<(b<0?1:2);++j) {
        int pos=-1;for(int i=0;i<n;++i)if(rest[i]==wanted[j])pos=i;
        if(pos<0)return {alpha,0};
        if(pos%2)sign=-sign;
        for(int i=pos;i<n-1;++i)rest[i]=rest[i+1];--n;
    }
    auto v=full_susy::word(gamma,rest,n,alpha);v.sign*=sign;return v;
}
__device__ Step antisymmetric_block(const Step* matrix,int a,int b,int input,int alpha,int inputs) {
    if(a==b)return {alpha,0};
    int sign=1;if(a>b){int t=a;a=b;b=t;sign=-1;}
    auto v=matrix[(pair_index(a,b)*inputs+input)*32+alpha];v.sign*=sign;return v;
}

__global__ void projector(const Step* gamma,Step* out,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=P_CELLS)return;
    int output=x/(55*32),input=(x/32)%55,alpha=x%32,a,b,c,d;
    pair(output,a,b);pair(input,c,d);Step z{alpha,0};
    if(output==input)add(z,{alpha,1},90,result);
    // -10 (Gamma_a t_b - Gamma_b t_a), t_d=Gamma^c, t_c=-Gamma^d.
    if(b==d)add(z,left(gamma,a,left(gamma,c,{alpha,1}),true),-10,result);
    if(b==c)add(z,left(gamma,a,left(gamma,d,{alpha,1}),true),10,result);
    if(a==d)add(z,left(gamma,b,left(gamma,c,{alpha,1}),true),10,result);
    if(a==c)add(z,left(gamma,b,left(gamma,d,{alpha,1}),true),-10,result);
    auto t=left(gamma,a,left(gamma,b,left(gamma,c,left(gamma,d,{alpha,1})),true),true);
    add(z,t,-2,result);out[x]=z;
    if(output==input&&z.to==alpha)atomicAdd(&result->projector_trace,unsigned(z.sign));
}

__global__ void phi_tensor(const Step* gamma,Step* phi,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=PHI_CELLS)return;
    int output=x/(330*32),input=(x/32)%330,alpha=x%32,a,b,axes[4];
    pair(output,a,b);quad(input,axes);Step z{alpha,0};
    add(z,contract(gamma,axes,a,b,alpha),15,result);
    add(z,left(gamma,a,contract(gamma,axes,b,-1,alpha),true),5,result);
    add(z,left(gamma,b,contract(gamma,axes,a,-1,alpha),true),-5,result);
    auto w=full_susy::word(gamma,axes,4,alpha);
    add(z,left(gamma,a,left(gamma,b,w,true),true),-2,result);
    phi[x]=z;
}

__global__ void projector_square(const Step* p,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=P_CELLS)return;
    int output=x/(55*32),input=(x/32)%55,alpha=x%32;Step sum{alpha,0};
    for(int k=0;k<55;++k) {
        auto right=p[(k*55+input)*32+alpha];
        auto left=p[(output*55+k)*32+right.to];
        add(sum,left,right.sign,result);
    }
    add(sum,p[x],-90,result);
    if(sum.sign)atomicAdd(&result->projector_bad,1u);
}

__global__ void gamma_trace(const Step* gamma,const Step* tensor,int inputs,
                            unsigned* bad,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=11*inputs*32)return;
    int b=x/(inputs*32),input=(x/32)%inputs,alpha=x%32;Step sum{alpha,0};
    for(int a=0;a<11;++a)
        add(sum,left(gamma,a,antisymmetric_block(tensor,a,b,input,alpha,inputs)),1,result);
    if(sum.sign)atomicAdd(bad,1u);
}

__global__ void right_inverse(const Step* gamma,const Step* phi,const Step* p,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=P_CELLS)return;
    int output=x/(55*32),input=(x/32)%55,alpha=x%32,c,d;pair(input,c,d);Step sum{alpha,0};
    for(int a=0;a<11;++a)for(int b=a+1;b<11;++b) {
        if(a==c||a==d||b==c||b==d)continue;
        int axes[4]={a,b,c,d},sign;int form=sort_quad(axes,sign);
        auto wedge=left(gamma,a,left(gamma,b,{alpha,1},true),true);
        auto mapped=phi[(output*330+form)*32+wedge.to];
        add(sum,mapped,90*sign*wedge.sign,result);
    }
    add(sum,p[x],315,result);
    if(sum.sign)atomicAdd(&result->inverse_bad,1u);
}

__device__ void seed_term(Step& sum,const Step* flux,const int* axes,int m,
                          int wedge,int contraction,int alpha,Result* result) {
    int pos=-1;for(int i=0;i<4;++i)if(axes[i]==contraction)pos=i;
    if(pos<0)return;
    int out[4]={wedge,0,0,0},k=1;
    for(int i=0;i<4;++i)if(i!=pos)out[k++]=axes[i];
    int sign;int form=sort_quad(out,sign);
    auto v=flux[(m*330+form)*32+alpha];
    add(sum,v,10*eta(contraction)*(pos%2?-1:1)*sign,result);
}

__global__ void polynomial_identity(const Step* gamma,const Step* phi,const Step* flux,Result* result) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=COEFFICIENTS)return;
    int monomial=x%66,m=(x/66)%11,alpha=(x/(66*11))%32,input=x/(66*11*32),u,v,axes[4];
    sympair(monomial,u,v);quad(input,axes);auto w=full_susy::word(gamma,axes,4,alpha);
    Step sum{alpha,0},mutation_term{alpha,0};
    // 5*(6 delta psi_seed).
    seed_term(sum,flux,axes,m,u,v,alpha,result);
    if(u!=v)seed_term(sum,flux,axes,m,v,u,alpha,result);
    // -2 slash(p) p^a Phi_am.
    add(sum,left(gamma,u,antisymmetric_block(phi,v,m,input,alpha,330)),-2*eta(v),result);
    if(u!=v)add(sum,left(gamma,v,antisymmetric_block(phi,u,m,input,alpha,330)),-2*eta(u),result);
    // -p_m chi, chi=-10 i_p H_(3)-4 slash(p) H_(4).
    if(m==u) {
        add(sum,contract(gamma,axes,v,-1,alpha),10*eta(v),result);
        auto uw=left(gamma,v,w);add(sum,uw,4,result);add(mutation_term,uw,1,result);
    }
    if(u!=v&&m==v) {
        add(sum,contract(gamma,axes,u,-1,alpha),10*eta(u),result);
        auto uw=left(gamma,u,w);add(sum,uw,4,result);add(mutation_term,uw,1,result);
    }
    // -s X_m, X_m=4 Gamma_m H_(4)-10 H_(3),m.
    if(u==v) {
        add(sum,left(gamma,m,w,true),-4*eta(u),result);
        add(sum,contract(gamma,axes,m,-1,alpha),10*eta(u),result);
    }
    if(sum.sign)atomicAdd(&result->polynomial_bad,1u);
    add(sum,mutation_term,-1,result);
    if(sum.sign)atomicAdd(&result->polynomial_mutation,1u);
}
}

int main(int argc,char** argv) {
    using namespace gravitino_lift;
    try {
        if(argc!=4)throw std::runtime_error("usage: gravitino_lift BASIS.bin CURVATURE_T.bin OUTPUT.json");
        std::ifstream input(argv[1],std::ios::binary|std::ios::ate);
        if(!input||input.tellg()!=28680)throw std::runtime_error("basis size");
        char magic[8];input.seekg(0);input.read(magic,8);
        if(std::string(magic,8)!="H1760MJ1")throw std::runtime_error("basis header");
        std::vector<int8_t> host_gamma(12288);input.seekg(16392);input.read((char*)host_gamma.data(),host_gamma.size());
        if(!input)throw std::runtime_error("basis read");
        std::ifstream flux_file(argv[2],std::ios::binary|std::ios::ate);
        if(!flux_file||flux_file.tellg()!=8+11*330*32*8)throw std::runtime_error("flux size");
        flux_file.seekg(0);flux_file.read(magic,8);if(std::string(magic,8)!="CURVCH01")throw std::runtime_error("flux header");
        std::vector<Step> host_flux(11*330*32);flux_file.read((char*)host_flux.data(),host_flux.size()*8);
        if(!flux_file)throw std::runtime_error("flux read");
        for(auto v:host_flux)if(v.to<0||v.to>=32||v.sign<-2||v.sign>2)throw std::runtime_error("flux input bound");
        auto* gamma=alloc<int8_t>(12288);ck(cudaMemcpy(gamma,host_gamma.data(),12288,cudaMemcpyHostToDevice));
        auto* steps=alloc<Step>(352);auto* basis=alloc<full_susy::Stats>(1);auto* result=alloc<Result>(1);
        auto* flux=alloc<Step>(host_flux.size());ck(cudaMemcpy(flux,host_flux.data(),host_flux.size()*8,cudaMemcpyHostToDevice));
        auto* p=alloc<Step>(P_CELLS);auto* phi=alloc<Step>(PHI_CELLS);
        full_susy::steps<<<4,256>>>(gamma,gamma+11264,steps,basis);
        projector<<<(P_CELLS+255)/256,256>>>(steps,p,result);
        phi_tensor<<<(PHI_CELLS+255)/256,256>>>(steps,phi,result);
        projector_square<<<(P_CELLS+255)/256,256>>>(p,result);
        gamma_trace<<<(11*55*32+255)/256,256>>>(steps,p,55,&result->gamma_trace_bad,result);
        gamma_trace<<<(11*330*32+255)/256,256>>>(steps,phi,330,&result->phi_trace_bad,result);
        right_inverse<<<(P_CELLS+255)/256,256>>>(steps,phi,p,result);
        polynomial_identity<<<(COEFFICIENTS+255)/256,256>>>(steps,phi,flux,result);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());Result h{};full_susy::Stats b{};
        ck(cudaMemcpy(&h,result,sizeof(h),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&b,basis,sizeof(b),cudaMemcpyDeviceToHost));
        printf("bad=%u projector=%u trace=%u gamma=%u Phi_gamma=%u inverse=%u polynomial=%u mutation=%u\n",
               h.bad,h.projector_bad,h.projector_trace,h.gamma_trace_bad,h.phi_trace_bad,h.inverse_bad,h.polynomial_bad,h.polynomial_mutation);
        if(b.bad||h.bad||h.projector_bad||h.gamma_trace_bad||h.phi_trace_bad||h.inverse_bad||h.polynomial_bad||!h.polynomial_mutation||h.projector_trace!=126720)
            throw std::runtime_error("polynomial gravitino lift gate");
        std::vector<Step> hp(P_CELLS),hf(PHI_CELLS);
        ck(cudaMemcpy(hp.data(),p,hp.size()*8,cudaMemcpyDeviceToHost));ck(cudaMemcpy(hf.data(),phi,hf.size()*8,cudaMemcpyDeviceToHost));
        std::ofstream payload(std::string(argv[3])+".bin",std::ios::binary);payload.write("GRAVPOL1",8);
        payload.write((char*)hp.data(),hp.size()*8);payload.write((char*)hf.data(),hf.size()*8);payload.close();
        std::ofstream report(std::string(argv[3])+".tmp");
        report << "{\"schema\":\"scalar-gravitino-polynomial-lift-v1\",\"passed\":true,\"two_form_spinor_dimension\":1760,"
                  "\"gamma_traceless_projector_rank\":1408,\"cleared_projector_trace\":126720,\"projector_denominator\":90,"
                  "\"Phi_right_inverse_coefficient\":-315,\"projector_residuals\":0,\"gamma_trace_residuals\":0,"
                  "\"right_inverse_residuals\":0,\"quadratic_coefficients\":" << COEFFICIENTS
               << ",\"quadratic_residuals\":0,\"wrong_gauge_coefficient_residuals\":" << h.polynomial_mutation
               << ",\"scope\":\"Explicit polynomial first descendant into gamma-traceless two-form-spinor parameters, with a polynomial gauge witness modulo p^2 and a complete parameter-space right inverse. Not the full scalar source gauge resolution.\"}\n";
        report.close();if(!payload||!report||std::rename((std::string(argv[3])+".tmp").c_str(),argv[3]))throw std::runtime_error("output write");
        ck(cudaDeviceReset());return 0;
    }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}
}
