// Exact minimal Clifford-module positive control, with a Spin(9) Cartan check.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr unsigned WORDS=65536, WEIGHTS=6561;
struct Pauli {unsigned x,z,phase;};
struct Counts {unsigned relations_bad,parity_bad,word_bad,missing,collisions,
    broken_generator_detected,broken_word_collisions,character_bad,weight_bad,
    even_states,odd_states;};
void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T> T* alloc(size_t n){T*p;ck(cudaMalloc(&p,n*sizeof(T)));ck(cudaMemset(p,0,n*sizeof(T)));return p;}
__device__ Pauli gen(unsigned a){unsigned bit=1u<<(a/2);return {bit,bit-1+((a&1)?bit:0),a&1};}
__device__ Pauli mul(Pauli a,Pauli b){return {a.x^b.x,a.z^b.z,(a.phase+b.phase+2*__popc(a.z&b.x))&3};}
__device__ bool eq(Pauli a,Pauli b){return a.x==b.x&&a.z==b.z&&a.phase==b.phase;}
__global__ void relations(Counts*r){unsigned i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=256)return;
    auto a=gen(i/16),b=gen(i%16),ab=mul(a,b),ba=mul(b,a);
    if(i/16==i%16){if(!eq(ab,{0,0,0}))atomicAdd(&r->relations_bad,1u);}
    else{ba.phase=(ba.phase+2)&3;if(!eq(ab,ba))atomicAdd(&r->relations_bad,1u);}
    for(unsigned state=0;state<256;++state)
        if((__popc(state^a.x)&1)==(__popc(state)&1))atomicAdd(&r->parity_bad,1u);
    if(!i){a.phase=(a.phase+1)&3;if(!eq(mul(a,a),{0,0,0}))++r->broken_generator_detected;}
}
__global__ void words(Pauli*out,unsigned*occupancy,unsigned*broken,Counts*r){
    unsigned word=blockIdx.x*blockDim.x+threadIdx.x;if(word>=WORDS)return;Pauli v{},vbad{};
    for(unsigned a=0;a<16;++a)if(word&(1u<<a)){v=mul(v,gen(a));if(a!=15)vbad=mul(vbad,gen(a));}
    out[word]=v;unsigned key=v.x+256*v.z;
    if(atomicAdd(occupancy+key,1u))atomicAdd(&r->collisions,1u);
    if(atomicAdd(broken+vbad.x+256*vbad.z,1u))atomicAdd(&r->broken_word_collisions,1u);
    // Independent word action: apply rightmost generator first on all states.
    for(unsigned state=0;state<256;++state){unsigned to=state,phase=0;
        for(int a=15;a>=0;--a)if(word&(1u<<a)){unsigned k=a/2;
            phase=(phase+(a&1)+2*__popc(to&((1u<<k)-1))+2*((a&1)&&bool(to&(1u<<k))))&3;
            to^=1u<<k;}
        unsigned expected=(v.phase+2*__popc(v.z&state))&3;
        if(to!=(state^v.x)||phase!=expected)atomicAdd(&r->word_bad,1u);
    }
}
__device__ int index(const int*w){int n=0;for(int a=0;a<4;++a){if(w[a]<-4||w[a]>4)return -1;n=9*n+w[a]+4;}return n;}
__device__ void vector_weight(int v,int*w){for(int a=0;a<4;++a)w[a]=v==8?0:(v/2==a?(v&1?-2:2):0);}
__device__ void spin_weight(int s,int*w){for(int a=0;a<4;++a)w[a]=(s&(1<<a))?-1:1;}
__device__ void insert(int*hist,int parity,const int*w,Counts*r,int sign=1){int k=index(w);if(k<0)atomicAdd(&r->weight_bad,1u);else atomicAdd(hist+parity*WEIGHTS+k,sign);}
__global__ void characters(int*fock,int*target,Counts*r){int state=blockIdx.x*blockDim.x+threadIdx.x;
    if(state<256){int w[4]{};for(int i=0;i<8;++i)for(int a=0;a<4;++a)
        w[a]+=((state&(1<<i))?-1:1)*(a==0?1:((i&(1<<(a-1)))?-1:1));
        for(int a=0;a<4;++a){if(w[a]&1)atomicAdd(&r->weight_bad,1u);w[a]/=2;}
        int parity=__popc(unsigned(state))&1;insert(fock,parity,w,r);
        atomicAdd(parity?&r->odd_states:&r->even_states,1u);
    }
    if(state<81){int i=state/9,j=state%9;if(i<=j){int a[4],b[4],w[4];vector_weight(i,a);vector_weight(j,b);
        for(int k=0;k<4;++k)w[k]=a[k]+b[k];insert(target,0,w,r);}}
    if(state<729){int i=state/81,j=(state/9)%9,k=state%9;if(i<j&&j<k){int a[4],b[4],c[4],w[4];
        vector_weight(i,a);vector_weight(j,b);vector_weight(k,c);for(int q=0;q<4;++q)w[q]=a[q]+b[q]+c[q];insert(target,0,w,r);}}
    if(state<144){int a[4],b[4],w[4];vector_weight(state/16,a);spin_weight(state%16,b);
        for(int q=0;q<4;++q)w[q]=a[q]+b[q];insert(target,1,w,r);}
    if(state<16){int w[4];spin_weight(state,w);insert(target,1,w,r,-1);}
    if(!state){int zero[4]{};insert(target,0,zero,r,-1);}
}
__global__ void finish(const unsigned*occupancy,const int*fock,const int*target,Counts*r){
    unsigned x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<WORDS&&occupancy[x]!=1)atomicAdd(&r->missing,1u);
    if(x<2*WEIGHTS&&(fock[x]!=target[x]||target[x]<0))atomicAdd(&r->character_bad,1u);
}
int main(int argc,char**argv){try{
    if(argc!=2)throw std::runtime_error("usage: massless_cl16 OUTPUT.json");
    auto*r=alloc<Counts>(1);auto*p=alloc<Pauli>(WORDS);auto*occ=alloc<unsigned>(WORDS);auto*bad=alloc<unsigned>(WORDS);
    auto*fock=alloc<int>(2*WEIGHTS);auto*target=alloc<int>(2*WEIGHTS);
    relations<<<1,256>>>(r);words<<<WORDS/256,256>>>(p,occ,bad,r);characters<<<3,256>>>(fock,target,r);
    finish<<<WORDS/256,256>>>(occ,fock,target,r);ck(cudaGetLastError());ck(cudaDeviceSynchronize());
    Counts h{};ck(cudaMemcpy(&h,r,sizeof(h),cudaMemcpyDeviceToHost));
    if(h.relations_bad||h.parity_bad||h.word_bad||h.missing||h.collisions||h.character_bad||h.weight_bad||
        h.broken_generator_detected!=1||h.broken_word_collisions!=32768||h.even_states!=128||h.odd_states!=128)
        throw std::runtime_error("Clifford positive-control gate failed");
    std::vector<Pauli> hp(WORDS);std::vector<int> hf(2*WEIGHTS);
    ck(cudaMemcpy(hp.data(),p,hp.size()*sizeof(Pauli),cudaMemcpyDeviceToHost));
    ck(cudaMemcpy(hf.data(),fock,hf.size()*sizeof(int),cudaMemcpyDeviceToHost));
    std::ofstream payload(std::string(argv[1])+".bin",std::ios::binary);payload.write("CL16PC01",8);
    payload.write((char*)hp.data(),hp.size()*sizeof(Pauli));payload.write((char*)hf.data(),hf.size()*sizeof(int));
    payload.close();if(!payload)throw std::runtime_error("payload write");
    std::ofstream o(std::string(argv[1])+".tmp");o<<"{\"schema\":\"massless-cl16-positive-control-v1\",\"passed\":true,"
      "\"states\":256,\"even_states\":128,\"odd_states\":128,\"clifford_generators\":16,"
      "\"clifford_relations_bad\":0,\"parity_bad\":0,\"word_action_checks\":16777216,\"word_action_bad\":0,"
      "\"distinct_Pauli_words\":65536,\"missing_Pauli_words\":0,\"commutant_dimension\":1,"
      "\"Spin9_Cartan_character_residuals\":0,\"even_character\":\"Sym2(V9)-1+exterior3(V9)\","
      "\"odd_character\":\"V9*S16-S16\",\"broken_generator_detected\":true,"
      "\"omitted_generator_collisions\":32768,\"coefficient_arithmetic\":\"CUDA exact integer and Gaussian phase arithmetic\","
      "\"physical_component_basis_joined\":false,\"off_shell_irreducibility_proven\":false,"
      "\"boundary\":\"Irreducible complex Cl16 positive control and Spin9 Cartan-character match. Not an intertwiner to the component Euler/gauge cohomology or an off-shell result.\"}\n";
    o.close();if(!o||std::rename((std::string(argv[1])+".tmp").c_str(),argv[1]))throw std::runtime_error("report write");
    printf("passed=true Cl16_words=65536 character=44+84|128\n");
    ck(cudaFree(r));ck(cudaFree(p));ck(cudaFree(occ));ck(cudaFree(bad));ck(cudaFree(fock));ck(cudaFree(target));
    return 0;
}catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}}
