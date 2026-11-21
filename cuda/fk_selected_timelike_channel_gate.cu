// Device-resident exact sketch and rank of a literal timelike Clifford restriction.
#define FK_RANK_DEVICE_ONLY
#define FK_TIMELIKE_BANK_INPUT
#include "fk_g27_cartan_rank.cu"
#include <array>
#include <fstream>
#include <stdexcept>
#include <string>

struct Word2 {uint16_t a,b;};
struct Action {int32_t j,create,sign;};
static_assert(sizeof(Word2)==4 && sizeof(Action)==12);

__host__ __device__ uint64_t mix(uint64_t x) {
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}

__global__ void stage_rows(uint32_t* acc,int rows,int n,
    const uint32_t* off,const Word2* bank,const Action* acts,const Word2* keys,uint64_t seed) {
    const int col=blockIdx.x,a=threadIdx.x;
    if(col>=n || a>=32) return;
    const auto src=keys[col];
    const auto dc=acts[a];
    const unsigned bit=1u<<dc.j, f=src.b;
    if(bool(f&bit)==bool(dc.create))return;
    const unsigned next=f^bit;
    const int sign=(__popc(f&(bit-1))&1)?-dc.sign:dc.sign;
    const unsigned si=unsigned(src.a)*32u+a;
    for(unsigned j=off[si];j<off[si+1];++j) {
        const auto r=bank[j];
        const uint64_t h=mix(((uint64_t(next)<<12)|r.a)^seed);
        const uint32_t bucket=h%rows;
        const uint32_t coefficient=((h>>32)%(P-1))+1;
        const uint32_t v=(sign>0?r.b:P-r.b)*coefficient;
        atomicAdd(acc+size_t(col)*rows+bucket,v);
    }
}

__global__ void unpack(uint16_t* a,const uint32_t* acc,size_t n) {
    const size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if(k<n) a[k]=acc[k]%P;
}

template<class T> void read(std::ifstream& f,T& x) {
    if(!f.read(reinterpret_cast<char*>(&x),sizeof(T)))throw std::runtime_error("truncated header");
}
template<class T> std::vector<T> read_vec(std::ifstream& f,size_t n) {
    std::vector<T> v(n);
    if(!f.read(reinterpret_cast<char*>(v.data()),sizeof(T)*n))throw std::runtime_error("truncated body");
    return v;
}
void require(bool b,const char* m) {if(!b)throw std::runtime_error(m);}
void header(std::ifstream& f,const char* tag) {
    std::array<char,8> h;
    read(f,h);
    require(std::memcmp(h.data(),tag,8)==0,"bad magic");
}

int main(int argc,char** argv) {
    try {
        if(argc!=3) throw std::runtime_error("usage: gate PROJECTOR JOB");
        std::ifstream fb(argv[1],std::ios::binary), fj(argv[2],std::ios::binary);
        header(fb,"FKTRBK01");header(fj,"FKTRJB01");
        uint32_t pb,po,nt,maxr,pj,n,m;uint64_t seed;
        read(fb,pb);read(fb,po);read(fb,nt);read(fb,maxr);
        read(fj,pj);read(fj,n);read(fj,m);read(fj,seed);
        require(pb==P&&pj==P&&po==65537&&nt&&n&&m>=n&&m<40000,"bad dimensions/prime");
        require(uint64_t(16)*maxr*(P-1)*(P-1)<(1ULL<<32),"capacity insufficient");
        auto off=read_vec<uint32_t>(fb,po);auto ins=read_vec<Word2>(fb,nt);
        auto acts=read_vec<Action>(fj,32);auto keys=read_vec<Word2>(fj,n);
        require(fb.peek()==EOF&&fj.peek()==EOF,"trailing bytes");
        require(off[0]==0&&off.back()==nt,"bad route offsets");
        for(size_t j=1;j<off.size();j++)require(off[j]>=off[j-1]&&off[j]-off[j-1]<=maxr,"bad route extent");
        for(auto r:ins)require(r.a<4096&&r.b>0&&r.b<P,"bad route values");
        std::array<int,16> seen{};
        for(auto a:acts) {
            require(a.j>=0&&a.j<16&&(a.create==0||a.create==1)&&(a.sign==1||a.sign==-1),"bad charge action");
            seen[a.j]|=(1<<a.create);
        }
        for(auto n:seen)require(n==3,"incomplete oscillator");
        for(auto a:keys)require(a.a<2048,"bad form mask");
        auto dof=copy_bank_vector(off);auto din=copy_bank_vector(ins);
        auto dac=copy_bank_vector(acts);auto dkey=copy_bank_vector(keys);
        const size_t count=size_t(n)*m;
        uint32_t *acc;uint16_t *mat0;
        CUDA(cudaMalloc(&acc,count*4));CUDA(cudaMalloc(&mat0,count*2));
        cudaEvent_t s,t;CUDA(cudaEventCreate(&s));CUDA(cudaEventCreate(&t));
        CUDA(cudaEventRecord(s));
        CUDA(cudaMemset(acc,0,count*4));
        stage_rows<<<n,32>>>(acc,m,n,dof,din,dac,dkey,seed);
        CUDA(cudaGetLastError());
        unpack<<<(count+B-1)/B,B>>>(mat0,acc,count);
        CUDA(cudaGetLastError());
        CUDA(cudaEventRecord(t));CUDA(cudaEventSynchronize(t));
        float sm,rm;CUDA(cudaEventElapsedTime(&sm,s,t));
        CUDA(cudaEventDestroy(s));CUDA(cudaEventDestroy(t));
        CUDA(cudaFree(acc));CUDA(cudaFree(dof));CUDA(cudaFree(din));CUDA(cudaFree(dac));CUDA(cudaFree(dkey));
        if(const char* path=std::getenv("FK_TIMELIKE_GATE_EXPORT")) {
            std::vector<uint16_t> z(count);
            CUDA(cudaMemcpy(z.data(),mat0,count*2,cudaMemcpyDeviceToHost));
            std::ofstream f(path,std::ios::binary);
            require(bool(f.write(reinterpret_cast<const char*>(z.data()),count*2)),"cannot export");
        }
        const int rank=fk_cartan_rank_device(mat0,m,n,n,&rm);
        require(rank>=0,"reduction failed");
        CUDA(cudaFree(mat0));
        printf("{\"prime\":%d,\"rows\":%u,\"columns\":%u,\"rank\":%d,\"staging_ms\":%.5f,\"rank_ms\":%.5f}\n",
               P,m,n,rank,sm,rm);
    } catch(const std::exception& e) {fprintf(stderr,"%s\n",e.what());return 1;}
}
