// Sparse exact B5 AST projection over F257 or F241.
#include "fk_b5_extremal_plan.hpp"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <utility>
#include <cuda_runtime.h>

using namespace fk_b5;
constexpr unsigned B=256;
#define CUDA(expr) do { auto st_=(expr); if(st_!=cudaSuccess) throw std::runtime_error(#expr ": "+std::string(cudaGetErrorString(st_))); } while(0)
struct Table {Key* keys;unsigned* vals;unsigned capacity;};
struct DeviceAction {const unsigned* offsets;const Term* edges;unsigned mask;};
struct Rotate {const Term *s,*h;};
struct Word {unsigned coefficient;std::vector<unsigned> roots;};
struct Transfer {
    std::vector<Word> words;
    std::array<Term,spin> s;
    std::array<Term,frame> h;
};

__device__ unsigned address(Key z,unsigned n) {
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;
    z=(z^(z>>27))*0x94d049bb133111ebull;
    return unsigned(z^(z>>31))&(n-1);
}
__device__ void add_item(Table t,Key k,unsigned v,unsigned* failed) {
    unsigned a=address(k,t.capacity);
    for(unsigned z=0;z<1024;++z) {
        Key j=atomicCAS(t.keys+a,0ull,k);
        if(j==k||!j){atomicAdd(t.vals+a,v);return;}
        a=(a+1)&(t.capacity-1);
    }
    atomicExch(failed,1);
}
__device__ unsigned lookup(Table t,Key k,unsigned* failed) {
    unsigned a=address(k,t.capacity);
    for(unsigned z=0;z<1024;++z) {
        Key j=t.keys[a];
        if(!j)return 0;
        if(j==k)return t.vals[a];
        a=(a+1)&(t.capacity-1);
    }
    atomicExch(failed,1);
    return 0;
}
__global__ void seed_table(const Coefficient* a,unsigned n,Table out,unsigned* failed) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) add_item(out,a[i].key,a[i].value,failed);
}
template<unsigned p> __global__ void step(Table a,Table t,DeviceAction op,unsigned* failed) {
    static_assert(uint64_t(p-1)*(p-1)<(1ull<<32));
    static_assert(uint64_t(p-1)*(32*32+320)<(1ull<<32));
    unsigned idx=blockIdx.x*blockDim.x+threadIdx.x;
    if(idx>=a.capacity) return;
    Key key=a.keys[idx];
    if(!key)return;
    unsigned x=a.vals[idx]%p;
    if(!x)return;
    uint32_t m=key>>9,h=key&511,z=m&op.mask;
    // Per destination, no more than 32^2 wedge terms and 320 frame terms.
    // Every term is reduced before addition; the unsigned table cannot wrap.
    while(z) {
        unsigned j=__ffs(z)-1, b=1u<<j;
        z^=b;
        for(unsigned k=op.offsets[j];k<op.offsets[j+1];++k) {
            Term edge=op.edges[k];
            unsigned d=1u<<edge.dst;
            if(m&d)continue;
            const unsigned lo=min(d,b),hi=max(d,b);
            unsigned c=edge.val*x%p;
            if(__popc(m&(hi-lo)&~lo)&1)c=p-c;
            add_item(t,(Key(m^b^d)<<9)|h,c,failed);
        }
    }
    for(unsigned k=op.offsets[spin+h];k<op.offsets[spin+h+1];++k) {
        Term edge=op.edges[k];
        add_item(t,(Key(m)<<9)|edge.dst,edge.val*x%p,failed);
    }
}
template<unsigned p> __global__ void add_vector(Table src,Table dst,unsigned k,unsigned* failed) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=src.capacity)return;
    Key key=src.keys[i];
    if(!key)return;
    unsigned c=(src.vals[i]%p)*k%p;
    if(c)add_item(dst,key,c,failed);
}
template<unsigned p> __global__ void count_terms(Table src,unsigned* out) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    const bool active=i<src.capacity && src.keys[i] && (src.vals[i]%p);
    const unsigned q=__ballot_sync(0xffffffffu,active);
    if((threadIdx.x&31)==0 && q) atomicAdd(out,__popc(q));
}
template<unsigned p> __global__ void read_terms(Table t,const Coefficient* a,
                                                unsigned n,unsigned* out,unsigned* failed) {
    unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n)out[i]=lookup(t,a[i].key,failed)%p;
}
constexpr unsigned fingerprint_rows=256;
template<unsigned p> __global__ void fingerprint(Table t,unsigned long long* rows) {
    __shared__ unsigned local[fingerprint_rows];
    static_assert(fingerprint_rows==B);
    unsigned j=threadIdx.x;
    local[j]=0;
    __syncthreads();
    unsigned i=blockIdx.x*blockDim.x+j;
    if(i<t.capacity && t.keys[i]) {
        Key z=t.keys[i];
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;
        z=(z^(z>>27))*0x94d049bb133111ebull;
        z^=z>>31;
        const unsigned v=t.vals[i]%p;
        if(v)atomicAdd(local+(z%fingerprint_rows),v*(1+unsigned((z>>32)%(p-1))));
    }
    // Local sum <= 256*(256^2); global sum <= (2^24)*(256^2).
    __syncthreads();
    if(local[j])atomicAdd(rows+j,(unsigned long long)local[j]);
}
template<unsigned p> __global__ void rotate(Table a,Table t,Rotate R,unsigned* failed) {
    const unsigned i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=a.capacity)return;
    const Key k=a.keys[i];
    if(!k)return;
    unsigned v=a.vals[i]%p;
    if(!v)return;
    unsigned m=k>>9, dst=0, par=0;
    Term f=R.h[k&511];
    v=v*f.val%p;
    while(m){
        const auto j=__ffs(m)-1;
        m^=1u<<j;
        const auto t=R.s[j];
        const unsigned b=1u<<t.dst;
        par^=__popc(dst&~(b-1));
        dst|=b;
        v=v*t.val%p;
    }
    if(par&1)v=p-v;
    if(v)add_item(t,(Key(dst)<<9)|f.dst,v,failed);
}
template<class T> T* device_copy(const T* a,size_t n) {
    if(!n)return nullptr;
    T* ret=nullptr;
    CUDA(cudaMalloc(&ret,n*sizeof(T)));
    CUDA(cudaMemcpy(ret,a,n*sizeof(T),cudaMemcpyHostToDevice));
    return ret;
}
Table get_table(unsigned n) {
    Table a{nullptr,nullptr,n};
    CUDA(cudaMalloc(&a.keys,n*sizeof(Key)));
    CUDA(cudaMalloc(&a.vals,n*sizeof(unsigned)));
    return a;
}
void reset(Table v) {
    CUDA(cudaMemset(v.keys,0,v.capacity*sizeof(Key)));
    CUDA(cudaMemset(v.vals,0,v.capacity*sizeof(unsigned)));
}
DeviceAction stage(const Action& a) {
    return {device_copy(a.offsets.data(),a.offsets.size()),device_copy(a.terms.data(),a.terms.size()),a.spin_columns};
}

struct Resident {
    unsigned *failed,*stat,*one,*device_out;
    unsigned long long* fingerprints=nullptr;
    Coefficient *seeds,*probes;
    Rotate rotor{nullptr,nullptr};
    std::array<DeviceAction,roots> raise{},lower{};
    std::array<Table,6> mem;
    size_t max_seed,max_probe;
    Resident(const Plan& plan,unsigned capacity,size_t ns,size_t np,bool hash,const Transfer* t=nullptr)
        : max_seed(ns),max_probe(np) {
        CUDA(cudaMalloc(&failed,sizeof(unsigned)));
        CUDA(cudaMalloc(&stat,(roots+5)*sizeof(unsigned)));
        CUDA(cudaMalloc(&one,sizeof(unsigned)));
        CUDA(cudaMalloc(&device_out,np*sizeof(unsigned)));
        CUDA(cudaMalloc(&seeds,ns*sizeof(Coefficient)));
        CUDA(cudaMalloc(&probes,np*sizeof(Coefficient)));
        if(hash)CUDA(cudaMalloc(&fingerprints,fingerprint_rows*sizeof(unsigned long long)));
        for(unsigned i=0;i<roots;++i){
            raise[i]=stage(plan.factors[i].raise);
            lower[i]=stage(plan.factors[i].lower);
        }
        for(auto& q:mem)q=get_table(capacity);
        if(t)rotor={device_copy(t->s.data(),spin),device_copy(t->h.data(),frame)};
    }
    ~Resident() {
        cudaFree(failed); cudaFree(stat); cudaFree(one); cudaFree(device_out);
        cudaFree(seeds); cudaFree(probes); cudaFree(fingerprints);
        cudaFree(const_cast<Term*>(rotor.s));cudaFree(const_cast<Term*>(rotor.h));
        for(auto& q:mem){cudaFree(q.keys);cudaFree(q.vals);}
        for(auto* v:{&raise,&lower})for(auto q:*v){
            cudaFree(const_cast<unsigned*>(q.offsets));
            cudaFree(const_cast<Term*>(q.edges));
        }
    }
};

Transfer load_transfer(const std::string& path,const Plan& plan) {
    std::ifstream f(path);
    Transfer t;
    std::string magic;
    unsigned p,n;
    if(!(f>>magic>>p>>n)||magic!="FK_B5_TRANSFER_1"||p!=unsigned(plan.p)||n<1||n>4096)
        throw std::runtime_error("bad transfer header");
    for(unsigned i=0;i<n;++i){
        Word w;
        unsigned l;
        if(!(f>>w.coefficient>>l)||w.coefficient<1||w.coefficient>=p||l>80)
            throw std::runtime_error("bad transfer word");
        for(unsigned j=0;j<l;++j){
            unsigned q;
            if(!(f>>q)||q>=roots||!plan.factors[q].simple)throw std::runtime_error("bad lowering index");
            w.roots.push_back(q);
        }
        t.words.push_back(std::move(w));
    }
    auto read_perm=[&](auto& table){
        std::vector<bool> seen(table.size());
        for(auto& q:table) {
            if(!(f>>q.dst>>q.val)||q.dst>=table.size()||!q.val||q.val>=p||seen[q.dst])
                throw std::runtime_error("bad inverse rotor entry");
            seen[q.dst]=true;
        }
    };
    read_perm(t.s);read_perm(t.h);
    if(f>>magic)throw std::runtime_error("trailing transfer data");
    return t;
}

bool exact_action_match(const Action& a,const Action& b) {
    return a.offsets==b.offsets && a.spin_columns==b.spin_columns &&
        a.terms.size()==b.terms.size() &&
        std::equal(a.terms.begin(),a.terms.end(),b.terms.begin(),[](Term x,Term y){
            return x.dst==y.dst && x.val==y.val;
        });
}

bool exact_root_match(const Plan& a,const Plan& b) {
    if(a.p!=b.p||a.exterior_grade!=b.exterior_grade)return false;
    for(unsigned i=0;i<roots;++i) {
        const auto &x=a.factors[i],&y=b.factors[i];
        if(x.cap!=y.cap||x.shift!=y.shift||x.simple!=y.simple||
           !exact_action_match(x.raise,y.raise)||!exact_action_match(x.lower,y.lower))return false;
    }
    return true;
}

template<unsigned p> int run(const Plan& plan,Resident& ctx,const char* output,const Transfer* transfer=nullptr) {
    using Clock=std::chrono::steady_clock;
    const auto start=Clock::now();
    auto sec=[&]{return std::chrono::duration<double>(Clock::now()-start).count();};
    auto failed=ctx.failed,stat=ctx.stat,one=ctx.one;
    CUDA(cudaMemset(failed,0,sizeof(unsigned)));
    CUDA(cudaMemset(stat,0,(roots+5)*sizeof(unsigned)));
    if(plan.seed.empty()||plan.readout.empty()||plan.seed.size()>ctx.max_seed||
       plan.readout.size()>ctx.max_probe)throw std::runtime_error("invalid resident vector sizes");
    auto seeds=ctx.seeds,probes=ctx.probes;
    CUDA(cudaMemcpy(seeds,plan.seed.data(),plan.seed.size()*sizeof(Coefficient),cudaMemcpyHostToDevice));
    CUDA(cudaMemcpy(probes,plan.readout.data(),plan.readout.size()*sizeof(Coefficient),cudaMemcpyHostToDevice));
    const auto &raise=ctx.raise,&lower=ctx.lower;
    const auto& mem=ctx.mem;
    const unsigned capacity=mem[0].capacity;
    auto r=mem[0], ret=mem[1];
    reset(r);
    if(!plan.seed.empty())seed_table<<<(plan.seed.size()+B-1)/B,B>>>(seeds,plan.seed.size(),r,failed);
    const unsigned grid=capacity/B;
    auto init=sec();
    auto action=[&](Table a,Table b,DeviceAction op) {
        reset(b);step<p><<<grid,B>>>(a,b,op,failed);
    };
    unsigned raises=0;
    std::vector<unsigned> powers;
    for(unsigned i=0;i<roots;++i) {
        const auto& f=plan.factors[i];
        reset(ret);
        add_vector<p><<<grid,B>>>(r,ret,1,failed);
        auto y=r;
        unsigned coeff=1,k=1;
        for(;k<=(unsigned)f.cap;++k) {
            auto dest=mem[2+(k&1)];
            action(y,dest,raise[i]);
            y=dest;
            CUDA(cudaMemset(one,0,sizeof(unsigned)));
            count_terms<p><<<grid,B>>>(y,one);
            unsigned n=0;
            CUDA(cudaMemcpy(&n,one,sizeof(unsigned),cudaMemcpyDeviceToHost));
            if(!n)break;
            auto z=y;
            for(unsigned q=0;q<k;++q) {
                auto w=mem[4+(q&1)];
                action(z,w,lower[i]);z=w;
            }
            coeff=(p-coeff)*inv(k*(f.shift+k)%p,p)%p;
            add_vector<p><<<grid,B>>>(z,ret,coeff,failed);
        }
        powers.push_back(k-1);
        count_terms<p><<<grid,B>>>(ret,stat+i);
        std::swap(r,ret);
    }
    for(unsigned j=0;j<roots;++j)if(plan.factors[j].simple){
        action(r,mem[2],raise[j]);
        count_terms<p><<<grid,B>>>(mem[2],stat+roots+raises++);
    }
    std::array<unsigned,roots+5> counts{};
    CUDA(cudaMemcpy(counts.data(),stat,counts.size()*sizeof(unsigned),cudaMemcpyDeviceToHost));
    auto device_out=ctx.device_out;
    read_terms<p><<<(plan.readout.size()+B-1)/B,B>>>(r,probes,plan.readout.size(),device_out,failed);
    std::vector<unsigned> values(plan.readout.size());
    CUDA(cudaMemcpy(values.data(),device_out,values.size()*sizeof(unsigned),cudaMemcpyDeviceToHost));
    unsigned err=0;
    CUDA(cudaMemcpy(&err,failed,sizeof(unsigned),cudaMemcpyDeviceToHost));
    if(err)throw std::runtime_error("sparse projection table overflow");
    unsigned num=0;
    for(auto j=roots;j<counts.size();++j)if(counts[j])throw std::runtime_error("nonzero simple raise");
    for(unsigned j=0;j<values.size();++j)num=(num+values[j]*plan.readout[j].value)%p;
    std::array<unsigned long long,fingerprint_rows> hashes{};
    if(ctx.fingerprints) {
        if constexpr(p<=257) {
            CUDA(cudaMemset(ctx.fingerprints,0,sizeof(hashes)));
            fingerprint<p><<<grid,B>>>(r,ctx.fingerprints);
            CUDA(cudaMemcpy(hashes.data(),ctx.fingerprints,sizeof(hashes),cudaMemcpyDeviceToHost));
        } else throw std::runtime_error("wide prime fingerprint not supported");
    }
    const auto wall=sec();
    unsigned transported=0;
    if(transfer) {
        reset(ret);
        for(const auto& w:transfer->words) {
            auto acc=r;
            for(unsigned j=0;j<w.roots.size();++j){
                auto dest=mem[2+(j&1)];
                action(acc,dest,lower[w.roots[j]]);
                acc=dest;
            }
            add_vector<p><<<grid,B>>>(acc,ret,w.coefficient,failed);
        }
        r=mem[4];reset(r);
        rotate<p><<<grid,B>>>(ret,r,ctx.rotor,failed);
        CUDA(cudaMemset(one,0,sizeof(unsigned)));
        count_terms<p><<<grid,B>>>(r,one);
        CUDA(cudaMemcpy(&transported,one,sizeof(unsigned),cudaMemcpyDeviceToHost));
        CUDA(cudaMemcpy(&err,failed,sizeof(unsigned),cudaMemcpyDeviceToHost));
        if(err)throw std::runtime_error("transport sparse table overflow");
        if(!transported)throw std::runtime_error("zero transported support");
    }
    const auto through_transport=sec();
    if(output) {
        std::vector<Key> keys(capacity);
        std::vector<unsigned> vals(capacity);
        CUDA(cudaMemcpy(keys.data(),r.keys,keys.size()*sizeof(Key),cudaMemcpyDeviceToHost));
        CUDA(cudaMemcpy(vals.data(),r.vals,vals.size()*sizeof(unsigned),cudaMemcpyDeviceToHost));
        std::vector<std::pair<Key,unsigned>> occ;
        for(unsigned j=0;j<keys.size();++j)if(keys[j]&&vals[j]%p)occ.emplace_back(keys[j],vals[j]%p);
        if(occ.size()!=(transfer?transported:counts[roots-1]))throw std::runtime_error("export support mismatch");
        std::sort(occ.begin(),occ.end());
        std::ofstream f(output,std::ios::binary);
        for(auto [k,x]:occ){
            f.write(reinterpret_cast<char*>(&k),sizeof(k));
            f.write(reinterpret_cast<char*>(&x),sizeof(x));
        }
        if(!f)throw std::runtime_error("cannot export projected vector");
    }
    std::cout<<"{\"prime\":"<<p<<",\"functional_residue\":"<<num<<",\"final_support\":"<<counts[roots-1]
             <<",\"simple_raises_zero\":"<<raises<<",\"capacity\":"<<capacity
             <<",\"init_seconds\":"<<init<<",\"wall_seconds_before_export\":"<<wall
             <<",\"supports\":[";
    for(auto i=0u;i<roots;++i)std::cout<<(i?",":"")<<counts[i];
    std::cout<<"],\"included_powers\":[";
    for(auto i=0u;i<roots;++i)std::cout<<(i?",":"")<<powers[i];
    std::cout<<"],\"functional_coordinates\":[";
    for(auto i=0u;i<values.size();++i)std::cout<<(i?",":"")<<values[i];
    std::cout<<"]";
    if(ctx.fingerprints) {
        std::cout<<",\"linear_fingerprint\":[";
        for(unsigned i=0;i<hashes.size();++i)std::cout<<(i?",":"")<<hashes[i]%p;
        std::cout<<"]";
    }
    if(transfer)std::cout<<",\"transported_support\":"<<transported
                         <<",\"through_transport_seconds\":"<<through_transport
                         <<",\"wall_seconds_with_export\":"<<sec();
    std::cout<<"}\n"<<std::flush;
    return 0;
}
int main(int argc,char** argv) try {
    if(argc>=4&&(std::string(argv[1])=="--fingerprints"||std::string(argv[1])=="--transport")){
        const bool transport=std::string(argv[1])=="--transport";
        if(transport&&argc<6)throw std::runtime_error("usage: --transport table_log2 transfer.plan outdir plan...");
        unsigned bits=std::stoul(argv[2]);
        if(bits<8||bits>24)throw std::runtime_error("invalid table size");
        size_t ns=0,np=0;
        std::vector<Plan> plans;
        for(int j=transport?5:3;j<argc;++j) {
            plans.push_back(load(argv[j]));
            const auto& q=plans.back();
            if(!exact_root_match(q,plans.front()))throw std::runtime_error("mixed resident root plans");
            ns=std::max(ns,q.seed.size());np=std::max(np,q.readout.size());
        }
        Transfer T;
        if(plans.front().p>257)throw std::runtime_error("wide primes require standalone export");
        if(transport)T=load_transfer(argv[3],plans.front());
        Resident ctx(plans.front(),1u<<bits,ns,np,true,transport?&T:nullptr);
        for(unsigned j=0;j<plans.size();++j){
            const auto& q=plans[j];
            const auto dest=transport?(std::filesystem::path(argv[4])/
                (std::filesystem::path(argv[5+j]).stem().string()+".anchor.bin")).string():std::string();
            if(q.p==257)run<257>(q,ctx,transport?dest.c_str():nullptr,transport?&T:nullptr);
            else run<241>(q,ctx,transport?dest.c_str():nullptr,transport?&T:nullptr);
        }
        return 0;
    }
    if(argc<2||argc>4)throw std::runtime_error("usage: B5-project plan [table_log2 [projected.bin]] or B5-project --fingerprints table_log2 plan...");
    Plan plan=load(argv[1]);
    unsigned bits=argc>=3?std::stoul(argv[2]):21;
    if(bits<8||bits>24||plan.seed.empty()||plan.readout.empty())
        throw std::runtime_error("invalid dimensions");
    Resident ctx(plan,1u<<bits,plan.seed.size(),plan.readout.size(),false);
    auto out=argc==4?argv[3]:nullptr;
    switch(plan.p){
        case 257:return run<257>(plan,ctx,out);
        case 241:return run<241>(plan,ctx,out);
        case 65521:return run<65521>(plan,ctx,out);
        case 65519:return run<65519>(plan,ctx,out);
        case 65497:return run<65497>(plan,ctx,out);
        case 65479:return run<65479>(plan,ctx,out);
        default:throw std::runtime_error("unsupported prime");
    }
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 2;}
