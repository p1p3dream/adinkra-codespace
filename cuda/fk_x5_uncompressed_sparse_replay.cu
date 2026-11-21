// Exact uncompressed highest-X5 division. Raw input is the checked 23-byte term stream.
// CUDA accumulates every canonical residual row, without a sketch or momentum evaluation.
#include <cuda_runtime.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <future>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using U=uint32_t;
using K=unsigned long long;
struct Z {U r,i;};
struct Edge {U index; Z z;};
struct Tables {U nc[32],nb[32*32]; Edge c[32*32],b[32*32*11];};
struct Slot {K key; U r,i;};
struct Counts {K multiplier,leading,cubic,used_m,used_r,errors;};
static void check(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
template<class T> struct Device {
    T* ptr=nullptr;
    explicit Device(size_t n){check(cudaMalloc(&ptr,sizeof(T)*n));}
    ~Device(){if(ptr)cudaFree(ptr);}
    Device(const Device&)=delete;
};
__host__ __device__ K hash(K x){
    x^=x>>30; x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27; x*=0x94d049bb133111ebULL; return x^(x>>31);
}
template<U P> __host__ __device__ constexpr U add(U a,U b){U s=a+b;return s>=P?s-P:s;}
template<U P> __host__ __device__ constexpr U neg(U a){return a?P-a:0;}
template<U P> __host__ __device__ constexpr U mul(U a,U b){return U((K(a)*b)%P);}
template<U P> __host__ __device__ Z mulz(Z a,Z b){
    return {add<P>(mul<P>(a.r,b.r),neg<P>(mul<P>(a.i,b.i))),add<P>(mul<P>(a.r,b.i),mul<P>(a.i,b.r))};
}
template<U P> __host__ __device__ Z scale(Z x,U a){return {mul<P>(x.r,a),mul<P>(x.i,a)};}
template<U P> __host__ __device__ Z sign(Z z,bool minus){return minus?Z{neg<P>(z.r),neg<P>(z.i)}:z;}
template<U P> __host__ __device__ constexpr U inverse20(){
    for(U j=1;j<20;++j)if((K(j)*P+1)%20==0)return U((K(j)*P+1)/20);
    return 0U;
}
template<U P> __device__ void addmod(U* dest,U v){
    if(!v)return;
    U old=atomicAdd(dest,0U),seen;
    do {seen=old;old=atomicCAS(dest,seen,add<P>(seen,v));}while(old!=seen);
}
template<U P> __device__ void insert(Slot* map,K mask,K key,Z value,Counts* c){
    if(!(value.r|value.i))return;
    K i=hash(key)&mask;
    for(U j=0;j<1024;++j,i=(i+1)&mask){
        K pre=atomicCAS(&map[i].key,0ULL,key);
        if(pre==0 || pre==key){addmod<P>(&map[i].r,value.r);addmod<P>(&map[i].i,value.i);return;}
    }
    atomicAdd(&c->errors,1ULL);
}
__host__ __device__ U load32(const unsigned char* b){return U(b[0])|(U(b[1])<<8)|(U(b[2])<<16)|(U(b[3])<<24);}
template<U P> __host__ __device__ U signed128(const unsigned char* b){
    constexpr U radix=U((1ULL<<32)%P), shift=mul<P>(mul<P>(radix,radix),mul<P>(radix,radix));
    U x=0;
    for(int i=12;i>=0;i-=4)x=add<P>(mul<P>(x,radix),load32(b+i)%P);
    return b[15]&128 ? add<P>(x,neg<P>(shift)) : x;
}
__host__ __device__ K key(U a,U b,U d,U row,U exterior){
    return (K(a)<<32)|(K(b)<<36)|(K(d)<<40)|(K(row)<<44)|exterior;
}
__host__ __device__ K cubic_key(U a,U b,U d,U row,U exterior){
    if(d<a){U t=a;a=d;d=t;}
    if(d<b){U t=b;b=d;d=t;}
    if(a>b){U t=a;a=b;b=t;}
    return key(a,b,d,row,exterior);
}
__host__ __device__ U popc(U m){
#ifdef __CUDA_ARCH__
    return __popc(m);
#else
    return __builtin_popcount(m);
#endif
}
__host__ __device__ bool left_odd(U m,U i){return popc(m&((1U<<i)-1))&1;}
__host__ __device__ bool right_odd(U m,U i){return (popc(m)-popc(m&((1U<<i)-1)))&1;}

template<U P> __global__ void raw(const unsigned char* bytes,K n,int weight,const Tables* t,
        Slot* m,K mm,Slot* r,K rm,Counts* counts,bool mutate){
    constexpr U div=inverse20<P>();
    static_assert(div>0 && mul<P>(div,20)==1);
    U scale_col=weight<0?P-U(-weight):U(weight);
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        const unsigned char* v=bytes+i*23;
        U a=v[0],b=v[1],s=v[2],bits=load32(v+3);
        if(a>b || b>=11 || s>=32 || __popc(bits)!=12){atomicAdd(&counts->errors,1ULL);continue;}
        U x=signed128<P>(v+7);
        if(mutate && i==0)x=add<P>(x,1);
        x=mul<P>(x,scale_col);
        if(!x)continue;
        for(U k=0;k<t->nc[s];++k){
            Edge out=t->c[s*32+k];U row=out.index;
            Z z=scale<P>(out.z,x);
            if(!(bits&1)){
                U plus=bits|1;
                // Each input is in degree twelve, so wedge on the right by 0 is positive.
                insert<P>(r,rm,key(a,b,15,row,plus),sign<P>(z,true),counts);
                if(plus&(1U<<row)){
                    Z v=scale<P>(sign<P>(z,left_odd(plus,row)),div);
                    insert<P>(m,mm,key(a,b,15,0,plus^(1U<<row)),v,counts);
                }
            }
            for(U remaining=bits;remaining;remaining&=remaining-1){
                U j=__ffs(remaining)-1, pair=j; // bracket[0][j]
                Z coef=sign<P>(z,!left_odd(bits,j)); // subtract observed cubic
                for(U k=0;k<t->nb[pair];++k){
                    Edge e=t->b[pair*11+k];
                    insert<P>(r,rm,cubic_key(a,b,e.index,row,bits^(1U<<j)),mulz<P>(coef,e.z),counts);
                }
            }
        }
    }
}
template<U P> __global__ void expand(const Slot* m,K n,const Tables* t,Slot* r,K rm,Counts* counts){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        Slot s=m[i];
        if(!(s.r|s.i))continue;
        U a=U(s.key>>32)&15,b=U(s.key>>36)&15,bits=U(s.key); Z z{s.r,s.i};
        if(!s.key || a>b || b>=11 || __popc(bits)!=12){atomicAdd(&counts->errors,1ULL);continue;}
        for(U row=0;row<32;++row){
            if(!(bits&(1U<<row)))
                insert<P>(r,rm,key(a,b,15,row,bits|(1U<<row)),sign<P>(z,right_odd(bits,row)),counts);
        }
        for(U remaining=bits;remaining;remaining&=remaining-1){
            U j=__ffs(remaining)-1;
            Z coef=sign<P>(z,!left_odd(bits,j)); // right contraction in even degree
            for(U row=0;row<32;++row){
                U pair=j*32+row;
                for(U k=0;k<t->nb[pair];++k){
                    Edge e=t->b[pair*11+k];
                    insert<P>(r,rm,cubic_key(a,b,e.index,row,bits^(1U<<j)),mulz<P>(coef,e.z),counts);
                }
            }
        }
    }
}
__global__ void count_slots(const Slot* s,K n,Counts* c,bool m){
    U a=0,b=0,used=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        Slot x=s[i];
        if(x.key)++used;
        if(x.r|x.i){if(((x.key>>40)&15)==15)++a;else ++b;}
    }
    for(int j=16;j;j>>=1){a+=__shfl_down_sync(0xffffffff,a,j);b+=__shfl_down_sync(0xffffffff,b,j);used+=__shfl_down_sync(0xffffffff,used,j);}
    if(threadIdx.x%32==0){
        if(m){if(a)atomicAdd(&c->multiplier,K(a));if(used)atomicAdd(&c->used_m,K(used));}
        else{if(a)atomicAdd(&c->leading,K(a));if(b)atomicAdd(&c->cubic,K(b));if(used)atomicAdd(&c->used_r,K(used));}
    }
}
static U readu(std::istream& f){std::array<unsigned char,4>b{}; if(!f.read(reinterpret_cast<char*>(b.data()),4))throw std::runtime_error("bad table length");return U(b[0])|(U(b[1])<<8)|(U(b[2])<<16)|(U(b[3])<<24);}
static Z readz(std::istream&f,U p){U r=readu(f),i=readu(f);if(r>=p||i>=p)throw std::runtime_error("noncanonical table residue");return{r,i};}
static Tables tables(std::istream& f,U p){
    Tables t{};
    for(U i=0;i<32;++i)for(U j=0;j<32;++j){Z z=readz(f,p);if(z.r|z.i)t.c[32*i+t.nc[i]++]={j,z};}
    for(U i=0;i<1024;++i)for(U j=0;j<11;++j){Z z=readz(f,p);if(z.r|z.i)t.b[11*i+t.nb[i]++]={j,z};}
    return t;
}
struct Input {std::vector<unsigned char> v; std::unique_ptr<Device<unsigned char>> d; size_t n;
    Input(const std::string& name,bool cpu):v(),n(size(name)/23){
        v.resize(n*23);std::ifstream f(name,std::ios::binary);
        if(!f.read(reinterpret_cast<char*>(v.data()),v.size()))throw std::runtime_error("short source");
        if(!cpu){
            d=std::make_unique<Device<unsigned char>>(v.size());
            check(cudaMemcpy(d->ptr,v.data(),v.size(),cudaMemcpyHostToDevice));
            std::vector<unsigned char>().swap(v);
        }
    }
    static size_t size(const std::string& name){
        std::ifstream f(name,std::ios::binary|std::ios::ate);auto end=f.tellg();
        if(end<=0 || end%23)throw std::runtime_error("invalid source size: "+name);
        return size_t(end);
    }
};
template<U P> static Counts replay(const Tables& t,const std::array<std::unique_ptr<Input>,6>& src,
        Device<Slot>& m,K mn,Device<Slot>& r,K rn,bool mutate){
    constexpr int block=256,grid=2048;
    Device<Tables> T(1);Device<Counts> d(1);
    check(cudaMemset(m.ptr,0,mn*sizeof(Slot)));check(cudaMemset(r.ptr,0,rn*sizeof(Slot)));check(cudaMemset(d.ptr,0,sizeof(Counts)));
    check(cudaMemcpy(T.ptr,&t,sizeof(t),cudaMemcpyHostToDevice));
    cudaEvent_t start,stop; check(cudaEventCreate(&start));check(cudaEventCreate(&stop));check(cudaEventRecord(start));
    const int scale[6]={8,-4,-1,1,1,-1};
    K n=0;
    for(int i=0;i<6;++i){
        n+=src[i]->n;
        raw<P><<<grid,block>>>(src[i]->d->ptr,src[i]->n,scale[i],T.ptr,m.ptr,mn-1,r.ptr,rn-1,d.ptr,mutate&&i==0);
    }
    expand<P><<<grid,block>>>(m.ptr,mn,T.ptr,r.ptr,rn-1,d.ptr);
    count_slots<<<grid,block>>>(m.ptr,mn,d.ptr,true);count_slots<<<grid,block>>>(r.ptr,rn,d.ptr,false);
    check(cudaGetLastError());check(cudaEventRecord(stop));check(cudaEventSynchronize(stop));
    float ms=0;check(cudaEventElapsedTime(&ms,start,stop));check(cudaEventDestroy(start));check(cudaEventDestroy(stop));
    Counts c{};check(cudaMemcpy(&c,d.ptr,sizeof(c),cudaMemcpyDeviceToHost));
    std::printf("{\"prime\":%u,\"raw_terms\":%llu,\"multiplier_support\":%llu,\"leading_residual\":%llu,\"cubic_residual\":%llu,\"used_multiplier_slots\":%llu,\"used_residual_slots\":%llu,\"errors\":%llu,\"device_ms\":%.3f,\"mutated\":%s}\n",
        P,n,c.multiplier,c.leading,c.cubic,c.used_m,c.used_r,c.errors,ms,mutate?"true":"false");
    std::fflush(stdout);
    if(c.errors)throw std::runtime_error("sparse table overflow or invalid input");
    return c;
}
template<U P> static Counts replay_cpu(const Tables& t,const std::array<std::unique_ptr<Input>,6>& src,
        K mn,K rn){
    auto begin=std::chrono::steady_clock::now();
    std::vector<Slot> m(mn),r(rn);
    auto put=[](std::vector<Slot>& a,K key,Z v){
        if(!(v.r|v.i))return;
        K mask=a.size()-1,i=hash(key)&mask;
        for(U probe=0;probe<1024;++probe,i=(i+1)&mask){
            Slot& s=a[i];
            if(!s.key || s.key==key){s={key,add<P>(s.r,v.r),add<P>(s.i,v.i)};return;}
        }
        throw std::runtime_error("CPU reference table overflow");
    };
    constexpr U div=inverse20<P>();
    const U weights[]={8,P-4,P-1,1,1,P-1};
    K n=0;
    for(int i=0;i<6;++i){
        const auto& column=*src[i]; n+=column.n;
        for(const auto* v=column.v.data();v<column.v.data()+column.v.size();v+=23){
            U a=v[0],b=v[1],f=v[2],bits=load32(v+3);
            if(a>b||b>=11||f>=32||popc(bits)!=12)throw std::runtime_error("invalid CPU benchmark source");
            U x=mul<P>(signed128<P>(v+7),weights[i]);
            if(!x)continue;
            for(U k=0;k<t.nc[f];++k){
                Edge e=t.c[32*f+k];U row=e.index;Z z=scale<P>(e.z,x);
                if(!(bits&1)){
                    U plus=bits|1;
                    put(r,key(a,b,15,row,plus),sign<P>(z,true));
                    if(plus&(1U<<row))
                        put(m,key(a,b,15,0,plus^(1U<<row)),scale<P>(sign<P>(z,left_odd(plus,row)),div));
                }
                for(U remaining=bits;remaining;remaining&=remaining-1){
                    U j=__builtin_ctz(remaining);
                    for(U h=0;h<t.nb[j];++h){
                        Edge b0=t.b[11*j+h];
                        put(r,cubic_key(a,b,b0.index,row,bits^(1U<<j)),mulz<P>(sign<P>(z,!left_odd(bits,j)),b0.z));
                    }
                }
            }
        }
    }
    Counts c{};
    for(auto s:m){
        c.used_m+=s.key!=0;
        if(!(s.r|s.i))continue;
        ++c.multiplier;
        U a=U(s.key>>32)&15,b=U(s.key>>36)&15,mask=U(s.key);Z z{s.r,s.i};
        for(U row=0;row<32;++row)
            if(!(mask&(1U<<row)))put(r,key(a,b,15,row,mask|(1U<<row)),sign<P>(z,right_odd(mask,row)));
        for(U rem=mask;rem;rem&=rem-1){
            U j=__builtin_ctz(rem);
            for(U row=0;row<32;++row){
                U pair=32*j+row;
                for(U k=0;k<t.nb[pair];++k){
                    Edge e=t.b[11*pair+k];
                    put(r,cubic_key(a,b,e.index,row,mask^(1U<<j)),mulz<P>(sign<P>(z,!left_odd(mask,j)),e.z));
                }
            }
        }
    }
    for(auto s:r){
        c.used_r+=s.key!=0;
        if(s.r|s.i){if(((s.key>>40)&15)==15)++c.leading;else ++c.cubic;}
    }
    std::printf("{\"prime\":%u,\"raw_terms\":%llu,\"multiplier_support\":%llu,\"leading_residual\":%llu,\"cubic_residual\":%llu,\"used_multiplier_slots\":%llu,\"used_residual_slots\":%llu,\"errors\":0,\"cpu_ms\":%.3f,\"mutated\":false}\n",
        P,n,c.multiplier,c.leading,c.cubic,c.used_m,c.used_r,
        std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count());
    return c;
}
#ifndef FK_X5_REPLAY_LIBRARY
int main(int argc,char** argv){
    try{
        if(argc!=6 || (std::string(argv[5])!="normal" && std::string(argv[5])!="mutate" && std::string(argv[5])!="cpu"))
            throw std::runtime_error("usage: replay TABLES SOURCE_DIR MULTIPLIER_LOG2 RESIDUAL_LOG2 normal|mutate|cpu");
        auto begin=std::chrono::steady_clock::now();
        int ml=std::stoi(argv[3]),rl=std::stoi(argv[4]);
        if(ml<10||ml>27||rl<10||rl>28)throw std::runtime_error("invalid capacity");
        bool mutate=std::string(argv[5])=="mutate";
        bool cpu=std::string(argv[5])=="cpu";
        std::ifstream f(argv[1],std::ios::binary);char magic[8]={};
        if(!f.read(magic,8)||std::string(magic,8)!="X5EXACT1")throw std::runtime_error("wrong table magic");
        constexpr U p0=1073741783,p1=1073741723,p2=1073741719;
        std::array<Tables,3> t{};
        for(U i=0;i<3;++i){U p=readu(f);if(p!=std::array<U,3>{p0,p1,p2}[i])throw std::runtime_error("wrong prime");t[i]=tables(f,p);}
        if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing table bytes");
        K mn=1ULL<<ml,rn=1ULL<<rl;
        std::array<std::unique_ptr<Input>,6> src;
        const char* ord[6]={"01","02","15","16","17","18"};
        for(int i=0;i<6;++i)src[i]=std::make_unique<Input>(std::string(argv[2])+"/exact-source-column-"+ord[i]+".bin",cpu);
        if(cpu){
            auto a=std::async(std::launch::async,[&](){return replay_cpu<p0>(t[0],src,mn,rn);});
            auto b=std::async(std::launch::async,[&](){return replay_cpu<p1>(t[1],src,mn,rn);});
            replay_cpu<p2>(t[2],src,mn,rn);a.get();b.get();
        }else{
            Device<Slot> m(mn),r(rn);
            const Counts fields[]={replay<p0>(t[0],src,m,mn,r,rn,mutate),replay<p1>(t[1],src,m,mn,r,rn,mutate),replay<p2>(t[2],src,m,mn,r,rn,mutate)};
            if(mutate)for(auto c:fields)if(!c.leading&&!c.cubic)throw std::runtime_error("mutation escaped detection");
        }
        std::printf("{\"wall_ms\":%.3f,\"multiplier_capacity\":%llu,\"residual_capacity\":%llu}\n",std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count(),mn,rn);
        return 0;
    }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());return 1;}
}
#endif
