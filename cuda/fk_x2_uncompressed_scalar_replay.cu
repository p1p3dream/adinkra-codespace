// Exact full-row check on the eight transported highest-X2 readout routes.
// The source files contain 23-byte signed terms in the existing PBW export format.
#define FK_X5_REPLAY_LIBRARY
#include "fk_x5_uncompressed_sparse_replay.cu"

template<U P> __device__ constexpr U inverse8(){
    for(U j=1;j<8;++j)if((K(j)*P+1)%8==0)return U((K(j)*P+1)/8);
    return 0U;
}
template<U P> __global__ void read_route(const unsigned char* bytes,K n,U derivative,
        bool minus,const Tables* table,Slot* m,K mm,Slot* r,K rm,Counts* c,bool mutate){
    constexpr U div=inverse20<P>(),i8=inverse8<P>();
    static_assert(mul<P>(div,20)==1 && mul<P>(i8,8)==1);
    U d=1U<<derivative;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        const unsigned char* v=bytes+i*23;
        U a=v[0],b=v[1],s=v[2],bits=load32(v+3);
        if(a>b||b>=11||s>=32||__popc(bits)!=12){atomicAdd(&c->errors,1ULL);continue;}
        U x=signed128<P>(v+7);
        if(mutate&&i==0)x=add<P>(x,1);
        x=mul<P>(x,minus?neg<P>(i8):i8);
        for(U k=0;k<table->nc[s];++k){
            Edge o=table->c[s*32+k];U row=o.index;
            // Multiplication by i times the certified signed numerator / 8.
            Z z{neg<P>(mul<P>(o.z.i,x)),mul<P>(o.z.r,x)};
            if(!(bits&d)){
                U plus=bits|d;
                Z lead=sign<P>(z,right_odd(bits,derivative));
                insert<P>(r,rm,key(a,b,15,row,plus),sign<P>(lead,true),c);
                if(plus&(1U<<row)){
                    auto contraction=scale<P>(sign<P>(lead,left_odd(plus,row)),div);
                    insert<P>(m,mm,key(a,b,15,0,plus^(1U<<row)),contraction,c);
                }
            }
            for(U remaining=bits;remaining;remaining&=remaining-1){
                U j=__ffs(remaining)-1,pair=derivative*32+j;
                Z coef=sign<P>(z,!left_odd(bits,j));
                for(U h=0;h<table->nb[pair];++h){
                    Edge e=table->b[pair*11+h];
                    insert<P>(r,rm,cubic_key(a,b,e.index,row,bits^(1U<<j)),mulz<P>(coef,e.z),c);
                }
            }
        }
    }
}

__global__ void min_residual(const Slot* s,K n,K* min_key){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        Slot z=s[i];if(!(z.r|z.i))continue;
        U a=(z.key>>32)&15,b=(z.key>>36)&15,d=(z.key>>40)&15,row=(z.key>>44)&31;
        K id=(K(row)<<44)|(K(a)<<40)|(K(b)<<36)|(K(d)<<32)|U(z.key);
        atomicMin(min_key+(d==15?0:1),id);
    }
}
__global__ void matching_residual(const Slot* s,K mask,const K* mins,Z* values){
    U i=threadIdx.x;if(i>=2 || mins[i]==~0ULL)return;
    K m=mins[i];
    K k=key((m>>40)&15,(m>>36)&15,(m>>32)&15,(m>>44)&31,U(m));
    K j=hash(k)&mask;
    for(U probes=0;probes<1024;++probes,j=(j+1)&mask)
        if(s[j].key==k){values[i]={s[j].r,s[j].i};return;}
}
struct Minimum {K key;Z value;};
static void print_witness(const Minimum& m){
    if(m.key==~0ULL){std::printf("null");return;}
    U d=(m.key>>32)&15;
    std::printf("{\"row\":%u,\"momentum\":[%u,%u,%u],\"mask\":%u,\"real\":%u,\"imaginary\":%u}",
        U(m.key>>44)&31,U(m.key>>40)&15,U(m.key>>36)&15,d==15?255:d,U(m.key),m.value.r,m.value.i);
}
template<U P> static Counts replay_x2(const Tables& t,const std::array<std::unique_ptr<Input>,8>& in,
                  Device<Slot>& m,K mn,Device<Slot>& r,K rn,bool mutate){
    constexpr int block=256,grid=2048;
    constexpr bool minus[8]={false,true,false,true,true,false,true,false};
    Device<Tables> table(1);Device<Counts> dc(1);Device<K> dk(2);Device<Z> dv(2);
    check(cudaMemset(m.ptr,0,mn*sizeof(Slot)));check(cudaMemset(r.ptr,0,rn*sizeof(Slot)));
    check(cudaMemset(dc.ptr,0,sizeof(Counts)));check(cudaMemset(dk.ptr,255,sizeof(K)*2));
    check(cudaMemset(dv.ptr,0,sizeof(Z)*2));
    check(cudaMemcpy(table.ptr,&t,sizeof(t),cudaMemcpyHostToDevice));
    cudaEvent_t start,end;check(cudaEventCreate(&start));check(cudaEventCreate(&end));check(cudaEventRecord(start));
    K n=0;
    for(U f=0;f<8;++f){
        n+=in[f]->n;
        read_route<P><<<grid,block>>>(in[f]->d->ptr,in[f]->n,f,minus[f],table.ptr,
                    m.ptr,mn-1,r.ptr,rn-1,dc.ptr,mutate&&f==0);
    }
    expand<P><<<grid,block>>>(m.ptr,mn,table.ptr,r.ptr,rn-1,dc.ptr);
    count_slots<<<grid,block>>>(m.ptr,mn,dc.ptr,true);count_slots<<<grid,block>>>(r.ptr,rn,dc.ptr,false);
    min_residual<<<grid,block>>>(r.ptr,rn,dk.ptr);
    matching_residual<<<1,32>>>(r.ptr,rn-1,dk.ptr,dv.ptr);
    check(cudaGetLastError());check(cudaEventRecord(end));check(cudaEventSynchronize(end));
    float ms=0;check(cudaEventElapsedTime(&ms,start,end));check(cudaEventDestroy(start));check(cudaEventDestroy(end));
    Counts c{};K k[2];Z vals[2];
    check(cudaMemcpy(&c,dc.ptr,sizeof(c),cudaMemcpyDeviceToHost));
    check(cudaMemcpy(k,dk.ptr,sizeof(k),cudaMemcpyDeviceToHost));check(cudaMemcpy(vals,dv.ptr,sizeof(vals),cudaMemcpyDeviceToHost));
    for(int j=0;j<2;++j)
        if((k[j]!=~0ULL)!=bool(vals[j].r|vals[j].i))throw std::runtime_error("missing witness value");
    std::printf("{\"prime\":%u,\"routed_terms\":%llu,\"multiplier_support\":%llu,\"leading_residual\":%llu,\"cubic_residual\":%llu,\"used_multiplier_slots\":%llu,\"used_residual_slots\":%llu,\"errors\":%llu,\"device_ms\":%.3f,\"leading_witness\":",
                P,n,c.multiplier,c.leading,c.cubic,c.used_m,c.used_r,c.errors,ms);
    print_witness({k[0],vals[0]});std::printf(",\"cubic_witness\":");print_witness({k[1],vals[1]});
    std::printf("}\n");std::fflush(stdout);
    if(c.errors)throw std::runtime_error("sparse table overflow or invalid input");
    return c;
}
int main(int argc,char** argv){
    try{
        if(argc!=6||(std::string(argv[5])!="normal"&&std::string(argv[5])!="mutate"))
            throw std::runtime_error("usage: replay TABLES ROUTE_DIR MULTIPLIER_LOG2 RESIDUAL_LOG2 normal|mutate");
        auto start=std::chrono::steady_clock::now();
        int ml=std::stoi(argv[3]),rl=std::stoi(argv[4]);
        if(ml<10||ml>25||rl<10||rl>27)throw std::runtime_error("invalid capacity");
        bool mutate=std::string(argv[5])=="mutate";
        std::ifstream f(argv[1],std::ios::binary);char magic[8]={};
        if(!f.read(magic,8)||std::string(magic,8)!="X5EXACT1")throw std::runtime_error("wrong charge and bracket table magic");
        constexpr U p0=1073741783,p1=1073741723,p2=1073741719;
        std::array<Tables,3> t{};
        for(U i=0;i<3;++i){U p=readu(f);if(p!=std::array<U,3>{p0,p1,p2}[i])throw std::runtime_error("wrong prime");t[i]=tables(f,p);}
        if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing table bytes");
        std::array<std::unique_ptr<Input>,8> in;
        for(U j=0;j<8;++j)in[j]=std::make_unique<Input>(std::string(argv[2])+"/route-"+std::to_string(j)+".bin",false);
        K mn=1ULL<<ml,rn=1ULL<<rl;
        Device<Slot> m(mn),r(rn);
        replay_x2<p0>(t[0],in,m,mn,r,rn,mutate);replay_x2<p1>(t[1],in,m,mn,r,rn,mutate);replay_x2<p2>(t[2],in,m,mn,r,rn,mutate);
        std::printf("{\"wall_ms\":%.3f,\"multiplier_capacity\":%llu,\"residual_capacity\":%llu,\"mutated\":%s}\n",
          std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-start).count(),mn,rn,mutate?"true":"false");
        return 0;
    }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());return 1;}
}
