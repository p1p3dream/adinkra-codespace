// Actual ordinary curvature probes on p0=1, p1=...=p10=0.
// The source momenta are pruned before any Chevalley root is applied:
// the highest vector axis 0 is never entered by a lowering operator.
#define FK_X5_REPLAY_LIBRARY
#include "fk_x5_uncompressed_sparse_replay.cu"
#include <map>

#ifndef FK_NULL_SLOTS_LOG2
#define FK_NULL_SLOTS_LOG2 22
#endif
constexpr K SN=1ULL<<FK_NULL_SLOTS_LOG2;
constexpr U GRID=1024,BLK=256;
constexpr U SK=4096;
struct W {U mask;Z z;};
struct N {
    std::map<U,N> children;
    std::vector<std::pair<U, std::array<long long,4>>> row;
};
struct B {U partner[32];Z x[32];};
struct Route {U mask;Z z;};

template<U P> __device__ void insert_lower(Slot* map,K key,Z value,Counts* c,U* touched,K* touched_n){
    if(!touched){insert<P>(map,SN-1,key,value,c);return;}
    if(!(value.r|value.i))return;
    K i=hash(key)&(SN-1);
    for(U j=0;j<1024;++j,i=(i+1)&(SN-1)){
        K pre=atomicCAS(&map[i].key,0ULL,key);
        if(pre==0){
            const U w=__activemask(), lane=threadIdx.x&31;
            const U root=__ffs(w)-1;
            K offset=lane==root?atomicAdd(touched_n,K(__popc(w))):0ULL;
            offset=__shfl_sync(w,offset,root);
            touched[offset+__popc(w&((1U<<lane)-1))]=U(i);
        }
        if(pre==0||pre==key){addmod<P>(&map[i].r,value.r);addmod<P>(&map[i].i,value.i);return;}
    }
    atomicAdd(&c->errors,1ULL);
}
template<U P> __global__ void load_null(const unsigned char* src,K n,int weight,Slot* dst,Counts* c,K* raw_l1,
                                       U* touched,K* touched_n){
    const U w=weight<0?P-U(-weight):U(weight);
    K l1=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        const unsigned char* t=src+23*i;
        if(t[0]||t[1])continue;
        U m=load32(t+3);
        if(t[2]>=32||popc(m)!=12){atomicAdd(&c->errors,1ULL);continue;}
        const K u=K(load32(t+7))|(K(load32(t+11))<<32);
        const U high=(u>>63)?0xffffffffU:0U;
        if(load32(t+15)!=high||load32(t+19)!=high){atomicAdd(&c->errors,1ULL);continue;}
        K v=(u>>63)?0ULL-u:u;
        if(v>570130496ULL){atomicAdd(&c->errors,1ULL);continue;}
        l1+=v*K(weight<0?-weight:weight);
        insert_lower<P>(dst,(K(t[2])<<32)|m,{mul<P>(signed128<P>(t+7),w),0},c,touched,touched_n);
    }
    if(l1)atomicAdd(raw_l1,l1);
}
template<U P> __global__ void load_packed(const unsigned char* src,K n,Slot* dst,Counts* c,Z coeff,
                                         U* touched,K* touched_n){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        const unsigned char* t=src+23*i;
        U m=load32(t+3);
        if(t[0]||t[1]||t[2]>=32||popc(m)!=12){atomicAdd(&c->errors,1ULL);continue;}
        insert_lower<P>(dst,(K(t[2])<<32)|m,scale<P>(coeff,signed128<P>(t+7)),c,touched,touched_n);
    }
}
__device__ U lower_s(U i,U root){
    if(root==5)return (i&1)?32:i^1;
    U b=4-root,mask=3U<<b;
    return (i&mask)==(1U<<b)?(i^mask):32;
}
template<U P> __global__ void lower_null(const Slot* src,K n,Slot* dst,U root,Counts* c,
                                        U* touched,K* touched_n){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        Slot s=src[i];U f=U(s.key>>32),m=U(s.key),to=lower_s(f,root);Z z{s.r,s.i};
        if(to<32)insert_lower<P>(dst,(K(to)<<32)|m,z,c,touched,touched_n);
        for(U rem=m;rem;rem&=rem-1){
            U j=__ffs(rem)-1;to=lower_s(j,root);
            if(to>=32||(m&(1U<<to)))continue;
            U t=m^(1U<<j);
            insert_lower<P>(dst,(K(f)<<32)|(t|(1U<<to)),sign<P>(z,left_odd(t,j)!=left_odd(t,to)),c,touched,touched_n);
        }
    }
}
template<U P> __global__ void size_null(const Slot* src,K* n){
    K norm=0,peak=0,count=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<SN;i+=K(gridDim.x)*blockDim.x){
        Slot s=src[i];
        if(s.r|s.i){
            ++count;
            K x=K(min(s.r,P-s.r))+min(s.i,P-s.i);
            norm+=x;peak=max(peak,x);
        }
    }
    if(count)atomicAdd(n,count);
    if(norm)atomicAdd(n+1,norm);
    if(peak)atomicMax(n+2,peak);
}
__global__ void compact_null(const Slot* src,Slot* dst,K* n){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<SN;i+=K(gridDim.x)*blockDim.x){
        Slot s=src[i];
        if(s.r|s.i)dst[atomicAdd(n,1ULL)]=s;
    }
}
template<U P> __global__ void compact_touched(Slot* map,K n,const U* touched,Slot* dst,K* count){
    K norm=0,peak=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        U index=touched[i];Slot s=map[index];
        map[index]=Slot{};
        if(s.r|s.i){
            const U w=__activemask(),lane=threadIdx.x&31,root=__ffs(w)-1;
            K offset=lane==root?atomicAdd(count,K(__popc(w))):0ULL;
            offset=__shfl_sync(w,offset,root);
            dst[offset+__popc(w&((1U<<lane)-1))]=s;
            K x=K(min(s.r,P-s.r))+min(s.i,P-s.i);
            norm+=x;peak=max(peak,x);
        }
    }
    if(norm)atomicAdd(count+1,norm);
    if(peak)atomicMax(count+2,peak);
}
template<U P> __device__ U left(W w,U d,const B* b,W* out){
    U n=0;
    if(!(w.mask&(1U<<d)))out[n++]={w.mask|(1U<<d),sign<P>(w.z,left_odd(w.mask,d))};
    U f=b->partner[d];
    if(f<32&&(w.mask&(1U<<f)))
        out[n++]={w.mask^(1U<<f),sign<P>(mulz<P>(w.z,b->x[d]),left_odd(w.mask,f))};
    return n;
}
template<U P> __device__ void put(Slot* out,U f,W w,Counts* c){
    insert<P>(out,SN-1,(K(f)<<32)|w.mask,w.z,c);
}
template<U P> __device__ void put_left(Slot* out,U f,W w,U d,const B* b,Counts* c){
    W v[2];U n=left<P>(w,d,b,v);
    for(U j=0;j<n;++j)put<P>(out,f,v[j],c);
}
template<U P,U DEPTH> __device__ __forceinline__ void put_ordered(Slot* out,U f,W w,U code,const B* b,Counts* c){
    if constexpr (DEPTH==0) {
        put<P>(out,f,w,c);
    } else if(!code) {
        put<P>(out,f,w,c);
    } else {
        U d=(code&63)-1;
        W ws[2]; U n=left<P>(w,d,b,ws);
        for(U j=0;j<n;++j)put_ordered<P,DEPTH-1>(out,f,ws[j],code>>6,b,c);
    }
}
template<U P> __global__ void eval_ordered(const Slot* src,K n,const Route* rr,U routes,const B* b,Slot* out,Counts* c){
#ifdef FK_NULL_ROUTE_GRID
    for(U j=blockIdx.y;j<routes;j+=gridDim.y){
        Route r=rr[j];
        for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
            Slot s=src[i];
            put_ordered<P,4>(out,U(s.key>>32),{U(s.key),mulz<P>({s.r,s.i},r.z)},r.mask,b,c);
        }
    }
#else
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n*routes;i+=K(gridDim.x)*blockDim.x){
        Slot s=src[i%n];Route r=rr[i/n];
        put_ordered<P,4>(out,U(s.key>>32),{U(s.key),mulz<P>({s.r,s.i},r.z)},r.mask,b,c);
    }
#endif
}
template<U P> __device__ U right(W w,U d,const B* b,W* out){
    U n=0;
    if(!(w.mask&(1U<<d)))out[n++]={w.mask|(1U<<d),sign<P>(w.z,(__popc((w.mask>>d)&~1U)&1))};
    U f=b->partner[d];
    if(f<32&&(w.mask&(1U<<f)))
        out[n++]={w.mask^(1U<<f),sign<P>(mulz<P>(w.z,b->x[d]),(__popc((w.mask>>f)&~1U)&1))};
    return n;
}
template<U P> __global__ void charge_rows(const Slot* in,const Tables* t,Slot* out,Counts* c){
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<SN;j+=K(gridDim.x)*blockDim.x){
        Slot s=in[j];if(!(s.r|s.i))continue;
        U f=U(s.key>>32);
        for(U k=0;k<t->nc[f];++k){
            Edge e=t->c[32*f+k];
            put<P>(out,e.index,{U(s.key),mulz<P>({s.r,s.i},e.z)},c);
        }
    }
}
template<U P> __global__ void scalar_section(const Slot* in,const B* b,Slot* out,Counts* c){
    // D*=D0+D15 squares to 2i on this chart. The exact unique
    // section M=(T0+T15)D*/(2i) requires no momentum denominator here.
    constexpr Z inv{0,(P-1)/2};
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<SN;j+=K(gridDim.x)*blockDim.x){
        Slot s=in[j];if(!(s.r|s.i))continue;
        U f=U(s.key>>32);
        if(f!=0&&f!=15)continue;
        W x{U(s.key),mulz<P>({s.r,s.i},inv)},tmp[2];
        for(U d=0;d<=15;d+=15){
            U n=right<P>(x,d,b,tmp);
            for(U k=0;k<n;++k)put<P>(out,0,tmp[k],c);
        }
    }
}
template<U P> __global__ void subtract_scalar(const Slot* m,const B* b,Slot* obs,Counts* c){
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<SN;j+=K(gridDim.x)*blockDim.x){
        Slot s=m[j];if(!(s.r|s.i))continue;
        W x{U(s.key),{neg<P>(s.r),neg<P>(s.i)}},tmp[2];
        for(U d=0;d<32;++d){
            U n=right<P>(x,d,b,tmp);
            for(U k=0;k<n;++k)put<P>(obs,d,tmp[k],c);
        }
    }
}
template<U P> __global__ void sample_rows(const Slot* r,Z* out){
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<SN;j+=K(gridDim.x)*blockDim.x){
        Slot s=r[j];if(!(s.r|s.i))continue;
        K h=hash(s.key^0x04a2b7995c3d1e75ULL);
        Z z=sign<P>({s.r,s.i},(h>>63)!=0);
        U k=U(h)&(SK-1);
        addmod<P>(&out[k].r,z.r);addmod<P>(&out[k].i,z.i);
    }
}
template<U P> __device__ __forceinline__ void eval_term(Slot s,Route r,const B* b,Slot* out,Counts* c){
    U f=U(s.key>>32),d=__ffs(r.mask)-1;
    W in{U(s.key),mulz<P>({s.r,s.i},r.z)};
    U rem=r.mask^(1U<<d);
    if(!rem){put_left<P>(out,f,in,d,b,c);return;}
    U e=__ffs(rem)-1,g=__ffs(rem^(1U<<e))-1;
    W a[2],v[2];U am=left<P>(in,g,b,a);
    for(U l=0;l<am;++l){
        U vm=left<P>(a[l],e,b,v);
        for(U k=0;k<vm;++k)put_left<P>(out,f,v[k],d,b,c);
    }
    // Exterior-normal D_d D_e D_g is the ordered product minus its
    // three pair contractions, evaluated on the same null bracket.
    if(b->partner[d]==e)put_left<P>(out,f,{in.mask,sign<P>(mulz<P>(in.z,b->x[d]),true)},g,b,c);
    if(b->partner[d]==g)put_left<P>(out,f,{in.mask,mulz<P>(in.z,b->x[d])},e,b,c);
    if(b->partner[e]==g)put_left<P>(out,f,{in.mask,sign<P>(mulz<P>(in.z,b->x[e]),true)},d,b,c);
}
template<U P> __global__ void eval(const Slot* src,K n,const Route* rr,U routes,const B* b,Slot* out,Counts* c){
#ifdef FK_NULL_ROUTE_GRID
    for(U j=blockIdx.y;j<routes;j+=gridDim.y){
        Route r=rr[j];
        for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x)
            eval_term<P>(src[i],r,b,out,c);
    }
#else
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n*routes;i+=K(gridDim.x)*blockDim.x)
        eval_term<P>(src[i%n],rr[i/n],b,out,c);
#endif
}
__global__ void report_bands(const Slot* out,K* counts,K* witness){
    U a[33]={},radical_free=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<SN;i+=K(gridDim.x)*blockDim.x){
        Slot s=out[i];if(!(s.r|s.i))continue;
        U m=U(s.key),n=popc(m);
        ++a[n];
        radical_free+=(m>>16)==0;
        atomicMin(witness,s.key);
    }
    for(U d=0;d<=32;++d)if(a[d])atomicAdd(counts+d,K(a[d]));
    if(radical_free)atomicAdd(counts+33,K(radical_free));
}
__global__ void get_witness(const Slot* out,const K* k,Slot* w){
    K j=hash(*k)&(SN-1);
    for(U i=0;i<1024;++i,j=(j+1)&(SN-1)){
        Slot x=out[j];if(!x.key)return;if(x.key==*k){*w=x;return;}
    }
}
template<U P> static U ratio(long long num,long long den){
    if(den<=0||den%P==0)throw std::runtime_error("illegal readout denominator");
    U b=den%P,r=1;for(U i=P-2;i;i>>=1,b=mul<P>(b,b))if(i&1)r=mul<P>(r,b);
    return mul<P>(U((num%P+P)%P),r);
}
static N plan_null(const char* name,bool ordered){
    std::ifstream f(name);N root;
    U d=0,n=0;
    while(f>>d){
        if(d>32)throw std::runtime_error("word exceeds null-plan cap");
        N* x=&root;
        for(U j=0;j<d;++j){
            U r=0;if(!(f>>r)||r<1||r>5)throw std::runtime_error("invalid root");
            x=&x->children[r];
        }
        U m=0;std::array<long long,4> z{};
        if(!(f>>m>>z[0]>>z[1]>>z[2]>>z[3]))
            throw std::runtime_error("invalid form route");
        if(ordered){
            U w=m,len=0;
            for(;w;w>>=6,++len)if((w&63)<1||(w&63)>32)throw std::runtime_error("invalid derivative in ordered route");
            if(len!=0&&len!=2&&len!=4)throw std::runtime_error("invalid ordered route length");
        }else if(popc(m)!=1&&popc(m)!=3)throw std::runtime_error("invalid form route");
        x->row.push_back({m,z});++n;
    }
    if(!n||!f.eof())throw std::runtime_error("empty or invalid G4 plan");
    return root;
}
template<U P> class Driver {
    Device<Slot> scratch{SN},output{SN},witness{1};
    Device<Counts> errors{1};
    Device<K> count{3},bands{34},which{1},input_l1{1};
    Device<B> bracket{1};
    std::array<std::unique_ptr<Device<Slot>>,33> depth;
    K cap[33]={};
    K nodes=0,rows=0;
    std::vector<K> node_l1;
    K max_certificate=0;
    bool require_centered=true;
#ifdef FK_NULL_TOUCH_LOWERING
    Device<U> touched{SN};
    Device<K> touched_n{1};
    U* history=touched.ptr;
    K* history_n=touched_n.ptr;
#else
    U* history=nullptr;
    K* history_n=nullptr;
#endif
    void allocate_depth(U d,K n){
        if(n<=cap[d])return;
        K c=1;while(c<n)c<<=1;
        depth[d].reset();depth[d]=std::make_unique<Device<Slot>>(c);cap[d]=c;
    }
    K size(U d){
#ifdef FK_NULL_TOUCH_LOWERING
        K n=0;check(cudaMemcpy(&n,history_n,sizeof(K),cudaMemcpyDeviceToHost));
        if(n>SN)throw std::runtime_error("null touched-slot count overflow");
        K ret[3]={};
        if(n){
            allocate_depth(d,n);
            check(cudaMemset(count.ptr,0,3*sizeof(K)));
            compact_touched<P><<<GRID,BLK>>>(scratch.ptr,n,history,depth[d]->ptr,count.ptr);
            check(cudaGetLastError());
            check(cudaMemset(history_n,0,sizeof(K)));
            check(cudaMemcpy(&ret,count.ptr,sizeof(ret),cudaMemcpyDeviceToHost));
        }
#else
        check(cudaMemset(count.ptr,0,3*sizeof(K)));
        size_null<P><<<GRID,BLK>>>(scratch.ptr,count.ptr);
        K ret[3]={};check(cudaMemcpy(&ret,count.ptr,sizeof(ret),cudaMemcpyDeviceToHost));
        allocate_depth(d,ret[0]);
        if(ret[0]){
            check(cudaMemset(count.ptr,0,sizeof(K)));
            compact_null<<<GRID,BLK>>>(scratch.ptr,depth[d]->ptr,count.ptr);
            check(cudaGetLastError());
        }
#endif
        node_l1.push_back(ret[1]);
        peak[d]=ret[2];
        return ret[0];
    }
    K peak[33]={};
    void walk(const N& x,U d,K n,bool& flip,bool ordered){
        ++nodes;rows+=x.row.size();
        if(n&&!x.row.empty()){
            std::vector<Route> r;
            for(const auto& a:x.row){
                Z z{ratio<P>(a.second[0],a.second[1]),ratio<P>(a.second[2],a.second[3])};
                if(flip){z=sign<P>(z,true);flip=false;}
                r.push_back({a.first,z});
            }
            Device<Route> rr(r.size());
            check(cudaMemcpy(rr.ptr,r.data(),r.size()*sizeof(Route),cudaMemcpyHostToDevice));
            dim3 grid(GRID);
#ifdef FK_NULL_ROUTE_GRID
            // Each block handles a single route at a time. This avoids
            // dividing by the input size and branching across route kinds.
            grid.y=std::min(U(r.size()),64U);
            grid.x=U(std::min((n+BLK-1)/BLK,K(2048/grid.y)));
#endif
            if(ordered)eval_ordered<P><<<grid,BLK>>>(depth[d]->ptr,n,rr.ptr,r.size(),bracket.ptr,output.ptr,errors.ptr);
            else eval<P><<<grid,BLK>>>(depth[d]->ptr,n,rr.ptr,r.size(),bracket.ptr,output.ptr,errors.ptr);
            check(cudaGetLastError());check(cudaDeviceSynchronize());
        }
        for(const auto& entry:x.children){
            const K bound=(entry.first==5?13ULL:9ULL)*peak[d];
            if(require_centered&&bound>P/2)throw std::runtime_error("centered residue lifting bound too large");
            max_certificate=std::max(max_certificate,bound);
            if(!history)check(cudaMemset(scratch.ptr,0,SN*sizeof(Slot)));
            if(n)lower_null<P><<<GRID,BLK>>>(depth[d]->ptr,n,scratch.ptr,entry.first,errors.ptr,history,history_n);
            walk(entry.second,d+1,size(d+1),flip,ordered);
        }
    }
public:
    void run(const Tables& t,const N& tree,const std::vector<std::unique_ptr<Input>>& src,bool flip,bool ordered,
             const char* sketch=nullptr,U ordinal=0,const std::vector<std::array<int64_t,2>>* mix=nullptr,
             bool packed_only=false){
        bool packed=sketch||packed_only;
        require_centered=!packed;
        B b{};
        for(U d=0;d<32;++d){
            b.partner[d]=32;
            for(U f=0;f<32;++f){
                U k=d*32+f;
                for(U i=0;i<t.nb[k];++i){
                    Edge e=t.b[11*k+i];if(e.index)continue;
                    if(b.partner[d]!=32)throw std::runtime_error("dense null Clifford edge");
                    b.partner[d]=f;b.x[d]=e.z;
                }
            }
            if((b.partner[d]<32)!=(d<16))throw std::runtime_error("wrong null active spinors");
        }
        check(cudaMemcpy(bracket.ptr,&b,sizeof(b),cudaMemcpyHostToDevice));
        check(cudaMemset(errors.ptr,0,sizeof(Counts)));check(cudaMemset(scratch.ptr,0,SN*sizeof(Slot)));
        if(history_n)check(cudaMemset(history_n,0,sizeof(K)));
        check(cudaMemset(input_l1.ptr,0,sizeof(K)));
        check(cudaMemset(output.ptr,0,SN*sizeof(Slot)));check(cudaMemset(bands.ptr,0,34*sizeof(K)));
        check(cudaMemset(which.ptr,0xff,sizeof(K)));check(cudaMemset(witness.ptr,0,sizeof(Slot)));
        const int weights[]={8,-4,-1,1,1,-1};
        if(!packed&&src.size()!=6)throw std::runtime_error("wrong literal source chain");
        if(mix&&src.size()!=mix->size())throw std::runtime_error("wrong fitted source chain");
        for(U i=0;i<src.size();++i)if(src[i]){
            if(packed) {
                Z c=mix?Z{ratio<P>((*mix)[i][0],1),ratio<P>((*mix)[i][1],1)}:Z{1,0};
                load_packed<P><<<GRID,BLK>>>(src[i]->d->ptr,src[i]->n,scratch.ptr,errors.ptr,c,history,history_n);
            }
            else load_null<P><<<GRID,BLK>>>(src[i]->d->ptr,src[i]->n,weights[i],scratch.ptr,errors.ptr,input_l1.ptr,history,history_n);
        }
        K raw=0;check(cudaMemcpy(&raw,input_l1.ptr,sizeof(raw),cudaMemcpyDeviceToHost));
        if(require_centered&&raw>P/2)throw std::runtime_error("centered residue input bound too large");
        max_certificate=raw;
        K n=size(0);
        walk(tree,0,n,flip,ordered);
        auto result=output.ptr;
        if(sketch){
            Counts pre{};
            check(cudaMemcpy(&pre,errors.ptr,sizeof(pre),cudaMemcpyDeviceToHost));
            if(pre.errors)throw std::runtime_error("null raw curvature overflow: "+std::to_string(pre.errors));
            if(b.partner[0]!=15||b.partner[15]!=0||b.x[0].r||b.x[0].i!=1||
               b.x[15].r||b.x[15].i!=1)throw std::runtime_error("unexpected scalar chart denominator");
            Device<Tables> transform(1);
            check(cudaMemcpy(transform.ptr,&t,sizeof(t),cudaMemcpyHostToDevice));
            check(cudaMemset(scratch.ptr,0,SN*sizeof(Slot)));
            charge_rows<P><<<GRID,BLK>>>(output.ptr,transform.ptr,scratch.ptr,errors.ptr);
            check(cudaMemset(output.ptr,0,SN*sizeof(Slot)));
            scalar_section<P><<<GRID,BLK>>>(scratch.ptr,bracket.ptr,output.ptr,errors.ptr);
            subtract_scalar<P><<<GRID,BLK>>>(output.ptr,bracket.ptr,scratch.ptr,errors.ptr);
            Device<Z> row(SK);
            check(cudaMemset(row.ptr,0,SK*sizeof(Z)));
            sample_rows<P><<<GRID,BLK>>>(scratch.ptr,row.ptr);
            std::array<Z,SK> rows{};
            check(cudaGetLastError());check(cudaMemcpy(rows.data(),row.ptr,sizeof(rows),cudaMemcpyDeviceToHost));
            Counts e{};check(cudaMemcpy(&e,errors.ptr,sizeof(e),cudaMemcpyDeviceToHost));
            if(e.errors)throw std::runtime_error("null scalar residual overflow: "+std::to_string(e.errors));
            char path[512];
            auto len=std::snprintf(path,sizeof(path),"%s/weyl-c%02u-p%u.rows",sketch,ordinal,P);
            if(len<0||size_t(len)>=sizeof(path))throw std::runtime_error("invalid output directory");
            std::ofstream f(path,std::ios::binary);
            if(!f.write(reinterpret_cast<const char*>(rows.data()),sizeof(rows)))throw std::runtime_error("cannot publish Weyl sketch");
            result=scratch.ptr;
        }
        report_bands<<<GRID,BLK>>>(result,bands.ptr,which.ptr);
        get_witness<<<1,1>>>(result,which.ptr,witness.ptr);
        Counts e{};Slot w{};K d[34]={};
        check(cudaMemcpy(&e,errors.ptr,sizeof(e),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(d,bands.ptr,sizeof(d),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&w,witness.ptr,sizeof(w),cudaMemcpyDeviceToHost));
        std::printf("{\"prime\":%u,\"source_p0_squared_terms\":%llu,\"nodes\":%llu,\"routes\":%llu,\"G4_degrees_15_13_11\":[%llu,%llu,%llu],\"G4_radical_free_rows\":%llu,\"errors\":%llu,\"witness\":[%llu,%u,%u],\"raw_L1\":%llu,\"max_exact_node_lifting_bound\":%llu,\"node_L1_DFS\":[",
                    P,n,nodes,rows,d[15],d[13],d[11],d[33],e.errors,w.key,w.r,w.i,raw,max_certificate);
        for(size_t i=0;i<node_l1.size();++i)std::printf("%s%llu",i?",":"",node_l1[i]);
        std::printf("],\"all_nonzero_rows_by_PBW_degree_0_16\":[");
        for(U i=0;i<=16;++i)std::printf("%s%llu",i?",":"",d[i]);
        std::printf("],\"all_nonzero_rows_by_PBW_degree_0_32\":[");
        for(U i=0;i<=32;++i)std::printf("%s%llu",i?",":"",d[i]);
        std::printf("],\"column\":%u,\"kind\":\"%s\"}\n",ordinal,sketch?"ordinary-null-scalar-residual":"literal-null-output");
        if(e.errors)throw std::runtime_error("null operator capacity error");
    }
};
#ifndef FK_ORDINARY_NULL_DRIVER_LIBRARY
int main(int argc,char** argv){
    try{
        if(argc!=5&&argc!=6&&argc!=7)throw std::runtime_error("usage: g4_null TABLES SOURCES PLAN normal|route-mutation|weyl ORDINAL OUTPUT|packed-literal ORDINAL");
        std::string mode=argv[4];
        bool packed=mode=="packed-literal"||mode=="packed-ordered";
        bool ordered=mode=="ordered-normal"||mode=="ordered-mutation"||mode=="packed-ordered"||mode=="weyl-ordered";
        bool mutation=mode=="route-mutation"||mode=="ordered-mutation";
        bool weyl=mode=="weyl"||mode=="weyl-ordered";
        if(weyl!=(argc==7)||packed!=(argc==6)||(!ordered&&!mutation&&!weyl&&!packed&&mode!="normal"))throw std::runtime_error("invalid mode");
        N plan=plan_null(argv[3],ordered);
        std::ifstream f(argv[1],std::ios::binary);char magic[8];
        if(!f.read(magic,8)||std::string(magic,8)!="X5EXACT1")throw std::runtime_error("wrong table magic");
        constexpr U p0=1073741783,p1=1073741723,p2=1073741719;
        std::array<Tables,3> ts{};
        for(U j=0;j<3;++j){U p=readu(f);if(p!=std::array<U,3>{p0,p1,p2}[j])throw std::runtime_error("bad prime");ts[j]=tables(f,p);}
        if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing table bytes");
        std::vector<std::unique_ptr<Input>> in(6);
        U ordinal=0;const char* sketch=nullptr;
        if(weyl||packed){
            int j=std::stoi(argv[5]);if(j<0||j>=77)throw std::runtime_error("invalid column");
            ordinal=U(j);sketch=weyl?argv[6]:nullptr;
            char filename[48];std::snprintf(filename,sizeof(filename),"exact-source-column-%02u.bin",ordinal);
            std::string p=std::string(argv[2])+"/"+filename;
            std::ifstream check_file(p,std::ios::binary|std::ios::ate);
            if(!check_file)throw std::runtime_error("missing null column");
            if(check_file.tellg()>0)in[0]=std::make_unique<Input>(p,false);
        }else{
            const char* ord[]={"01","02","15","16","17","18"};
            for(U j=0;j<6;++j)in[j]=std::make_unique<Input>(std::string(argv[2])+"/exact-source-column-"+ord[j]+".bin",false);
        }
        {Driver<p0> d;d.run(ts[0],plan,in,mutation,ordered,sketch,ordinal,nullptr,packed);}
        {Driver<p1> d;d.run(ts[1],plan,in,mutation,ordered,sketch,ordinal,nullptr,packed);}
        {Driver<p2> d;d.run(ts[2],plan,in,mutation,ordered,sketch,ordinal,nullptr,packed);}
        return 0;
    }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());return 1;}
}
#endif
