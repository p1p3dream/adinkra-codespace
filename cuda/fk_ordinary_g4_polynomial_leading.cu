// Highest exterior-degree ordinary G4 test after full momentum lowering.
// The p0,p1 chart is evaluated only at a readout node, never before lowering.
#define FK_ORDINARY_ROWS_LOG2 26
#define FK_ORDINARY_LOWERING_LOG2 25
#define FK_ORDINARY_WEYL_DRIVER_LIBRARY
#include "fk_ordinary_weyl_candidate.cu"
#include <limits>

#ifndef FK_G4_POLYNOMIAL_PRIME
#define FK_G4_POLYNOMIAL_PRIME 1073741783
#endif
constexpr U PRIME=FK_G4_POLYNOMIAL_PRIME, FIRST_PRIME=1073741783, SKETCH=4096;
struct Row {U m;Z z;};
struct Cut {std::vector<Row> readout;std::map<U,Cut> child;};
struct Chart {U partner[32];Z b[32];};
struct Term {U mask;Z z;};

static U ratio(long long n,long long d){
    if(d<=0||!(d%PRIME))throw std::runtime_error("invalid leading coefficient denominator");
    U b=d%PRIME,r=1;
    for(U j=PRIME-2;j;j>>=1,b=mul<PRIME>(b,b))if(j&1)r=mul<PRIME>(r,b);
    return mul<PRIME>(r,U((n%PRIME+PRIME)%PRIME));
}
static Cut cut(const char* path,bool full=false,bool ordered=false){
    Cut root;
    std::ifstream f(path);
    U d=0;K terms=0;
    while(f>>d){
        if(d>32)throw std::runtime_error("invalid lowering depth");
        Cut* t=&root;
        for(U i=0;i<d;++i){
            U j=0;if(!(f>>j)||j<1||j>5)throw std::runtime_error("invalid lowering axis");
            t=&t->child[j];
        }
        U m;long long a,b,c,e;
        if(!(f>>m>>a>>b>>c>>e))throw std::runtime_error("invalid polynomial readout");
        if(ordered){
            U len=0;
            for(U w=m;w;w>>=6,++len)if((w&63)<1||(w&63)>32)throw std::runtime_error("invalid ordered derivative");
            if(len!=0&&len!=2&&len!=4)throw std::runtime_error("invalid ordered word length");
        } else if(popc(m)!=3&&!(full&&popc(m)==1))throw std::runtime_error("not a valid exterior readout");
        t->readout.push_back({m,{ratio(a,b),ratio(c,e)}});
        ++terms;
    }
    if(!terms||!f.eof())throw std::runtime_error("bad leading cut");
    return root;
}
static Tables chart_tables(std::istream& f){
    if(readu(f)!=FIRST_PRIME)throw std::runtime_error("wrong source field");
    auto t=tables(f,FIRST_PRIME);
    if constexpr(PRIME==FIRST_PRIME)return t;
    auto transfer=[](U u){
        int n=int(2ULL*u%FIRST_PRIME);
        if(n>int(FIRST_PRIME)/2)n-=FIRST_PRIME;
        if(n< -4||n>4)throw std::runtime_error("unexpected exact small Clifford coefficient");
        return ratio(n,2);
    };
    auto edge=[&](Edge& e){e.z={transfer(e.z.r),transfer(e.z.i)};};
    for(U i=0;i<32;++i)for(U j=0;j<t.nc[i];++j)edge(t.c[32*i+j]);
    for(U i=0;i<1024;++i)for(U j=0;j<t.nb[i];++j)edge(t.b[11*i+j]);
    return t;
}

__device__ U multiply_d(Term w,U d,const Chart* b,Term* out,bool right){
    U n=0;
    auto odd=[&](U j){return right?right_odd(w.mask,j)^bool(w.mask&(1U<<j)):left_odd(w.mask,j);};
    if(!(w.mask&(1U<<d)))out[n++]={w.mask|(1U<<d),sign<PRIME>(w.z,odd(d))};
    U f=b->partner[d];
    if(f<32&&(w.mask&(1U<<f)))
        out[n++]={w.mask^(1U<<f),sign<PRIME>(mulz<PRIME>(w.z,b->b[d]),odd(f))};
    return n;
}
__device__ void final_left(Term t,U d,U f,const Chart* b,Slot* target,Counts* c){
    Term out[2];
    U n=multiply_d(t,d,b,out,false);
    for(U i=0;i<n;++i)insert<PRIME>(target,RN-1,(K(f)<<32)|out[i].mask,out[i].z,c);
}
template<unsigned N> __device__ __forceinline__ void ordered_left(
        Term w,U order,U f,const Chart* b,Slot* target,Counts* c){
    if constexpr(N==0){insert<PRIME>(target,RN-1,(K(f)<<32)|w.mask,w.z,c);}
    else if(!order){insert<PRIME>(target,RN-1,(K(f)<<32)|w.mask,w.z,c);}
    else {
        Term v[2];
        const U n=multiply_d(w,(order&63)-1,b,v,false);
        for(U i=0;i<n;++i)ordered_left<N-1>(v[i],order>>6,f,b,target,c);
    }
}
__global__ void add_ordered(const Slot* entries,K n,const Row* rows,U nr,U active,
                           const Tables* table,const Chart* b,Slot* target,Counts* counts){
    for(U j=blockIdx.y;j<nr;j+=gridDim.y){
        const Row r=rows[j];
        for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
            Slot s=entries[i];if(axis(s.key,1)>active)continue;
            U f=U(s.key>>44)&31;
            for(U k=0;k<table->nc[f];++k){
                Edge c=table->c[32*f+k];
                Term w{U(s.key),mulz<PRIME>(mulz<PRIME>({s.r,s.i},r.z),c.z)};
                ordered_left<4>(w,r.m,c.index,b,target,counts);
            }
        }
    }
}
__global__ void add_full(const Slot* entries,K n,const Row* rows,U nr,U active,
                        const Tables* table,const Chart* b,Slot* target,Counts* counts){
    for(U j=blockIdx.y;j<nr;j+=gridDim.y){
        const Row r=rows[j];
        const U d=__ffs(r.m)-1,rem=r.m^(1U<<d);
        const U e=rem?__ffs(rem)-1:0,g=rem?__ffs(rem^(1U<<e))-1:0;
        for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
            Slot s=entries[i];if(axis(s.key,1)>active)continue;
            U f=U(s.key>>44)&31;
            for(U k=0;k<table->nc[f];++k){
                Edge c=table->c[32*f+k];
                Term w{U(s.key),mulz<PRIME>(mulz<PRIME>({s.r,s.i},r.z),c.z)};
                if(!rem){final_left(w,d,c.index,b,target,counts);continue;}
                Term a[2],v[2];
                U an=multiply_d(w,g,b,a,false);
                for(U l=0;l<an;++l){
                    U vn=multiply_d(a[l],e,b,v,false);
                    for(U h=0;h<vn;++h)final_left(v[h],d,c.index,b,target,counts);
                }
                if(b->partner[d]==e)final_left({w.mask,sign<PRIME>(mulz<PRIME>(w.z,b->b[d]),true)},g,c.index,b,target,counts);
                if(b->partner[d]==g)final_left({w.mask,mulz<PRIME>(w.z,b->b[d])},e,c.index,b,target,counts);
                if(b->partner[e]==g)final_left({w.mask,sign<PRIME>(mulz<PRIME>(w.z,b->b[e]),true)},d,c.index,b,target,counts);
            }
        }
    }
}
__global__ void full_trace(const Slot* target,Slot* scalar,const Chart* b,Counts* c){
    constexpr Z inv{0,(PRIME-1)/2};
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<RN;i+=K(gridDim.x)*blockDim.x){
        Slot s=target[i];
        U j=U(s.key>>32);if(!(s.r|s.i)||(j!=0&&j!=15))continue;
        Term w{U(s.key),mulz<PRIME>({s.r,s.i},inv)},a[2];
        for(U d=0;d<=15;d+=15){
            const U n=multiply_d(w,d,b,a,true);
            for(U l=0;l<n;++l)insert<PRIME>(scalar,RN-1,a[l].mask,a[l].z,c);
        }
    }
}
__global__ void subtract_full(const Slot* scalar,Slot* target,const Chart* b,Counts* c){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<RN;i+=K(gridDim.x)*blockDim.x){
        Slot s=scalar[i];if(!(s.r|s.i))continue;
        Term w{U(s.key),{neg<PRIME>(s.r),neg<PRIME>(s.i)}},a[2];
        for(U d=0;d<32;++d){
            const U n=multiply_d(w,d,b,a,true);
            for(U l=0;l<n;++l)insert<PRIME>(target,RN-1,(K(d)<<32)|a[l].mask,a[l].z,c);
        }
    }
}

__global__ void add_leading(const Slot* entries,K n,const Row* rows,U nr,U active,
                            const Tables* table,Slot* target,Counts* counts){
    for(U j=blockIdx.y;j<nr;j+=gridDim.y){
        const Row r=rows[j];
        for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
            Slot s=entries[i];const U b=axis(s.key,1),m=U(s.key);
            if(b>active||(m&r.m))continue;
            const U f=U(s.key>>44)&31;
            bool odd=false;
            for(U left=r.m;left;left&=left-1)odd^=left_odd(m,__ffs(left)-1);
            Z z=sign<PRIME>(mulz<PRIME>({s.r,s.i},r.z),odd);
            for(U k=0;k<table->nc[f];++k){
                const Edge e=table->c[32*f+k];
                insert<PRIME>(target,RN-1,(K(e.index)<<32)|(m|r.m),mulz<PRIME>(z,e.z),counts);
            }
        }
    }
}
__global__ void leading_trace(Slot* target,Slot* scalar,Counts* c){
    U inv=0;
    for(U k=1;k<18;++k)if((U(1)+K(k)*PRIME)%18==0){inv=(1+K(k)*PRIME)/18;break;}
    if(!inv){if(!threadIdx.x&&!blockIdx.x)atomicAdd(&c->errors,1ULL);return;}
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<RN;i+=K(gridDim.x)*blockDim.x){
        Slot s=target[i];if(!(s.r|s.i))continue;
        const U j=U(s.key>>32),m=U(s.key);
        if(!(m&(1U<<j)))continue;
        const U b=m^(1U<<j);
        insert<PRIME>(scalar,RN-1,b,scale<PRIME>(sign<PRIME>({s.r,s.i},right_odd(b,j)),inv),c);
    }
}
__global__ void subtract_leading(const Slot* scalar,Slot* target,Counts* c){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<RN;i+=K(gridDim.x)*blockDim.x){
        Slot s=scalar[i];if(!(s.r|s.i))continue;
        U m=U(s.key); if(popc(m)!=14){atomicAdd(&c->errors,1ULL);continue;}
        for(U q=~m;q;q&=q-1){
            U j=__ffs(q)-1;
            insert<PRIME>(target,RN-1,(K(j)<<32)|(m|(1U<<j)),
                 sign<PRIME>({s.r,s.i},!right_odd(m,j)),c);
        }
    }
}
__global__ void sketch_leading(const Slot* target,Z* s,K* total,Counts* errors,bool full){
    K n=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<RN;i+=K(gridDim.x)*blockDim.x){
        Slot r=target[i];if(!(r.r|r.i))continue;
        if(!full&&popc(U(r.key))!=15){atomicAdd(&errors->errors,1ULL);continue;}
        K h=hash(r.key^0x04a2b7995c3d1e75ULL);
        Z z=sign<PRIME>({r.r,r.i},h>>63);
        U j=U(h)&(SKETCH-1);
        addmod<PRIME>(&s[j].r,z.r);addmod<PRIME>(&s[j].i,z.i);++n;
    }
    if(n)atomicAdd(total,n);
}
__global__ void count_source(const Slot* src,K* out){
    K n=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<SN;i+=K(gridDim.x)*blockDim.x){
        Slot s=src[i];n+=bool(s.r|s.i);
    }
    if(n)atomicAdd(out,n);
}

#ifdef FK_G4_LITERAL_OUTPUT
constexpr U kLiteralGrades=4;
__global__ void literal_counts(const Slot* rows,K* counts,K* first,Counts* errors){
    K seen[kLiteralGrades]={0,0,0,0},minima[kLiteralGrades]={~0ULL,~0ULL,~0ULL,~0ULL};
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<RN;i+=K(gridDim.x)*blockDim.x){
        Slot s=rows[i];if(!(s.r|s.i))continue;
        U d=popc(U(s.key));
        if(d!=15&&d!=13&&d!=11&&d!=9){atomicAdd(&errors->errors,1ULL);continue;}
        U j=(15-d)/2;
        ++seen[j];
        minima[j]=min(minima[j],s.key);
    }
    for(U j=0;j<kLiteralGrades;++j){
        for(int d=16;d;d>>=1){
            seen[j]+=__shfl_down_sync(0xffffffff,seen[j],d);
            minima[j]=min(minima[j],__shfl_down_sync(0xffffffff,minima[j],d));
        }
        if(threadIdx.x%32==0&&seen[j]){
            atomicAdd(counts+j,seen[j]);
            atomicMin(first+j,minima[j]);
        }
    }
}
__global__ void literal_first(const Slot* rows,const K* first,Z* out){
    U j=threadIdx.x;
    if(j>=kLiteralGrades||first[j]==~0ULL)return;
    K k=first[j],ix=hash(k)&(RN-1);
    for(U r=0;r<1024;++r,ix=(ix+1)&(RN-1)){
        Slot s=rows[ix];
        if(s.key==k){out[j]={s.r,s.i};return;}
    }
}
#endif

class LeadingEngine {
    struct Level {std::unique_ptr<Device<Slot>> d;K n=0,cap=0;};
    std::array<Level,33> depth;
    Device<Slot> work{SN},target{RN};
#ifndef FK_G4_LITERAL_OUTPUT
    Device<Slot> scalar{RN};
#endif
    Device<Tables> table{1};
    Device<Chart> br{1};
    Device<Counts> errors{1};
    Device<Z> sketch{SKETCH};
    Device<K> count{1},total{1};
    K max_terms=0,visits=0,readouts=0;
    void checked(const char* s,U d=0){
        Counts z{};check(cudaMemcpy(&z,errors.ptr,sizeof(z),cudaMemcpyDeviceToHost));
        if(z.errors)throw std::runtime_error(std::string(s)+" depth "+std::to_string(d)+
                                             " errors "+std::to_string(z.errors));
    }
    void collect(U d){
        auto& l=depth[d];
        check(cudaMemset(count.ptr,0,sizeof(K)));
        count_source<<<GRID,BLK>>>(work.ptr,count.ptr);
        check(cudaMemcpy(&l.n,count.ptr,sizeof(K),cudaMemcpyDeviceToHost));
        if(l.n>l.cap){
            K cap=1;while(cap<l.n)cap<<=1;
            l.d.reset();l.d=std::make_unique<Device<Slot>>(cap);l.cap=cap;
        }
        if(l.n){
            check(cudaMemset(count.ptr,0,sizeof(K)));
            compact<<<GRID,BLK>>>(work.ptr,SN,l.d->ptr,l.cap,count.ptr,errors.ptr);
            check(cudaGetLastError());
        }
        max_terms=std::max(max_terms,l.n);
    }
    void visit(const Cut& t,U d,U active,bool full,bool ordered){
        ++visits;
        readouts+=t.readout.size();
        const auto& l=depth[d];
        if(l.n&&!t.readout.empty()){
            Device<Row> r(t.readout.size());
            check(cudaMemcpy(r.ptr,t.readout.data(),t.readout.size()*sizeof(Row),cudaMemcpyHostToDevice));
            dim3 blocks(GRID/16,std::min(U(t.readout.size()),32U));
            if(ordered)add_ordered<<<blocks,BLK>>>(l.d->ptr,l.n,r.ptr,t.readout.size(),active,table.ptr,br.ptr,target.ptr,errors.ptr);
            else if(full)add_full<<<blocks,BLK>>>(l.d->ptr,l.n,r.ptr,t.readout.size(),active,table.ptr,br.ptr,target.ptr,errors.ptr);
            else add_leading<<<blocks,BLK>>>(l.d->ptr,l.n,r.ptr,t.readout.size(),active,table.ptr,target.ptr,errors.ptr);
            check(cudaGetLastError());check(cudaDeviceSynchronize());
            checked("readout map",d);
        }
        for(auto& [j,sub]:t.child){
            check(cudaMemset(work.ptr,0,SN*sizeof(Slot)));
            if(l.n)step<PRIME><<<GRID,BLK>>>(l.d->ptr,l.n,work.ptr,j,false,errors.ptr);
            collect(d+1);
            checked("lowering map",d+1);
            visit(sub,d+1,active,full,ordered);
        }
    }
public:
    void run(const Cut& tree,const Tables& t,const std::array<std::unique_ptr<Input>,6>& raw,
             U active,U ordinal,const char* output,bool full,bool ordered){
        check(cudaMemcpy(table.ptr,&t,sizeof(t),cudaMemcpyHostToDevice));
        if(full){
            Chart c{};
            for(U j=0;j<32;++j){
                c.partner[j]=32;
                for(U k=0;k<32;++k){
                    const U row=32*j+k;
                    Z val{0,0};
                    for(U q=0;q<t.nb[row];++q){
                        const Edge x=t.b[11*row+q];
                        if(x.index<=active)val={add<PRIME>(val.r,x.z.r),add<PRIME>(val.i,x.z.i)};
                    }
                    if(!(val.r|val.i))continue;
                    if(c.partner[j]!=32)throw std::runtime_error("nonmonomial Clifford chart");
                    c.partner[j]=k;c.b[j]=val;
                }
            }
            if(c.partner[0]!=15||c.partner[15]!=0||c.b[0].r||c.b[15].r||c.b[0].i!=1||c.b[15].i!=1)
                throw std::runtime_error("unexpected Dstar square");
            check(cudaMemcpy(br.ptr,&c,sizeof(c),cudaMemcpyHostToDevice));
        }
        check(cudaMemset(errors.ptr,0,sizeof(Counts)));
        check(cudaMemset(work.ptr,0,SN*sizeof(Slot)));
        check(cudaMemset(target.ptr,0,RN*sizeof(Slot)));
#ifndef FK_G4_LITERAL_OUTPUT
        check(cudaMemset(scalar.ptr,0,RN*sizeof(Slot)));
#endif
        check(cudaMemset(sketch.ptr,0,SKETCH*sizeof(Z)));
        check(cudaMemset(total.ptr,0,sizeof(K)));
        constexpr int xs[]={8,-4,-1,1,1,-1}, qs[]={0,0,-1,0,1,0};
        for(U j=0;j<6;++j){
            const int s=(ordinal==0?xs:qs)[j];
            if(s)source<PRIME><<<GRID,BLK>>>(raw[j]->d->ptr,raw[j]->n,s,work.ptr,errors.ptr,false);
        }
        collect(0);
        checked("source load");
        visit(tree,0,active,full,ordered);
#ifdef FK_G4_LITERAL_OUTPUT
        if(!full || ordered)throw std::runtime_error("literal ordinary G4 requires the complete Weyl readout");
        Device<K> counted(kLiteralGrades),first(kLiteralGrades);
        Device<Z> residues(kLiteralGrades);
        check(cudaMemset(counted.ptr,0,kLiteralGrades*sizeof(K)));
        check(cudaMemset(first.ptr,255,kLiteralGrades*sizeof(K)));
        check(cudaMemset(residues.ptr,0,kLiteralGrades*sizeof(Z)));
        literal_counts<<<GRID,BLK>>>(target.ptr,counted.ptr,first.ptr,errors.ptr);
        literal_first<<<1,32>>>(target.ptr,first.ptr,residues.ptr);
        check(cudaGetLastError());checked("literal complete G4 extraction");
        K n[kLiteralGrades],ks[kLiteralGrades];Z z[kLiteralGrades];
        check(cudaMemcpy(n,counted.ptr,sizeof(n),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(ks,first.ptr,sizeof(ks),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(z,residues.ptr,sizeof(z),cudaMemcpyDeviceToHost));
        for(U j=0;j<kLiteralGrades;++j)
            if(bool(n[j])!=bool(z[j].r|z[j].i))throw std::runtime_error("literal witness lookup failed");
        std::printf("{\"prime\":%u,\"chart_B5_p1\":%u,\"ordinal\":%u,\"literal_g4\":true,"
                    "\"visits\":%llu,\"routes\":%llu,\"max_source_terms\":%llu,\"errors\":0,\"bands\":[",
                    PRIME,active,ordinal,visits,readouts,max_terms);
        for(U j=0;j<kLiteralGrades;++j){
            if(j)std::printf(",");
            std::printf("{\"exterior_degree\":%u,\"momentum_degree\":%u,\"nonzero\":%llu,\"first\":",
                        15-2*j,3+j,n[j]);
            if(!n[j])std::printf("null}");
            else std::printf("{\"source_spinor\":%u,\"mask\":%u,\"residue\":[%u,%u]}}",
                             U(ks[j]>>32),U(ks[j]),z[j].r,z[j].i);
        }
        std::printf("]}\n");std::fflush(stdout);
#else
        if(full)full_trace<<<GRID,BLK>>>(target.ptr,scalar.ptr,br.ptr,errors.ptr);
        else leading_trace<<<GRID,BLK>>>(target.ptr,scalar.ptr,errors.ptr);
        checked("exterior trace");
        if(full)subtract_full<<<GRID,BLK>>>(scalar.ptr,target.ptr,br.ptr,errors.ptr);
        else subtract_leading<<<GRID,BLK>>>(scalar.ptr,target.ptr,errors.ptr);
        checked("scalar subtraction");
        sketch_leading<<<GRID,BLK>>>(target.ptr,sketch.ptr,total.ptr,errors.ptr,full);
        check(cudaGetLastError());
        std::array<Z,SKETCH> host{};
        Counts qc{};K nonzero=0;
        check(cudaMemcpy(host.data(),sketch.ptr,sizeof(host),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&qc,errors.ptr,sizeof(qc),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&nonzero,total.ptr,sizeof(nonzero),cudaMemcpyDeviceToHost));
        if(qc.errors)throw std::runtime_error("polynomial leading hash or PBW error: "+std::to_string(qc.errors));
        std::string name=std::string(output)+(full?"/full-":"/leading-")+std::to_string(active)+"-"+std::to_string(ordinal)+".rows";
        std::ofstream packet(name,std::ios::binary);
        if(!packet.write(reinterpret_cast<const char*>(host.data()),sizeof(host)))throw std::runtime_error("cannot write projection");
        std::printf("{\"prime\":%u,\"chart_B5_p1\":%u,\"ordinal\":%u,\"leading_residual\":%llu,"
                    "\"visits\":%llu,\"routes\":%llu,\"max_source_terms\":%llu,\"errors\":0}\n",
                    PRIME,active,ordinal,nonzero,visits,readouts,max_terms);
        std::fflush(stdout);
#endif
    }
};
int main(int argc,char** argv){
    try{
        if(argc<5||argc>7)throw std::runtime_error("usage: polynomial G4 TABLES SOURCES NULL_CUT OUT [SPACELIKE_CUT [x-only]]");
        const bool full=argc>=6;
        const bool ordered=argc==7&&std::string(argv[6])=="ordered-x-only";
        const bool x_only=ordered||(argc==7&&std::string(argv[6])=="x-only");
        if(argc==7&&!x_only)throw std::runtime_error("invalid field replay mode");
        auto tree=cut(argv[3],full,ordered);
        auto second=full?cut(argv[5],true,ordered):Cut{};
        std::ifstream f(argv[1],std::ios::binary);char magic[8];
        if(!f.read(magic,8)||std::string(magic,8)!="X5EXACT1")
            throw std::runtime_error("bad leading exact input table");
        auto t=chart_tables(f);
        std::array<std::unique_ptr<Input>,6> in;
        const char* ord[]={"01","02","15","16","17","18"};
        for(U j=0;j<6;++j)in[j]=std::make_unique<Input>(std::string(argv[2])+"/exact-source-column-"+ord[j]+".bin",false);
        for(U chart=x_only?1:0;chart<=1;++chart)
            for(U j=0;j<(x_only?1U:2U);++j){LeadingEngine e;e.run(full&&chart?second:tree,t,in,chart,j,argv[4],full,ordered);}
        return 0;
    }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());return 1;}
}
