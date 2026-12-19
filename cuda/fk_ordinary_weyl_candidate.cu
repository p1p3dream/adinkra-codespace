// Literal ordinary Weyl row on the corrected physical F/K candidate.
// Resident sparse Chevalley lowering and full symbolic PBW accumulation.
#define FK_X5_REPLAY_LIBRARY
#include "fk_x5_uncompressed_sparse_replay.cu"
#include <map>
#include <algorithm>

struct Route {U a,b,d; int coefficient;};
struct Node {std::vector<Route> routes;std::map<U,Node> children;};
#ifndef FK_ORDINARY_ROWS_LOG2
#define FK_ORDINARY_ROWS_LOG2 25
#endif
#ifndef FK_ORDINARY_LOWERING_LOG2
#define FK_ORDINARY_LOWERING_LOG2 23
#endif
constexpr K SN=1ULL<<FK_ORDINARY_LOWERING_LOG2,MN=1ULL<<21,RN=1ULL<<FK_ORDINARY_ROWS_LOG2;
constexpr U BLK=256,GRID=2048;

__device__ void accumulate_error(Counts* c) {atomicAdd(&c->errors,1ULL);}
template<U P> __global__ void source(const unsigned char* x,K n,int weight,Slot* dst,Counts* c,bool mutate){
    U w=weight<0?P-U(-weight):U(weight);
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<n;j+=K(gridDim.x)*blockDim.x){
        const unsigned char* t=x+23*j;
        U a=t[0],b=t[1],f=t[2],m=load32(t+3);
        if(a>b||b>=11||f>=32||popc(m)!=12){accumulate_error(c);continue;}
        U z=signed128<P>(t+7);
        if(mutate&&j==0)z=add<P>(z,1);
        insert<P>(dst,SN-1,key(a,b,15,f,m),{mul<P>(z,w),0},c);
    }
}
__device__ K small_key(U a,U b,U f,U m){if(a>b){U t=a;a=b;b=t;}return key(a,b,15,f,m);}
__device__ U step_s(U s,U r,bool raise){
    if(r==5)return ((bool(s&1)==raise)?(s^1):32);
    U shift=4-r,expect=(raise?2:1)<<shift,mask=3<<shift;
    return (s&mask)==expect?(s^mask):32;
}
__device__ U step_v(U v,U r,bool raise,U& q){
    q=1;
    if(r==5){
        if(v==(raise?9:8))return 10;
        if(v==10){q=2;return raise?8:9;}
        return 11;
    }
    U h=2*(r-1);
    if(raise){if(v==h+2)return h;if(v==h+1)return h+3;}
    else{if(v==h)return h+2;if(v==h+3)return h+1;}
    return 11;
}
template<U P> __global__ void step(const Slot* src,K n,Slot* dst,U r,bool raise,Counts* c){
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<n;j+=K(gridDim.x)*blockDim.x){
        Slot t=src[j];U a=U(t.key>>32)&15,b=U(t.key>>36)&15,f=U(t.key>>44)&31,m=U(t.key);
        Z z{t.r,t.i}; U q, v=step_v(a,r,raise,q);
        if(v<11)insert<P>(dst,SN-1,small_key(v,b,f,m),scale<P>(z,q),c);
        v=step_v(b,r,raise,q);
        if(v<11)insert<P>(dst,SN-1,small_key(a,v,f,m),scale<P>(z,q),c);
        v=step_s(f,r,raise);
        if(v<32)insert<P>(dst,SN-1,small_key(a,b,v,m),z,c);
        for(U rem=m;rem;rem&=rem-1){
            U u=__ffs(rem)-1;v=step_s(u,r,raise);
            if(v>=32||(m&(1U<<v)))continue;
            U n=m^(1U<<u);
            bool minus=left_odd(n,u)!=left_odd(n,v);
            insert<P>(dst,SN-1,small_key(a,b,f,n|(1U<<v)),sign<P>(z,minus),c);
        }
    }
}
__global__ void compact(const Slot* src,K n,Slot* dst,K cap,K* count,Counts* c){
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<n;j+=K(gridDim.x)*blockDim.x){
        Slot s=src[j];if(!(s.r|s.i))continue;
        K k=atomicAdd(count,1ULL);
        if(k>=cap)accumulate_error(c);
        else dst[k]=s;
    }
}
__device__ K poly_key(U a,U b,U c,U d,U e,U row,U m){
    U v[5]={a,b,c,d,e};
#pragma unroll
    for(int j=1;j<5;++j){
#pragma unroll
        for(int k=j;k>0;--k)
            if(v[k]<v[k-1]){U t=v[k];v[k]=v[k-1];v[k-1]=t;}
    }
    K z=K(row)<<52;
#pragma unroll
    for(int j=0;j<5;++j)z|=K(v[j])<<(32+4*j);
    return z|m;
}
__device__ U axis(K k,U j){return U(k>>(32+4*j))&15;}
__device__ bool leading(K k){return axis(k,4)==15;}
template<U P> __global__ void readout(const Slot* src,K n,Route route,const Tables* t,Slot* r,Counts* counts){
    const U d=route.d;
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<n;j+=K(gridDim.x)*blockDim.x){
        Slot s=src[j];U a=axis(s.key,0),b=axis(s.key,1),f=U(s.key>>44)&31,m=U(s.key);
        Z x=sign<P>({s.r,s.i},route.coefficient<0);
        for(U k=0;k<t->nc[f];++k){
            Edge col=t->c[32*f+k];Z z=mulz<P>(x,col.z);U row=col.index;
            if(!(m&(1U<<d)))insert<P>(r,RN-1,poly_key(a,b,route.a,route.b,15,row,m|(1U<<d)),sign<P>(z,left_odd(m,d)),counts);
            for(U rem=m;rem;rem&=rem-1){
                U u=__ffs(rem)-1,pair=d*32+u;
                Z v=sign<P>(z,left_odd(m,u));
                for(U g=0;g<t->nb[pair];++g){
                    Edge e=t->b[pair*11+g];
                    insert<P>(r,RN-1,poly_key(a,b,route.a,route.b,e.index,row,m^(1U<<u)),mulz<P>(v,e.z),counts);
                }
            }
        }
    }
}
template<U P> __global__ void trace(Slot* obs,Slot* m,Counts* c){
    constexpr U div=inverse20<P>();
    K lead=0,cubic=0;
    for(K j=K(blockIdx.x)*blockDim.x+threadIdx.x;j<RN;j+=K(gridDim.x)*blockDim.x){
        Slot s=obs[j];if(!(s.r|s.i))continue;
        obs[j].r=neg<P>(s.r);obs[j].i=neg<P>(s.i);
        if(!leading(s.key)){++cubic;continue;}
        ++lead;U row=U(s.key>>52)&31,base=U(s.key),bit=1U<<row;
        if(!(base&bit))continue;
        K k=(s.key&((1ULL<<52)-1))^bit;
        insert<P>(m,MN-1,k,scale<P>(sign<P>({s.r,s.i},left_odd(base,row)),div),c);
    }
    if(lead)atomicAdd(&c->leading,lead);
    if(cubic)atomicAdd(&c->cubic,cubic);
}
template<U P> __global__ void expectation(const Slot* m,const Tables* t,Slot* r,Counts* c){
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<MN;i+=K(gridDim.x)*blockDim.x){
        Slot s=m[i];if(!(s.r|s.i))continue;
        U a=axis(s.key,0),b=axis(s.key,1),u=axis(s.key,2),v=axis(s.key,3),bits=U(s.key);
        Z z{s.r,s.i};
        for(U row=0;row<32;++row){
            if(!(bits&(1U<<row)))
                insert<P>(r,RN-1,poly_key(a,b,u,v,15,row,bits|(1U<<row)),sign<P>(z,right_odd(bits,row)),c);
        }
        for(U rem=bits;rem;rem&=rem-1){
            U j=__ffs(rem)-1;
            Z coef=sign<P>(z,!left_odd(bits,j));
            for(U row=0;row<32;++row){
                U pair=j*32+row;
                for(U k=0;k<t->nb[pair];++k){
                    Edge e=t->b[pair*11+k];
                    insert<P>(r,RN-1,poly_key(a,b,u,v,e.index,row,bits^(1U<<j)),mulz<P>(coef,e.z),c);
                }
            }
        }
    }
}
__global__ void summary(const Slot* s,K n,Counts* c,K* sample){
    K l=0,b=0,used=0;
    for(K i=K(blockIdx.x)*blockDim.x+threadIdx.x;i<n;i+=K(gridDim.x)*blockDim.x){
        Slot x=s[i];used+=x.key!=0;
        if(!(x.r|x.i))continue;
        if(leading(x.key))++l;else ++b;
        if(sample)atomicMin(sample,x.key);
    }
    if(l)atomicAdd(&c->leading,l);if(b)atomicAdd(&c->cubic,b);if(used)atomicAdd(&c->used_r,used);
}
__global__ void sample_value(const Slot* s,K n,const K* target,Slot* result){
    K k=*target,z=hash(k)&(n-1);
    for(U j=0;j<1024;++j,z=(z+1)&(n-1)){
        Slot x=s[z]; if(!x.key)break;
        if(x.key==k){*result=x;break;}
    }
}

template<U P> class Engine {
    struct Level {std::unique_ptr<Device<Slot>> x; K n=0;};
    Device<Slot> work{SN},out{RN},m{MN};
    Device<Tables> t{1};
    Device<Counts> c{1},observed{1},final{1},scalars{1};
    Device<K> compact_count{1},witness_key{1};
    Device<Slot> witness_value{1};
    Level levels[13];
    K nodes=0,max_terms=0;
    void reset(){check(cudaMemset(work.ptr,0,SN*sizeof(Slot)));}
    K count(K level){
        if(!levels[level].x)levels[level].x=std::make_unique<Device<Slot>>(SN/2);
        check(cudaMemset(compact_count.ptr,0,sizeof(K)));
        compact<<<GRID,BLK>>>(work.ptr,SN,levels[level].x->ptr,SN/2,compact_count.ptr,c.ptr);
        K n=0;check(cudaMemcpy(&n,compact_count.ptr,sizeof(n),cudaMemcpyDeviceToHost));
        if(n>SN/2)throw std::runtime_error("resident source element capacity");
        max_terms=std::max(max_terms,n);
        return n;
    }
    void visit(const Node& node,U d,bool mute_route){
        Level& L=levels[d];++nodes;
        for(auto route:node.routes){
            if(mute_route && d==0 && route.a==2 && route.b==2)route.coefficient=-route.coefficient;
            if(L.n)readout<P><<<GRID,BLK>>>(L.x->ptr,L.n,route,t.ptr,out.ptr,c.ptr);
        }
        for(const auto& child:node.children){
            reset();
            if(L.n)step<P><<<GRID,BLK>>>(L.x->ptr,L.n,work.ptr,child.first,false,c.ptr);
            levels[d+1].n=count(d+1);
            visit(child.second,d+1,mute_route);
        }
    }
public:
    void run(const Tables& T,const Node& tree,const std::array<std::unique_ptr<Input>,6>& sources,
             bool mutate_source,bool mutate_route,int only){
        const auto begin=std::chrono::steady_clock::now();
        check(cudaMemcpy(t.ptr,&T,sizeof(T),cudaMemcpyHostToDevice));
        for(auto q:{c.ptr,observed.ptr,final.ptr,scalars.ptr})check(cudaMemset(q,0,sizeof(Counts)));
        check(cudaMemset(out.ptr,0,RN*sizeof(Slot)));check(cudaMemset(m.ptr,0,MN*sizeof(Slot)));
        check(cudaMemset(witness_key.ptr,0xff,sizeof(K)));check(cudaMemset(witness_value.ptr,0,sizeof(Slot)));
        reset();const int weights[]={8,-4,-1,1,1,-1};
        for(U j=0;j<6;++j)if(only<0||j==U(only))
            source<P><<<GRID,BLK>>>(sources[j]->d->ptr,sources[j]->n,only<0?weights[j]:1,work.ptr,c.ptr,mutate_source&&j==0);
        levels[0].n=count(0);
        K raises[5]={};
        for(U r=1;r<=5;++r){
            reset();
            step<P><<<GRID,BLK>>>(levels[0].x->ptr,levels[0].n,work.ptr,r,true,c.ptr);
            raises[r-1]=count(1);
        }
        visit(tree,0,mutate_route);
        trace<P><<<GRID,BLK>>>(out.ptr,m.ptr,observed.ptr);
        expectation<P><<<GRID,BLK>>>(m.ptr,t.ptr,out.ptr,c.ptr);
        summary<<<GRID,BLK>>>(m.ptr,MN,scalars.ptr,nullptr);
        summary<<<GRID,BLK>>>(out.ptr,RN,final.ptr,witness_key.ptr);
        sample_value<<<1,1>>>(out.ptr,RN,witness_key.ptr,witness_value.ptr);
        Counts cs{},o{},f{},ms{};Slot wit{};
        check(cudaGetLastError());
        check(cudaMemcpy(&cs,c.ptr,sizeof(cs),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&o,observed.ptr,sizeof(o),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&f,final.ptr,sizeof(f),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&ms,scalars.ptr,sizeof(ms),cudaMemcpyDeviceToHost));
        check(cudaMemcpy(&wit,witness_value.ptr,sizeof(wit),cudaMemcpyDeviceToHost));
        const double wall=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
        std::printf("{\"prime\":%u,\"source_terms\":%llu,\"root_residuals\":[%llu,%llu,%llu,%llu,%llu],\"nodes\":%llu,\"max_node_terms\":%llu,"
                    "\"ordinary_leading\":%llu,\"ordinary_cubic\":%llu,\"scalar_multiplier\":%llu,\"leading_residual\":%llu,"
                    "\"cubic_residual\":%llu,\"used_residual_slots\":%llu,\"errors\":%llu,\"sample\":[%llu,%u,%u],\"wall_ms\":%.3f}\n",
                    P,levels[0].n,raises[0],raises[1],raises[2],raises[3],raises[4],nodes,max_terms,
                    o.leading,o.cubic,ms.leading,f.leading,f.cubic,f.used_r,cs.errors+o.errors,wit.key,wit.r,wit.i,wall);
        std::fflush(stdout);
        if(cs.errors||o.errors)throw std::runtime_error("capacity or input check failed");
    }
};

static Node plan(const char* name){
    std::ifstream f(name);Node root;
    size_t n=0;U d=0;
    while(f>>d){
        if(d>12)throw std::runtime_error("invalid word depth");
        Node* v=&root;
        for(U j=0;j<d;++j){
            U r=0;if(!(f>>r)||r<1||r>5)throw std::runtime_error("invalid lowering root");
            v=&v->children[r];
        }
        Route r{};if(!(f>>r.a>>r.b>>r.d>>r.coefficient)||r.a>r.b||r.b>2||r.d>=32||
                      (r.coefficient!=1&&r.coefficient!=-1))
            throw std::runtime_error("invalid ordinary Weyl route");
        v->routes.push_back(r);++n;
    }
    if(n!=56||!f.eof())throw std::runtime_error("expected exactly 56 ordinary Weyl routes");
    return root;
}

#ifndef FK_ORDINARY_WEYL_DRIVER_LIBRARY
int main(int argc,char** argv){
    try{
        if(argc!=5)throw std::runtime_error("usage: ordinary TABLES SOURCES PLAN normal|source-mutation|route-mutation|single-N");
        std::string mode=argv[4];bool mut=mode=="source-mutation",route=mode=="route-mutation";
        int only=-1;
        if(mode.size()==8&&mode.substr(0,7)=="single-"&&mode[7]>='0'&&mode[7]<='5')only=mode[7]-'0';
        if(!mut&&!route&&mode!="normal"&&only<0)throw std::runtime_error("invalid mode");
        auto tree=plan(argv[3]);std::ifstream f(argv[1],std::ios::binary);char magic[8];
        if(!f.read(magic,8)||std::string(magic,8)!="X5EXACT1")throw std::runtime_error("wrong table magic");
        constexpr U p0=1073741783,p1=1073741723,p2=1073741719;
        std::array<Tables,3> ts{};
        for(U j=0;j<3;++j){
            U p=readu(f);if(p!=std::array<U,3>{p0,p1,p2}[j])throw std::runtime_error("invalid prime order");
            ts[j]=tables(f,p);
        }
        if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing table bytes");
        std::array<std::unique_ptr<Input>,6> in;
        const char* ord[]={"01","02","15","16","17","18"};
        for(U j=0;j<6;++j)in[j]=std::make_unique<Input>(std::string(argv[2])+"/exact-source-column-"+ord[j]+".bin",false);
        {Engine<p0> e;e.run(ts[0],tree,in,mut,route,only);}
        {Engine<p1> e;e.run(ts[1],tree,in,mut,route,only);}
        {Engine<p2> e;e.run(ts[2],tree,in,mut,route,only);}
        return 0;
    }catch(const std::exception& e){std::fprintf(stderr,"%s\n",e.what());return 1;}
}
#endif
