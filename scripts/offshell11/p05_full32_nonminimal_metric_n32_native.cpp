// Native, resumable literal top and harmonic-request stages.
#define P05_N32_ONLINE_NO_MAIN
#include "p05_full32_nonminimal_metric_n32_online.cpp"
int C[32][32];
int inv40,inv2880,inv4;

template<class Seq> U seqkey(const Seq& a){
    U x=0;for(int j:a)x=(x<<5)|j;return x;
}
std::vector<int> unseq(U k,int n){
    std::vector<int> x(n);
    for(int j=n-1;j>=0;--j){x[j]=k&31;k>>=5;}return x;
}
std::vector<int> word_of(uint32_t w){
    std::vector<int> a;
    while(w){a.push_back(__builtin_ctz(w));w&=w-1;}
    return a;
}
unsigned fact(std::vector<int> l){
    unsigned f=1,j=1;
    for(size_t i=1;i<l.size();++i){
        j=(l[i]==l[i-1])?j+1:1;f*=j;
    }
    return f;
}
Map laplacian(const Map&a,int degree){
    Map out;
    for(auto[k,c]:a){
        auto l=unseq(k,degree);
        for(int i=0;i<degree;){
            int j=i+1;
            while(j<degree&&l[i]==l[j])++j;
            if(j-i>=2){
                auto z=l;z.erase(z.begin()+i,z.begin()+i+2);
                // Zero key does occur at degree 0.
                U q=seqkey(z);
                int y=md(out[q]+1LL*c*(j-i)*(j-i-1));
                if(y)out[q]=y;else out.erase(q);
            }
            i=j;
        }
    }
    return out;
}
Map qmul(const Map&a,int degree){
    Map out;
    for(auto[k,c]:a){
        auto l=unseq(k,degree);
        for(int j=16;j<32;++j){
            auto x=l;x.push_back(j);x.push_back(j);std::sort(x.begin(),x.end());
            add(out,seqkey(x),c);
        }
    }
    return out;
}
Map request_group(U group,const Map& raw){
    auto w=word_of(group>>5);
    const int v=group&31;
    if(w.size()!=7||v<16)throw std::runtime_error("bad literal top group");
    auto hh=raw;
    auto dd=laplacian(raw,4);
    for(auto[k,c]:qmul(dd,2))add(hh,k,-1LL*c*inv40);
    for(auto[k,c]:qmul(qmul(laplacian(dd,2),0),2))add(hh,k,1LL*c*inv2880);
    Map requests;
    for(auto[k,c]:hh){
        auto l=unseq(k,4);
        const int cf=md(1LL*c*fact(l));
        for(int i=0;i<7;++i)if(C[v][w[i]]){
            auto a=w;a.erase(a.begin()+i);
            add(requests,(seqkey(a)<<20)|k,-1LL*cf*(i&1?-1:1)*C[v][w[i]]);
        }
        for(int i=0;i<4;++i){
            int j=l[i];
            if(i&&j==l[i-1])continue;
            auto p=std::lower_bound(w.begin(),w.end(),j);
            if(p!=w.end()&&*p==j)continue;
            auto t=w;t.insert(t.begin()+(p-w.begin()),j);
            auto L=l;L.erase(L.begin()+i);
            L.insert(std::lower_bound(L.begin(),L.end(),v),v);
            int dv=int(std::count(L.begin(),L.end(),v));
            const U lambda=seqkey(L);
            const int s0=((p-w.begin())&1)?-1:1;
            for(int a=0;a<8;++a)for(int b=a+1;b<8;++b)if(C[t[a]][t[b]]){
                U theta=0;
                for(int m=0;m<8;++m)if(m!=a&&m!=b)theta=(theta<<5)|t[m];
                int sg=((a+b-1)&1)?-1:1;
                add(requests,(theta<<20)|lambda,1LL*cf*s0*sg*C[t[a]][t[b]]*dv*inv4);
            }
        }
    }
    return requests;
}
Run plain(Store& store,const Map&buf){
    std::vector<std::pair<U,int>> entries(buf.begin(),buf.end());
    std::sort(entries.begin(),entries.end());
    Run r{0,store.s.next++,entries.size()};
    auto p=store.name(r.id);
    {
        std::ofstream f(p,std::ios::binary);
        for(auto[k,c]:entries)store.write(f,k,c);
        f.close();
        if(!f)throw std::runtime_error("plain run write failed");
    }
    store.sync(p);store.created.insert(r.id);
    return r;
}
int main(int argc,char**argv){
    // mode, input, stage dir, byte quota, binding, pause-after, max live keys
    if(argc!=8)return 2;
    const std::string mode(argv[1]);
    if(mode!="top"&&mode!="requests")return 3;
    const U quota=std::stoull(argv[4]),pause=std::stoull(argv[6]),cap=std::stoull(argv[7]);
    if(cap>450000||cap<2)return 4;
    std::cin>>inv40>>inv2880>>inv4;
    for(auto& a:C)for(int& c:a)std::cin>>c;
    try{
        Store store(argv[3],quota,argv[5]);
        auto status=[&](const char* text){
            std::cout<<text<<" "<<store.s.processed<<" "<<store.s.words<<" "<<store.s.commits
                     <<" "<<store.peak<<" "<<store.s.runs.size();
            if(store.s.final&&store.s.runs.size()==1)
                std::cout<<" "<<store.name(store.s.runs[0].id).filename().string()<<" "<<store.s.runs[0].n;
            std::cout<<std::endl;
        };
        if(store.s.final){status("done");return 0;}
        std::ifstream f(argv[2],std::ios::binary);
        if(!f)return 5;
        U done=store.s.processed,groups=store.s.words;
        U prev=0;
        if(done){
            f.seekg(12*(done-1));f.read(reinterpret_cast<char*>(&prev),8);
        }
        f.seekg(12*done);
        Map buf;
        auto flush=[&](){
            if(!buf.empty()){
                store.s.runs.push_back(plain(store,buf));
                buf.clear();
            }
            store.compact();
            store.s.processed=done;store.s.words=groups;++store.s.commits;
            store.commit();
            if(store.s.commits%25==0)
                std::cerr<<mode<<" commit "<<store.s.commits<<" records "<<done
                         <<" groups "<<groups<<" bytes "<<store.live<<"\n";
        };
        auto read_item=[&](U& k,uint32_t& a){
            if(!f.read(reinterpret_cast<char*>(&k),8))return false;
            if(!f.read(reinterpret_cast<char*>(&a),4))throw std::runtime_error("bad input record");
            if(k<=prev||!a||a>=P)throw std::runtime_error("input not increasing/normalized");
            prev=k;return true;
        };
        try{
            U k;uint32_t a;
            if(mode=="top"){
                while(read_item(k,a)){
                    auto b=unpack(k);
                    if(b[0]<16||b[11]<16||std::count_if(b.begin()+3,b.begin()+11,[](int s){return s<16;})!=6)
                        throw std::runtime_error("angular input has incorrect extreme support");
                    if(buf.size()+2>cap)flush();
                    for(int j=3;j<11;++j)if(b[j]>=16){
                        uint32_t theta=uint32_t(k)^(uint32_t(1)<<b[j]);
                        std::array<int,4> lam={b[0],b[1],b[2],b[j]};
                        std::sort(lam.begin(),lam.end());
                        U p=(U(theta)<<5)|b[11];
                        add(buf,(p<<20)|seqkey(lam),1LL*a*((j-3)&1?-1:1));
                    }
                    ++done;
                    if(pause&&done>=pause){flush();status("paused");return 0;}
                }
            }else{
                bool have=read_item(k,a);
                while(have){
                    U group=k>>20,at=0;
                    Map l;
                    do{
                        l.emplace(k&((1<<20)-1),a);++at;
                        have=read_item(k,a);
                    }while(have&&(k>>20)==group);
                    // The group is complete; if the previous buffered
                    // checkpoint is committed here, it excludes this group.
                    auto r=request_group(group,l);
                    if(r.size()>cap)throw Limit("complete group exceeds live request cap");
                    if(buf.size()+r.size()>cap)flush();
                    for(auto [j,c]:r)add(buf,j,c);
                    done+=at;++groups;
                    if(pause&&groups>=pause){flush();status("paused");return 0;}
                }
            }
            flush();
            if(store.s.runs.size()>1){
                auto r=store.merge(store.s.runs,100);
                store.s.runs={r};
            }
            if(store.s.runs.empty())store.s.runs={plain(store,buf)};
            store.s.final=true;store.commit();status("done");
        }catch(const Limit&e){
            std::cerr<<e.what()<<"; resume at committed input count "<<store.s.processed<<"\n";
            status("bounded_stop");
        }
        return 0;
    }catch(const Limit&e){std::cerr<<e.what()<<"\n";return 10;}
}
