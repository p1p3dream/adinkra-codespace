// Bounded online angular pass. Complete input boundaries commit atomically.
#define main old_external_angular_main
#include "p05_full32_nonminimal_metric_n32_ind.cpp"
#undef main
#include <filesystem>
#include <queue>
#include <set>
#include <stdexcept>
#include <fcntl.h>
#include <unistd.h>
namespace fs=std::filesystem;
struct Run{int level;U id,n;};
struct State{
    std::string token;
    U processed=0, words=0, next=0, commits=0, peak=0;
    bool final=false;
    std::vector<Run> runs;
};
struct Limit:std::runtime_error{using std::runtime_error::runtime_error;};
struct Store {
    fs::path root;
    U quota,live=0,peak=0;
    State s;
    std::set<U> durable, created;
    fs::path name(U id)const{return root/("run-"+std::to_string(id)+".bin");}
    Store(fs::path dir,U q,const std::string& token):root(std::move(dir)),quota(q){
        fs::create_directories(root);
        std::ifstream f(root/"manifest");
        if(f){
            size_t n;
            if(!(f>>s.token>>s.processed>>s.words>>s.next>>s.commits>>s.peak>>s.final>>n)||s.token!=token)
                throw std::runtime_error("manifest/input binding mismatch");
            peak=s.peak;
            for(size_t j=0;j<n;++j){
                Run r; if(!(f>>r.level>>r.id>>r.n))throw std::runtime_error("incomplete manifest");
                if(!durable.insert(r.id).second||fs::file_size(name(r.id))!=12*r.n)
                    throw std::runtime_error("bad manifest run");
                s.runs.push_back(r);live+=12*r.n;
            }
        }else s.token=token;
        // The caller holds the exclusive root lock. Files not in the
        // committed manifest are uncommitted transaction outputs only.
        for(auto& e:fs::directory_iterator(root)){
            auto n=e.path().filename().string();
            if(n=="manifest.new"){fs::remove(e.path());continue;}
            if(n.rfind("run-",0)!=0||n.size()<9||n.substr(n.size()-4)!=".bin")continue;
            U id=std::stoull(n.substr(4,n.size()-8));
            if(!durable.count(id))fs::remove(e.path());
        }
        if(live>quota)throw Limit("existing stage over quota");
    }
    void sync(const fs::path& path){
        int fd=::open(path.c_str(),O_RDONLY);
        if(fd<0)throw std::runtime_error("cannot sync output");
        if(::fsync(fd)!=0){::close(fd);throw std::runtime_error("cannot sync output");}
        ::close(fd);
    }
    void charge(U bytes){
        if(bytes>quota-live)throw Limit("online disk cap");
        live+=bytes;peak=std::max(peak,live);
    }
    void erase(Run r){
        if(fs::remove(name(r.id)))live-=12*r.n;
        created.erase(r.id);
    }
    void commit(){
        std::set<U> keep;
        s.peak=peak;
        auto tmp=root/"manifest.new";
        {
            std::ofstream f(tmp);
            f<<s.token<<" "<<s.processed<<" "<<s.words<<" "<<s.next<<" "<<s.commits<<" "
             <<s.peak<<" "<<s.final<<" "<<s.runs.size()<<"\n";
            for(auto r:s.runs){
                f<<r.level<<" "<<r.id<<" "<<r.n<<"\n";keep.insert(r.id);
            }
            f.close();
            if(!f)throw std::runtime_error("manifest write failed");
        }
        sync(tmp);
        fs::rename(tmp,root/"manifest");
        std::set<U> all=durable;
        all.insert(created.begin(),created.end());
        for(U j:all)if(!keep.count(j)){
            live-=fs::file_size(name(j));
            fs::remove(name(j));
        }
        durable=std::move(keep);created.clear();
    }
    void write(std::ofstream&f,U k,uint32_t c){
        charge(12);
        f.write(reinterpret_cast<const char*>(&k),8);
        f.write(reinterpret_cast<const char*>(&c),4);
    }
    Run from_map(Map&raw){
        Map canonical;fold(raw,canonical);
        std::vector<std::pair<U,int>> v(canonical.begin(),canonical.end());
        std::sort(v.begin(),v.end());
        Run r{0,s.next++,v.size()};
        auto p=name(r.id);
        {
            std::ofstream f(p,std::ios::binary);
            for(auto[k,c]:v)write(f,k,c);
            f.close();
            if(!f)throw std::runtime_error("run write failed");
        }
        sync(p);created.insert(r.id);
        return r;
    }
    struct Node{U k;uint32_t c;size_t j;bool operator>(const Node&r)const{return k>r.k;}};
    Run merge(std::vector<Run> input,int level){
        Run out{level,s.next++,0};
        auto p=name(out.id);
        std::vector<std::ifstream> fs;
        fs.reserve(input.size());
        for(auto r:input){fs.emplace_back(name(r.id),std::ios::binary);if(!fs.back())throw std::runtime_error("cannot open run");}
        std::priority_queue<Node,std::vector<Node>,std::greater<Node>> q;
        auto refill=[&](size_t j){
            Node a{0,0,j};
            if(fs[j].read(reinterpret_cast<char*>(&a.k),8)){
                if(!fs[j].read(reinterpret_cast<char*>(&a.c),4))throw std::runtime_error("truncated run");
                q.push(a);
            }
        };
        for(size_t j=0;j<fs.size();++j)refill(j);
        {
            std::ofstream f(p,std::ios::binary);
            while(!q.empty()){
                U k=q.top().k;unsigned c=0;
                do{auto z=q.top();q.pop();c+=z.c;if(c>=P)c-=P;refill(z.j);}
                while(!q.empty()&&q.top().k==k);
                if(c){write(f,k,c);++out.n;}
            }
            f.close();
            if(!f)throw std::runtime_error("merge write failed");
        }
        sync(p);created.insert(out.id);
        for(auto r:input)if(created.count(r.id)&&!durable.count(r.id))erase(r);
        return out;
    }
    void compact(){
        for(int level=0;;++level){
            std::vector<Run> at,other;
            int maxlevel=0;
            for(auto r:s.runs){
                (r.level==level?at:other).push_back(r);maxlevel=std::max(maxlevel,r.level);
            }
            if(at.size()>=8){
                Run carry=merge(at,level+1);
                other.push_back(carry);s.runs=std::move(other);
                maxlevel=std::max(maxlevel,level+1);
            }
            if(level>=maxlevel)break;
        }
    }
};
#ifndef P05_N32_ONLINE_NO_MAIN
int main(int argc,char**argv){
    // input, stage dir, axis, reach, byte cap, work cap, binding, pause_after, raw chunk
    if(argc!=10)return 2;
    const int axis=std::stoi(argv[3]),code=std::stoi(argv[4]);
    const bool flipped=code<0;
    const int reach=flipped?-code-1:code,target_r=flipped?2:6;
    const U quota=std::stoull(argv[5]),maxwords=std::stoull(argv[6]);
    const U pause=std::stoull(argv[8]),chunksize=std::stoull(argv[9]);
    std::cin>>ngrp>>nker;
    if(ngrp>16||nker>16)return 3;
    for(int i=0;i<ngrp;++i)for(auto&m:group[i])std::cin>>m.j>>m.sg;
    for(int j=0;j<nker;++j)std::cin>>kernel[j];
    for(int f=0;f<2;++f){
        int n;std::cin>>n;
        for(int j=0;j<n;++j){
            int a,b,x,y,c;std::cin>>a>>b>>x>>y>>c;
            pairs[f][a][b].push_back({x,y,c});
        }
    }
    try{
        Store store(argv[2],quota,argv[7]);
        auto status=[&](const char*text){
            std::cout<<text<<" "<<store.s.processed<<" "<<store.s.words<<" "
                     <<store.s.commits<<" "<<store.peak<<" "<<store.s.runs.size();
            if(store.s.final&&store.s.runs.size()==1)
                std::cout<<" "<<store.name(store.s.runs[0].id).filename().string()
                         <<" "<<store.s.runs[0].n;
            std::cout<<std::endl;
        };
        if(store.s.final){status("done");return 0;}
        std::ifstream in(argv[1],std::ios::binary);
        if(!in)return 4;
        U done=store.s.processed, work=store.s.words;
        in.seekg(12*done);
        Map raw;
        auto flush=[&](){
            if(!raw.empty()){
                auto r=store.from_map(raw);
                if(r.n)store.s.runs.push_back(r);
            }
            store.compact();
            store.s.processed=done;store.s.words=work;++store.s.commits;
            store.commit();
            if(store.s.commits%100==0)
                std::cerr<<"commit "<<store.s.commits<<" input "<<done<<" bytes "<<store.live<<"\n";
        };
        try{
            U key;uint32_t coeff;
            while(in.read(reinterpret_cast<char*>(&key),8)){
                if(!in.read(reinterpret_cast<char*>(&coeff),4))return 5;
                ++done;
                auto x=unpack(key);
                int bad=0,r=0,ds[12];
                for(int i=0;i<12;++i){
                    ds[i]=x[i]<16?-1:1;
                    if(i<3||i==11)bad+=((x[i]<16)!=flipped);
                    else r+=(x[i]<16);
                }
                if(bad+std::abs(r-target_r)<=reach)add(raw,key,27*coeff);
                for(int i=0;i<12;++i)for(int j=i+1;j<12;++j){
                    const int bi=(i<3||i==11),bj=(j<3||j==11);
                    if(bad+(flipped?-1:1)*(bi*ds[i]+bj*ds[j])+std::abs(r+(1-bi)*ds[i]+(1-bj)*ds[j]-target_r)>reach)
                        continue;
                    const auto& l=pairs[axis][x[i]][x[j]];
                    work+=l.size();
                    if(work>maxwords)throw Limit("pair work cap");
                    for(auto p:l){
                        auto z=x;z[i]=p.j;z[j]=p.k;int s=1;
                        const auto k=pack(z,s);
                        add(raw,k,1LL*coeff*p.c*s);
                    }
                }
                if(raw.size()>=chunksize)flush();
                if(pause&&done>=pause){flush();status("paused");return 0;}
            }
            flush();
            if(store.s.runs.size()>1){
                auto final=store.merge(store.s.runs,100);
                store.s.runs={final};
            }
            if(store.s.runs.empty()){
                // The reader expects a genuine empty final artifact too.
                store.s.runs={store.from_map(raw)};
            }
            store.s.final=true;store.commit();status("done");return 0;
        }catch(const Limit& e){
            std::cerr<<e.what()<<"; restart from the last manifest, not current input "<<done<<"\n";
            status("bounded_stop");return 0;
        }
    }catch(const Limit&e){std::cerr<<e.what()<<"\n";return 10;}
}

#endif
