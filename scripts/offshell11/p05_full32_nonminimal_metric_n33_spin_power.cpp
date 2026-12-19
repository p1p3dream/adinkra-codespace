// A single capped angular power with the verified signed Spin(9) quotient.
#define P05_N33_FOLD_NO_MAIN
#include "p05_full32_nonminimal_metric_n33_spin_fold.cpp"
#include <string>

using Map=std::unordered_map<U,int>;
struct Pair {int x,y,c;};
using Row=std::vector<Pair>;
std::array<std::array<Row,32>,32> table;
// Angular maps are separate from the later 450000-live-request cofactor cap.
constexpr U work_cap=2500000000, live_cap=4000000, chunk=180000;
struct Guard:std::runtime_error{ using std::runtime_error::runtime_error; };

void add(Map &m,U k,int c){
    if(!k||!c)return;
    int v=(m[k]+c)%P;if(v<0)v+=P;
    if(v)m[k]=v;else m.erase(k);
}
std::array<int,12> unpack(U k){
    std::array<int,12> x;
    for(int j=0;j<3;j++)x[j]=(k>>(32+5*j))&31;
    x[11]=k>>47;
    auto m=uint32_t(k);
    for(int j=3;j<11;j++){x[j]=__builtin_ctz(m);m&=m-1;}
    return x;
}
U pack(std::array<int,12> x,int& sg){
    std::sort(x.begin(),x.begin()+3);
    uint32_t mask=0;
    for(int j=3;j<11;j++){
        auto b=1u<<x[j];
        if(mask&b)return 0;
        if(__builtin_parity(mask>>x[j]))sg=-sg;
        mask|=b;
    }
    return (U(x[11])<<47)|(U(x[2])<<42)|(U(x[1])<<37)|(U(x[0])<<32)|mask;
}
U next_cost(const Map& z,int reach){
    U count[5][9]={}, cost=0;
    for(auto [q,_]:z){
        int b=0,r=__builtin_popcount(unsigned(q)&65535);
        for(unsigned bit:{36,41,46,51})b+=((q>>bit)&1)==0;
        count[b][r]++;
    }
    for(int b=0;b<=4;b++)for(int r=0;r<=8;r++){
        int size[]={b,4-b,r,8-r}, db[]={-1,1,0,0}, dr[]={0,0,-1,1};
        if(count[b][r]&&reach>=0)
            for(int i=0;i<4;i++)for(int j=i;j<4;j++)
                if(b+db[i]+db[j]+std::abs(r+dr[i]+dr[j]-6)<=reach)
                    cost+=9*count[b][r]*(i==j?size[i]*(size[i]-1)/2:size[i]*size[j]);
    }
    return cost;
}
int main(int argc,char** argv) {
    U words=0,done=0,peak=0,filesize=0,next=0,count=0;
    try{
        if(argc!=6)return 2;
        int reach=std::stoi(argv[3]);
        U quota=std::stoull(argv[4]);
        bool small=std::string(argv[5])=="test";
        if(reach!=4&&reach!=2&&reach!=0)return 3;
        Chain c;
        for(int i=0;i<9216;i++){
            int a,b,x,y,z;
            if(!(std::cin>>a>>b>>x>>y>>z)||a<0||a>=32||b<0||b>=32||
               x<0||x>=32||y<0||y>=32||!z||z>=P||
               ((a<16)==(x<16))||((b<16)==(y<16)))throw std::runtime_error("bad A pair table");
            table[a][b].push_back({x,y,z});
        }
        for(auto &r:table)for(auto &v:r)if(v.size()!=9)throw std::runtime_error("A row !=9");
        Map raw,out,unreduced;
        auto flush=[&](){
            for(auto [k,b]:raw){
                auto [q,s]=c.canon(k);
                add(out,q,s*b);
                if(small)add(unreduced,k,b);
                if(out.size()>live_cap)throw Guard("bounded in-memory pass: 4000000 folded angular keys");
                peak=std::max(peak,U(out.size()));
            }
            raw.clear();
        };
        std::ifstream in(argv[1],std::ios::binary);
        if(!in)return 4;
        U k,last=0;
        uint32_t a;
        while(in.read(reinterpret_cast<char*>(&k),8)){
            if(!in.read(reinterpret_cast<char*>(&a),4)||k<=last||!a||a>=P)
                throw std::runtime_error("bad input");
            last=k;
            auto x=unpack(k);
            int bad=0,r=0,d[12];
            for(int i=0;i<12;i++){
                d[i]=x[i]<16?-1:1;
                if(i<3||i==11)bad+=x[i]<16;else r+=x[i]<16;
            }
            if(bad+std::abs(r-6)<=reach)add(raw,k,27*a);
            for(int i=0;i<12;i++)for(int j=i+1;j<12;j++){
                int bi=(i<3||i==11),bj=(j<3||j==11);
                if(bad+bi*d[i]+bj*d[j]+std::abs(r+(1-bi)*d[i]+(1-bj)*d[j]-6)>reach)continue;
                words+=9;
                if(words>work_cap)throw Guard("2.5B pair words");
                for(auto p:table[x[i]][x[j]]){
                    auto z=x;z[i]=p.x;z[j]=p.y;
                    int s=1;
                    U q=pack(z,s);
                    add(raw,q,int(1LL*a*p.c*s%P));
                }
            }
            if(raw.size()>chunk)flush();
            ++done;
        }
        flush();
        if(small){
            // Direct finite-group reduction of each key, without the chain.
            Map check;
            for(auto [k,z]:unreduced){auto [q,s]=c.brute(k);add(check,q,s*z);}
            if(check!=out)throw std::runtime_error("full-orbit versus chained angular control");
        }
        count=out.size();
        next=next_cost(out,reach-2);
        filesize=12*count;
        if(filesize>quota)throw Guard("disk quota on complete checkpoint");
        std::vector<std::pair<U,int>> aout(out.begin(),out.end());
        std::sort(aout.begin(),aout.end());
        std::ofstream f(argv[2],std::ios::binary);
        for(auto [q,z]:aout){
            uint32_t v=z;
            f.write(reinterpret_cast<const char*>(&q),8);
            f.write(reinterpret_cast<const char*>(&v),4);
        }
        f.close();
        if(!f)throw std::runtime_error("checkpoint write failed");
        std::cout<<"done "<<done<<' '<<words<<' '<<peak<<' '<<count<<' '<<filesize<<' '<<next<<"\n";
        return 0;
    }catch(const Guard&e){
        std::cerr<<e.what()<<"\n";
        std::cout<<"bounded_stop "<<done<<' '<<words<<' '<<peak<<' '<<count<<' '<<filesize<<' '<<next<<"\n";
        return 0;
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
