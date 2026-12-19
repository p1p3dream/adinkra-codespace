#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

template<class T> std::vector<T> read(const std::string& p) {
    std::ifstream a(p,std::ios::binary|std::ios::ate);
    size_t n=a.tellg();
    if(!a || n%sizeof(T)) throw std::runtime_error(p);
    a.seekg(0);
    std::vector<T> r(n/sizeof(T));
    if(!a.read(reinterpret_cast<char*>(r.data()),n)) throw std::runtime_error(p);
    return r;
}
template<class T> void write(const std::string& p,const std::vector<T>& v) {
    std::ofstream f(p,std::ios::binary);
    if(!f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T))) throw std::runtime_error(p);
}
constexpr uint32_t FULL=UINT32_MAX;
struct Edge {uint32_t operand,source; int32_t signed_contraction_power;};
struct Frame {uint32_t word,slot,scale;};
constexpr uint32_t N3=320*4960,N1=320*32,N2=496;
int wedgeSign(uint32_t word,int a) {
    return (__builtin_popcount(word&((uint32_t(1)<<a)-1))&1)?-1:1;
}

int main(int argc,char**argv) {
    if(argc!=2)return 2;
    std::string out=argv[1];
    auto coordinates=read<Frame>(out+"/source-keys.u32");
    auto targets=read<uint32_t>(out+"/A3-words.u32");
    auto bracket=read<int32_t>(out+"/B-imag.i32");
    if(bracket.size()!=32*32 || targets.empty() || coordinates.empty())return 3;
    std::array<int,32> partner{},phase{};
    partner.fill(-1);
    for(int d=0;d<32;d++) for(int j=0;j<32;j++) {
        int s=bracket[d*32+j];
        if(s) {
            if(partner[d]>=0 || abs(s)!=4096)return 4;
            partner[d]=j; phase[d]=s/4096;
        }
    }
    std::array<int,32768> triple{};
    std::array<int,1024> pair{};
    auto h=[](int i,int j,int k){return i+32*j+1024*k;};
    int cub=0,quad=0;
    for(int i=0;i<32;i++) for(int j=i+1;j<32;j++){
        pair[i+32*j]=quad++;
        for(int k=j+1;k<32;k++)triple[h(i,j,k)]=cub++;
    }
    if(cub!=4960 || quad!=496)return 5;
    std::unordered_map<uint32_t,uint32_t> pos;
    int min_even=32;
    std::array<bool,33> wanted{};
    for(size_t i=0;i<targets.size();i++) {
        if(!pos.emplace(targets[i],i).second)return 6;
        const int degree=__builtin_popcount(targets[i]);
        wanted[degree]=true;
        min_even=std::min(min_even,degree);
    }
    if(std::any_of(targets.begin(),targets.end(),[&](uint32_t x){
       return (__builtin_popcount(x)-min_even)%2!=0;
    }))return 8;
    std::vector<std::vector<Edge>> records(targets.size());
    uint64_t omitted=0;
    std::array<uint64_t,4> actual{};
    for(size_t at=0;at<coordinates.size();at++){
        const auto word=coordinates[at].word,slot=coordinates[at].slot,scale=coordinates[at].scale;
        int r=__builtin_popcount(word);
        std::array<int,32> active{};
        int n=0;
        for(int d=0;d<32;d++) if(partner[d]>=0 && (word&(uint32_t(1)<<partner[d])))active[n++]=d;
        for(int order: (scale?std::array<int,2>{0,2}:std::array<int,2>{1,3})){
          for(int even=min_even;even<=32;even+=2){
            if(!wanted[even])continue;
            int k=r+order-even;
            if(k<0 || k%2 || k/2>order)continue;
            int num=k/2;
            std::array<int,3> u{},w{};
            auto contract=[&](auto&& cur,int p,int j) -> void {
                if(p<num){
                    for(int l=j;l<=n-(num-p);l++){
                        u[p]=active[l]; cur(cur,p+1,l+1);
                    }
                    return;
                }
                int sg=1;
                uint32_t bits=word;
                uint32_t uMask=0;
                for(int a=num-1;a>=0;a--){
                    int f=u[a],x=partner[f];
                    auto bit=uint32_t(1)<<x;
                    if(!(bits&bit))return;
                    sg*=wedgeSign(bits,x)*phase[f];
                    bits^=bit;
                    uMask|=uint32_t(1)<<f;
                }
                uint32_t left=(FULL^bits)&~uMask;
                int nW=order-num;
                auto wedge=[&](auto&& it,int l,uint32_t avail) -> void {
                    if(l<nW){
                        while(avail){
                            int j=__builtin_ctz(avail);
                            avail&=avail-1;
                            w[l]=j;
                            it(it,l+1,avail);
                        }
                        return;
                    }
                    auto dest=bits;
                    int a=sg;
                    for(int k=nW-1;k>=0;k--){
                        int d=w[k];
                        for(int x=0;x<num;x++)if(u[x]<d)a=-a;
                        a*=wedgeSign(dest,d);dest|=uint32_t(1)<<d;
                    }
                    auto q=pos.find(dest);
                    if(q==pos.end()){omitted++;return;}
                    std::array<int,3> id{};
                    for(int j=0;j<num;j++)id[j]=u[j];
                    for(int j=0;j<nW;j++)id[num+j]=w[j];
                    std::sort(id.begin(),id.begin()+order);
                    uint32_t cat = order==3 ? slot*4960+triple[h(id[0],id[1],id[2])]
                        : order==1 ? N3+slot*32+id[0]
                        : order==2 ? N3+N1+pair[id[0]+32*id[1]] : N3+N1+N2;
                    records[q->second].push_back({cat,uint32_t(at),a*(num+1)});
                    actual[num]++;
                };
                wedge(wedge,0,left);
            };
            contract(contract,0,0);
          }
        }
    }
    std::vector<uint64_t> off{0};
    std::ofstream f(out+"/A3-routes.bin",std::ios::binary);
    size_t max=0;
    for(const auto& x:records){
        f.write(reinterpret_cast<const char*>(x.data()),x.size()*sizeof(Edge));
        off.push_back(off.back()+x.size());
        max=std::max(max,x.size());
    }
    if(!f)return 7;
    write(out+"/A3-route-offsets.u64",off);
    printf("{\"source_coordinates\":%zu,\"A3_words\":%zu,\"routes\":%llu,\"routes_outside_weight_support\":%llu,"
        "\"max_routes_per_word\":%zu,\"contraction_order_counts\":[%llu,%llu,%llu,%llu]}\n",
        coordinates.size(),targets.size(),(unsigned long long)off.back(),(unsigned long long)omitted,max,
        (unsigned long long)actual[0],(unsigned long long)actual[1],(unsigned long long)actual[2],(unsigned long long)actual[3]);
}
