// Replay exact bounded ordinary null-curvature combinations in several fields.
#define FK_ORDINARY_NULL_DRIVER_LIBRARY
#include "fk_ordinary_g4_null_probe.cu"
#include <algorithm>

constexpr U P0=1073741783;
constexpr std::array<U,8> fields={P0,1073741723,1073741719,1073741671,1073741663,1073741651,1073741567,1073741527};
static int signed_numerator(U x){
    U n=U(2ULL*x%P0);
    if(n<=4)return int(n);
    if(n>=P0-4)return int(n)-int(P0);
    throw std::runtime_error("non-small denominator-two basis coefficient");
}
template<U P> Tables expand_tables(const Tables& raw){
    Tables t=raw;
    auto convert=[](Z z){
        return Z{ratio<P>(signed_numerator(z.r),2),ratio<P>(signed_numerator(z.i),2)};
    };
    for(U i=0;i<32;++i)for(U j=0;j<t.nc[i];++j)t.c[32*i+j].z=convert(t.c[32*i+j].z);
    for(U i=0;i<1024;++i)for(U j=0;j<t.nb[i];++j)t.b[11*i+j].z=convert(t.b[11*i+j].z);
    return t;
}
template<U P> void replay(const Tables& t,const N& n,const std::vector<std::unique_ptr<Input>>& s,
                          const std::vector<std::array<std::array<int64_t,2>,8>>& all,const char* out,bool ordered,
                          bool literal){
    auto p=std::find(fields.begin(),fields.end(),P)-fields.begin();
    std::vector<std::array<int64_t,2>> c;
    for(auto& x:all)c.push_back(x.at(p));
    Driver<P> d;d.run(expand_tables<P>(t),n,s,false,ordered,literal?nullptr:out,0,&c,literal);
}
int main(int argc,char**argv){
    try{
        if(argc!=5&&argc!=6)throw std::runtime_error("usage: combo TABLES ROUTE WEIGHTED_INPUTS OUT [ordered|literal|first-field]");
        const bool ordered=argc==6&&std::string(argv[5])=="ordered";
        const bool literal=argc==6&&std::string(argv[5])=="literal";
        const bool first=argc==6&&std::string(argv[5])=="first-field";
        if(argc==6&&!ordered&&!literal&&!first)throw std::runtime_error("invalid route mode");
        N n=plan_null(argv[2],ordered);
        std::ifstream f(argv[1],std::ios::binary);char magic[8];
        if(!f.read(magic,8)||std::string(magic,8)!="X5EXACT1"||readu(f)!=P0)
            throw std::runtime_error("invalid source table");
        auto t=tables(f,P0);std::ifstream input(argv[3]);
        std::vector<std::unique_ptr<Input>> s;
        std::vector<std::array<std::array<int64_t,2>,8>> scales;
        std::string path;
        while(input>>path){
            std::array<std::array<int64_t,2>,8> coefficient{};
            for(size_t i=0;i<fields.size();++i){
                auto& z=coefficient[i];
                if(!(input>>z[0]>>z[1])||z[0]<0||z[1]<0||z[0]>=fields[i]||z[1]>=fields[i])
                    throw std::runtime_error("invalid exact weighted-input residues");
            }
            std::ifstream check(path,std::ios::binary|std::ios::ate);
            if(!check)throw std::runtime_error("missing source input");
            if(check.tellg()==0)continue;
            s.push_back(std::make_unique<Input>(path,false));scales.push_back(coefficient);
        }
        if(!input.eof())throw std::runtime_error("invalid weighted inputs");
        replay<P0>(t,n,s,scales,argv[4],ordered,literal);
        if(first)return 0;
        replay<1073741723>(t,n,s,scales,argv[4],ordered,literal);replay<1073741719>(t,n,s,scales,argv[4],ordered,literal);
        replay<1073741671>(t,n,s,scales,argv[4],ordered,literal);replay<1073741663>(t,n,s,scales,argv[4],ordered,literal);
        replay<1073741651>(t,n,s,scales,argv[4],ordered,literal);replay<1073741567>(t,n,s,scales,argv[4],ordered,literal);
        replay<1073741527>(t,n,s,scales,argv[4],ordered,literal);
        return 0;
    }catch(const std::exception&e){fprintf(stderr,"%s\n",e.what());return 1;}
}
