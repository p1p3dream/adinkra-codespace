// Exact sparse Cartesian Clifford projection and small Hermitian Gram.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using i128=__int128_t;
struct Z{int64_t x=0,y=0;};
struct V{int32_t row,c;};
struct Term{int32_t form,rest,re,im;};
constexpr int N=10560,cols=5;

void good(bool b,const char* why){if(!b)throw std::runtime_error(why);}
template<class T> T pull(std::istream& f){
    T x;
    good(bool(f.read(reinterpret_cast<char*>(&x),sizeof(x))),"truncated read");
    return x;
}
template<class T> std::vector<T> many(std::istream& f,size_t n){
    std::vector<T> x(n);
    good(bool(f.read(reinterpret_cast<char*>(x.data()),sizeof(T)*x.size())),"truncated array");
    return x;
}
void head(std::istream& f,std::string h){
    char x[8];good(bool(f.read(x,8))&&std::string(x,8)==h,"wrong magic");
}
std::string fmt(i128 a) {
    if(!a)return "0";
    bool minus=a<0;if(minus)a=-a;
    std::string s;
    while(a){s.push_back(char('0'+int(a%10)));a/=10;}
    if(minus)s+='-';
    std::reverse(s.begin(),s.end());return s;
}
std::vector<std::vector<V>> build(const std::vector<uint32_t>& off,const std::vector<V>& op,int channel) {
    std::array<int,5> eig{32,21,12,5,0};
    std::vector<std::vector<V>> routes(N);
    std::array<int64_t,N> acc{};
    std::vector<int> touched; touched.reserve(128);
    std::vector<V> a,b;
    for(int c=0;c<N;c++){
        a={{c,1}};
        for(int s=0;s<5;s++){
            if(s==channel)continue;
            for(auto x:a){
                if(!acc[x.row]) touched.push_back(x.row);
                acc[x.row]-=int64_t(eig[s])*x.c;
                for(unsigned j=off[x.row];j<off[x.row+1];j++){
                    auto y=op[j];
                    if(!acc[y.row])touched.push_back(y.row);
                    acc[y.row]+=int64_t(y.c)*x.c;
                }
            }
            b.clear();
            for(int r:touched)if(acc[r]){
                const auto v=acc[r];good(v<INT32_MAX && v>INT32_MIN,"projection integer capacity");
                b.push_back({r,int32_t(v)});acc[r]=0;
            }
            touched.clear();a.swap(b);
        }
        routes[c]=a;
    }
    return routes;
}

int main(int argc,char** argv){
    try{
        good(argc==2,"usage: gram DIR");
        std::string dir=argv[1];
        std::ifstream ff(dir+"/WT.bin",std::ios::binary);
        head(ff,"FKNWT101");
        auto n=pull<uint32_t>(ff), m=pull<uint32_t>(ff);
        good(n==N,"wrong carrier");
        auto off=many<uint32_t>(ff,n+1);auto op=many<V>(ff,m);
        good(ff.peek()==EOF && off.front()==0 && off.back()==m,"bad WT extent");
        for(auto r:op)good(r.row>=0&&r.row<N,"bad sparse row");
        std::array<std::vector<Term>,cols+1> deriv;
        for(int j=0;j<=cols;j++){
            std::ifstream f(dir+"/derivative-"+std::to_string(j)+".bin",std::ios::binary);
            head(f,"FKNRD101");auto k=pull<uint32_t>(f);
            deriv[j]=many<Term>(f,k);good(f.peek()==EOF,"extra bytes");
            for(auto r:deriv[j])good(r.form>=0&&r.form<N&&r.rest>=0&&r.rest<16777216&&std::abs(int64_t(r.re))+std::abs(int64_t(r.im))<16384,"bad derivative term");
        }
        int64_t max_input=0;
        for(auto& d:deriv){
            std::sort(d.begin(),d.end(),[](const Term&a,const Term&b){
                return a.rest<b.rest || (a.rest==b.rest&&a.form<b.form);
            });
            for(size_t j=0;j<d.size();j++){
                if(j)good(d[j].rest!=d[j-1].rest||d[j].form!=d[j-1].form,"duplicate source coefficient");
                max_input=std::max(max_input,std::abs(int64_t(d[j].re))+std::abs(int64_t(d[j].im)));
            }
        }
        std::cout<<"[";
        bool first=true;
        for(int r: {0,1,4}){
            auto w=build(off,op,r);
            int64_t largest=0;
            for(auto& route:w)for(auto v:route)largest=std::max(largest,std::abs(int64_t(v.c)));
            const i128 component=i128(N)*largest*max_input;
            good(component<(i128(1)<<40),"projected integer capacity");
            static_assert(int64_t(16777216)*N < (1LL<<39),"Gram row budget exceeds the checked bound");
            // At most 2^39 rows with pair-wise Gaussian product below
            // 2^81. The signed 128-bit accumulator has ample headroom.
            std::array<size_t,cols+1> nnz{},cursor{};
            std::array<std::array<Z,cols+1>,N> L{};
            std::array<std::array<std::array<i128,2>,cols>,cols> gram{};
            std::array<bool,N> hit{};
            std::vector<int> touched;touched.reserve(N);
            for(;;){
                int k=16777216;
                for(int j=0;j<=cols;j++)if(cursor[j]<deriv[j].size())k=std::min(k,deriv[j][cursor[j]].rest);
                if(k==16777216)break;
                for(int j=0;j<=cols;j++){
                    while(cursor[j]<deriv[j].size()&&deriv[j][cursor[j]].rest==k){
                        auto x=deriv[j][cursor[j]++];
                        for(auto t:w[x.form]){
                            if(!hit[t.row]){hit[t.row]=true;touched.push_back(t.row);}
                            auto& z=L[t.row][j];
                            z.x+=int64_t(x.re)*t.c;
                            z.y+=int64_t(x.im)*t.c;
                        }
                    }
                }
                for(int u:touched){
                    auto& z=L[u];
                    for(int j=0;j<=cols;j++)nnz[j]+=bool(z[j].x||z[j].y);
                    for(int i=0;i<cols;i++)if(z[i+1].x||z[i+1].y)for(int j=i;j<cols;j++){
                        auto a=z[i+1],b=z[j+1];
                        gram[i][j][0]+=i128(a.x)*b.x+i128(a.y)*b.y;
                        gram[i][j][1]+=i128(a.x)*b.y-i128(a.y)*b.x;
                    }
                    hit[u]=false;z={};
                }
                touched.clear();
            }
            if(!first)std::cout<<",";
            first=false;
            std::cout<<"{\"channel\":"<<r<<",\"nonzero_residuals\":[";
            for(int j=0;j<=cols;j++)std::cout<<(j?",":"")<<nnz[j];
            std::cout<<"],\"gram\":[";
            for(int i=0;i<cols;i++){
                if(i)std::cout<<",";
                std::cout<<"[";
                for(int j=0;j<cols;j++){
                    const auto& g=gram[std::min(i,j)][std::max(i,j)];
                    if(j)std::cout<<",";
                    std::cout<<"[\""<<fmt(g[0])<<"\",\""<<fmt(i<=j?g[1]:-g[1])<<"\"]";
                }
                std::cout<<"]";
            }
            std::cout<<"]}"<<std::flush;
        }
        std::cout<<"]\n";
    }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
