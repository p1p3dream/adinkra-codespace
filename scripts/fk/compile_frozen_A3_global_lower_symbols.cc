#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

template <typename T> std::vector<T> read(const std::string& name, std::size_t n) {
    std::vector<T> out(n);
    std::ifstream in(name,std::ios::binary);
    if (!in.read(reinterpret_cast<char*>(out.data()), n*sizeof(T)) || in.peek()!=EOF)
        throw std::runtime_error("bad input: "+name);
    return out;
}

int main(int argc,char** argv) {
    if (argc!=4) return 2;
    constexpr int n=45705,v=11,s=32,h=320,k=496;
    const std::string source=argv[1], dest=argv[2];
    const auto plan=read<int32_t>(source+"/strict-A3-formal-plan.bin",3+7*n);
    if (std::memcmp(plan.data(),"FKSTRA31",8) || plan[2]!=n) return 3;
    const auto gamma=read<int16_t>(source+"/gamma.i16",2048*s);
    const auto dual=read<int16_t>(source+"/h-dual.i16",4*h);
    const auto b=read<int16_t>(argv[3],v*s*s);
    std::array<std::vector<const int32_t*>,2048> records;
    for(int j=0;j<n;++j) records.at(plan[3+7*j]).push_back(&plan[3+7*j]);
    std::ofstream line(dest+"/global-linear.i32",std::ios::binary);
    std::ofstream scale(dest+"/global-scale.i32",std::ios::binary);
    auto G=[&](int mask,int i){return gamma[mask*s+i];};
    auto S=[](int i){return i<0?-1:1;};
    auto B=[&](int a,int i,int j){return b[(a*s+i)*s+j];};
    for(int a=0;a<v;++a) for(int d=a+1;d<v;++d) for(int e=d+1;e<v;++e){
        const auto& rr=records[(1<<a)|(1<<d)|(1<<e)];
        std::vector<int32_t> l(v*s*s*v),z(s*s);
        auto L=[&](int j,int f,int ax)->int32_t&{return l[(j*s+f)*v+ax];};
        for (const auto* r:rr) {
            const int kind=r[1],K=r[2],Q=r[3],row=r[4],ax=r[5],c=r[6];
            if(kind==2) {
                for(int i=0;i<s;++i){int x=G(K,i);z[(std::abs(x)-1)*s+i]+=11*c*S(x);}
                continue;
            }
            for(int i=0;i<s;++i){
                int y=G(Q,i),w=std::abs(y)-1,factor=c*S(y),col=row*s+i;
                if(kind==1){ L(col,w,ax)+=factor; continue; }
                if(kind!=0) return 4;
                for(int j=0;j<s;++j){
                    int x=G(K,j),u=std::abs(x)-1,cf=factor*S(x);
                    for(int ax2=0;ax2<v;++ax2){
                        L(col,w,ax2)+=cf*B(ax2,u,j);
                        L(col,j,ax2)-=cf*B(ax2,u,w);
                        L(col,u,ax2)+=cf*B(ax2,j,w);
                    }
                }
            }
        }
        std::vector<int32_t> typed(h*s*v);
        for(int j=0;j<h;++j){
            const auto* r=dual.data()+4*j;
            const int f=r[0]*s+r[1],g=r[3]%s,ss=r[3]>=s?-1:1;
            for(int t=0;t<s*v;++t) typed[j*s*v+t]=r[2]*l[f*s*v+t]+ss*l[g*s*v+t];
        }
        line.write(reinterpret_cast<const char*>(typed.data()),typed.size()*sizeof(int32_t));
        std::array<int32_t,k+v> zo{};
        int t=0;
        for(int u=0;u<s;++u) for(int w=u+1;w<s;++w) zo[t++]=z[u*s+w]-z[w*s+u];
        for(int ax=0;ax<v;++ax) for(int u=0;u<s;++u) for(int w=0;w<s;++w)
            zo[k+ax]-=z[u*s+w]*B(ax,u,w);
        scale.write(reinterpret_cast<const char*>(zo.data()),zo.size()*sizeof(int32_t));
    }
    return !(line&&scale);
}
