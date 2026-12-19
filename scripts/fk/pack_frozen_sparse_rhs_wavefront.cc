// Convert verified exact sparse elimination files into dependency-level CSR.
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
using U32=uint32_t;
using U64=uint64_t;
constexpr U32 P=257,NONE=UINT32_MAX;
template<class T> void read(std::ifstream& f,T* x,size_t n) {
    if(n&&!f.read(reinterpret_cast<char*>(x),sizeof(T)*n))throw std::runtime_error("short packet");
}
template<class T> void write(std::ofstream& f,const T* x,size_t n) {
    if(n&&!f.write(reinterpret_cast<const char*>(x),sizeof(T)*n))throw std::runtime_error("write failed");
}
template<class T> void put(std::ofstream& f,const std::vector<T>& a){write(f,a.data(),a.size());}
void tag(std::ifstream& f,const char* s) {
    char b[8];read(f,b,8);if(std::memcmp(b,s,8))throw std::runtime_error("bad magic");
}
U32 size32(size_t k) {
    if(k>UINT32_MAX)throw std::runtime_error("packet exceeds uint32");
    return U32(k);
}
auto levels(const std::vector<U32>& dep) {
    std::vector<U32> off(2+*std::max_element(dep.begin(),dep.end()),0),ids(dep.size());
    for(auto v:dep)++off[v+1];
    for(size_t i=1;i<off.size();++i)off[i]+=off[i-1];
    auto pos=off;
    for(U32 i=0;i<dep.size();++i)ids[pos[dep[i]]++]=i;
    return std::pair(off,ids);
}
int main(int argc,char* argv[])try {
    if(argc!=4)throw std::runtime_error("usage: rhs.trace basis.plan output");
    std::ifstream f(argv[1],std::ios::binary);tag(f,"FKRHS001");
    U32 h[6];read(f,h,6);
    U32 m=h[1],n=h[2],r=h[3],t=h[4],c=h[5];
    if(h[0]!=P||!r||r>std::min(m,n)||t>m-r||c>n-r||n>=1u<<23)
        throw std::runtime_error("unsupported trace dimensions");
    std::vector<U32> row(r+t),rowid(m,NONE),dep(m,0),fd(r),counts(m),stamp(m,NONE);
    std::vector<uint16_t> scale(r+t);
    std::vector<U64> entries;
    for(U32 i=0;i<r;++i) {
        U32 z[3];read(f,z,3);
        U32 x=z[0];
        if(x>=m||rowid[x]!=NONE||!z[1]||z[1]>=P||z[2]>m-i-1)throw std::runtime_error("bad pivot");
        row[i]=x;rowid[x]=i;scale[i]=z[1];fd[i]=dep[x];
        entries.resize(z[2]);read(f,entries.data(),entries.size());
        for(U64 w:entries) {
            U64 v=w>>16, a=w&65535;
            if(v>=m||rowid[v]!=NONE||!a||a>=P||stamp[v]==i)throw std::runtime_error("bad trace update");
            stamp[v]=i;dep[v]=std::max(dep[v],fd[i]+1);++counts[v];
        }
    }
    for(U32 i=r;i<r+t;++i) {
        U64 z;read(f,&z,1);
        U64 x=z>>16,s=z&65535;
        if(x>=m||rowid[x]!=NONE||!s||s>=P||(i>r&&x<=row[i-1]))throw std::runtime_error("bad tail row");
        row[i]=x;rowid[x]=i;scale[i]=s;
    }
    if(f.peek()!=EOF)throw std::runtime_error("trailing trace");
    std::vector<U32> fp(uint64_t(r)+t+1);
    for(U32 i=0;i<r+t;++i)fp[i+1]=size32(uint64_t(fp[i])+counts[row[i]]);
    std::vector<U32> fe(fp.back());
    auto at=fp;
    f.clear();f.seekg(32);
    for(U32 i=0;i<r;++i) {
        U32 z[3];read(f,z,3);entries.resize(z[2]);read(f,entries.data(),entries.size());
        if(z[0]!=row[i]||z[1]!=scale[i])throw std::runtime_error("changed trace");
        for(U64 w:entries) {
            U64 v=w>>16,a=w&65535;
            if(v>=m||!a||a>=P)throw std::runtime_error("changed trace edge");
            U32 j=rowid[v];if(j==NONE)continue;
            if(j<=i||at[j]>=fp[j+1])throw std::runtime_error("unsupported dependency");
            fe[at[j]++]=(i<<9)|a;
        }
    }
    for(U32 i=0;i<r+t;++i)if(at[i]!=fp[i+1])throw std::runtime_error("trace count changed");
    auto [fl,fi]=levels(fd);
    std::ifstream g(argv[2],std::ios::binary);tag(g,"FKPEEL01");
    U32 k[4];read(g,k,4);
    if(k[0]!=P||k[1]!=n||k[2]!=r||k[3]!=c)throw std::runtime_error("plan mismatch");
    std::vector<U32> bp(r+1),be,piv(r),free(n-r),bd(r),idx(n,NONE);
    for(U32 i=0;i<r;++i) {
        U32 j[2];read(g,j,2);
        if(j[0]>=n||idx[j[0]]!=NONE||j[1]>=n-i)throw std::runtime_error("bad pivot column");
        piv[i]=j[0];idx[j[0]]=i;
        entries.resize(j[1]);read(g,entries.data(),entries.size());
        for(auto s:entries) {
            if(s>>16>=n||!(s&65535)||(s&65535)>=P)throw std::runtime_error("bad backward edge");
            be.push_back(U32((s>>16)<<9)|(s&65535));
        }
        bp[i+1]=size32(be.size());
    }
    read(g,free.data(),free.size());if(g.peek()!=EOF)throw std::runtime_error("trailing plan");
    dep.assign(n,NONE);
    for(U32 x:free) {
        if(x>=n||idx[x]!=NONE||dep[x]!=NONE)throw std::runtime_error("bad free column");
        dep[x]=0;
    }
    for(U32 i=r;i--;) {
        U32 d=0;
        for(U32 j=bp[i];j<bp[i+1];++j){
            U32 x=dep[be[j]>>9];
            if(x==NONE)throw std::runtime_error("cyclic back dependency");
            if(idx[be[j]>>9]!=NONE)d=std::max(d,x+1);
        }
        dep[piv[i]]=bd[i]=d;
    }
    auto [bl,bi]=levels(bd);
    std::ofstream w(argv[3],std::ios::binary|std::ios::trunc);
    write(w,"FKWAVE01",8);
    const U32 head[]={P,m,n,r,t,size32(fe.size()),size32(be.size()),size32(fl.size()),size32(bl.size())};
    write(w,head,9);
    put(w,fp);put(w,fe);put(w,row);put(w,scale);put(w,fl);put(w,fi);
    put(w,bp);put(w,be);put(w,piv);put(w,free);put(w,bl);put(w,bi);
    w.close();if(!w)throw std::runtime_error("could not finish packet");
    std::cout<<"{\"prime\":"<<P<<",\"rows\":"<<m<<",\"columns\":"<<n<<",\"retained_forward_edges\":"<<fe.size()
        <<",\"forward_levels\":"<<fl.size()-1<<",\"backward_levels\":"<<bl.size()-1<<"}\n";
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
