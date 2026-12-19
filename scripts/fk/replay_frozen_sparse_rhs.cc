// Reuse the actual saved sparse eliminations on a new right-hand side.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#ifndef FK_RANK_PRIME
#define FK_RANK_PRIME 257
#endif
constexpr uint32_t P=FK_RANK_PRIME;
static_assert(P>=3 && P<=65521);

template<class T> void read(std::istream& f,T* a,size_t n) {
    if(n&&!f.read(reinterpret_cast<char*>(a),sizeof(T)*n))throw std::runtime_error("short read");
}
template<class T> void write(std::ostream& f,const T* a,size_t n) {
    if(n&&!f.write(reinterpret_cast<const char*>(a),sizeof(T)*n))throw std::runtime_error("short write");
}
void expect(std::istream& f,const char* a) {
    char b[8];read(f,b,8);
    if(memcmp(a,b,8))throw std::runtime_error("wrong input magic");
}

struct RHS {
    uint32_t rows=0,width=0;
    std::vector<uint16_t> data;
    RHS()=default;
    RHS(uint32_t n,uint32_t k):rows(n),width(k),data(size_t(n)*k) {}
    uint16_t* at(uint32_t r) { return data.data()+size_t(r)*width; }
    void input(const char* path) {
        std::ifstream f(path,std::ios::binary);expect(f,"FKRHSI01");
        uint32_t h[3];read(f,h,3);
        if(h[0]!=P||!h[2]||h[2]>32)throw std::runtime_error("bad RHS dimensions");
        rows=h[1];width=h[2];data.resize(size_t(rows)*width);
        read(f,data.data(),data.size());
        if(f.peek()!=EOF||(!data.empty()&&*std::max_element(data.begin(),data.end())>=P))
            throw std::runtime_error("bad RHS values");
    }
    void output(const char* path) {
        std::ofstream f(path,std::ios::binary|std::ios::trunc);
        write(f,"FKRHSI01",8);
        const uint32_t h[]={P,rows,width};write(f,h,3);write(f,data.data(),data.size());
        f.close();if(!f)throw std::runtime_error("cannot close RHS output");
    }
};

void forward(const char* trace,const char* input,const char* pivout,const char* tailout) {
    RHS b;b.input(input);
    std::ifstream f(trace,std::ios::binary);expect(f,"FKRHS001");
    uint32_t h[6];read(f,h,6);
    if(h[0]!=P||!h[1]||!h[2]||h[1]!=b.rows||h[3]>std::min(h[1],h[2])||h[4]>h[1]-h[3]||h[5]>h[2]-h[3])
        throw std::runtime_error("invalid RHS trace shape");
    RHS piv(h[3],b.width),tail(h[4],b.width);
    std::vector<uint8_t> pivoted(b.rows,0);
    std::vector<uint32_t> stamp(b.rows,UINT32_MAX);
    std::vector<uint64_t> changes;
    uint64_t updates=0;
    for(uint32_t i=0;i<h[3];++i) {
        uint32_t d[3];read(f,d,3);
        auto r=d[0],s=d[1];
        if(r>=b.rows||pivoted[r]||!s||s>=P||d[2]>b.rows-i-1)throw std::runtime_error("invalid trace pivot");
        pivoted[r]=1;
        const auto z=b.at(r);
        for(uint32_t j=0;j<b.width;++j)piv.at(i)[j]=(uint32_t(z[j])*s)%P;
        changes.resize(d[2]);read(f,changes.data(),changes.size());updates+=changes.size();
        for(auto delta:changes) {
            auto k=delta>>16;
            uint32_t a=delta&65535;
            if(k>=b.rows||pivoted[k]||stamp[k]==i||!a||a>=P)throw std::runtime_error("invalid trace update");
            stamp[k]=i;
            auto y=b.at(k);
            for(uint32_t j=0;j<b.width;++j)y[j]=(y[j]+a*z[j])%P;
        }
    }
    uint32_t last=0;
    for(uint32_t i=0;i<h[4];++i) {
        uint64_t d;read(f,&d,1);
        const auto r=d>>16;
        const uint32_t s=d&65535;
        if(r>=b.rows||pivoted[r]||!s||s>=P||(i&&r<=last))throw std::runtime_error("invalid representative");
        for(uint32_t j=0;j<b.width;++j)tail.at(i)[j]=(s*b.at(r)[j])%P;
        last=r;
    }
    if(f.peek()!=EOF)throw std::runtime_error("trailing RHS trace bytes");
    piv.output(pivout);tail.output(tailout);
    std::cout<<"{\"mode\":\"forward\",\"prime\":"<<P<<",\"rhs_width\":"<<b.width
        <<",\"original_rows\":"<<b.rows<<",\"sparse_pivots\":"<<piv.rows
        <<",\"tail_rows\":"<<tail.rows<<",\"row_updates\":"<<updates;
}

void backward(const char* plan,const char* pin,const char* fin,const char* output) {
    RHS b,z;b.input(pin);z.input(fin);
    std::ifstream f(plan,std::ios::binary);expect(f,"FKPEEL01");
    uint32_t h[4];read(f,h,4);
    const auto n=h[1],r=h[2];
    if(h[0]!=P||!n||r>n||r!=b.rows||h[3]>n-r||z.rows!=n-r||z.width!=b.width)
        throw std::runtime_error("invalid sparse backsolve dimensions");
    std::vector<uint32_t> piv(r),free(n-r),order(n,UINT32_MAX);
    std::vector<uint64_t> ptr{0},a,tmp;
    for(uint32_t i=0;i<r;++i) {
        uint32_t t[2];read(f,t,2);
        if(t[0]>=n||order[t[0]]!=UINT32_MAX||t[1]>n-i-1)
            throw std::runtime_error("invalid backsolve pivot");
        piv[i]=t[0];order[t[0]]=i;
        tmp.resize(t[1]);read(f,tmp.data(),tmp.size());
        a.insert(a.end(),tmp.begin(),tmp.end());ptr.push_back(a.size());
    }
    read(f,free.data(),free.size());
    if(f.peek()!=EOF)throw std::runtime_error("trailing plan bytes");
    RHS x(n,z.width);
    for(uint32_t i=0;i<n-r;++i) {
        if(free[i]>=n||order[free[i]]!=UINT32_MAX)throw std::runtime_error("invalid free index");
        order[free[i]]=r+i;std::copy_n(z.at(i),z.width,x.at(free[i]));
    }
    for(uint32_t i=r;i--;) {
        uint64_t sum[32]={};
        for(uint64_t j=ptr[i];j<ptr[i+1];++j) {
            auto cell=a[j],c=cell>>16;
            uint32_t v=cell&65535;
            if(c>=n||order[c]<=i||!v||v>=P)throw std::runtime_error("invalid triangular coefficient");
            auto y=x.at(c);
            for(uint32_t l=0;l<z.width;++l)sum[l]+=v*y[l];
        }
        auto y=x.at(piv[i]);
        for(uint32_t l=0;l<z.width;++l)y[l]=(b.at(i)[l]+P-sum[l]%P)%P;
    }
    x.output(output);
    std::cout<<"{\"mode\":\"backward\",\"prime\":"<<P<<",\"rhs_width\":"<<b.width
        <<",\"variables\":"<<n<<",\"sparse_pivots\":"<<r<<",\"free_variables\":"<<z.rows;
}

uint32_t hash_row(uint32_t x) {
    x^=x>>16;x*=0x7feb352dU;x^=x>>15;x*=0x846ca68bU;return x^(x>>16);
}

void sketch(const char* dimension,const char* seed,const char* input,const char* output) {
    auto d=std::stoul(dimension),s=std::stoul(seed);
    if(!d||d>UINT32_MAX||s>UINT32_MAX-3)throw std::runtime_error("invalid sketch operand");
    RHS y;y.input(input);RHS z(d,y.width);
    for(uint32_t r=0;r<y.rows;++r)for(uint32_t j=0;j<4;++j) {
        uint32_t h=hash_row(r^hash_row(s+j));
        uint32_t w=1+(hash_row(h^0x9e3779b9U)&255);
        auto a=z.at(h%d);
        auto b=y.at(r);
        for(uint32_t k=0;k<y.width;++k)a[k]=(a[k]+w*b[k])%P;
    }
    z.output(output);
    std::cout<<"{\"mode\":\"sketch\",\"prime\":"<<P<<",\"tail_rows\":"<<y.rows
        <<",\"sketched_rows\":"<<d<<",\"seed\":"<<s;
}

void compact(const char* packet,const char* input,const char* free_input,const char* output) {
    RHS y,g;y.input(input);g.input(free_input);
    std::ifstream f(packet,std::ios::binary);expect(f,"FKRANKF1");
    uint32_t h[5];read(f,h,5);
    const auto m=h[1],n=h[2],r=h[3],np=h[4];
    if(h[0]!=P||!r||r>std::min(m,n)||!np||np>r||y.rows!=m||g.rows!=n-r||y.width!=g.width)
        throw std::runtime_error("invalid compact solve dimensions");
    std::vector<uint32_t> piv(r),perm(r),width(np);
    read(f,piv.data(),piv.size());read(f,perm.data(),perm.size());read(f,width.data(),width.size());
    std::vector<uint16_t> lower(size_t(m)*r),upper(size_t(m)*n);
    read(f,lower.data(),lower.size());read(f,upper.data(),upper.size());
    if(f.peek()!=EOF||*std::max_element(lower.begin(),lower.end())>=P||
        *std::max_element(upper.begin(),upper.end())>=P)throw std::runtime_error("invalid factor values");
    if(!std::is_sorted(piv.begin(),piv.end())||piv.back()>=n||
        std::adjacent_find(piv.begin(),piv.end())!=piv.end())throw std::runtime_error("invalid pivots");
    auto subtract=[&](uint32_t j,uint32_t scale,const uint16_t* q) {
        auto v=y.at(j);
        for(uint32_t l=0;l<y.width;++l)v[l]=(v[l]+P-uint32_t(q[l])*scale%P)%P;
    };
    uint32_t a=0;
    for(auto d:width) {
        if(!d||d>r-a)throw std::runtime_error("invalid factor panel");
        for(uint32_t i=a;i<a+d;++i) {
            if(perm[i]<i||perm[i]>=m)throw std::runtime_error("invalid row exchange");
            if(perm[i]!=i)std::swap_ranges(y.at(i),y.at(i)+y.width,y.at(perm[i]));
        }
        for(uint32_t i=a;i<a+d;++i) {
            auto l=lower.data()+size_t(i)*m;
            const auto q=y.at(i);
            for(uint32_t j=i+1;j<m;++j)if(l[j])subtract(j,l[j],q);
        }
        a+=d;
    }
    if(a!=r)throw std::runtime_error("factor widths do not span rank");
    if(std::any_of(y.at(r),y.data.data()+y.data.size(),[](auto x){return x!=0;}))
        throw std::runtime_error("right-hand side inconsistent below compact pivots");
    RHS x(n,y.width);
    for(uint32_t c=0,j=0,k=0;c<n;++c) {
        if(j<r&&piv[j]==c){++j;continue;}
        auto u=upper.data()+size_t(c)*m;
        auto q=g.at(k++);std::copy_n(q,y.width,x.at(c));
        for(uint32_t i=0;i<r;++i)if(u[i])subtract(i,u[i],q);
    }
    std::vector<uint32_t> inv(P);
    inv[1]=1;
    for(uint32_t j=2;j<P;++j)inv[j]=P-((P/j)*inv[P%j]%P);
    for(uint32_t i=r;i--;) {
        auto u=upper.data()+size_t(piv[i])*m;
        if(!u[i])throw std::runtime_error("zero factor diagonal");
        auto q=x.at(piv[i]);
        for(uint32_t j=0;j<y.width;++j)q[j]=uint32_t(y.at(i)[j])*inv[u[i]]%P;
        for(uint32_t j=0;j<i;++j)if(u[j])subtract(j,u[j],q);
    }
    x.output(output);
    std::cout<<"{\"mode\":\"compact\",\"prime\":"<<P<<",\"pivots\":"<<r
        <<",\"columns\":"<<n<<",\"rhs_width\":"<<y.width<<",\"panels\":"<<np;
}

int main(int argc,char** argv)try {
    if(argc!=6)throw std::runtime_error("usage: replay MODE ARG1 ARG2 ARG3 ARG4");
    auto start=std::chrono::steady_clock::now();
    if(std::string(argv[1])=="forward")forward(argv[2],argv[3],argv[4],argv[5]);
    else if(std::string(argv[1])=="backward")backward(argv[2],argv[3],argv[4],argv[5]);
    else if(std::string(argv[1])=="sketch")sketch(argv[2],argv[3],argv[4],argv[5]);
    else if(std::string(argv[1])=="compact")compact(argv[2],argv[3],argv[4],argv[5]);
    else throw std::runtime_error("mode must be forward, backward, sketch or compact");
    std::cout<<",\"wall_seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";
    return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 2;}
