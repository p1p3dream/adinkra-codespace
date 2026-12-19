// Bounded sparse row-span reduction. Track only pivot history and queried witnesses.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int P=65521;
constexpr int64_t CAP=15000000, LIVE=2000000;
using Row=std::vector<std::pair<int,int>>;
int md(int64_t a){ a%=P; return a<0?a+P:a; }
int inv(int a){int z=1,k=P-2;while(k){if(k&1)z=md(int64_t(z)*a);a=md(int64_t(a)*a);k>>=1;}return z;}

struct System {
    struct Pivot{Row row, deps; int orig, inverse;};
    std::vector<Pivot> p;
    std::vector<int> at;
    int64_t work=0,live=0;
    explicit System(int n):at(n,-1){}
    void charge(int64_t k){ work+=k; if(work>CAP) throw std::runtime_error("constraint arithmetic cap");}
    void reduce(Row &r, Row &history){
        Row t;
        while(!r.empty()){
            auto [c,v]=r.front();int j=at[c];
            if(j<0) return;
            history.emplace_back(j,v);
            auto &s=p[j].row;
            charge(r.size()+s.size());
            t.clear();size_t a=1,b=1;
            while(a<r.size()||b<s.size()){
                if(b==s.size()||(a<r.size()&&r[a].first<s[b].first))t.push_back(r[a++]);
                else if(a==r.size()||s[b].first<r[a].first){t.emplace_back(s[b].first,md(-int64_t(v)*s[b].second));b++;}
                else{int z=md(r[a].second-int64_t(v)*s[b].second);if(z)t.emplace_back(r[a].first,z);a++;b++;}
            }
            r.swap(t);
        }
    }
    // Query reduction must also eliminate pivots later than a free coordinate.
    void reduce_query(Row &r,Row &history){
        Row t,left;
        while(!r.empty()){
            auto [c,v]=r.front();int j=at[c];
            if(j<0){
                left.push_back(r.front());charge(r.size());r.erase(r.begin());continue;
            }
            history.emplace_back(j,v);
            auto &s=p[j].row;
            charge(r.size()+s.size());
            t.clear();size_t a=1,b=1;
            while(a<r.size()||b<s.size()){
                if(b==s.size()||(a<r.size()&&r[a].first<s[b].first))t.push_back(r[a++]);
                else if(a==r.size()||s[b].first<r[a].first){t.emplace_back(s[b].first,md(-int64_t(v)*s[b].second));b++;}
                else{int z=md(r[a].second-int64_t(v)*s[b].second);if(z)t.emplace_back(r[a].first,z);a++;b++;}
            }
            r.swap(t);
        }
        r.swap(left);
    }
    Row expand(const Row &hist,int m){
        std::vector<int> u(p.size(),0),z(m,0);
        for(auto [i,v]:hist)u[i]=md(u[i]+v);
        for(int i=int(p.size())-1;i>=0;i--){
            if(!u[i])continue;
            const auto &b=p[i];int v=md(int64_t(u[i])*b.inverse);
            z[b.orig]=md(z[b.orig]+v);charge(1+b.deps.size());
            for(auto [j,w]:b.deps)u[j]=md(u[j]-int64_t(v)*w);
        }
        Row out;for(int i=0;i<m;i++)if(z[i])out.emplace_back(i,z[i]);
        return out;
    }
    Row witness(int j){
        std::vector<int> x(at.size(),0);x[j]=1;
        for(int i=int(at.size())-1;i>=0;i--)if(at[i]>=0){
            auto &s=p[at[i]].row;int64_t a=0;charge(s.size());
            for(size_t k=1;k<s.size();k++)a+=int64_t(s[k].second)*x[s[k].first];
            x[i]=md(-a);
        }
        Row r;for(size_t i=0;i<x.size();i++)if(x[i])r.emplace_back(i,x[i]);
        return r;
    }
};

Row readrow(int n){
    int k;
    if(!(std::cin>>k)||k<0||k>n)throw std::runtime_error("row size");
    Row r(k);int prev=-1;
    for(auto &[i,c]:r){
        if(!(std::cin>>i>>c)||i<=prev||i>=n||c<=0||c>=P)throw std::runtime_error("row order or field");
        prev=i;
    }
    return r;
}
void print(const Row &r){
    std::cout<<r.size();
    for(auto [i,z]:r)std::cout<<' '<<i<<' '<<z;
    std::cout<<'\n';
}

int main(){
    System s(0);
    try {
        int n,m,k,q;
        if(!(std::cin>>n>>m>>k>>q)||n<=0||n>13000||m<=0||m>400000||k<0||k>64||q<1||q>8)return 2;
        s=System(n);
        std::vector<Row> rows(m),qs(q);
        int64_t used=0;
        for(auto &r:rows){r=readrow(n);used+=r.size();if(used>LIVE)throw std::runtime_error("input entry cap");}
        for(auto &r:qs)r=readrow(n);
        std::vector<int> order(m);for(int i=0;i<m;i++)order[i]=i;
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return rows[a].size()<rows[b].size();});
        int det=1;Row minor;
        for(int i:order){
            if(int(s.p.size())==n-k)break;
            Row r=std::move(rows[i]),deps;s.reduce(r,deps);
            if(r.empty())continue;
            auto [j,c]=r.front();int u=inv(c);det=md(int64_t(det)*c);minor.emplace_back(i,j);
            s.at[j]=int(s.p.size());for(auto &[z,v]:r)v=md(int64_t(v)*u);
            s.live+=r.size()+deps.size();
            if(s.live>LIVE)throw std::runtime_error("pivot history live cap");
            s.p.push_back({std::move(r),std::move(deps),i,u});
        }
        if(int(s.p.size())!=n-k)throw std::runtime_error("rank short of character prediction");
        struct Result{Row rem,coef,witness;};std::vector<Result> out;
        for(auto &r:qs){
            Row hist;s.reduce_query(r,hist);
            Row z=s.expand(hist,m),v;
            if(!r.empty())v=s.witness(r.front().first);
            out.push_back({std::move(r),std::move(z),std::move(v)});
        }
        std::cout<<n<<' '<<m<<' '<<s.p.size()<<' '<<det<<' '<<s.work<<' '<<s.live<<' '<<used<<' '<<q<<'\n';
        print(minor);
        for(const auto &t:out){print(t.rem);print(t.coef);print(t.witness);}
        return 0;
    }catch(const std::exception &e){
        std::cerr<<e.what()<<"; rank "<<s.p.size()<<"; counted "<<s.work<<"; pivot live "<<s.live<<'\n';
        return 1;
    }
}
