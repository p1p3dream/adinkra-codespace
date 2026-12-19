// Bounded sparse good-prime elimination of the evaluated top equations.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

constexpr int P=65521;
using U=uint64_t;
using Row=std::vector<std::pair<int,int>>;
int md(int64_t a){a%=P;return a<0?a+P:a;}
int inverse(int a){int b=1,n=P-2;while(n){if(n&1)b=md(int64_t(b)*a);a=md(int64_t(a)*a);n>>=1;}return b;}

int main(){
    try{
        int n,m,maxnull;
        if(!(std::cin>>n>>m>>maxnull)||n>13000||m>400000||maxnull>64)return 2;
        struct Input{Row a;int id;};
        std::vector<Input> rows(m);
        std::vector<Row> piv(n);
        U input=0,live=0,work=0,largest=0;
        for(int t=0;t<m;t++){
            auto &r=rows[t].a;rows[t].id=t;
            int k;if(!(std::cin>>k)||k<1||k>n)return 3;
            r.resize(k);input+=k;
            if(input>10000000)throw std::runtime_error("input sparse entries cap");
            int prev=-1;
            for(auto&[i,c]:r)if(!(std::cin>>i>>c)||i<=prev||i>=n||c<=0||c>=P)return 4;else prev=i;
        }
        std::stable_sort(rows.begin(),rows.end(),[](auto&a,auto&b){return a.a.size()<b.a.size();});
        int rk=0,det=1;
        std::vector<std::pair<int,int>> minor;
        int done_rows=0;
        for(int t=0;t<m;t++){
            Row a=std::move(rows[t].a),buf;
            while(!a.empty()){
                auto [k,c]=a[0];
                if(piv[k].empty()){
                    det=md(int64_t(det)*c);
                    minor.emplace_back(rows[t].id,k);
                    int u=inverse(c);
                    for(auto&[i,v]:a)v=md(int64_t(v)*u);
                    piv[k]=std::move(a);
                    live+=piv[k].size();
                    if(live>12000000)throw std::runtime_error("live pivot entries cap");
                    ++rk;
                    break;
                }
                auto &b=piv[k];
                work+=a.size()+b.size();
                if(work>1500000000){
                    std::cerr<<"rank "<<rk<<", live entries "<<live<<", rows seen "<<t<<'\n';
                    throw std::runtime_error("sparse elimination work cap");
                }
                buf.clear();
                size_t i=1,j=1;
                while(i<a.size()||j<b.size()){
                    if(j==b.size()||(i<a.size()&&a[i].first<b[j].first))buf.push_back(a[i++]);
                    else if(i==a.size()||a[i].first>b[j].first){
                        buf.emplace_back(b[j].first,md(-int64_t(c)*b[j].second));++j;
                    }else{
                        int v=md(a[i].second-int64_t(c)*b[j].second);
                        if(v)buf.emplace_back(a[i].first,v);
                        ++i;++j;
                    }
                }
                a.swap(buf);largest=std::max(largest,U(a.size()));
            }
            done_rows=t+1;
            if(rk==n-maxnull)break; // Python verifies every row on the returned nullspace.
        }
        std::cerr<<"processed "<<done_rows<<" independent search rows\n";
        std::cout<<n<<' '<<m<<' '<<rk<<' '<<input<<' '<<live<<' '<<work<<' '<<largest<<' '<<det<<"\n";
        for(auto [i,j]:minor)std::cout<<i<<' '<<j<<' ';
        std::cout<<"\n";
        if(n-rk>maxnull)throw std::runtime_error("nullity above requested chart size");
        for(int j=0;j<n;j++)if(piv[j].empty()){
            std::vector<int> u(n);u[j]=1;
            for(int k=n-1;k>=0;k--)if(!piv[k].empty()){
                int64_t q=0;
                for(size_t i=1;i<piv[k].size();i++){
                    auto [l,c]=piv[k][i];q+=int64_t(c)*u[l];
                }
                u[k]=md(-q);
            }
            std::cout<<j;for(auto c:u)std::cout<<' '<<c;std::cout<<"\n";
        }
        return 0;
    }catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}
}
