// Streaming elimination for the bounded P05 common-Gram relaxation.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <utility>
#include <vector>
using Row=std::vector<std::pair<int,int>>;
int P;
int mod(int64_t x) { x%=P; return x<0?x+P:x; }
int powmod(int x,int n) {int y=1;for(;n;n>>=1,x=mod((int64_t)x*x))if(n&1)y=mod((int64_t)y*x);return y;}
void add(Row& a,const Row& b,int c) {
  Row out; out.reserve(a.size()+b.size());
  size_t i=0,j=0; while(i<a.size()||j<b.size()){
    if(j==b.size()||(i<a.size()&&a[i].first>b[j].first))out.push_back(a[i++]);
    else if(i==a.size()||b[j].first>a[i].first){int k=b[j].first;int x=mod((int64_t)c*b[j++].second);if(x)out.push_back({k,x});}
    else {int k=a[i].first;int x=mod(a[i++].second+(int64_t)c*b[j++].second);if(x)out.push_back({k,x});}
  }a.swap(out);
}
struct Record {int id=0,inv=1,rhs=0;Row r,ops;};
int main(int argc,char** argv) {
 if(argc!=3)return 2;
 std::ifstream in(argv[1],std::ios::binary);std::ofstream out(argv[2],std::ios::binary);
 auto get=[&](){int x;in.read((char*)&x,4);if(!in)std::exit(3);return x;};
 auto put=[&](int x){out.write((char*)&x,4);};
 P=get();int n=get(),full=get(); const int m=n*n;
 std::vector<std::vector<int>> vp(8,std::vector<int>(80*n)),vm=vp;
 for(auto* s:{&vp,&vm})for(auto& z:*s)for(auto& x:z)x=get();
 std::vector<std::vector<int>> rhs(64);
 for(int i=0;i<8;i++)for(int j=i;j<8;j++)if(full||i==j){rhs[i*8+j].resize(6400);for(int& x:rhs[i*8+j])x=get();}
 std::vector<std::vector<Row>> a(8,std::vector<Row>(80)),b=a;
 for(int i=0;i<8;i++)for(int j=0;j<80;j++)for(int k=n-1;k>=0;k--){
  if(vm[i][j*n+k]) a[i][j].push_back({k,vm[i][j*n+k]});
  if(vp[i][j*n+k]) b[i][j].push_back({k,vp[i][j*n+k]});
 }
 std::vector<Record> rec; std::vector<int> idx(m,-1);
 long maxrow=0, merges=0;
 auto frob=[&](const Row& u,const Row& v){Row x;x.reserve(u.size()*v.size());for(auto [i,e]:u)for(auto [j,f]:v)x.push_back({i*n+j,mod((int64_t)e*f)});return x;};
 auto solve=[&](int i,int j)->bool {
  for(int r=79;r>=0;r--)for(int c=79;c>=0;c--){
   int t=rhs[i*8+j][80*r+c], id=(i*8+j)*6400+80*r+c;
   Row x=frob(a[i][r],b[j][c]),ops;
   if(i!=j)add(x,frob(a[j][r],b[i][c]),1);
   while(!x.empty()&&idx[x.front().first]>=0){
    int l=idx[x.front().first],h=x.front().second;ops.push_back({l,h});
    add(x,rec[l].r,P-h);t=mod(t-(int64_t)h*rec[l].rhs);merges++;
   }
   if(x.empty()){
    if(!t)continue;
    std::vector<int> dep(rec.size());for(auto [l,h]:ops)dep[l]=mod(dep[l]-h);
    Row sep={{id,1}};
    for(int l=int(rec.size())-1;l>=0;l--) if(dep[l]){
      int h=mod((int64_t)dep[l]*rec[l].inv);
      sep.push_back({rec[l].id,h});for(auto [k,e]:rec[l].ops)dep[k]=mod(dep[k]-(int64_t)h*e);
    }
    std::sort(sep.begin(),sep.end());
    put(0);put(rec.size());put(id);put(t);put(sep.size());for(auto [k,h]:sep){put(k);put(h);}
    std::cerr<<"inconsistent "<<i<<" "<<j<<" rank "<<rec.size()<<" coeffs "<<sep.size()<<" merges "<<merges<<"\n";return false;
   }
   int k=x.front().first,inv=powmod(x.front().second,P-2);idx[k]=rec.size();
   for(auto& [_,h]:x)h=mod((int64_t)h*inv);
   maxrow=std::max(maxrow,(long)x.size());rec.push_back({id,inv,mod((int64_t)t*inv),std::move(x),std::move(ops)});
  }
  std::cerr<<"pair "<<i<<" "<<j<<" rank "<<rec.size()<<" maxrow "<<maxrow<<" merges "<<merges<<"\n";return true;
 };
 for(int i=7;i>=0;i--)if(!solve(i,i))return 0;
 if(full)for(int i=7;i>=0;i--)for(int j=7;j>i;j--)if(!solve(i,j))return 0;
 std::vector<int> sol(m);
 for(int k=0;k<m;k++)if(idx[k]>=0){const auto& z=rec[idx[k]];int64_t x=z.rhs;for(size_t h=1;h<z.r.size();h++)x-=(int64_t)z.r[h].second*sol[z.r[h].first];sol[k]=mod(x);}
 put(1);put(rec.size());for(int x:sol)put(x);
}
