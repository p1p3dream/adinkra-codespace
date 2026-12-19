// Sparse linear solve for the antisymmetric P-slot correction, 32 RHS at once.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <utility>
#include <vector>
using Row=std::vector<std::pair<int,int>>;
using RHS=std::array<int,32>;
int p;
int mod(int64_t a){a%=p;return a<0?a+p:a;}
int pw(int x,int n){int y=1;for(;n;n>>=1,x=mod((int64_t)x*x))if(n&1)y=mod((int64_t)y*x);return y;}
void add(Row& a,const Row& b,int c){
 Row r;r.reserve(a.size()+b.size());
 size_t i=0,j=0;
 while(i<a.size()||j<b.size()){
  if(j==b.size()||(i<a.size()&&a[i].first>b[j].first))r.push_back(a[i++]);
  else if(i==a.size()||b[j].first>a[i].first){auto [k,t]=b[j++];int x=mod((int64_t)c*t);if(x)r.push_back({k,x});}
  else{auto [k,t]=a[i++];int x=mod(t+(int64_t)c*b[j++].second);if(x)r.push_back({k,x});}
 }
 a.swap(r);
}
struct Piv{int id,inv;Row a,ops;RHS y;};
int main(int argc,char**argv){
 if(argc!=3)return 2;
 std::ifstream fin(argv[1],std::ios::binary);std::ofstream fout(argv[2],std::ios::binary);
 auto get=[&](){int x;fin.read((char*)&x,4);if(!fin)std::exit(3);return x;};
 auto put=[&](int x){fout.write((char*)&x,4);};
 p=get();const int n=get(),full=get(),nvars=28*n;
 std::array<std::array<Row,80>,8> V;
 for(int a=0;a<8;a++)for(int b=0;b<80;b++){
  for(int c=0;c<n;c++){int x=get();if(x)V[a][b].push_back({c,x});}
  std::reverse(V[a][b].begin(),V[a][b].end());
 }
 int ord[8][8]={};int k0=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)ord[i][j]=ord[j][i]=k0++;
 auto row=[&](int i,int k,const Row& a){Row r;if(i!=k){r.reserve(a.size());for(auto [id,x]:a)r.push_back({ord[i][k]*n+id,i<k?x:p-x});}return r;};
 auto id=[&](int i,int j,int k,int a){return ((i*8+j)*8+k)*80+a;};
 std::vector<Piv> qs;std::vector<int> perm(nvars,-1);
 auto solve=[&](int i,int j)->bool{
  for(int k=0;k<8;k++)for(int a=0;a<80;a++){
   RHS t;for(int& x:t)x=get();
   Row u=row(i,k,V[j][a]),ops;
   if(i!=j)add(u,row(j,k,V[i][a]),1);
   while(!u.empty()&&perm[u.front().first]>=0){
    int pivot=perm[u.front().first],x=u.front().second;
    ops.push_back({pivot,x});const auto& z=qs[pivot];
    add(u,z.a,p-x);for(int c=0;c<32;c++)t[c]=mod(t[c]-(int64_t)x*z.y[c]);
   }
   if(u.empty()){
    auto bad=std::find_if(t.begin(),t.end(),[](int x){return x!=0;});
    if(bad==t.end())continue;
    std::vector<int> dem(qs.size());
    for(auto [l,x]:ops)dem[l]=mod(dem[l]-x);
    Row cert={{id(i,j,k,a),1}};
    for(int l=static_cast<int>(qs.size())-1;l>=0;l--)if(dem[l]){
      int x=mod((int64_t)dem[l]*qs[l].inv);cert.push_back({qs[l].id,x});
      for(auto [h,y]:qs[l].ops)dem[h]=mod(dem[h]-(int64_t)x*y);
    }
    std::sort(cert.begin(),cert.end());
    put(0);put(qs.size());put(id(i,j,k,a));put(bad-t.begin());put(*bad);put(cert.size());
    for(auto [l,x]:cert){put(l);put(x);}
    std::cerr<<"inconsistency "<<i<<" "<<j<<" "<<k<<" "<<a<<" rank "<<qs.size()<<" cert "<<cert.size()<<"\n";
    return false;
   }
   int c=u.front().first,ip=pw(u.front().second,p-2);perm[c]=qs.size();
   for(auto& [l,x]:u)x=mod((int64_t)x*ip);
   for(int& x:t)x=mod((int64_t)x*ip);
   qs.push_back({id(i,j,k,a),ip,std::move(u),std::move(ops),t});
  }
  return true;
 };
 for(int i=0;i<8;i++)if(!solve(i,i))return 0;
 std::cerr<<"diagonal rank "<<qs.size()<<"\n";
 if(full)for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)if(!solve(i,j))return 0;
 std::vector<RHS> sol(nvars);
 for(int a=0;a<nvars;a++)if(perm[a]>=0){
  const auto& z=qs[perm[a]];std::array<int64_t,32> t;
  for(int c=0;c<32;c++)t[c]=z.y[c];
  for(size_t j=1;j<z.a.size();j++){auto [r,x]=z.a[j];for(int c=0;c<32;c++)t[c]-=(int64_t)x*sol[r][c];}
  for(int c=0;c<32;c++)sol[a][c]=mod(t[c]);
 }
 put(1);put(qs.size());for(auto& a:sol)for(int x:a)put(x);
}
