#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <utility>
#include <cassert>
using E=std::pair<int,int>;
using Row=std::vector<E>;
constexpr uint32_t P=65521;
uint32_t pw(uint32_t x,uint32_t a) {
  uint32_t b=1;
  while(a){ if(a&1)b=uint64_t(b)*x%P; x=uint64_t(x)*x%P; a>>=1; }
  return b;
}
int rd(){int x; assert(fread(&x,4,1,stdin)==1);return x;}
void wr(int x){assert(fwrite(&x,4,1,stdout)==1);}
int main(){
 assert(rd()==P); int n=rd(), m=rd(), expected=rd(); int rank=0; 
 std::vector<Row> piv(n);
 Row a,tmp;
 for(int rr=0;rr<m;++rr){
   int s=rd(); a.resize(s);
   for(int i=0;i<s;++i){ a[i].first=rd(); a[i].second=rd(); }
   while(!a.empty()){
     int k=a.front().first,d=a.front().second;
     const auto &b=piv[k];
     if(b.empty()){
       uint32_t inv=pw(d,P-2);
       for(auto &x:a)x.second=uint64_t(x.second)*inv%P;
       piv[k].swap(a);
       ++rank;
       break;
     }
     tmp.clear(); uint32_t neg=P-d;
     auto i=a.begin()+1, ai=a.end(); auto j=b.begin()+1, bj=b.end();
     while(i!=ai && j!=bj){
       if(i->first < j->first){tmp.push_back(*i++);}
       else if(i->first > j->first){tmp.emplace_back(j->first,uint64_t(j->second)*neg%P); ++j;}
       else { uint32_t c=(uint64_t(j->second)*neg+i->second)%P; if(c) tmp.emplace_back(i->first,c); ++i; ++j; }
     }
     tmp.insert(tmp.end(),i,ai);
     for(;j!=bj;++j)tmp.emplace_back(j->first,uint64_t(j->second)*neg%P);
     a.swap(tmp);
   }
   if(rank==n-expected) break;
 }
 wr(rank); return 0;
}
