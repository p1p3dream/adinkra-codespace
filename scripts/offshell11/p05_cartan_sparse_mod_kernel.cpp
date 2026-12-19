#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <utility>
#include <cassert>
using E=std::pair<int,int>;
using Row=std::vector<E>;
uint32_t P=65521;
uint32_t pw(uint32_t x,uint32_t a) {
  uint32_t b=1;
  while(a){ if(a&1)b=uint64_t(b)*x%P; x=uint64_t(x)*x%P; a>>=1; }
  return b;
}
int rd(){int x; assert(fread(&x,4,1,stdin)==1);return x;}
void wr(int x){assert(fwrite(&x,4,1,stdout)==1);}
int main(int argc,char **argv){
 P=rd(); int n=rd(), m=rd(); 
 const int expected=(argc==2) ? std::atoi(argv[1]) : -1;
 assert(expected<=n);
 int rank=0;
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
   if(expected>=0 && rank==n-expected)break;
 }
 std::vector<int> free;
 for(int i=0;i<n;++i)if(piv[i].empty())free.push_back(i);
 wr(free.size());for(int i:free)wr(i);
 std::vector<int> val(n);
 for(int z:free){
   std::fill(val.begin(),val.end(),0); val[z]=1;
   for(int i=n-1;i>=0;--i){
     const Row &ar=piv[i];
     if(ar.empty())continue;
     uint64_t y=0;
     for(size_t k=1;k<ar.size();++k)y+=uint64_t(ar[k].second)*val[ar[k].first];
     auto yy=y%P; if(yy)val[i]=P-yy;
   }
   wr(std::count_if(val.begin(),val.end(),[](int x){return x!=0;}));
   for(int i=0;i<n;++i)if(val[i]){wr(i);wr(val[i]);}
 }
}
