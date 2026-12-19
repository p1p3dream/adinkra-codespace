// Sparse modular elimination for the constrained exterior projections.
#include <algorithm>
#include <iostream>
#include <queue>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;
using Row=vector<pair<int,int>>;
static const int p=65521;
int mod(long long a){return (a%p+p)%p;}
int inv(int a){int u=1;for(int e=p-2;e;e>>=1,a=mod(1LL*a*a))if(e&1)u=mod(1LL*u*a);return u;}
int rankit(vector<Row> R,int n){
  vector<set<int>> inc(n); using Key=pair<int,int>;
  priority_queue<Key,vector<Key>,greater<Key>> q;
  for(int i=0;i<(int)R.size();i++){for(auto [c,v]:R[i])inc[c].insert(i);if(!R[i].empty())q.emplace(R[i].size(),i);}
  int rk=0;
  while(!q.empty()){
    auto [sz,r]=q.top();q.pop(); if((int)R[r].size()!=sz)continue;
    Row a; a.swap(R[r]); int c=a[0].first;
    for(auto [j,v]:a)if(inc[j].size()<inc[c].size())c=j;
    const int pv=lower_bound(a.begin(),a.end(),make_pair(c,0))->second;
    const int pinv=inv(pv);
    for(auto [j,v]:a)inc[j].erase(r);
    vector<int> depend(inc[c].begin(),inc[c].end());
    for(int k:depend){
      auto &b=R[k];
      int f=mod(1LL*pinv*lower_bound(b.begin(),b.end(),make_pair(c,0))->second);
      Row u; size_t l=0,h=0;
      while(l<b.size()||h<a.size()){
        if(h==a.size()||(l<b.size()&&b[l].first<a[h].first)){u.push_back(b[l++]);continue;}
        int j=a[h].first, v=mod(-1LL*f*a[h++].second);
        if(l<b.size()&&b[l].first==j){v=mod(v+b[l++].second);if(!v)inc[j].erase(k);}
        else if(v)inc[j].insert(k);
        if(v)u.emplace_back(j,v);
      }
      b.swap(u); if(!b.empty())q.emplace(b.size(),k);
    }
    ++rk;
  }
  return rk;
}
int main(){
 int n,m,t;if(!(cin>>n>>m>>t))return 1;vector<int> keep(n,1);
 for(int i=0;i<t;i++){int j;cin>>j;keep.at(j)=0;}
 vector<Row> a(m),b(m);
 for(int i=0;i<m;i++){
  int k;cin>>k;for(int z=0;z<k;z++){int j,v;cin>>j>>v;v=mod(v);if(v){a[i].emplace_back(j,v);if(keep.at(j))b[i].emplace_back(j,v);}}
  sort(a[i].begin(),a[i].end());sort(b[i].begin(),b[i].end());
 }
 if(!cin)throw runtime_error("incomplete input");
 int ra=rankit(std::move(a),n), rb=rankit(std::move(b),n);
 cout<<ra<<" "<<rb<<" "<<(t+rb-ra)<<endl;
}
