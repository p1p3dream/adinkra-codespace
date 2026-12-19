// Independent slot-first replay of the exact CUDA quartet bank.
#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

struct Term { int form,k,l,v,c; };
struct Project { int area,spin,c; };
static_assert(sizeof(Term)==20 && sizeof(Project)==12);

template<typename T>
std::vector<T> readvec(std::istream &in,size_t n) {
  std::vector<T> x(n);
  if(n&&!in.read(reinterpret_cast<char*>(x.data()),n*sizeof(T)))
    throw std::runtime_error("truncated reference input");
  return x;
}
static int idx(int v) { return (v<0 ? -v : v)-1; }
static int sgn(int v) { return v<0?-1:1; }
static void left_insert(int d,uint32_t &word,int &sign) {
  auto b=uint32_t(1)<<d;
  if(word&b) throw std::runtime_error("duplicate PBW label");
  if(__builtin_popcountll(uint64_t(word)>>(d+1))&1) sign=-sign;
  word|=b;
}

int main(int argc,char** argv) {
  try {
    if(argc!=3) throw std::runtime_error("usage: h26-reference REQUESTS CUDA_OUTPUT");
    std::ifstream f(argv[1],std::ios::binary);
    char magic[8]; f.read(magic,8);
    const bool mixed=std::string(magic,8)=="FKH26S02";
    if(!f||(!mixed && std::string(magic,8)!="FKH26S01")) throw std::runtime_error("bad magic");
    auto h=readvec<uint32_t>(f,5);
    if(!h[0]||h[0]>(mixed?40920:35960)||!h[1]||h[2]!=44550||h[3]>2048||h[4]>70000)
      throw std::runtime_error("bad shape");
    auto masks=readvec<uint32_t>(f,h[0]);
    auto req=readvec<int>(f,size_t(h[0])*352);
    auto terms=readvec<Term>(f,h[2]);
    auto gam=readvec<int>(f,size_t(h[3])*32);
    auto inv=readvec<int>(f,size_t(h[3])*32);
    auto cinv=readvec<int>(f,32);
    auto gaxis=readvec<int>(f,11);
    auto offs=readvec<int>(f,5281);
    auto proj=readvec<Project>(f,h[4]);
    auto formSlot=readvec<int>(f,mixed?165:0);
    auto formXor=readvec<int>(f,mixed?165:0);
    if(f.peek()!=EOF) throw std::runtime_error("bad extent");
    std::array<std::vector<Term>,11> by_v;
    for(const auto &t:terms) by_v.at(t.v).push_back(t);
    std::ifstream result(argv[2],std::ios::binary);
    auto cuda=readvec<int64_t>(result,size_t(h[1])*11);
    if(result.peek()!=EOF) throw std::runtime_error("CUDA output extent");
    std::atomic<size_t> next{0},checked{0},disagree{0};
    auto job=[&] {
      for(size_t at; (at=next.fetch_add(1))<masks.size();) {
        auto q=masks[at];
        const int n=__builtin_popcount(q);
        if(n!=4 && !(mixed&&n==3)) {++disagree; continue;}
        for(int col=0;col<352;++col) {
          auto id=req[at*352+col];
          if(id<0) continue;
          std::array<int64_t,11> y{};
          for(const auto &t:by_v[col/32]) {
            if(n==3 && formSlot[t.form]<0) continue;
            int fore=gam[t.l*32+col%32],f=idx(fore);
            auto fb=uint32_t(1)<<f;
            if(!(q&fb)) continue;
            for(auto pool=q^fb;pool;pool&=pool-1) {
              int e=__builtin_ctz(pool);
              auto eb=uint32_t(1)<<e;
              int back=gam[t.k*32+e],d=idx(back);
              auto db=uint32_t(1)<<d;
              if(d==e||d==f||!(q&db)) continue;
              uint32_t word=~q;
              int sign=sgn(fore)*sgn(back);
              // Act right to left on the actual descending Weyl word.
              left_insert(f,word,sign);
              left_insert(e,word,sign);
              left_insert(d,word,sign);
              if(n==3) {
                if(word!=UINT32_MAX || formSlot[t.form]>=11 ||
                   (d^e^f^(col%32)^gaxis[col/32])!=formXor[t.form]) {++disagree; continue;}
                y[formSlot[t.form]]+=2LL*t.c*sign;
                continue;
              }
              int alpha=__builtin_ctz(q^fb^eb^db);
              auto c=cinv[alpha];
              sign*=sgn(c);
              left_insert(alpha,word,sign);
              if(word!=UINT32_MAX) ++disagree;
              int key=t.form*32+idx(c);
              for(int k=offs[key];k<offs[key+1];++k)
                y[proj[k].area]+=2LL*t.c*sign*proj[k].c;
            }
          }
          for(int a=0;a<11;++a)
            if(y[a]!=cuda[size_t(id)*11+a]) ++disagree;
          checked+=11;
        }
      }
    };
    std::vector<std::thread> pool;
    auto n=std::max(1u,std::min(16u,std::thread::hardware_concurrency()));
    for(unsigned i=0;i<n;++i) pool.emplace_back(job);
    for(auto &t:pool)t.join();
    std::printf("{\"cells\":%zu,\"different_cells\":%zu,\"threads\":%u}\n",
                checked.load(),disagree.load(),n);
    return disagree||checked!=cuda.size()?2:0;
  } catch(const std::exception &e) {
    std::fprintf(stderr,"%s\n",e.what());
    return 1;
  }
}
