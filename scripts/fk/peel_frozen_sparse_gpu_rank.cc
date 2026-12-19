// Exact sparse F257 pivots, then a compact COO Schur complement for the CUDA rank solver.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

#ifndef FK_RANK_PRIME
#define FK_RANK_PRIME 257
#endif
constexpr int P=FK_RANK_PRIME;
using Cell=std::pair<uint32_t,uint16_t>;
using Row=std::vector<Cell>;
using Clock=std::chrono::steady_clock;
struct HashRow {
    size_t operator()(const Row& a) const {
        size_t h=0x517cc1b727220a95ull;
        for(auto [j,x]:a) h=(h^((uint64_t(j)<<16)|x))*1099511628211ull;
        return h;
    }
};
template<class T> void read(std::ifstream& f,T* a,size_t n) {
    if(!f.read(reinterpret_cast<char*>(a),sizeof(T)*n)) throw std::runtime_error("short input");
}
template<class T> void write(std::ofstream& f,const T* a,size_t n) {
    if(!f.write(reinterpret_cast<const char*>(a),sizeof(T)*n)) throw std::runtime_error("short write");
}
uint32_t positive(const char* c) {
    size_t p=0; auto v=std::stoull(c,&p);
    if(c[p] || v==0 || v>UINT32_MAX) throw std::runtime_error("invalid dimension");
    return uint32_t(v);
}
int main(int argc,char** argv) try {
    const auto start=Clock::now();
    auto sec=[&](){ return std::chrono::duration<double>(Clock::now()-start).count(); };
    if(argc!=6 && argc!=7 && argc!=8)
        throw std::runtime_error("usage: peel rows columns input.coo max_tail_columns output.coo [basis.plan [rhs.trace]]");
    const bool save_plan=argc>=7, save_trace=argc==8;
    const uint32_t m=positive(argv[1]), n=positive(argv[2]);
    const uint32_t tail=std::string(argv[4])=="0"?0:positive(argv[4]);
    if(uint64_t(m)*n>=(1ull<<48)) throw std::runtime_error("coordinate range");
    std::ifstream f(argv[3],std::ios::binary);
    const char magic[]="FKRCOO01";
    char header[8]; uint64_t nnz;
    read(f,header,8);read(f,&nnz,1);
    if(memcmp(header,magic,8) || nnz>uint64_t(m)*n) throw std::runtime_error("bad COO");
    std::vector<Row> rows(m);
    std::vector<std::unordered_set<uint32_t>> incidence(n);
    uint64_t prev=0;
    std::array<uint64_t,8192> buf;
    for(uint64_t pos=0;pos<nnz;){
        const auto len=std::min<uint64_t>(buf.size(),nnz-pos);
        read(f,buf.data(),len);
        for(size_t z=0;z<len;++z,++pos) {
            uint64_t k=buf[z]>>16;
            unsigned x=buf[z]&65535;
            if((pos&&k<=prev)||k>=uint64_t(m)*n||x==0||x>=P) throw std::runtime_error("invalid COO cell");
            const uint32_t col=k/m, r=k%m;
            rows[r].emplace_back(col,x);
            incidence[col].insert(r);
            prev=k;
        }
    }
    if(f.peek()!=EOF) throw std::runtime_error("trailing COO data");
    std::array<unsigned,P> inv{};
    inv[1]=1;
    for(unsigned x=2;x<P;++x) inv[x]=P-((P/x)*inv[P%x]%P);
    using Work=std::pair<size_t,uint32_t>;
    std::vector<Work> init;
    for(uint32_t i=0;i<m;++i) if(!rows[i].empty()) init.emplace_back(rows[i].size(),i);
    std::priority_queue<Work,std::vector<Work>,std::greater<Work>> q(std::greater<Work>{},std::move(init));
    std::vector<bool> pivots(n,false);
    uint32_t rank=0;
    uint64_t updates=0, active_nnz=nnz, peak_nnz=nnz;
    auto load=sec();
    std::vector<uint32_t> affected;
    Row next;
    std::ofstream plan,trace;
    if(save_plan) {
        plan.open(argv[6],std::ios::binary|std::ios::trunc);
        write(plan,"FKPEEL01",8);
        const uint32_t h[]={P,n,0,0};
        write(plan,h,4);
    }
    if(save_trace) {
        trace.open(argv[7],std::ios::binary|std::ios::trunc);
        write(trace,"FKRHS001",8);
        const uint32_t h[]={P,m,n,0,0,0};
        write(trace,h,6);
    }
    while(!q.empty() && n-rank>tail) {
        auto [len,i]=q.top();q.pop();
        if(rows[i].empty()||rows[i].size()!=len) continue;
        Row pivot;
        pivot.swap(rows[i]);
        auto p=*std::min_element(pivot.begin(),pivot.end(),[&](auto a,auto b) {
            auto A=incidence[a.first].size(),B=incidence[b.first].size();
            return A!=B?A<B:a.first<b.first;
        });
        if(pivots[p.first]) throw std::runtime_error("repeated pivot");
        pivots[p.first]=true;
        ++rank;
        active_nnz-=pivot.size();
        for(auto [j,v]:pivot) incidence[j].erase(i);
        auto& use=incidence[p.first];
        affected.assign(use.begin(),use.end());
        if(save_trace) {
            const uint32_t h[]={i,inv[p.second],uint32_t(affected.size())};
            write(trace,h,3);
        }
        for(uint32_t k:affected) {
            auto& row=rows[k];
            const auto l=std::lower_bound(row.begin(),row.end(),Cell(p.first,0));
            if(l==row.end()||l->first!=p.first) throw std::runtime_error("invalid incidence");
            const unsigned d=P-(l->second*inv[p.second]%P);
            if(save_trace) {
                const uint64_t item=(uint64_t(k)<<16)|d;
                write(trace,&item,1);
            }
            auto a=row.begin(),b=pivot.begin();
            next.clear();
            while(a!=row.end()||b!=pivot.end()) {
                if(b==pivot.end()||(a!=row.end()&&a->first<b->first)) {
                    next.push_back(*a++);
                } else if(a==row.end()||b->first<a->first) {
                    next.emplace_back(b->first,d*b->second%P);
                    incidence[b->first].insert(k);
                    ++b;
                } else {
                    unsigned x=(a->second+d*b->second)%P;
                    if(x) next.emplace_back(a->first,x);
                    else if(a->first!=p.first) incidence[a->first].erase(k);
                    ++a;++b;
                }
            }
            const auto old=row.size();
            active_nnz=active_nnz+next.size()-old;
            peak_nnz=std::max(peak_nnz,active_nnz);
            row.swap(next);
            ++updates;
            if(!row.empty()&&row.size()!=old) q.emplace(row.size(),k);
        }
        use.clear();
        if(save_plan) {
            const uint32_t h[]={p.first,uint32_t(pivot.size()-1)};
            write(plan,h,2);
            for(auto [c,v]:pivot) if(c!=p.first) {
                const uint64_t item=(uint64_t(c)<<16)|(v*inv[p.second]%P);
                write(plan,&item,1);
            }
        }
        if(rank%25000==0 || (rank%1000==0 && active_nnz>5*nnz)) std::cerr<<"pivots "<<rank<<" nnz "<<active_nnz<<" seconds "<<sec()<<'\n';
    }
    const auto peel=sec()-load;
    // Project away killed columns and remove proportional copies of rows.
    std::vector<uint32_t> remap(n,UINT32_MAX);
    uint32_t columns=0,live_rows=0;
    for(uint32_t c=0;c<n;++c) if(!pivots[c]&&!incidence[c].empty()) remap[c]=columns++;
    std::unordered_set<Row,HashRow> distinct;
    std::vector<uint64_t> out;
    std::vector<uint16_t> scales(save_trace?m:0);
    size_t duplicates=0;
    for(uint32_t i=0;i<m;++i) if(!rows[i].empty()) {
        auto& row=rows[i];
        auto scale=inv[row.front().second];
        if(save_trace)scales[i]=scale;
        for(auto& [j,x]:row){
            if(remap[j]==UINT32_MAX) throw std::runtime_error("tail references eliminated column");
            j=remap[j];x=x*scale%P;
        }
        if(!distinct.insert(row).second) ++duplicates;
    }
    live_rows=distinct.size();
    uint32_t r=0;
    // Insertion follows parent row order, independent of hash order.
    for(uint32_t i=0;i<m;++i) if(!rows[i].empty()&&distinct.erase(rows[i])) {
        auto& row=rows[i];
        for(auto [j,x]:row) out.push_back(((uint64_t(j)*live_rows+r)<<16)|x);
        if(save_trace) {
            const uint64_t item=(uint64_t(i)<<16)|scales[i];
            write(trace,&item,1);
        }
        ++r;
    }
    std::sort(out.begin(),out.end());
    std::ofstream g(argv[5],std::ios::binary);
    nnz=out.size();
    write(g,magic,8);write(g,&nnz,1);write(g,out.data(),out.size());
    g.close(); if(!g) throw std::runtime_error("cannot close output");
    if(save_plan) {
        // List all unpivoted variables: live compact columns followed by
        // isolated columns, whose unit vectors must also be restored.
        for(uint32_t c=0;c<n;++c) if(remap[c]!=UINT32_MAX) write(plan,&c,1);
        for(uint32_t c=0;c<n;++c) if(!pivots[c]&&remap[c]==UINT32_MAX) write(plan,&c,1);
        plan.seekp(16);
        const uint32_t h[]={rank,columns}; write(plan,h,2);
        plan.close(); if(!plan) throw std::runtime_error("cannot close basis plan");
    }
    if(save_trace) {
        trace.seekp(20);
        const uint32_t h[]={rank,live_rows,columns};
        write(trace,h,3);
        trace.close();if(!trace)throw std::runtime_error("cannot close rhs trace");
    }
    std::cout<<"{\"prime\":"<<P<<",\"rows\":"<<m<<",\"columns\":"<<n
        <<",\"sparse_rank\":"<<rank<<",\"row_updates\":"<<updates
        <<",\"peak_nonzero\":"<<peak_nnz<<",\"tail_rows\":"<<live_rows
        <<",\"tail_columns\":"<<columns<<",\"tail_nonzero\":"<<nnz
        <<",\"proportional_rows_removed\":"<<duplicates<<",\"load_seconds\":"<<load
        <<",\"peel_seconds\":"<<peel<<",\"wall_seconds\":"<<sec()<<"}\n";
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n';return 2; }
