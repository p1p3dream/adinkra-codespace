// Independent exact CPU baseline for the certified FKPRMR01 rank batch.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

struct Job { uint32_t start,rows,cols; };
static_assert(sizeof(Job)==12);
using Clock=std::chrono::steady_clock;

template<uint32_t P> inline uint32_t mul(uint32_t a,uint32_t b) { return uint64_t(a)*b%P; }

template<uint32_t P> uint32_t inverse(uint32_t a) {
    uint32_t z=1;
    for(uint32_t n=P-2;n;n>>=1) {
        if(n&1)z=mul<P>(z,a);
        a=mul<P>(a,a);
    }
    return z;
}

template<uint32_t P> void run(const std::vector<Job>& jobs,const std::vector<int32_t>& data) {
    std::vector<uint32_t> result(jobs.size());
    auto begin=Clock::now();
    #pragma omp parallel
    {
        std::vector<uint32_t> matrix(120*341);
        #pragma omp for schedule(dynamic,2)
        for(int j=0;j<int(jobs.size());++j) {
            auto [start,rows,cols]=jobs[j];
            uint32_t* A=matrix.data();
            for(uint32_t k=0;k<rows*cols;++k) {
                int64_t x=data[start+k]%int64_t(P);
                A[k]=x<0?x+P:x;
            }
            uint32_t rank=0;
            for(uint32_t c=0;c<cols && rank<rows;++c) {
                uint32_t q=rank;
                while(q<rows && !A[q*cols+c])++q;
                if(q==rows)continue;
                auto* top=A+rank*cols;
                auto* pivot=A+q*cols;
                if(q!=rank)std::swap_ranges(top+c,top+cols,pivot+c);
                const auto inv=inverse<P>(top[c]);
                for(uint32_t k=c+1;k<cols;++k)top[k]=mul<P>(top[k],inv);
                for(uint32_t r=rank+1;r<rows;++r) {
                    auto* row=A+r*cols;
                    const auto factor=row[c];
                    if(!factor)continue;
                    for(uint32_t k=c+1;k<cols;++k) {
                        const uint32_t y=mul<P>(factor,top[k]),x=row[k];
                        row[k]=x>=y?x-y:x+P-y;
                    }
                }
                ++rank;
            }
            result[j]=rank;
        }
    }
    std::cerr<<"cpu_rank_ms "<<P<<" "<<std::chrono::duration<double,std::milli>(Clock::now()-begin).count()<<"\n";
    std::cout<<P;
    for(auto r:result)std::cout<<" "<<r;
    std::cout<<"\n";
}

int main(int argc,char** argv) try {
    if(argc!=2)throw std::runtime_error("usage INPUT");
    std::ifstream f(argv[1],std::ios::binary);
    auto read=[&](auto* dst,size_t n) {
        if(!f.read(reinterpret_cast<char*>(dst),n))throw std::runtime_error("truncated input");
    };
    char tag[8];uint32_t n,count;
    read(tag,8);read(&n,4);read(&count,4);
    if(std::string(tag,8)!="FKPRMR01"||!n||n>4096||!count||count>200000000)
        throw std::runtime_error("wrong input dimension");
    std::vector<Job> jobs(n);
    std::vector<int32_t> data(count);
    read(jobs.data(),n*sizeof(Job));read(data.data(),size_t(count)*4);
    if(f.peek()!=EOF)throw std::runtime_error("trailing input");
    uint32_t cursor=0;
    for(const auto& j:jobs) {
        if(j.start!=cursor||!j.rows||!j.cols||j.rows>120||j.cols>341||j.rows*j.cols>count-cursor)
            throw std::runtime_error("wrong job extent");
        cursor+=j.rows*j.cols;
    }
    if(cursor!=count)throw std::runtime_error("unclaimed input cells");
    run<1073741719>(jobs,data);run<1073741723>(jobs,data);run<1073741783>(jobs,data);
} catch(const std::exception& err) { std::cerr<<err.what()<<"\n";return 1; }
