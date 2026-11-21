#include "quartic_charge_products.cuh"
int main(int argc,char** argv){using namespace quartic_products;try{
    ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    if(argc!=3)throw std::runtime_error("usage: quartic_products ROOT OUTPUT");
    std::string root=argv[1];
    auto path=[&](const char* suite){return root+"/results/"+suite+"/device_report.json.bin";};
    auto load=[&](auto* ptr,const std::string& file,const char* magic,size_t off,size_t n){
        using T=std::remove_pointer_t<decltype(ptr)>;std::ifstream f(file,std::ios::binary);char head[8];
        f.read(head,8);if(!f||std::string(head,8)!=magic)throw std::runtime_error("header");
        std::vector<T> data(n);f.seekg(off);f.read((char*)data.data(),n*sizeof(T));
        if(!f)throw std::runtime_error("read");ck(cudaMemcpy(ptr,data.data(),n*sizeof(T),cudaMemcpyHostToDevice));
    };
    auto* st=alloc<Stats>(1);auto* rot=alloc<Step>(2048*32);auto* c=alloc<int8_t>(1024);
    auto* dims=alloc<unsigned>(2048);auto* witness=alloc<int16_t>(2048*ORBITS);
    auto* codes=alloc<int>(MONOMIALS);auto* reps=alloc<int>(ORBITS);
    auto* offsets=alloc<int>(2048);auto* pair_K=alloc<int>(PAIRS);
    auto* pair_code=alloc<int>(PAIRS);auto* pair_orbit=alloc<int>(PAIRS);
    auto* values=alloc<int8_t>(size_t(PAIRS)*2048);auto* words=alloc<int16_t>(PAIRS*CAP);
    auto* signs=alloc<int8_t>(PAIRS*CAP);auto* counts=alloc<unsigned>(PAIRS);
    load(rot,path("fermion_finite_gauge_resolution_v1"),"FERMRES1",7008,2048*32);
    load(c,root+"/results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin","H1760MJ1",27656,1024);
    load(dims,path("quartic_charge_orbits_v1"),"Q4ORBIT1",8+sizeof(QuarticStats),2048);
    load(witness,path("quartic_charge_orbits_v1"),"Q4ORBIT1",8+sizeof(QuarticStats)+2048*4,2048*ORBITS);
    size_t off=8+sizeof(OrbitStats)+4+2048*4+32*4+1024*4+32*4+4*5984*4+187*4+size_t(2)*2048*5984;
    load(codes,path("higher_charge_orbits_v1"),"CHGORBT1",off,MONOMIALS);
    load(reps,path("higher_charge_orbits_v1"),"CHGORBT1",off+3*MONOMIALS*4,ORBITS);
    auto gate=[&](){ck(cudaGetLastError());Stats h{};ck(cudaMemcpy(&h,st,sizeof(h),cudaMemcpyDeviceToHost));if(h.bad)throw std::runtime_error("gate");};
    index<<<16,128>>>(dims,witness,reps,codes,offsets,pair_K,pair_code,pair_orbit,st);gate();
    weights<<<(size_t(PAIRS)*2048+127)/128,128>>>(pair_K,pair_code,rot,c,values,st);gate();
    verify_weights<<<(size_t(PAIRS)*2048+127)/128,128>>>(pair_K,pair_code,rot,c,values,st);gate();
    lists<<<(PAIRS+127)/128,128>>>(values,words,signs,counts,st);gate();
    Stats stats{};ck(cudaMemcpy(&stats,st,sizeof(stats),cudaMemcpyDeviceToHost));
    bool passed=!stats.bad&&stats.checks==size_t(PAIRS)*2048;
    printf("passed=%d bad=%u checks=%llu nonzero=%llu max=%u max_support=%u\n",passed,stats.bad,stats.checks,stats.nonzero,stats.maximum,stats.max_support);
    std::ofstream bin(std::string(argv[2])+".bin",std::ios::binary);bin.write("Q4PROD01",8);bin.write((char*)&stats,sizeof(stats));
    auto save=[&](auto* ptr,size_t n){using T=std::remove_pointer_t<decltype(ptr)>;std::vector<T> host(n);ck(cudaMemcpy(host.data(),ptr,n*sizeof(T),cudaMemcpyDeviceToHost));bin.write((char*)host.data(),n*sizeof(T));};
    save(dims,2048);save(offsets,2048);save(pair_K,PAIRS);save(pair_code,PAIRS);save(pair_orbit,PAIRS);
    save(counts,PAIRS);save(words,PAIRS*CAP);save(signs,PAIRS*CAP);bin.close();
    std::ofstream out(argv[2]);out<<"{\"passed\":"<<(passed?"true":"false")<<",\"checks\":"<<stats.checks<<",\"max_weight\":"<<stats.maximum<<",\"max_support\":"<<stats.max_support<<",\"prototype_only\":true,\"actual_A4_exported\":false}\n";out.close();
    if(!out||!bin)throw std::runtime_error("write");ck(cudaDeviceReset());return passed?0:1;
}catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}}
