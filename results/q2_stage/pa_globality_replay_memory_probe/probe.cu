// Isolate the final source-construction shard with reserved replay memory.
#define main pa_projector_production_main
#include "common_parent_q1_pa_globality_streamed_source_projectors_cuda.cu"
#undef main
int main(int argc,char** argv) {
 using namespace pa_globality_streamed_projector;
 try {
  if(argc!=4)throw std::runtime_error("usage: probe FIRST LAST RESERVE_MIB");
  auto source=highest_weight("10102"),target=highest_weight("00101");
  auto uses=product_endpoints(source,target);auto endpoints=endpoint_set(uses);
  std::vector<Coordinate> coordinates;for(auto& entry:endpoints)coordinates.push_back(entry.first);
  uint32_t first=std::stoul(argv[1]),last=std::stoul(argv[2]);uint64_t reserve=std::stoull(argv[3])<<20;
  if(first>=last||last>coordinates.size())throw std::runtime_error("invalid shard");
  std::map<Coordinate,int> shard;for(uint32_t i=first;i<last;++i)shard.emplace(coordinates[i],0);
  check(cudaSetDevice(0),"device");auto* reservation=allocate<uint8_t>(reserve);check(cudaMemset(reservation,0,reserve),"reserve replay-equivalent memory");
  uint8_t* parked=nullptr;check(cudaMallocHost(reinterpret_cast<void**>(&parked),4ull<<30),"allocate parked host table");
  BasisWorkspace workspace;initialize_workspace(workspace);
  auto highest=read_fixture("results/q2_stage/pa_globality_level16/10102.kernel.bin.copy1.i64le",8);
  auto started=std::chrono::steady_clock::now();auto retained=retain_endpoint_spaces(16,source,highest,shard,workspace);
  size_t free_bytes=0,total_bytes=0;check(cudaMemGetInfo(&free_bytes,&total_bytes),"probe memory");
  std::cout<<"{\"passed\":true,\"first\":"<<first<<",\"last\":"<<last<<",\"reserved_bytes\":"<<reserve<<",\"free_bytes\":"<<free_bytes<<",\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<<"}"<<std::endl;
  for(auto& entry:retained.spaces)destroy_space(entry.second);cudaFree(reservation);cudaFreeHost(parked);return 0;
 } catch(const std::exception& e){std::cerr<<"MEMORY_PROBE_FAIL "<<e.what()<<std::endl;return 1;}
}
