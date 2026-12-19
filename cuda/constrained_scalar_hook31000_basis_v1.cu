// GPU memory-sizing preflight for a specific derivative-dressed source channel.
#include "scalar_constraint_weight_basis.cuh"
#include <fstream>
#include <iostream>
using namespace scalar_constraint_probe;
int main(int argc,char**argv){try{if(argc!=2)throw std::runtime_error("OUTPUT");check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"device");BasisWorkspace ws;initialize_workspace(ws);std::ofstream o(argv[1]);o<<"{\"degree\":8,\"highest_weight\":[8,2,0,0,0],\"dimensions\":[";for(int r=-1;r<5;++r){Weight w{{8,2,0,0,0}};if(r>=0)for(int a=0;a<5;++a)w.value[a]+=root_component(r,a);unsigned n=0;auto*m=build_masks(8,w,ws,n);cudaFree(m);if(r>=0)o<<",";o<<n;}check(cudaGetLastError(),"kernels");o<<"],\"passed\":true,\"embedding_constructed\":false,\"irreducibility_proved\":false}\n";}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
