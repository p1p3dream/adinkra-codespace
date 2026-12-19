// Bounded exterior multiplicity preflight for the pure-spinor top trace.
#include "scalar_constraint_weight_basis.cuh"
#include <fstream>
#include <iostream>
using namespace scalar_constraint_probe;
int main(int argc,char**argv){try{if(argc!=2)throw std::runtime_error("OUTPUT");check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync),"device");BasisWorkspace ws;initialize_workspace(ws);std::ofstream o(argv[1]);o<<"{\"scope\":\"exterior_weight_dimensions_only\",\"channels\":[";bool first=true;for(int l=6;l<=8;++l)for(int p=0;p<=l/2;++p){Weight w{{l,l,l-2*p,l-2*p,l-2*p}};if(!first)o<<",";first=false;o<<"{\"lambda\":"<<l<<",\"theta\":"<<16-l<<",\"p\":"<<p<<",\"dimensions\":[";for(int r=-1;r<5;++r){Weight t=w;if(r>=0)for(int a=0;a<5;++a)t.value[a]+=root_component(r,a);unsigned n=0;auto*m=build_masks(16-l,t,ws,n);cudaFree(m);if(r>=0)o<<",";o<<n;}o<<"]}";}check(cudaGetLastError(),"kernels");o<<"],\"passed\":true,\"irreducibility_proved\":false}\n";}catch(const std::exception&e){std::cerr<<e.what()<<"\n";return 1;}}
