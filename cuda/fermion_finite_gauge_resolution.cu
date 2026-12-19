// Exact constant joins for a finite fermion resolution, in a Clifford-rotated basis.
#include "physical_section_generator_types.cuh"
namespace fermion_resolution {
using sections::Step;
constexpr int MASKS=2048;
struct Stats {
    unsigned bad,rotation_checks,projector_checks,first_kernel_checks;
    unsigned first_recovery_checks,second_recovery_checks,factor_controls,basis_checks;
};
__device__ int eta(int a){return a?1:-1;}
__device__ int sign_at(int mask,int a){return __popc(unsigned(mask&((1<<a)-1)))%2?-1:1;}
__device__ int square(int mask){int r=__popc(unsigned(mask));return ((r*(r-1)/2)%2?-1:1)*(mask&1?-1:1);}
__global__ void rotations(const Step* g,Step* s) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=MASKS*32)return;
    int mask=x/32;Step value{x%32,1};
    for(int a=10;a>=0;--a)if(mask&(1<<a)) {
        auto v=g[a*32+value.to];value={v.to,value.sign*v.sign*eta(a)};
    }
    s[x]=value;
}
__device__ Step unrotate(const Step* s,int mask,Step v) {
    auto w=s[mask*32+v.to];return {w.to,w.sign*v.sign*square(mask)};
}
__global__ void rotation_checks(const Step* g,const Step* s,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=MASKS*32)return;
    int mask=x/32,alpha=x%32,r=__popc(unsigned(mask));auto input=s[x];
    auto inverse=unrotate(s,mask,input);
    if(inverse.to!=alpha||inverse.sign!=1)atomicAdd(&stats->bad,1u);
    unsigned count=1;
    for(int a=0;a<11;++a)if(mask&(1<<a)) {
        auto v=unrotate(s,mask^(1<<a),{input.to,input.sign*eta(a)*sign_at(mask,a)});
        auto expected=g[a*32+alpha];expected.sign*=r%2?1:-1;
        if(v.to!=expected.to||v.sign!=expected.sign)atomicAdd(&stats->bad,1u);
        ++count;
    }
    atomicAdd(&stats->rotation_checks,count);
}
__global__ void tuples(int* pairs,int* triples,int* quads,int* pair_index) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<2048)pair_index[x]=-1;
    if(x<55){int a,b;sections::pair(x,a,b);pairs[x]=(1<<a)|(1<<b);}
    if(x<165){int a[3];theta29::tuple(x,11,3,a);triples[x]=(1<<a[0])|(1<<a[1])|(1<<a[2]);}
    if(x<330){int a[4];theta29::tuple(x,11,4,a);quads[x]=(1<<a[0])|(1<<a[1])|(1<<a[2])|(1<<a[3]);}
}
__global__ void index_pairs(const int* pairs,int* index) {int i=threadIdx.x;if(i<55)index[pairs[i]]=i;}
__global__ void projector_join(const Step* physical,const Step* s,const int* pairs,int16_t* scalar,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=55*55*32)return;
    int i=x/(55*32),j=(x/32)%55,alpha=x%32;
    auto input=s[pairs[j]*32+alpha];auto v=physical[(i*55+j)*32+input.to];v.sign*=input.sign;
    v=unrotate(s,pairs[i],v);
    int expected=90*(i==j)-10*__popc(unsigned(pairs[i]&pairs[j]))+2;
    if(v.sign!=expected || (v.sign&&v.to!=alpha))atomicAdd(&stats->bad,1u);
    if(alpha==0)scalar[i*55+j]=expected;
    atomicAdd(&stats->projector_checks,1u);
}
__global__ void free_basis(const int* pairs,int* edges,int8_t* embedding) {
    if(threadIdx.x||blockIdx.x)return;
    int count=0;
    for(int j=0;j<55;++j)if(!(pairs[j]&1)&&pairs[j]!=6)edges[count++]=j;
    for(int j=0;j<44;++j)for(int i=0;i<55;++i) {
        int source=pairs[edges[j]],target=pairs[i],value=0;
        if(target==source)value=1;
        else if(target==6)value=-1;
        else if(target==3)value=1-((source&2)!=0);
        else if(target==5)value=1-((source&4)!=0);
        else if(target&1)value=-((source&(target^1))!=0);
        embedding[i*44+j]=value;
    }
}
__global__ void basis_checks(const int16_t* p,const int* pairs,const int* edges,const int8_t* embedding,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<55*44) {
        int i=x/44,j=x%44,value=0;
        for(int k=0;k<55;++k)value+=p[i*55+k]*embedding[k*44+j];
        if(value!=90*embedding[x])atomicAdd(&stats->bad,1u);
        atomicAdd(&stats->basis_checks,1u);
    }
    if(x<55*55) {
        int i=x/55,j=x%55,value=0;
        for(int k=0;k<44;++k)value+=embedding[i*44+k]*p[edges[k]*55+j];
        if(value!=p[x])atomicAdd(&stats->bad,1u);
        atomicAdd(&stats->basis_checks,1u);
    }
    if(x<11*44) {
        int a=x/44,j=x%44,value=0;
        for(int k=0;k<55;++k)if(pairs[k]&(1<<a))value+=embedding[k*44+j];
        if(value)atomicAdd(&stats->bad,1u);
        atomicAdd(&stats->basis_checks,1u);
    }
    if(x<44*44) {
        int i=x/44,j=x%44;
        if(embedding[edges[i]*44+j]!=(i==j))atomicAdd(&stats->bad,1u);
        atomicAdd(&stats->basis_checks,1u);
    }
}
__global__ void first_kernel(const int16_t* p,const int* pairs,const int* triples,const int* index,Stats* stats) {
    int row=blockIdx.x*blockDim.x+threadIdx.x;if(row>=55*11)return;
    int output=row/11,a=row%11,value=0;
    for(int j=0;j<165;++j)if(triples[j]&(1<<a))value+=p[output*55+index[triples[j]^(1<<a)]];
    if(value)atomicAdd(&stats->bad,1u);
    atomicAdd(&stats->first_kernel_checks,1u);
}
__global__ void recovery_matrices(const int16_t* p,const int* triples,const int* quads,const int* index,int64_t* a,int64_t* b,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;
    if(x<165*165) {
        int i=x/165,j=x%165,common=triples[i]&triples[j],value=0;
        for(int axis=0;axis<11;++axis)if(common&(1<<axis))
            value+=p[index[triples[i]^(1<<axis)]*55+index[triples[j]^(1<<axis)]];
        int k=__popc(unsigned(common)),expected=270*(i==j)+12*k-10*k*k;
        if(value!=expected)atomicAdd(&stats->bad,1u);
        a[x]=value;
    }
    if(x<330*330) {
        int i=x/330,j=x%330,k=__popc(unsigned(quads[i]&quads[j]));
        b[x]=660*(i==j)-k;
    }
}
// Dense scalar products replace 32 redundant spinor copies after the exact join.
__global__ void product(const int64_t* m,int64_t* out,int n,int left,int right) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;
    int i=x/n,j=x%n;int64_t value=0;
    for(int k=0;k<n;++k)value+=(left*(i==k)-m[i*n+k])*(right*(k==j)-m[k*n+j]);
    out[x]=value;
}
__global__ void final_product(const int64_t* m,const int64_t* first,int n,int last,int64_t expected,Stats* stats) {
    int x=blockIdx.x*blockDim.x+threadIdx.x;if(x>=n*n)return;
    int i=x/n,j=x%n;int64_t value=0,mutation=0;
    for(int k=0;k<n;++k){value+=first[i*n+k]*(last*(k==j)-m[k*n+j]);mutation+=first[i*n+k]*((last-1)*(k==j)-m[k*n+j]);}
    if(value!=expected)atomicAdd(&stats->bad,1u);
    if(mutation!=expected)atomicAdd(&stats->factor_controls,1u);
    if(n==165)atomicAdd(&stats->first_recovery_checks,1u);else atomicAdd(&stats->second_recovery_checks,1u);
}
}
int main(int argc,char** argv) {
    using namespace fermion_resolution;
    try {
        ck(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
        if(argc!=4)throw std::runtime_error("usage: finite_fermion BASIS GRAVPOL OUTPUT");
        auto read=[](const char* path,const char* magic,size_t offset,void* out,size_t size){
            std::ifstream f(path,std::ios::binary);char header[8];f.read(header,8);
            if(!f||std::string(header,8)!=magic)throw std::runtime_error("header");
            f.seekg(offset);f.read((char*)out,size);if(!f)throw std::runtime_error("read");};
        std::vector<int8_t> rh(12288);std::vector<Step> ph(55*55*32);
        read(argv[1],"H1760MJ1",16392,rh.data(),rh.size());
        read(argv[2],"GRAVPOL1",8,ph.data(),ph.size()*sizeof(Step));
        auto* raw=alloc<int8_t>(rh.size());auto* g=alloc<Step>(352);auto* gs=alloc<full_susy::Stats>(1);
        auto* p=alloc<Step>(ph.size());auto* s=alloc<Step>(MASKS*32);auto* stats=alloc<Stats>(1);
        auto* pairs=alloc<int>(55);auto* triples=alloc<int>(165);auto* quads=alloc<int>(330);auto* index=alloc<int>(2048);
        auto* edges=alloc<int>(44);auto* embedding=alloc<int8_t>(55*44);
        auto* scalar=alloc<int16_t>(55*55);auto* a=alloc<int64_t>(165*165);auto* a2=alloc<int64_t>(165*165);
        auto* b=alloc<int64_t>(330*330);auto* b2=alloc<int64_t>(330*330);
        ck(cudaMemcpy(raw,rh.data(),rh.size(),cudaMemcpyHostToDevice));
        ck(cudaMemcpy(p,ph.data(),ph.size()*sizeof(Step),cudaMemcpyHostToDevice));
        auto no_shared=[](auto k){cudaFuncAttributes a{};ck(cudaFuncGetAttributes(&a,k));if(a.sharedSizeBytes)throw std::runtime_error("unexpected shared memory");};
        no_shared(full_susy::steps);no_shared(rotations);no_shared(rotation_checks);no_shared(tuples);no_shared(index_pairs);
        no_shared(projector_join);no_shared(free_basis);no_shared(basis_checks);no_shared(first_kernel);no_shared(recovery_matrices);no_shared(product);no_shared(final_product);
        full_susy::steps<<<4,256>>>(raw,raw+11264,g,gs);
        rotations<<<MASKS*32/128,128>>>(g,s);rotation_checks<<<MASKS*32/128,128>>>(g,s,stats);
        tuples<<<16,128>>>(pairs,triples,quads,index);index_pairs<<<1,64>>>(pairs,index);
        projector_join<<<(55*55*32+127)/128,128>>>(p,s,pairs,scalar,stats);
        free_basis<<<1,1>>>(pairs,edges,embedding);
        basis_checks<<<(55*55+127)/128,128>>>(scalar,pairs,edges,embedding,stats);
        first_kernel<<<(55*11+127)/128,128>>>(scalar,pairs,triples,index,stats);
        recovery_matrices<<<(330*330+127)/128,128>>>(scalar,triples,quads,index,a,b,stats);
        product<<<(165*165+127)/128,128>>>(a,a2,165,270,130);
        final_product<<<(165*165+127)/128,128>>>(a,a2,165,22,4680,stats);
        product<<<(330*330+127)/128,128>>>(b,b2,330,660,576);
        final_product<<<(330*330+127)/128,128>>>(b,b2,330,180,0,stats);
        ck(cudaGetLastError());ck(cudaDeviceSynchronize());
        Stats value{};full_susy::Stats basis{};
        ck(cudaMemcpy(&value,stats,sizeof(value),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&basis,gs,sizeof(basis),cudaMemcpyDeviceToHost));
        bool pass=!value.bad&&!basis.bad&&value.rotation_checks==MASKS*32+11*(MASKS/2)*32&&value.basis_checks==55*44+55*55+11*44+44*44&&value.projector_checks==55*55*32&&value.first_kernel_checks==55*11&&
            value.first_recovery_checks==165*165&&value.second_recovery_checks==330*330&&value.factor_controls;
        printf("passed=%d bad=%u basis=%u rotations=%u projector=%u kernel=%u A=%u B=%u controls=%u\n",pass,value.bad,basis.bad,
               value.rotation_checks,value.projector_checks,value.first_kernel_checks,value.first_recovery_checks,value.second_recovery_checks,value.factor_controls);
        printf("basis_checks=%u\n",value.basis_checks);
        std::ofstream out(argv[3]);out<<"{\"schema\":\"fermion-finite-gauge-resolution-v1\",\"passed\":"<<(pass?"true":"false")
            <<",\"bad\":"<<value.bad<<",\"rotation_checks\":"<<value.rotation_checks<<",\"projector_checks\":"<<value.projector_checks
            <<",\"first_kernel_checks\":"<<value.first_kernel_checks<<",\"first_recovery_checks\":"<<value.first_recovery_checks
            <<",\"second_recovery_checks\":"<<value.second_recovery_checks<<",\"controls\":"<<value.factor_controls
            <<",\"basis_checks\":"<<value.basis_checks<<",\"shared_memory_kernels\":0}\n";out.close();
        std::ofstream payload(std::string(argv[3])+".bin",std::ios::binary);payload.write("FERMRES1",8);
        payload.write((char*)&value,sizeof(value));payload.write((char*)&basis,sizeof(basis));
        auto save=[&](auto* device,size_t count){using T=typename std::remove_pointer<decltype(device)>::type;std::vector<T> h(count);
            ck(cudaMemcpy(h.data(),device,count*sizeof(T),cudaMemcpyDeviceToHost));payload.write((char*)h.data(),count*sizeof(T));};
        save(g,352);save(s,MASKS*32);save(pairs,55);save(triples,165);save(quads,330);save(scalar,55*55);save(a,165*165);save(b,330*330);save(edges,44);save(embedding,55*44);
        payload.close();if(!out||!payload)throw std::runtime_error("write");ck(cudaDeviceReset());return pass?0:1;
    }catch(const std::exception& e){fprintf(stderr,"%s\n",e.what());return 1;}
}
