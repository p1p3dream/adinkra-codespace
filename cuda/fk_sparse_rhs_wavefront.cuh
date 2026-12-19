// Included by the exact F257 workspace, after the scalar packet I/O helpers.
__global__ void wave_forward(const Pair* b,Pair* raw,Pair* scaled,
    const uint32_t* ptr,const uint32_t* entries,const uint32_t* rows,const uint16_t* scale,
    const uint32_t* ids,uint32_t start,uint32_t count) {
    const uint32_t k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=count)return;
    const uint32_t r=ids?ids[start+k]:start+k;
    auto v=b[rows[r]];
    uint64_t x=v.x,y=v.y;
    for(uint32_t j=ptr[r];j<ptr[r+1];++j) {
        auto e=entries[j]; auto z=raw[e>>9]; auto a=e&511u;
        x+=a*z.x;y+=a*z.y;
    }
    const auto a=x%P,c=y%P;
    raw[r]=make_ushort2(a,c);
    scaled[r]=make_ushort2(a*scale[r]%P,c*scale[r]%P);
}
__device__ uint32_t wave_hash(uint32_t x) {
    x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;return x^(x>>16);
}
__global__ void wave_sketch(const Pair* tail,uint2* sum,uint32_t count,uint32_t m,uint32_t seed) {
    uint32_t r=blockIdx.x*blockDim.x+threadIdx.x;
    if(r>=count)return;
    auto a=tail[r];
    for(uint32_t i=0;i<4;++i) {
        auto h=wave_hash(r^wave_hash(seed+i));
        auto q=1+(wave_hash(h^0x9e3779b9u)&255u);
        auto pos=h%m;
        atomicAdd(&sum[pos].x,(q*a.x)%P);
        atomicAdd(&sum[pos].y,(q*a.y)%P);
    }
}
__global__ void wave_sketch_fold(const uint2* sum,Pair* result,uint32_t m) {
    uint32_t r=blockIdx.x*blockDim.x+threadIdx.x;
    if(r<m)result[r]=make_ushort2(sum[r].x%P,sum[r].y%P);
}
__global__ void wave_free(Pair* x,const Pair* v,const uint32_t* ids,uint32_t count) {
    uint32_t r=blockIdx.x*blockDim.x+threadIdx.x;
    if(r<count)x[ids[r]]=v[r];
}
__global__ void wave_backward(const Pair* b,Pair* x,const uint32_t* ptr,const uint32_t* entries,
    const uint32_t* variables,const uint32_t* ids,uint32_t begin,uint32_t count) {
    uint32_t k=blockIdx.x*blockDim.x+threadIdx.x;
    if(k>=count)return;
    const uint32_t r=ids[begin+k];
    uint64_t s=0,t=0;
    for(uint32_t j=ptr[r];j<ptr[r+1];++j) {
        auto e=entries[j];auto z=x[e>>9];auto a=e&511u;
        s+=a*z.x;t+=a*z.y;
    }
    auto z=b[r];
    x[variables[r]]=make_ushort2((z.x+P-s%P)%P,(z.y+P-t%P)%P);
}

struct SparseWave {
    uint32_t m,n,r,t,seed;
    uint32_t *fp,*fe,*rows,*fi,*bp,*be,*vars,*free,*bi;
    uint16_t* scale;
    Pair *input,*raw,*scaled,*x;
    uint2* sum;
    std::vector<uint32_t> fl,bl;
    std::vector<void*> allocations;

    template<class V> V* buffer(size_t count) {
        V *p=nullptr;
        if(count) {
            CUDA(cudaMalloc(&p,count*sizeof(V)));
            allocations.push_back(p);
        }
        return p;
    }
    template<class V> V* load_device(std::ifstream& f,size_t count) {
        V* p=buffer<V>(count);
        if(count) {
            std::vector<V> a(count);
            read(f,a.data(),count);
            CUDA(cudaMemcpy(p,a.data(),count*sizeof(V),cudaMemcpyHostToDevice));
        }
        return p;
    }
    SparseWave(const char* file,uint32_t sketch_rows,uint32_t sketch_cols,uint32_t seed_arg):seed(seed_arg) {
        std::ifstream f(file,std::ios::binary);magic(f,"FKWAVE01");
        uint32_t h[9];read(f,h,9);
        m=h[1];n=h[2];r=h[3];t=h[4];
        if(h[0]!=P||!m||!n||!r||r>std::min(m,n)||!t||t>m-r||sketch_cols>n-r||
            !sketch_rows||uint64_t(t)*4*(P-1)>UINT32_MAX||seed>UINT32_MAX-3||
            h[7]<2||h[8]<2||h[7]>r+1||h[8]>r+1||n>=1u<<23)
            throw std::runtime_error("invalid dependency wave shape");
        size_t available,total; CUDA(cudaMemGetInfo(&available,&total));
        size_t need=sizeof(uint32_t)*(size_t(h[5])+h[6]+5*size_t(r)+2*size_t(t)+n+2)
            +sizeof(uint16_t)*(size_t(r)+t)+sizeof(Pair)*(size_t(m)+2*size_t(r+t)+n)+sizeof(uint2)*sketch_rows;
        if(available<need+(256ull<<20))throw std::runtime_error("insufficient wavefront device capacity");
        fp=load_device<uint32_t>(f,r+t+1);fe=load_device<uint32_t>(f,h[5]);
        rows=load_device<uint32_t>(f,r+t);scale=load_device<uint16_t>(f,r+t);
        fl.resize(h[7]);read(f,fl.data(),fl.size());fi=load_device<uint32_t>(f,r);
        bp=load_device<uint32_t>(f,r+1);be=load_device<uint32_t>(f,h[6]);
        vars=load_device<uint32_t>(f,r);free=load_device<uint32_t>(f,n-r);
        bl.resize(h[8]);read(f,bl.data(),bl.size());bi=load_device<uint32_t>(f,r);
        if(f.peek()!=EOF)throw std::runtime_error("trailing wavefront packet");
        for(auto p:{&fl,&bl})
            if(p->front()!=0||p->back()!=r||!std::is_sorted(p->begin(),p->end()))
                throw std::runtime_error("invalid wavefront schedule");
        input=buffer<Pair>(m);raw=buffer<Pair>(r+t);scaled=buffer<Pair>(r+t);
        x=buffer<Pair>(n);sum=buffer<uint2>(sketch_rows);
    }
    ~SparseWave(){for(auto p:allocations)cudaFree(p);}
    void forwards(const Pair* rhs,Pair* dst,uint32_t sketched) {
        CUDA(cudaMemcpy(input,rhs,m*sizeof(Pair),cudaMemcpyHostToDevice));
        for(size_t j=0;j+1<fl.size();++j) {
            uint32_t k=fl[j+1]-fl[j];
            if(k)wave_forward<<<(k+T-1)/T,T>>>(input,raw,scaled,fp,fe,rows,scale,fi,fl[j],k);
        }
        wave_forward<<<(t+T-1)/T,T>>>(input,raw,scaled,fp,fe,rows,scale,nullptr,r,t);
        CUDA(cudaMemset(sum,0,sketched*sizeof(uint2)));
        wave_sketch<<<(t+T-1)/T,T>>>(scaled+r,sum,t,sketched,seed);
        wave_sketch_fold<<<(sketched+T-1)/T,T>>>(sum,dst,sketched);
        CUDA(cudaGetLastError());
    }
    void backwards(const Pair* free_values,uint32_t cols,Pair* out) {
        CUDA(cudaMemset(x,0,n*sizeof(Pair)));
        if(cols)wave_free<<<(cols+T-1)/T,T>>>(x,free_values,free,cols);
        for(size_t j=0;j+1<bl.size();++j) {
            uint32_t k=bl[j+1]-bl[j];
            if(k)wave_backward<<<(k+T-1)/T,T>>>(scaled,x,bp,be,vars,bi,bl[j],k);
        }
        CUDA(cudaGetLastError());CUDA(cudaMemcpy(out,x,n*sizeof(Pair),cudaMemcpyDeviceToHost));
    }
};
