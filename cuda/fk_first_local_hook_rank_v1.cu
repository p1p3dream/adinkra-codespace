// Exact sampled hook residual and rank on the first local Riemann kernel.
// Input FKGRD201 contains literal integer coefficient rows A and rational basis N.
// The GPU evaluates A*N mod p, then finds a nonzero rank witness.
#include <cuda_runtime.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

static void check(cudaError_t code) {
    if (code != cudaSuccess) throw std::runtime_error(cudaGetErrorString(code));
}
struct Edge { int32_t source, coefficient; };
struct Basis { int32_t source, lane, numerator, denominator; };
static_assert(sizeof(Edge) == 8 && sizeof(Basis) == 16);
template<class T> struct Buffer {
    T* ptr = nullptr;
    size_t count;
    explicit Buffer(size_t n): count(n) { check(cudaMalloc(&ptr, n * sizeof(T))); }
    ~Buffer() { cudaFree(ptr); }
    void upload(const T* src) { check(cudaMemcpy(ptr, src, count * sizeof(T), cudaMemcpyHostToDevice)); }
    void download(T* dst) { check(cudaMemcpy(dst, ptr, count * sizeof(T), cudaMemcpyDeviceToHost)); }
    Buffer(const Buffer&) = delete;
};
template<class T> static bool read(std::ifstream& f, T* ptr, size_t n) {
    return bool(f.read(reinterpret_cast<char*>(ptr), n*sizeof(T)));
}
template<class T> static void write(std::ofstream& f, const T* ptr, size_t n) {
    f.write(reinterpret_cast<const char*>(ptr), n*sizeof(T));
    if (!f) throw std::runtime_error("witness write");
}
template<uint32_t P> __host__ __device__ uint32_t mod(int64_t a) {
    int64_t r = a % P;
    return uint32_t(r < 0 ? r + P : r);
}
template<uint32_t P> __host__ __device__ uint32_t multiply(uint32_t a, uint32_t b) {
    return uint64_t(a) * b % P;
}
template<uint32_t P> __host__ __device__ uint32_t inverse(uint32_t a) {
    uint32_t ans = 1;
    for (uint32_t n = P - 2; n; n >>= 1, a = multiply<P>(a, a))
        if (n & 1) ans = multiply<P>(ans, a);
    return ans;
}

template<uint32_t P>
__global__ void contract(const uint32_t* offsets, const Edge* edges, const uint32_t* basis,
                         uint32_t* out, int cols) {
    const int row = blockIdx.x;
    for (int col = threadIdx.x; col < cols; col += blockDim.x) {
        int64_t sum = 0;
        for (uint32_t j = offsets[row]; j < offsets[row + 1]; ++j) {
            const Edge e = edges[j];
            sum += int64_t(e.coefficient) * basis[e.source * cols + col];
        }
        out[row * cols + col] = mod<P>(sum);
    }
}
__global__ void pivot(const uint32_t* m, const uint8_t* used, int rows, int cols, int c, int* piv) {
    const int r = blockIdx.x * blockDim.x + threadIdx.x;
    if (r < rows && !used[r] && m[r*cols + c]) atomicMin(piv + c, r);
}
template<uint32_t P>
__global__ void normalize(uint32_t* m, uint8_t* used, int rows, int cols, int c, const int* piv) {
    const int r = piv[c];
    if (r == rows) return;
    __shared__ uint32_t factor;
    if (!threadIdx.x) {
        factor = inverse<P>(m[r*cols+c]);
        used[r] = 1;
    }
    __syncthreads();
    for (int j = c + threadIdx.x; j < cols; j += blockDim.x)
        m[r*cols+j] = multiply<P>(m[r*cols+j], factor);
}
template<uint32_t P>
__global__ void reduce(uint32_t* m, const uint8_t* used, int rows, int cols, int c, const int* piv) {
    const int r = blockIdx.x * (blockDim.x/32) + threadIdx.x/32;
    const int src = piv[c];
    if (r >= rows || src == rows || used[r]) return;
    const int lane = threadIdx.x % 32;
    uint32_t f = lane == 0 ? m[r*cols+c] : 0;
    f = __shfl_sync(0xffffffff, f, 0);
    if (!f) return;
    for (int j = c + lane; j < cols; j += 32) {
        uint32_t before = m[r*cols+j];
        uint32_t sub = multiply<P>(f, m[src*cols+j]);
        m[r*cols+j] = before >= sub ? before - sub : before + P - sub;
    }
}
__global__ void extract(const uint32_t* original, uint32_t* minor, const int* prs,
                        const int* pcs, int cols, int rank) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < rank * rank) minor[i] = original[prs[i/rank]*cols+pcs[i%rank]];
}

template<uint32_t P>
static void solve(const std::string& output, int sources, int cols, int rows,
                  const std::vector<uint32_t>& offsets, const std::vector<Edge>& edges,
                  const std::vector<Basis>& entries, int row_limit) {
    rows = std::min(row_limit, rows);
    std::vector<uint32_t> basis(size_t(sources)*cols);
    for (Basis t : entries) {
        const uint32_t den = mod<P>(t.denominator);
        if (den == 0) throw std::runtime_error("invalid modular denominator");
        auto& dst = basis[t.source*cols+t.lane];
        if (dst != 0) throw std::runtime_error("duplicate basis entry");
        dst = multiply<P>(mod<P>(t.numerator), inverse<P>(den));
    }
    const size_t cells = size_t(rows)*cols;
    Buffer<uint32_t> d_offsets(rows+1), d_basis(basis.size()), original(cells), m(cells);
    Buffer<Edge> d_edges(offsets[rows]);
    Buffer<uint8_t> used(rows);
    Buffer<int> d_piv(cols);
    std::vector<int> piv(cols, rows);
    d_offsets.upload(offsets.data());
    d_edges.upload(edges.data());
    d_basis.upload(basis.data());
    d_piv.upload(piv.data());
    check(cudaMemset(used.ptr, 0, rows));
    cudaEvent_t begin, mid, end;
    check(cudaEventCreate(&begin)); check(cudaEventCreate(&mid)); check(cudaEventCreate(&end));
    check(cudaEventRecord(begin));
    contract<P><<<rows, 256>>>(d_offsets.ptr, d_edges.ptr, d_basis.ptr, original.ptr, cols);
    check(cudaGetLastError());
    check(cudaEventRecord(mid));
    check(cudaMemcpyAsync(m.ptr, original.ptr, cells*sizeof(uint32_t), cudaMemcpyDeviceToDevice));
    for (int c = 0; c < cols; ++c) {
        pivot<<<(rows+255)/256,256>>>(m.ptr,used.ptr,rows,cols,c,d_piv.ptr);
        normalize<P><<<1,256>>>(m.ptr,used.ptr,rows,cols,c,d_piv.ptr);
        reduce<P><<<(rows+7)/8,256>>>(m.ptr,used.ptr,rows,cols,c,d_piv.ptr);
    }
    check(cudaGetLastError());
    check(cudaEventRecord(end));
    d_piv.download(piv.data());
    float contract_ms, rank_ms;
    check(cudaEventElapsedTime(&contract_ms,begin,mid));
    check(cudaEventElapsedTime(&rank_ms,mid,end));
    std::vector<int> rs, cs;
    for (int c=0;c<cols;++c) if (piv[c]!=rows) {
        rs.push_back(piv[c]); cs.push_back(c);
    }
    const int rank = rs.size();
    std::ofstream w(output, std::ios::binary);
    w.write("FKGRDM01",8);
    uint32_t head[]={P,uint32_t(rows),uint32_t(cols),uint32_t(rank)};
    write(w,head,4); write(w,rs.data(),rank); write(w,cs.data(),rank);
    if (rank) {
        Buffer<int> d_rs(rank), d_cs(rank);
        Buffer<uint32_t> d_minor(size_t(rank)*rank);
        std::vector<uint32_t> h_minor(size_t(rank)*rank);
        d_rs.upload(rs.data()); d_cs.upload(cs.data());
        extract<<<(rank*rank+255)/256,256>>>(original.ptr,d_minor.ptr,d_rs.ptr,d_cs.ptr,cols,rank);
        check(cudaGetLastError());
        d_minor.download(h_minor.data());
        write(w,h_minor.data(),h_minor.size());
    }
    std::cout << "prime=" << P << " rows=" << rows << " cols=" << cols << " rank=" << rank
              << " contract_ms=" << contract_ms << " rank_ms=" << rank_ms << '\n';
    check(cudaEventDestroy(begin)); check(cudaEventDestroy(mid)); check(cudaEventDestroy(end));
}
int main(int argc, char** argv) try {
    if (argc != 4 && argc != 5) throw std::runtime_error("usage: INPUT PRIME WITNESS [ROW_LIMIT]");
    check(cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync));
    std::ifstream f(argv[1],std::ios::binary);
    char magic[8]; uint32_t n[5];
    if (!read(f,magic,8) || std::string(magic,8)!="FKGRD201" || !read(f,n,5))
        throw std::runtime_error("header");
    const int sources=n[0], cols=n[1], rows=n[2];
    if (sources!=10240 || cols<1 || cols>1024 || rows<1 || rows>10240 || n[3]>20000000 || n[4]>300000)
        throw std::runtime_error("shape");
    int row_limit = argc == 5 ? std::stoi(argv[4]) : rows;
    if (row_limit < 1 || row_limit > rows) throw std::runtime_error("row limit");
    std::vector<uint32_t> offsets(rows+1);
    std::vector<Edge> edges(n[3]);
    std::vector<Basis> basis(n[4]);
    if(!read(f,offsets.data(),offsets.size()) || !read(f,edges.data(),n[3]) ||
       !read(f,basis.data(),n[4]) || f.peek()!=EOF) throw std::runtime_error("payload");
    if(offsets.front()!=0 || offsets.back()!=edges.size() || !std::is_sorted(offsets.begin(),offsets.end()))
        throw std::runtime_error("offsets");
    for(int r=0;r<rows;++r) {
        uint64_t bound=0;
        int prev=-1;
        for(uint32_t j=offsets[r];j<offsets[r+1];++j) {
            Edge e=edges[j];
            if(e.source<=prev || e.source>=sources || !e.coefficient) throw std::runtime_error("edge");
            prev=e.source;
            bound+=uint64_t(e.coefficient < 0 ? -int64_t(e.coefficient) : e.coefficient);
        }
        if (bound>uint64_t(std::numeric_limits<int64_t>::max())/1073741783)
            throw std::runtime_error("signed accumulation overflow bound");
    }
    for(Basis t:basis)
        if(t.source<0 || t.source>=sources || t.lane<0 || t.lane>=cols || t.denominator<1 || !t.numerator)
            throw std::runtime_error("basis");
    const uint32_t prime=std::stoul(argv[2]);
    switch(prime) {
    case 1073741783: solve<1073741783>(argv[3],sources,cols,rows,offsets,edges,basis,row_limit); break;
    case 1073741723: solve<1073741723>(argv[3],sources,cols,rows,offsets,edges,basis,row_limit); break;
    case 1073741719: solve<1073741719>(argv[3],sources,cols,rows,offsets,edges,basis,row_limit); break;
    default: throw std::runtime_error("unsupported prime");
    }
    return 0;
} catch(const std::exception& e) { std::cerr<<e.what()<<'\n'; return 1; }
