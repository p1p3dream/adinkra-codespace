#include <cuda_runtime.h>
#include <cub/cub.cuh>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <unistd.h>

namespace {

constexpr uint32_t WIDTH = 32;
constexpr uint32_t PRIME_LANES = 9;
constexpr uint32_t ACTIVE_LANES = 27;
constexpr uint32_t MAX_NULLITY = 7;
constexpr uint32_t THREADS = 256;
constexpr uint32_t PARTS = 256;
constexpr uint32_t SIGN_BIT = 0x80000000u;
constexpr uint32_t INDEX_MASK = 0x7fffffffu;
constexpr uint32_t ACTIVE = 0;
constexpr uint32_t CONVERGED = 1;
constexpr uint32_t BROKEN = 2;
constexpr uint32_t PRIMES[3] = {1073741783u, 1073741723u, 1073741719u};
constexpr uint64_t MUS[3] = {17179869840ull, 17179870800ull, 17179870864ull};
constexpr char MATRIX_MAGIC[8] = {'A','D','Q','2','E','X','T','1'};
constexpr char OUTPUT_MAGIC[8] = {'A','D','Q','2','K','E','R','1'};

struct MatrixHeader {
  char magic[8];
  uint32_t version, degree, columns, rows, nonzeros, nullity;
  char label[8];
  uint32_t blocks[5];
  uint32_t primes[3];
  uint64_t basis_ms_x1000, raising_ms_x1000, peak_bytes;
};
static_assert(sizeof(MatrixHeader) == 96);

struct Matrix {
  MatrixHeader header{};
  std::vector<uint32_t> source_masks;
  std::vector<uint32_t> csr_offsets;
  std::vector<uint32_t> csr_entries;
  std::vector<int8_t> csr_signs;
  std::vector<uint32_t> packed_entries;
  std::vector<uint32_t> csc_offsets;
  std::vector<uint32_t> csc_rows;
  std::vector<int8_t> csc_signs;
};

uint64_t fnv_update(uint64_t digest, const void* pointer, size_t bytes) {
  const auto* data = static_cast<const uint8_t*>(pointer);
  for (size_t index = 0; index < bytes; ++index) {
    digest ^= data[index];
    digest *= 0x100000001b3ull;
  }
  return digest;
}

uint64_t matrix_fingerprint(const Matrix& matrix) {
  uint64_t digest = 0xcbf29ce484222325ull;
  digest = fnv_update(digest, &matrix.header, sizeof(matrix.header));
  digest = fnv_update(digest, matrix.source_masks.data(), matrix.source_masks.size() * 4);
  digest = fnv_update(digest, matrix.csr_offsets.data(), matrix.csr_offsets.size() * 4);
  digest = fnv_update(digest, matrix.csr_entries.data(), matrix.csr_entries.size() * 4);
  digest = fnv_update(digest, matrix.csr_signs.data(), matrix.csr_signs.size());
  return digest;
}

template <typename T>
void read_exact(std::ifstream& input, std::vector<T>& values, size_t count) {
  values.resize(count);
  input.read(reinterpret_cast<char*>(values.data()), std::streamsize(count * sizeof(T)));
  if (!input) throw std::runtime_error("truncated matrix input");
}

Matrix read_matrix(const std::string& path) {
  std::ifstream input(path, std::ios::binary);
  if (!input) throw std::runtime_error("cannot open level16 exterior matrix input");
  Matrix matrix;
  input.read(reinterpret_cast<char*>(&matrix.header), sizeof(matrix.header));
  const bool accepted_magic =
      std::memcmp(matrix.header.magic, MATRIX_MAGIC, 8) == 0 ||
      std::memcmp(matrix.header.magic, "ADQ1EXT1", 8) == 0;
  if (!input || !accepted_magic ||
      matrix.header.version != 2 || matrix.header.degree != 16 ||
      matrix.header.nullity < 1 || matrix.header.nullity > 7 ||
      matrix.header.columns >= INDEX_MASK) {
    throw std::runtime_error("matrix header is not a level16 exterior system");
  }
  uint64_t block_rows=0; for(uint32_t x:matrix.header.blocks) block_rows+=x;
  if(block_rows!=matrix.header.rows || matrix.header.primes[0]!=PRIMES[0] ||
     matrix.header.primes[1]!=PRIMES[1] || matrix.header.primes[2]!=PRIMES[2])
    throw std::runtime_error("level16 exterior header shape/prime drift");
  read_exact(input, matrix.source_masks, matrix.header.columns);
  input.seekg(std::streamoff(matrix.header.rows)*4, std::ios::cur); // device-built raised masks
  read_exact(input, matrix.csr_offsets, size_t(matrix.header.rows) + 1);
  read_exact(input, matrix.packed_entries, matrix.header.nonzeros);
  const auto& packed = matrix.packed_entries;
  matrix.csr_entries.resize(packed.size()); matrix.csr_signs.resize(packed.size());
  for(size_t i=0;i<packed.size();++i){matrix.csr_entries[i]=packed[i]&INDEX_MASK;matrix.csr_signs[i]=(packed[i]&SIGN_BIT)?-1:1;}
  if (input.peek() != std::ifstream::traits_type::eof()) throw std::runtime_error("matrix input has trailing bytes");
  if (matrix.csr_offsets.front()!=0 || matrix.csr_offsets.back()!=matrix.header.nonzeros)
    throw std::runtime_error("matrix CSR offsets are invalid");
  return matrix;
}

void cuda_check(cudaError_t error, const char* operation) {
  if (error != cudaSuccess) throw std::runtime_error(std::string(operation) + ": " + cudaGetErrorString(error));
}

template <typename T>
T* device_allocate(size_t count) {
  T* result = nullptr;
  cuda_check(cudaMalloc(reinterpret_cast<void**>(&result), std::max<size_t>(count, 1) * sizeof(T)), "cudaMalloc");
  return result;
}

__host__ __device__ __forceinline__ uint32_t lane_prime(uint32_t lane) {
  const uint32_t slot = lane < ACTIVE_LANES ? lane / 9u : 0u;
  return slot == 0 ? 1073741783u : (slot == 1 ? 1073741723u : 1073741719u);
}

__host__ __device__ __forceinline__ uint32_t prime_at(uint32_t slot) {
  return slot == 0 ? 1073741783u :
         (slot == 1 ? 1073741723u : 1073741719u);
}

__host__ __device__ __forceinline__ bool lane_is_active(uint32_t lane, uint32_t nullity) {
  if (lane >= ACTIVE_LANES || nullity == 0 || nullity > MAX_NULLITY) return false;
  const uint32_t used_per_prime = (PRIME_LANES / nullity) * nullity;
  return lane % PRIME_LANES < used_per_prime;
}

__host__ __device__ __forceinline__ uint32_t lane_border_base(
    uint32_t lane, uint32_t nullity) {
  const uint32_t prime_base = (lane / PRIME_LANES) * PRIME_LANES;
  const uint32_t local = lane % PRIME_LANES;
  return prime_base + (local / nullity) * nullity;
}

__host__ __device__ __forceinline__ uint64_t lane_mu(uint32_t lane) {
  const uint32_t slot = lane < ACTIVE_LANES ? lane / 9u : 0u;
  return slot == 0 ? 17179869840ull : (slot == 1 ? 17179870800ull : 17179870864ull);
}

__device__ __forceinline__ uint32_t reduce_lane(uint64_t value, uint32_t lane) {
  const uint64_t prime = lane_prime(lane);
  uint64_t quotient = __umul64hi(value, lane_mu(lane));
  uint64_t residual = value - quotient * prime;
  while (residual >= prime) residual -= prime;
  return static_cast<uint32_t>(residual);
}

__device__ __forceinline__ uint32_t add_lane(uint32_t a, uint32_t b, uint32_t lane) {
  const uint32_t p = lane_prime(lane);
  const uint64_t sum = uint64_t(a) + b;
  return uint32_t(sum >= p ? sum - p : sum);
}

__device__ __forceinline__ uint32_t sub_lane(uint32_t a, uint32_t b, uint32_t lane) {
  const uint32_t p = lane_prime(lane);
  return a >= b ? a - b : uint32_t(uint64_t(a) + p - b);
}

__device__ __forceinline__ uint32_t mul_lane(uint32_t a, uint32_t b, uint32_t lane) {
  return reduce_lane(uint64_t(a) * b, lane);
}

__device__ uint32_t inv_lane(uint32_t value, uint32_t lane) {
  uint32_t result = 1, base = value, exponent = lane_prime(lane) - 2;
  while (exponent) {
    if (exponent & 1u) result = mul_lane(result, base, lane);
    base = mul_lane(base, base, lane);
    exponent >>= 1;
  }
  return result;
}

__global__ void csr_d_block(
    uint32_t rows, const uint32_t* offsets, const uint32_t* entries,
    const uint32_t* diagonal, const uint32_t* input, uint32_t* output) {
  const uint32_t warps = blockDim.x / WIDTH;
  const uint32_t row = blockIdx.x * warps + threadIdx.x / WIDTH;
  const uint32_t lane = threadIdx.x & 31u;
  if (row >= rows) return;
  uint64_t accumulator = 0;
  const uint32_t prime = lane_prime(lane);
  for (uint32_t at = offsets[row]; at < offsets[row + 1]; ++at) {
    const uint32_t packed = entries[at];
    const uint32_t value = input[size_t(packed & INDEX_MASK) * WIDTH + lane];
    accumulator += (packed & SIGN_BIT) ? prime - value : value;
  }
  const uint32_t value = reduce_lane(accumulator, lane);
  output[size_t(row) * WIDTH + lane] = mul_lane(value, diagonal[row] % prime, lane);
}

__global__ void csc_block(
    uint32_t columns, const uint32_t* offsets, const uint32_t* entries,
    const uint32_t* input, uint32_t* output) {
  const uint32_t warps = blockDim.x / WIDTH;
  const uint32_t column = blockIdx.x * warps + threadIdx.x / WIDTH;
  const uint32_t lane = threadIdx.x & 31u;
  if (column >= columns) return;
  uint64_t accumulator = 0;
  const uint32_t prime = lane_prime(lane);
  for (uint32_t at = offsets[column]; at < offsets[column + 1]; ++at) {
    const uint32_t packed = entries[at];
    const uint32_t value = input[size_t(packed & INDEX_MASK) * WIDTH + lane];
    accumulator += (packed & SIGN_BIT) ? prime - value : value;
  }
  output[size_t(column) * WIDTH + lane] = reduce_lane(accumulator, lane);
}

__global__ void direction_partials(
    uint32_t coordinates, uint32_t nullity,
    const uint32_t* status, const uint32_t* border,
    const uint32_t* p, const uint32_t* bp, uint32_t* partials) {
  const uint32_t lane = threadIdx.x & 31u;
  const uint32_t warp = threadIdx.x / WIDTH;
  const uint32_t warps = blockDim.x / WIDTH;
  const uint32_t part = blockIdx.x;
  uint64_t sums[MAX_NULLITY + 1] = {};
  if (status[lane] == ACTIVE) {
    const uint32_t base = lane_border_base(lane, nullity);
    for (uint32_t coordinate = part * warps + warp; coordinate < coordinates;
         coordinate += PARTS * warps) {
      const size_t lane_index = size_t(coordinate) * WIDTH + lane;
      const uint32_t pv = p[lane_index];
      for (uint32_t k = 0; k < nullity; ++k)
        sums[k] += mul_lane(border[size_t(coordinate) * WIDTH + base + k], pv, lane);
      sums[nullity] += mul_lane(pv, bp[lane_index], lane);
    }
  }
  __shared__ uint64_t shared[MAX_NULLITY + 1][THREADS];
  for (uint32_t k = 0; k <= nullity; ++k) shared[k][threadIdx.x] = sums[k];
  __syncthreads();
  if (warp == 0) {
    for (uint32_t k = 0; k <= nullity; ++k) {
      uint64_t sum = 0;
      for (uint32_t w = 0; w < warps; ++w) sum += shared[k][w * WIDTH + lane];
      partials[(k * WIDTH + lane) * PARTS + part] =
          status[lane] == ACTIVE ? reduce_lane(sum, lane) : 0;
    }
  }
}

__global__ void finish_direction(
    uint32_t nullity, uint32_t* status, const uint32_t* rr, uint32_t* sigma,
    uint32_t* alpha, uint32_t* lane_steps, const uint32_t* partials) {
  const uint32_t lane = threadIdx.x;
  if (lane >= WIDTH || status[lane] != ACTIVE) return;
  uint32_t sums[MAX_NULLITY + 1] = {};
  for (uint32_t part = 0; part < PARTS; ++part)
    for (uint32_t k = 0; k <= nullity; ++k)
      sums[k] = add_lane(sums[k], partials[(k * WIDTH + lane) * PARTS + part], lane);
  uint32_t pcp = sums[nullity];
  for (uint32_t k = 0; k < nullity; ++k) {
    sigma[lane * MAX_NULLITY + k] = sums[k];
    pcp = add_lane(pcp, mul_lane(sums[k], sums[k], lane), lane);
  }
  if (rr[lane] == 0 || pcp == 0) {
    status[lane] = BROKEN;
    alpha[lane] = 0;
    return;
  }
  alpha[lane] = mul_lane(rr[lane], inv_lane(pcp, lane), lane);
}

__global__ void update_xr(
    size_t count, uint32_t nullity, const uint32_t* status, const uint32_t* sigma,
    const uint32_t* alpha, const uint32_t* border, uint32_t* x,
    uint32_t* r, const uint32_t* p, const uint32_t* bp) {
  const size_t index = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (index >= count) return;
  const uint32_t lane = index & 31u;
  if (status[lane] != ACTIVE) return;
  const uint32_t coordinate = uint32_t(index / WIDTH);
  const uint32_t base = lane_border_base(lane, nullity);
  uint32_t cp = bp[index];
  for (uint32_t k = 0; k < nullity; ++k)
    cp = add_lane(cp, mul_lane(border[size_t(coordinate) * WIDTH + base + k],
                              sigma[lane * MAX_NULLITY + k], lane), lane);
  x[index] = add_lane(x[index], mul_lane(alpha[lane], p[index], lane), lane);
  r[index] = sub_lane(r[index], mul_lane(alpha[lane], cp, lane), lane);
}

__global__ void residual_partials(
    uint32_t coordinates, const uint32_t* status, const uint32_t* r,
    uint32_t* partials) {
  const uint32_t lane = threadIdx.x & 31u;
  const uint32_t warp = threadIdx.x / WIDTH;
  const uint32_t warps = blockDim.x / WIDTH;
  const uint32_t part = blockIdx.x;
  uint64_t squared = 0;
  uint32_t nonzero = 0;
  if (status[lane] == ACTIVE) {
    for (uint32_t coordinate = part * warps + warp; coordinate < coordinates;
         coordinate += PARTS * warps) {
      const uint32_t value = r[size_t(coordinate) * WIDTH + lane];
      squared += mul_lane(value, value, lane);
      nonzero |= value;
    }
  }
  __shared__ uint64_t shared_squared[THREADS];
  __shared__ uint32_t shared_nonzero[THREADS];
  shared_squared[threadIdx.x] = squared;
  shared_nonzero[threadIdx.x] = nonzero;
  __syncthreads();
  if (warp == 0) {
    uint64_t sum = 0;
    uint32_t any = 0;
    for (uint32_t w = 0; w < warps; ++w) {
      sum += shared_squared[w * WIDTH + lane];
      any |= shared_nonzero[w * WIDTH + lane];
    }
    partials[lane * PARTS + part] = status[lane] == ACTIVE ? reduce_lane(sum, lane) : 0;
    partials[WIDTH * PARTS + lane * PARTS + part] = any;
  }
}

__global__ void finish_residual(
    uint32_t* status, uint32_t* rr, uint32_t* beta,
    uint32_t* lane_steps, const uint32_t* partials) {
  const uint32_t lane = threadIdx.x;
  if (lane >= WIDTH || status[lane] != ACTIVE) return;
  uint32_t next = 0, any = 0;
  for (uint32_t part = 0; part < PARTS; ++part) {
    next = add_lane(next, partials[lane * PARTS + part], lane);
    any |= partials[WIDTH * PARTS + lane * PARTS + part];
  }
  ++lane_steps[lane];
  if (any == 0) {
    status[lane] = CONVERGED;
    rr[lane] = 0;
    beta[lane] = 0;
  } else if (next == 0) {
    status[lane] = BROKEN;
    rr[lane] = 0;
    beta[lane] = 0;
  } else {
    beta[lane] = mul_lane(next, inv_lane(rr[lane], lane), lane);
    rr[lane] = next;
  }
}

__global__ void update_p(
    size_t count, const uint32_t* status, const uint32_t* beta,
    const uint32_t* r, uint32_t* p) {
  const size_t index = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (index >= count) return;
  const uint32_t lane = index & 31u;
  if (status[lane] == ACTIVE)
    p[index] = add_lane(r[index], mul_lane(beta[lane], p[index], lane), lane);
}

struct DeviceState {
  uint32_t *csr_offsets{}, *csr_entries{}, *csc_offsets{}, *csc_entries{}, *diagonal{};
  uint32_t *row_block{}, *bp{}, *border{}, *x{}, *r{}, *p{};
  uint32_t *status{}, *rr{}, *sigma{}, *alpha{}, *beta{}, *steps{}, *partials{};
  size_t resident_bytes{};
};

void release(DeviceState& d) {
  cudaFree(d.partials); cudaFree(d.steps); cudaFree(d.beta); cudaFree(d.alpha);
  cudaFree(d.sigma); cudaFree(d.rr); cudaFree(d.status); cudaFree(d.p);
  cudaFree(d.r); cudaFree(d.x); cudaFree(d.border); cudaFree(d.bp);
  cudaFree(d.row_block); cudaFree(d.diagonal); cudaFree(d.csc_entries);
  cudaFree(d.csc_offsets); cudaFree(d.csr_entries); cudaFree(d.csr_offsets);
}

__global__ void csr_to_keys(uint32_t nnz, uint32_t rows, const uint32_t* offsets,
    const uint32_t* packed, uint64_t* keys, uint32_t* values) {
  uint32_t i=blockIdx.x*blockDim.x+threadIdx.x; if(i>=nnz)return;
  uint32_t l=0,r=rows; while(l<r){uint32_t m=l+(r-l)/2;if(offsets[m+1]<=i)l=m+1;else r=m;}
  uint32_t col=packed[i]&INDEX_MASK; keys[i]=(uint64_t(col)<<32)|l;
  values[i]=l|(packed[i]&SIGN_BIT);
}
__global__ void count_csc(uint32_t nnz,const uint64_t* keys,uint32_t* counts){uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i<nnz)atomicAdd(counts+uint32_t(keys[i]>>32),1u);}
__global__ void copy_csc(uint32_t nnz,const uint32_t* values,uint32_t* out){uint32_t i=blockIdx.x*blockDim.x+threadIdx.x;if(i<nnz)out[i]=values[i];}
__device__ uint64_t device_mix64(uint64_t value) {
  value += 0x9e3779b97f4a7c15ull;
  value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ull;
  value = (value ^ (value >> 27)) * 0x94d049bb133111ebull;
  return value ^ (value >> 31);
}
__global__ void fill_diagonal(uint32_t rows, uint32_t *diagonal) {
  uint32_t row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row < rows)
    diagonal[row] = uint32_t(device_mix64(0x6431375f30303101ull + row) %
                             (1073741719u - 1)) + 1;
}
__global__ void fill_border(uint32_t columns, uint32_t nullity,
                            uint32_t *border, uint32_t *x, uint32_t *r,
                            uint32_t *p) {
  uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t count = uint64_t(columns) * WIDTH;
  if (index >= count) return;
  uint32_t lane = index & 31u;
  uint32_t value = 0;
  if (lane_is_active(lane, nullity))
    value = uint32_t(device_mix64(0x6c31375f30303101ull + index) %
                     lane_prime(lane));
  border[index] = value;
  x[index] = 0;
  r[index] = value;
  p[index] = value;
}
__global__ void finish_initial_state(uint32_t columns, uint32_t nullity,
                                     const uint32_t *border,
                                     uint32_t *status, uint32_t *rr,
                                     uint32_t *steps) {
  uint32_t lane = threadIdx.x;
  if (lane >= WIDTH) return;
  steps[lane] = 0;
  if (!lane_is_active(lane, nullity)) {
    status[lane] = BROKEN;
    rr[lane] = 0;
    return;
  }
  uint32_t sum = 0;
  for (uint32_t coordinate = 0; coordinate < columns; ++coordinate) {
    uint32_t value = border[uint64_t(coordinate) * WIDTH + lane];
    sum = add_lane(sum, mul_lane(value, value, lane), lane);
  }
  rr[lane] = sum;
  status[lane] = sum ? ACTIVE : BROKEN;
}
__global__ void verify_csc_transcript(uint32_t nnz, uint32_t columns,
                                      const uint64_t *keys,
                                      const uint32_t *values,
                                      const uint32_t *offsets,
                                      const uint32_t *entries,
                                      uint32_t *invalid) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nnz) return;
  uint32_t column = uint32_t(keys[i] >> 32);
  if (column >= columns || values[i] != entries[i] ||
      i < offsets[column] || i >= offsets[column + 1] ||
      (i && keys[i] < keys[i - 1]))
    atomicAdd(invalid, 1u);
}

void upload_matrix(const Matrix& matrix, DeviceState& d) {
  const auto& csr=matrix.packed_entries;
  const size_t cols=size_t(matrix.header.columns)*WIDTH, rows=size_t(matrix.header.rows)*WIDTH;
#define ALLOC(field,count) do { d.field=device_allocate<uint32_t>(count); d.resident_bytes+=size_t(count)*4; } while(0)
  ALLOC(csr_offsets,matrix.csr_offsets.size()); ALLOC(csr_entries,csr.size());
  ALLOC(csc_offsets,size_t(matrix.header.columns)+1); ALLOC(csc_entries,csr.size());
  ALLOC(diagonal,matrix.header.rows); ALLOC(row_block,rows); ALLOC(bp,cols);
  ALLOC(border,cols); ALLOC(x,cols); ALLOC(r,cols); ALLOC(p,cols);
  ALLOC(status,WIDTH); ALLOC(rr,WIDTH); ALLOC(sigma,WIDTH*MAX_NULLITY);
  ALLOC(alpha,WIDTH); ALLOC(beta,WIDTH); ALLOC(steps,WIDTH);
  ALLOC(partials,(MAX_NULLITY+1)*WIDTH*PARTS);
#undef ALLOC
  cuda_check(cudaMemcpy(d.csr_offsets,matrix.csr_offsets.data(),matrix.csr_offsets.size()*4,cudaMemcpyHostToDevice),"upload CSR offsets");
  cuda_check(cudaMemcpy(d.csr_entries,csr.data(),csr.size()*4,cudaMemcpyHostToDevice),"upload CSR entries");
    uint64_t *keys0=device_allocate<uint64_t>(csr.size()),*keys1=device_allocate<uint64_t>(csr.size());
  uint32_t *vals0=device_allocate<uint32_t>(csr.size()),*vals1=device_allocate<uint32_t>(csr.size()),*counts=device_allocate<uint32_t>(matrix.header.columns);
  cuda_check(cudaMemset(counts,0,size_t(matrix.header.columns)*4),"zero CSC counts");
  csr_to_keys<<<(csr.size()+THREADS-1)/THREADS,THREADS>>>(csr.size(),matrix.header.rows,d.csr_offsets,d.csr_entries,keys0,vals0);
  size_t temp_bytes=0; cub::DeviceRadixSort::SortPairs(nullptr,temp_bytes,keys0,keys1,vals0,vals1,csr.size());
  void* temp=device_allocate<uint8_t>(temp_bytes); cub::DeviceRadixSort::SortPairs(temp,temp_bytes,keys0,keys1,vals0,vals1,csr.size());
  count_csc<<<(csr.size()+THREADS-1)/THREADS,THREADS>>>(csr.size(),keys1,counts);
  size_t scan_bytes=0; cub::DeviceScan::ExclusiveSum(nullptr,scan_bytes,counts,d.csc_offsets,matrix.header.columns);
  if(scan_bytes>temp_bytes){cudaFree(temp);temp=device_allocate<uint8_t>(scan_bytes);}
  cub::DeviceScan::ExclusiveSum(temp,scan_bytes,counts,d.csc_offsets,matrix.header.columns);
  uint32_t nnz=matrix.header.nonzeros; cuda_check(cudaMemcpy(d.csc_offsets+matrix.header.columns,&nnz,4,cudaMemcpyHostToDevice),"set CSC terminal");
  copy_csc<<<(csr.size()+THREADS-1)/THREADS,THREADS>>>(csr.size(),vals1,d.csc_entries);
  uint32_t *invalid=device_allocate<uint32_t>(1);cuda_check(cudaMemset(invalid,0,4),"clear CSC transcript receipt");
  verify_csc_transcript<<<(csr.size()+THREADS-1)/THREADS,THREADS>>>(csr.size(),matrix.header.columns,keys1,vals1,d.csc_offsets,d.csc_entries,invalid);
  uint32_t host_invalid=0;cuda_check(cudaMemcpy(&host_invalid,invalid,4,cudaMemcpyDeviceToHost),"download CSC transcript receipt");
  if(host_invalid)throw std::runtime_error("device CSC transcript verification failed");
  cuda_check(cudaDeviceSynchronize(),"device CSC transpose");
  fill_diagonal<<<(matrix.header.rows+THREADS-1)/THREADS,THREADS>>>(matrix.header.rows,d.diagonal);
  cudaFree(invalid);
  cudaFree(temp);cudaFree(counts);cudaFree(vals1);cudaFree(vals0);cudaFree(keys1);cudaFree(keys0);
}

void apply_b(const Matrix& matrix, DeviceState& d, const uint32_t* input, uint32_t* output) {
  const uint32_t warps = THREADS / WIDTH;
  csr_d_block<<<(matrix.header.rows + warps - 1)/warps, THREADS>>>(
      matrix.header.rows, d.csr_offsets, d.csr_entries, d.diagonal, input, d.row_block);
  csc_block<<<(matrix.header.columns + warps - 1)/warps, THREADS>>>(
      matrix.header.columns, d.csc_offsets, d.csc_entries, d.row_block, output);
}

void initialize(const Matrix& matrix, DeviceState& d) {
  const size_t count = size_t(matrix.header.columns) * WIDTH;
  fill_border<<<(count+THREADS-1)/THREADS,THREADS>>>(matrix.header.columns,
      matrix.header.nullity,d.border,d.x,d.r,d.p);
  finish_initial_state<<<1,WIDTH>>>(matrix.header.columns,matrix.header.nullity,
      d.border,d.status,d.rr,d.steps);
  cuda_check(cudaGetLastError(),"initialize device CG state");
}

uint32_t adopt_checkpoint(const std::string& path, const Matrix& matrix, DeviceState& d) {
  if (path.empty()) return 0;
  std::ifstream input(path, std::ios::binary | std::ios::ate);
  if (!input) return 0;
  const size_t bytes = size_t(input.tellg());
  input.seekg(0);
  std::vector<uint8_t> payload(bytes);
  input.read(reinterpret_cast<char*>(payload.data()), std::streamsize(bytes));
  if (!input || bytes < 64 + 8) throw std::runtime_error("truncated checkpoint");
  uint64_t stored_hash = 0;
  std::memcpy(&stored_hash, payload.data() + bytes - 8, 8);
  if (fnv_update(0xcbf29ce484222325ull, payload.data(), bytes - 8) != stored_hash)
    throw std::runtime_error("checkpoint checksum mismatch");
  size_t cursor = 0;
  auto take = [&](void* target, size_t count) {
    if (cursor + count > bytes - 8) throw std::runtime_error("checkpoint field truncated");
    std::memcpy(target, payload.data() + cursor, count);
    cursor += count;
  };
  char magic[8]; take(magic,8);
  uint32_t header[10]; take(header,sizeof(header));
  uint64_t fingerprint; take(&fingerprint,8);
  if (std::memcmp(magic,"ADL17CP1",8) != 0 || header[0] != 1 ||
      header[1] != matrix.header.rows || header[2] != matrix.header.columns ||
      header[3] != matrix.header.nonzeros || header[5] != ACTIVE_LANES ||
      header[6] != PRIMES[0] || header[7] != PRIMES[1] || header[8] != PRIMES[2] ||
      header[9] != matrix.header.nullity || fingerprint != matrix_fingerprint(matrix))
    throw std::runtime_error("checkpoint identity mismatch");
  const uint32_t completed = header[4];
  if (completed > matrix.header.columns) throw std::runtime_error("checkpoint round overflow");
  const size_t count = size_t(matrix.header.columns) * WIDTH;
  std::vector<uint32_t> x(count), r(count), p(count);
  std::array<uint32_t,WIDTH> rr{}, status{}, steps{};
  take(x.data(),count*4); take(r.data(),count*4); take(p.data(),count*4);
  take(rr.data(),WIDTH*4); take(status.data(),WIDTH*4); take(steps.data(),WIDTH*4);
  if (cursor != bytes - 8) throw std::runtime_error("checkpoint has trailing payload");
  cuda_check(cudaMemcpy(d.x,x.data(),count*4,cudaMemcpyHostToDevice),"adopt checkpoint x");
  cuda_check(cudaMemcpy(d.r,r.data(),count*4,cudaMemcpyHostToDevice),"adopt checkpoint r");
  cuda_check(cudaMemcpy(d.p,p.data(),count*4,cudaMemcpyHostToDevice),"adopt checkpoint p");
  cuda_check(cudaMemcpy(d.rr,rr.data(),WIDTH*4,cudaMemcpyHostToDevice),"adopt checkpoint rr");
  cuda_check(cudaMemcpy(d.status,status.data(),WIDTH*4,cudaMemcpyHostToDevice),"adopt checkpoint status");
  cuda_check(cudaMemcpy(d.steps,steps.data(),WIDTH*4,cudaMemcpyHostToDevice),"adopt checkpoint steps");
  return completed;
}

void save_checkpoint(const std::string& path, uint32_t completed,
                     const Matrix& matrix, DeviceState& d) {
  if (path.empty()) return;
  const size_t count = size_t(matrix.header.columns) * WIDTH;
  std::vector<uint32_t> x(count), r(count), p(count);
  std::array<uint32_t,WIDTH> rr{}, status{}, steps{};
  cuda_check(cudaMemcpy(x.data(),d.x,count*4,cudaMemcpyDeviceToHost),"checkpoint x");
  cuda_check(cudaMemcpy(r.data(),d.r,count*4,cudaMemcpyDeviceToHost),"checkpoint r");
  cuda_check(cudaMemcpy(p.data(),d.p,count*4,cudaMemcpyDeviceToHost),"checkpoint p");
  cuda_check(cudaMemcpy(rr.data(),d.rr,WIDTH*4,cudaMemcpyDeviceToHost),"checkpoint rr");
  cuda_check(cudaMemcpy(status.data(),d.status,WIDTH*4,cudaMemcpyDeviceToHost),"checkpoint status");
  cuda_check(cudaMemcpy(steps.data(),d.steps,WIDTH*4,cudaMemcpyDeviceToHost),"checkpoint steps");
  std::vector<uint8_t> payload;
  payload.reserve(64 + 3*count*4 + 3*WIDTH*4 + 8);
  auto append = [&](const void* pointer,size_t bytes) {
    const auto* first = static_cast<const uint8_t*>(pointer);
    payload.insert(payload.end(),first,first+bytes);
  };
  append("ADL17CP1",8);
  uint32_t header[10] = {1,matrix.header.rows,matrix.header.columns,matrix.header.nonzeros,
                         completed,ACTIVE_LANES,PRIMES[0],PRIMES[1],PRIMES[2],
                         matrix.header.nullity};
  append(header,sizeof(header));
  const uint64_t fingerprint = matrix_fingerprint(matrix); append(&fingerprint,8);
  append(x.data(),count*4); append(r.data(),count*4); append(p.data(),count*4);
  append(rr.data(),WIDTH*4); append(status.data(),WIDTH*4); append(steps.data(),WIDTH*4);
  const uint64_t checksum = fnv_update(0xcbf29ce484222325ull,payload.data(),payload.size());
  append(&checksum,8);
  const std::string temporary = path + ".tmp." + std::to_string(::getpid());
  std::ofstream output(temporary,std::ios::binary|std::ios::trunc);
  output.write(reinterpret_cast<const char*>(payload.data()),std::streamsize(payload.size()));
  output.flush();
  if (!output) throw std::runtime_error("checkpoint write failed");
  output.close();
  if (std::rename(temporary.c_str(),path.c_str()) != 0)
    throw std::runtime_error("checkpoint atomic rename failed");
}

void run_round(const Matrix& matrix, DeviceState& d) {
  apply_b(matrix, d, d.p, d.bp);
  direction_partials<<<PARTS, THREADS>>>(matrix.header.columns, matrix.header.nullity,
      d.status, d.border, d.p, d.bp, d.partials);
  finish_direction<<<1, WIDTH>>>(matrix.header.nullity, d.status, d.rr, d.sigma,
      d.alpha, d.steps, d.partials);
  const size_t count = size_t(matrix.header.columns) * WIDTH;
  update_xr<<<(count+THREADS-1)/THREADS, THREADS>>>(count, matrix.header.nullity,
      d.status, d.sigma, d.alpha, d.border, d.x, d.r, d.p, d.bp);
  residual_partials<<<PARTS, THREADS>>>(matrix.header.columns, d.status, d.r, d.partials);
  finish_residual<<<1, WIDTH>>>(d.status, d.rr, d.beta, d.steps, d.partials);
  update_p<<<(count+THREADS-1)/THREADS, THREADS>>>(count, d.status, d.beta, d.r, d.p);
}

std::array<uint32_t,WIDTH> download32(uint32_t* pointer) {
  std::array<uint32_t,WIDTH> result{};
  cuda_check(cudaMemcpy(result.data(), pointer, WIDTH*4, cudaMemcpyDeviceToHost), "download scalar state");
  return result;
}

__device__ uint32_t power_mod(uint32_t value, uint32_t exponent,
                              uint32_t prime) {
  uint32_t result = 1;
  while (exponent) {
    if (exponent & 1u) result = uint64_t(result) * value % prime;
    value = uint64_t(value) * value % prime;
    exponent >>= 1;
  }
  return result;
}
__global__ void select_kernel_lanes(const uint32_t *status, uint32_t nullity,
                                    uint32_t *lanes, uint32_t *invalid) {
  if (blockIdx.x || threadIdx.x) return;
  for (uint32_t slot = 0; slot < 3; ++slot) {
    uint32_t count = 0;
    for (uint32_t lane = slot * 9; lane < slot * 9 + 9 && count < nullity;
         ++lane)
      if (status[lane] == CONVERGED) lanes[slot * MAX_NULLITY + count++] = lane;
    if (count != nullity) ++*invalid;
  }
}
__global__ void gather_kernel_basis(const uint32_t *x, uint32_t columns,
                                    uint32_t nullity, const uint32_t *lanes,
                                    uint32_t *basis) {
  uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t total = uint64_t(3) * nullity * columns;
  if (index >= total) return;
  uint32_t column = index % columns;
  uint32_t q = index / columns, copy = q % nullity, slot = q / nullity;
  basis[index] = x[uint64_t(column) * WIDTH +
                   lanes[slot * MAX_NULLITY + copy]];
}
__global__ void canonicalize_kernel_basis(uint32_t *basis, uint32_t columns,
                                          uint32_t nullity,
                                          uint32_t *pivots,
                                          uint32_t *invalid) {
  uint32_t slot = threadIdx.x;
  if (blockIdx.x || slot >= 3) return;
  uint32_t prime = prime_at(slot), rank = 0;
  uint32_t *matrix = basis + uint64_t(slot) * nullity * columns;
  uint32_t *out = pivots + slot * MAX_NULLITY;
  for (uint32_t column = 0; column < columns && rank < nullity; ++column) {
    uint32_t selected = rank;
    while (selected < nullity && !matrix[uint64_t(selected) * columns + column])
      ++selected;
    if (selected == nullity) continue;
    if (selected != rank)
      for (uint32_t c = 0; c < columns; ++c) {
        uint32_t z = matrix[uint64_t(rank) * columns + c];
        matrix[uint64_t(rank) * columns + c] =
            matrix[uint64_t(selected) * columns + c];
        matrix[uint64_t(selected) * columns + c] = z;
      }
    uint32_t inverse = power_mod(matrix[uint64_t(rank) * columns + column],
                                 prime - 2, prime);
    for (uint32_t c = 0; c < columns; ++c)
      matrix[uint64_t(rank) * columns + c] =
          uint64_t(matrix[uint64_t(rank) * columns + c]) * inverse % prime;
    for (uint32_t row = 0; row < nullity; ++row) if (row != rank) {
      uint32_t factor = matrix[uint64_t(row) * columns + column];
      if (!factor) continue;
      for (uint32_t c = 0; c < columns; ++c) {
        uint32_t sub = uint64_t(factor) *
                       matrix[uint64_t(rank) * columns + c] % prime;
        uint32_t &value = matrix[uint64_t(row) * columns + c];
        value = value >= sub ? value - sub : uint32_t(uint64_t(value) + prime - sub);
      }
    }
    out[rank++] = column;
  }
  if (rank != nullity) atomicAdd(invalid, 1u);
}
__global__ void replay_modular_kernel(const uint32_t *offsets,
                                      const uint32_t *entries,
                                      uint32_t rows, uint32_t columns,
                                      uint32_t nullity,
                                      const uint32_t *basis,
                                      uint64_t *residuals) {
  uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t total = uint64_t(rows) * 3 * nullity;
  if (index >= total) return;
  uint32_t row = index % rows;
  uint32_t q = index / rows, copy = q % nullity, slot = q / nullity;
  uint32_t prime = prime_at(slot), sum = 0;
  const uint32_t *vector = basis + (uint64_t(slot) * nullity + copy) * columns;
  for (uint32_t at = offsets[row]; at < offsets[row + 1]; ++at) {
    uint32_t packed = entries[at], value = vector[packed & INDEX_MASK];
    if (packed & SIGN_BIT) value = value ? prime - value : 0;
    sum = uint32_t((uint64_t(sum) + value) % prime);
  }
  if (sum) atomicAdd(reinterpret_cast<unsigned long long *>(residuals + slot), 1ull);
}
__global__ void find_mutation_witness(const uint32_t *entries, uint32_t nnz,
                                      uint32_t columns, uint32_t nullity,
                                      const uint32_t *basis,
                                      unsigned long long *witness) {
  uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t total = uint64_t(nnz) * nullity;
  if (index >= total) return;
  uint32_t at = index / nullity, copy = index % nullity;
  uint32_t column = entries[at] & INDEX_MASK;
  bool all = true;
  for (uint32_t slot = 0; slot < 3; ++slot)
    all &= basis[(uint64_t(slot) * nullity + copy) * columns + column] != 0;
  if (all) atomicMin(witness, static_cast<unsigned long long>(index));
}
__device__ uint64_t gcd64(uint64_t a, uint64_t b) {
  while (b) { uint64_t z = a % b; a = b; b = z; }
  return a;
}
__device__ uint32_t signed_mod(int64_t value, uint32_t prime) {
  int64_t result = value % int64_t(prime);
  return result < 0 ? uint32_t(result + prime) : uint32_t(result);
}
__global__ void reconstruct_rational_kernel(const uint32_t *basis,
                                            uint32_t columns,
                                            uint32_t nullity,
                                            int64_t *numerators,
                                            uint32_t *denominators,
                                            uint32_t *invalid) {
  uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t count = uint64_t(nullity) * columns;
  if (index >= count) return;
  constexpr uint64_t p0 = 1073741783ull, p1 = 1073741723ull;
  constexpr uint64_t modulus = 1152921352135512109ull;
  constexpr uint64_t bound = 759250074ull;
  uint64_t r0 = basis[index], r1 = basis[count + index];
  uint64_t delta = (r1 + p1 - r0 % p1) % p1;
  uint64_t factor = delta * 232644040ull % p1;
  uint64_t residue = r0 + p0 * factor;
  if (!residue) { numerators[index] = 0; denominators[index] = 1; return; }
  uint64_t old_r = modulus, current_r = residue;
  int64_t old_s = 0, current_s = 1;
  while (current_r > bound) {
    uint64_t quotient = old_r / current_r;
    uint64_t next_r = old_r - quotient * current_r;
    int64_t next_s = old_s - int64_t(quotient) * current_s;
    old_r = current_r; current_r = next_r;
    old_s = current_s; current_s = next_s;
    if (!current_r || current_s == 0) break;
  }
  int64_t numerator = int64_t(current_r), denominator = current_s;
  if (denominator < 0) { numerator = -numerator; denominator = -denominator; }
  uint64_t divisor = gcd64(numerator < 0 ? uint64_t(-numerator) : uint64_t(numerator),
                           uint64_t(denominator));
  if (divisor) { numerator /= int64_t(divisor); denominator /= int64_t(divisor); }
  bool valid = denominator > 0 && uint64_t(denominator) <= bound &&
               uint64_t(numerator < 0 ? -numerator : numerator) <= bound;
  for (uint32_t slot = 0; slot < 3 && valid; ++slot) {
    uint32_t prime = prime_at(slot);
    uint32_t expected = basis[uint64_t(slot) * count + index];
    valid &= uint64_t(signed_mod(numerator, prime)) *
             power_mod(uint32_t(uint64_t(denominator) % prime), prime - 2, prime) %
             prime == expected;
  }
  if (!valid) { atomicAdd(invalid, 1u); numerator = 0; denominator = 1; }
  numerators[index] = numerator;
  denominators[index] = uint32_t(denominator);
}
__global__ void scale_primitive_vectors(const int64_t *numerators,
                                        const uint32_t *denominators,
                                        uint32_t columns, uint32_t nullity,
                                        int64_t *exact, uint32_t *invalid) {
  uint32_t copy = threadIdx.x;
  if (blockIdx.x || copy >= nullity) return;
  uint64_t lcm = 1;
  for (uint32_t column = 0; column < columns; ++column) {
    uint32_t denominator = denominators[uint64_t(copy) * columns + column];
    uint64_t divisor = gcd64(lcm, denominator);
    if (lcm / divisor > uint64_t(INT64_MAX) / denominator) {
      atomicAdd(invalid, 1u); return;
    }
    lcm = lcm / divisor * denominator;
  }
  uint64_t common = 0;
  for (uint32_t column = 0; column < columns; ++column) {
    uint64_t index = uint64_t(copy) * columns + column;
    int64_t numerator = numerators[index];
    uint64_t scale = lcm / denominators[index];
    uint64_t magnitude = numerator < 0 ? uint64_t(-numerator) : uint64_t(numerator);
    if (magnitude && scale > uint64_t(INT64_MAX) / magnitude) {
      atomicAdd(invalid, 1u); return;
    }
    exact[index] = numerator * int64_t(scale);
    common = gcd64(common, magnitude * scale);
  }
  if (!common) { atomicAdd(invalid, 1u); return; }
  for (uint32_t column = 0; column < columns; ++column)
    exact[uint64_t(copy) * columns + column] /= int64_t(common);
  for (uint32_t column = 0; column < columns; ++column) {
    int64_t value = exact[uint64_t(copy) * columns + column];
    if (!value) continue;
    if (value < 0)
      for (uint32_t c = 0; c < columns; ++c)
        exact[uint64_t(copy) * columns + c] =
            -exact[uint64_t(copy) * columns + c];
    break;
  }
}
__global__ void replay_exact_kernel(const uint32_t *offsets,
                                    const uint32_t *entries,
                                    uint32_t rows, uint32_t columns,
                                    uint32_t nullity, const int64_t *exact,
                                    uint64_t *residuals,
                                    uint32_t *overflow) {
  uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t total = uint64_t(rows) * nullity;
  if (index >= total) return;
  uint32_t row = index % rows, copy = index / rows;
  int64_t sum = 0;
  for (uint32_t at = offsets[row]; at < offsets[row + 1]; ++at) {
    uint32_t packed = entries[at];
    int64_t value = exact[uint64_t(copy) * columns + (packed & INDEX_MASK)];
    if ((packed & SIGN_BIT) && value == INT64_MIN) {
      atomicAdd(overflow, 1u); return;
    }
    if (packed & SIGN_BIT) value = -value;
    if ((value > 0 && sum > INT64_MAX - value) ||
        (value < 0 && sum < INT64_MIN - value)) {
      atomicAdd(overflow, 1u); return;
    }
    sum += value;
  }
  if (sum)
    atomicAdd(reinterpret_cast<unsigned long long *>(residuals), 1ull);
}
__global__ void find_exact_mutation(const uint32_t *entries, uint32_t nnz,
                                    uint32_t columns, uint32_t nullity,
                                    const int64_t *exact,
                                    unsigned long long *witness) {
  uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t total = uint64_t(nnz) * nullity;
  if (index >= total) return;
  uint32_t at = index / nullity, copy = index % nullity;
  if (exact[uint64_t(copy) * columns + (entries[at] & INDEX_MASK)])
    atomicMin(witness, static_cast<unsigned long long>(index));
}

void write_output(const std::string& path, const Matrix& matrix,
                  const std::array<std::vector<uint32_t>,3>& bases,
                  const std::array<std::vector<uint32_t>,3>& pivots,
                  const std::array<uint32_t,WIDTH>& steps,
                  const std::array<uint32_t,WIDTH>& status) {
  const std::string temporary=path+".tmp."+std::to_string(::getpid());
  std::ofstream out(temporary,std::ios::binary|std::ios::trunc);if(!out)throw std::runtime_error("cannot create kernel output");
  out.write(OUTPUT_MAGIC,8);uint32_t header[6]={1,matrix.header.columns,matrix.header.nullity,3,matrix.header.columns-matrix.header.nullity,matrix.header.nonzeros};
  out.write(reinterpret_cast<char*>(header),sizeof(header));out.write(reinterpret_cast<const char*>(PRIMES),sizeof(PRIMES));
  for(const auto& p:pivots)out.write(reinterpret_cast<const char*>(p.data()),std::streamsize(p.size()*4));
  out.write(reinterpret_cast<const char*>(steps.data()),sizeof(steps));out.write(reinterpret_cast<const char*>(status.data()),sizeof(status));
  for(const auto& basis:bases)out.write(reinterpret_cast<const char*>(basis.data()),std::streamsize(basis.size()*4));
  out.flush();if(!out)throw std::runtime_error("kernel output write failed");out.close();if(std::rename(temporary.c_str(),path.c_str())!=0)throw std::runtime_error("kernel output rename failed");
}

void write_exact_outputs(const std::string& path, const Matrix& matrix,
                         const std::vector<int64_t>& exact,
                         const std::vector<uint32_t>& pivots) {
  const std::string container=path+".exact.bin", temporary=container+".tmp."+std::to_string(::getpid());
  std::ofstream out(temporary,std::ios::binary|std::ios::trunc);
  if(!out)throw std::runtime_error("cannot create exact kernel output");
  out.write("ADQ2EXQ1",8);
  uint32_t header[6]={1,matrix.header.degree,matrix.header.columns,
                      matrix.header.nullity,matrix.header.columns-matrix.header.nullity,
                      matrix.header.nullity*matrix.header.columns};
  out.write(reinterpret_cast<char*>(header),sizeof(header));
  out.write(reinterpret_cast<const char*>(pivots.data()),
            std::streamsize(matrix.header.nullity*4));
  out.write(reinterpret_cast<const char*>(matrix.source_masks.data()),
            std::streamsize(matrix.source_masks.size()*4));
  out.write(reinterpret_cast<const char*>(exact.data()),
            std::streamsize(exact.size()*8));
  out.flush();if(!out)throw std::runtime_error("exact kernel container write failed");out.close();
  if(std::rename(temporary.c_str(),container.c_str())!=0)
    throw std::runtime_error("exact kernel container rename failed");
  for(uint32_t copy=0;copy<matrix.header.nullity;++copy){
    std::string raw=path+".copy"+std::to_string(copy+1)+".i64le";
    std::string raw_tmp=raw+".tmp."+std::to_string(::getpid());
    std::ofstream fixture(raw_tmp,std::ios::binary|std::ios::trunc);
    fixture.write(reinterpret_cast<const char*>(exact.data()+uint64_t(copy)*matrix.header.columns),
                  std::streamsize(matrix.header.columns*8));
    fixture.flush();if(!fixture)throw std::runtime_error("exact fixture write failed");fixture.close();
    if(std::rename(raw_tmp.c_str(),raw.c_str())!=0)
      throw std::runtime_error("exact fixture rename failed");
  }
}

}  // namespace

int main(int argc, char** argv) {
  try {
    if (argc < 3) {
      std::cerr << "usage: q1_level16_exterior_kernel MATRIX.bin KERNEL.bin [rounds] [checkpoint]\n";
      return 2;
    }
    Matrix matrix = read_matrix(argv[1]);
    const uint32_t requested = argc > 3 ? uint32_t(std::stoul(argv[3])) : matrix.header.columns;
    const uint32_t rounds = std::min(requested, matrix.header.columns);
    const std::string checkpoint = argc > 4 ? argv[4] : "";
    cuda_check(cudaSetDevice(0), "cudaSetDevice");
    cudaDeviceProp properties{};
    cuda_check(cudaGetDeviceProperties(&properties, 0), "cudaGetDeviceProperties");
    DeviceState device;
    upload_matrix(matrix, device);
    initialize(matrix, device);
    uint32_t completed = adopt_checkpoint(checkpoint,matrix,device);
    if (completed > rounds) throw std::runtime_error("checkpoint is beyond requested target rounds");
    const uint32_t adopted_rounds = completed;
    const auto started = std::chrono::steady_clock::now();
    auto last_heartbeat = started;
    uint32_t next_checkpoint = ((completed / 32768u) + 1u) * 32768u;
    while (completed < rounds) {
      const uint32_t chunk = std::min<uint32_t>(4096, rounds-completed);
      for (uint32_t index = 0; index < chunk; ++index) run_round(matrix, device);
      cuda_check(cudaDeviceSynchronize(), "synchronize CG chunk");
      completed += chunk;
      const auto now = std::chrono::steady_clock::now();
      if (std::chrono::duration<double>(now-last_heartbeat).count() >= 5.0 || completed == rounds) {
        const auto statuses = download32(device.status);
        const auto steps = download32(device.steps);
        const uint32_t active = std::count(statuses.begin(), statuses.end(), ACTIVE);
        const uint32_t converged = std::count(statuses.begin(), statuses.end(), CONVERGED);
        const double elapsed = std::chrono::duration<double>(now-started).count();
        std::cout << "heartbeat rounds=" << completed << "/" << matrix.header.columns
                  << " rate=" << std::fixed << std::setprecision(1) << (completed-adopted_rounds)/elapsed
                  << " active=" << active << " converged=" << converged
                  << " vram_bytes=" << device.resident_bytes << std::endl;
        last_heartbeat = now;
      }
      if (!checkpoint.empty() && (completed >= next_checkpoint || completed == rounds)) {
        save_checkpoint(checkpoint,completed,matrix,device);
        std::cout << "checkpoint rounds=" << completed << " path=\"" << checkpoint << "\"" << std::endl;
        next_checkpoint = completed + 32768u;
      }
    }
    const auto statuses = download32(device.status);
    const auto steps = download32(device.steps);
    const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    if (rounds < matrix.header.columns) {
      std::cout << "benchmark device=\"" << properties.name << "\" rounds=" << completed
                << " adopted_rounds=" << adopted_rounds << " seconds=" << elapsed
                << " rounds_per_second=" << (completed-adopted_rounds)/elapsed
                << " resident_bytes=" << device.resident_bytes << std::endl;
      release(device);
      return 0;
    }
    uint32_t *device_lanes=device_allocate<uint32_t>(3*MAX_NULLITY);
    uint32_t *device_basis=device_allocate<uint32_t>(uint64_t(3)*matrix.header.nullity*matrix.header.columns);
    uint32_t *device_pivots=device_allocate<uint32_t>(3*MAX_NULLITY);
    uint32_t *device_invalid=device_allocate<uint32_t>(1);
    uint64_t *device_residuals=device_allocate<uint64_t>(3);
    unsigned long long *device_mutation=device_allocate<unsigned long long>(1);
    cuda_check(cudaMemset(device_invalid,0,4),"clear kernel selection receipt");
    cuda_check(cudaMemset(device_residuals,0,24),"clear modular replay receipt");
    cuda_check(cudaMemset(device_mutation,0xff,8),"clear mutation receipt");
    select_kernel_lanes<<<1,1>>>(device.status,matrix.header.nullity,device_lanes,device_invalid);
    const uint64_t basis_count=uint64_t(3)*matrix.header.nullity*matrix.header.columns;
    gather_kernel_basis<<<(basis_count+THREADS-1)/THREADS,THREADS>>>(device.x,matrix.header.columns,matrix.header.nullity,device_lanes,device_basis);
    canonicalize_kernel_basis<<<1,3>>>(device_basis,matrix.header.columns,matrix.header.nullity,device_pivots,device_invalid);
    const uint64_t replay_count=uint64_t(matrix.header.rows)*3*matrix.header.nullity;
    replay_modular_kernel<<<(replay_count+THREADS-1)/THREADS,THREADS>>>(device.csr_offsets,device.csr_entries,matrix.header.rows,matrix.header.columns,matrix.header.nullity,device_basis,device_residuals);
    const uint64_t mutation_count=uint64_t(matrix.header.nonzeros)*matrix.header.nullity;
    find_mutation_witness<<<(mutation_count+THREADS-1)/THREADS,THREADS>>>(device.csr_entries,matrix.header.nonzeros,matrix.header.columns,matrix.header.nullity,device_basis,device_mutation);
    uint32_t invalid=0;std::array<uint64_t,3> residuals{};unsigned long long mutation=~0ull;
    cuda_check(cudaMemcpy(&invalid,device_invalid,4,cudaMemcpyDeviceToHost),"download kernel selection receipt");
    cuda_check(cudaMemcpy(residuals.data(),device_residuals,24,cudaMemcpyDeviceToHost),"download modular replay receipt");
    cuda_check(cudaMemcpy(&mutation,device_mutation,8,cudaMemcpyDeviceToHost),"download mutation receipt");
    if(invalid||residuals!=std::array<uint64_t,3>{0,0,0}||mutation==~0ull)
      throw std::runtime_error("device canonical kernel replay or mutation gate failed");
    std::vector<uint32_t> host_basis(basis_count),host_pivots(3*MAX_NULLITY);
    cuda_check(cudaMemcpy(host_basis.data(),device_basis,basis_count*4,cudaMemcpyDeviceToHost),"serialize modular kernels");
    cuda_check(cudaMemcpy(host_pivots.data(),device_pivots,host_pivots.size()*4,cudaMemcpyDeviceToHost),"serialize canonical pivots");
    std::array<std::vector<uint32_t>,3> bases;
    std::array<std::vector<uint32_t>,3> pivots;
    for(uint32_t slot=0;slot<3;++slot){
      bases[slot].assign(host_basis.begin()+uint64_t(slot)*matrix.header.nullity*matrix.header.columns,host_basis.begin()+uint64_t(slot+1)*matrix.header.nullity*matrix.header.columns);
      pivots[slot].assign(host_pivots.begin()+slot*MAX_NULLITY,host_pivots.begin()+slot*MAX_NULLITY+matrix.header.nullity);
      bool rank_proof=false;for(uint32_t lane=slot*9;lane<slot*9+9;++lane)rank_proof|=statuses[lane]==CONVERGED&&steps[lane]==matrix.header.columns;
      if(!rank_proof)throw std::runtime_error("prime has no full-dimension rank-proof lane");
    }
    if(!(pivots[0]==pivots[1]&&pivots[1]==pivots[2]))throw std::runtime_error("canonical kernel pivots disagree across primes");
    const uint64_t exact_count=uint64_t(matrix.header.nullity)*matrix.header.columns;
    int64_t *device_numerators=device_allocate<int64_t>(exact_count);
    uint32_t *device_denominators=device_allocate<uint32_t>(exact_count);
    int64_t *device_exact=device_allocate<int64_t>(exact_count);
    cuda_check(cudaMemset(device_invalid,0,4),"clear rational reconstruction receipt");
    reconstruct_rational_kernel<<<(exact_count+THREADS-1)/THREADS,THREADS>>>(device_basis,matrix.header.columns,matrix.header.nullity,device_numerators,device_denominators,device_invalid);
    scale_primitive_vectors<<<1,matrix.header.nullity>>>(device_numerators,device_denominators,matrix.header.columns,matrix.header.nullity,device_exact,device_invalid);
    cuda_check(cudaMemset(device_residuals,0,24),"clear exact replay receipt");
    cuda_check(cudaMemset(device_mutation,0xff,8),"clear exact mutation receipt");
    const uint64_t exact_replay_count=uint64_t(matrix.header.rows)*matrix.header.nullity;
    replay_exact_kernel<<<(exact_replay_count+THREADS-1)/THREADS,THREADS>>>(device.csr_offsets,device.csr_entries,matrix.header.rows,matrix.header.columns,matrix.header.nullity,device_exact,device_residuals,device_invalid);
    find_exact_mutation<<<(mutation_count+THREADS-1)/THREADS,THREADS>>>(device.csr_entries,matrix.header.nonzeros,matrix.header.columns,matrix.header.nullity,device_exact,device_mutation);
    invalid=0;residuals={};mutation=~0ull;
    cuda_check(cudaMemcpy(&invalid,device_invalid,4,cudaMemcpyDeviceToHost),"download exact reconstruction receipt");
    cuda_check(cudaMemcpy(residuals.data(),device_residuals,24,cudaMemcpyDeviceToHost),"download exact replay receipt");
    cuda_check(cudaMemcpy(&mutation,device_mutation,8,cudaMemcpyDeviceToHost),"download exact mutation receipt");
    if(invalid||residuals[0]||mutation==~0ull)
      throw std::runtime_error("device rational reconstruction, exact replay, or mutation gate failed");
    std::vector<int64_t> host_exact(exact_count);
    cuda_check(cudaMemcpy(host_exact.data(),device_exact,exact_count*8,cudaMemcpyDeviceToHost),"serialize exact primitive kernels");
    cudaFree(device_exact);cudaFree(device_denominators);cudaFree(device_numerators);
    cudaFree(device_mutation);cudaFree(device_residuals);cudaFree(device_invalid);cudaFree(device_pivots);cudaFree(device_basis);cudaFree(device_lanes);
    write_output(argv[2], matrix, bases, pivots, steps, statuses);
    write_exact_outputs(argv[2],matrix,host_exact,pivots[0]);
    std::cout << "solve device=\"" << properties.name << "\" rounds=" << completed
              << " adopted_rounds=" << adopted_rounds << " seconds=" << elapsed
              << " rank=" << matrix.header.columns-matrix.header.nullity
              << " nullity=" << matrix.header.nullity << " first_pivot=" << pivots[0][0]
              << " resident_bytes=" << device.resident_bytes << std::endl;
    release(device);
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << std::endl;
    return 1;
  }
}
