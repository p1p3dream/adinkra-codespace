// Exact device audit of the projected D Xi correction in the two X hook sectors.
#include <cuda_runtime.h>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#define CUDA(call) do { const auto err = (call); if (err != cudaSuccess) \
  throw std::runtime_error(cudaGetErrorString(err)); } while (0)

constexpr int N = 11, S = 32, Masks = 1 << N, Forms = 55 + 462;
__device__ __constant__ int8_t literal[12 * S];
__device__ __constant__ uint16_t forms[Forms];

__device__ __forceinline__ int sign(int v) { return v > 0 ? 1 : -1; }
__device__ __forceinline__ int index(int v) { return abs(v) - 1; }
__device__ __forceinline__ int eta(int a) { return a ? 1 : -1; }
__device__ __forceinline__ int perm(int a, int x) {
  return sign(x) * literal[a * S + index(x)];
}
__device__ __forceinline__ int ins(int mask, int a) {
  return (__popc(unsigned(mask) >> (a + 1)) & 1) ? -1 : 1;
}

__global__ void words(int8_t* out) {
  int q = blockIdx.x * blockDim.x + threadIdx.x;
  if (q >= Masks * S) return;
  int mask = q / S, v = q % S + 1;
  while (mask) {
    int axis = 31 - __clz(unsigned(mask));
    mask ^= 1 << axis;
    v = eta(axis) * perm(axis, v);
  }
  out[q] = v;
}

// Unscaled gamma contraction of the trace correction, with output spinor row
// and signed unit numerator packed together. C variance differs only by a
// metric sign for the product of the two mixed gamma factors; that identity
// is checked against all literal one-particle actions before launch.
__device__ __forceinline__ int correction(const int8_t* g, int mask,
                                         int c, int b, int e, int mode) {
  int value = perm(N, perm(c, perm(b, e + 1)));
  int v = sign(value) * g[mask * S + index(value)] * eta(b);
  if (mode) v *= eta(c) * eta(b);
  if (mode == 2 && b == 0 && c == 0) v = -v;
  return v;
}

struct Counts {
  unsigned long long entries;
  unsigned long long support_mismatches;
  unsigned long long nonzero;
};

__global__ void raw_audit(const int8_t* g, unsigned* bad) {
  int q = blockIdx.x * blockDim.x + threadIdx.x;
  int e = q % S; q /= S;
  if (q >= Forms * (N + 1)) return;
  int p = q % (N + 1), mask = forms[q / (N + 1)];
  int value = perm(N, e + 1);
  int v = sign(value) * g[mask * S + index(value)];
  if (p == N) {
    int rev = perm(N, abs(v));
    if (sign(rev) * g[mask * S + index(rev)] != sign(v) * (e + 1))
      atomicAdd(bad, 1);
    return;
  }
  int lower = perm(N, perm(p, e + 1));
  int sum = index(v) == index(lower) ? sign(v) * sign(lower) : 0;
  for (int offset = 16; offset; offset >>= 1)
    sum += __shfl_down_sync(0xffffffff, sum, offset);
  if (!e && sum) atomicAdd(bad, 1);
}

__global__ void screen(const int8_t* g, Counts* results) {
  int degree5 = blockIdx.y, mode = blockIdx.z;
  const int work = (degree5 ? 462 : 55) * N * N * S;
  int lane = threadIdx.x & 31;
  int q = blockIdx.x * blockDim.x + threadIdx.x;
  if (blockIdx.x * blockDim.x >= work) return;
  int valid = q < work;
  int count = 0, mismatch = 0, nonzero = 0;
  if (valid) {
    int e = q % S; q /= S;
    int c = q % N; q /= N;
    int b = q % N; q /= N;
    int mask = forms[q + (degree5 ? 55 : 0)], degree = degree5 ? 5 : 2;
    int current = correction(g, mask, c, b, e, mode);
    int projection = 0, denominator = 0;
    if (mask & (1 << c)) {
      int j = mask ^ (1 << c);
      denominator = N - degree + 1;
      for (int v = 0; v < N; ++v) if (!(j & (1 << v))) {
        int other = correction(g, j | (1 << v), v, b, e, mode);
        mismatch |= index(other) != index(current);
        projection += ins(j, c) * ins(j, v) * sign(other);
      }
    } else {
      int j = mask | (1 << c);
      denominator = degree + 1;
      for (int v = 0; v < N; ++v) if (j & (1 << v)) {
        int k = j ^ (1 << v);
        int other = correction(g, k, v, b, e, mode);
        mismatch |= index(other) != index(current);
        projection += eta(c) * ins(mask, c) * eta(v) * ins(k, v) * sign(other);
      }
    }
    nonzero = denominator * sign(current) != projection;
    count = 1;
  }
  // Each warp covers all 32 spinor columns for a single row. Reduce
  // within the thread block so global atomics occur once per block.
  unsigned mask = 0xffffffff;
  __shared__ int n[4], r[4], m[4];
  int ns = __popc(__ballot_sync(mask, count));
  int rs = __popc(__ballot_sync(mask, nonzero));
  int ms = __popc(__ballot_sync(mask, mismatch));
  if (!lane) {
    int warp = threadIdx.x >> 5;
    n[warp] = ns; r[warp] = rs; m[warp] = ms;
  }
  __syncthreads();
  if (!threadIdx.x) {
    ns = n[0] + n[1] + n[2] + n[3];
    rs = r[0] + r[1] + r[2] + r[3];
    ms = m[0] + m[1] + m[2] + m[3];
    Counts& out = results[2 * mode + degree5];
    atomicAdd(&out.entries, ns);
    if (ms) atomicAdd(&out.support_mismatches, ms);
    if (rs) atomicAdd(&out.nonzero, rs);
  }
}

int main(int argc, char** argv) try {
  if (argc != 2) return 1;
  std::array<int8_t, 12 * S> pack{};
  std::ifstream input(argv[1], std::ios::binary);
  if (!input.read(reinterpret_cast<char*>(pack.data()), pack.size()) || input.peek() != EOF)
    throw std::runtime_error("invalid literal size");
  auto apply = [&](int a, int x) { return (x > 0 ? 1 : -1) * pack[a * S + abs(x) - 1]; };
  for (int a = 0; a <= N; ++a) {
    unsigned seen = 0;
    for (int e = 0; e < S; ++e) {
      int x = pack[a * S + e];
      if (!x || abs(x) > S || (seen & (1u << (abs(x) - 1))))
        throw std::runtime_error("invalid literal signed permutation");
      seen |= 1u << (abs(x) - 1);
    }
  }
  for (int a = 0; a < N; ++a) for (int e = 1; e <= S; ++e) {
    if (apply(N, apply(N, e)) != -e ||
        apply(N, apply(a, -apply(N, e))) != (a ? -1 : 1) * apply(a, e))
      throw std::runtime_error("charge-variance identity fails");
    for (int b = 0; b <= a; ++b) {
      int ab = apply(a, apply(b, e));
      if (a == b ? ab != (a ? e : -e) : ab != -apply(b, apply(a, e)))
        throw std::runtime_error("Clifford identity fails");
    }
  }
  std::vector<uint16_t> masks;
  for (int degree : {2, 5}) for (int i = 1; i < Masks; ++i)
    if (__builtin_popcount(i) == degree) masks.push_back(i);
  if (masks.size() != Forms) throw std::runtime_error("form count");
  CUDA(cudaMemcpyToSymbol(literal, pack.data(), pack.size()));
  CUDA(cudaMemcpyToSymbol(forms, masks.data(), Forms * sizeof(uint16_t)));
  int8_t* table;
  Counts* result;
  unsigned* bad;
  CUDA(cudaMalloc(&table, Masks * S));
  CUDA(cudaMalloc(&result, 6 * sizeof(Counts)));
  CUDA(cudaMalloc(&bad, sizeof(unsigned)));
  CUDA(cudaMemset(result, 0, 6 * sizeof(Counts)));
  CUDA(cudaMemset(bad, 0, sizeof(unsigned)));
  cudaEvent_t begin, end;
  CUDA(cudaEventCreate(&begin)); CUDA(cudaEventCreate(&end));
  CUDA(cudaEventRecord(begin));
  words<<<Masks * S / 128, 128>>>(table);
  raw_audit<<<(Forms * (N + 1) * S + 127) / 128, 128>>>(table, bad);
  screen<<<dim3((462 * N * N * S + 127) / 128, 2, 3), 128>>>(table, result);
  CUDA(cudaEventRecord(end));
  CUDA(cudaGetLastError());
  std::array<Counts, 6> observed{};
  unsigned rejected = 0;
  CUDA(cudaMemcpy(observed.data(), result, 6 * sizeof(Counts), cudaMemcpyDeviceToHost));
  CUDA(cudaMemcpy(&rejected, bad, sizeof(unsigned), cudaMemcpyDeviceToHost));
  if (rejected) throw std::runtime_error("unprojected bilinear PBW check failed");
  float elapsed;
  CUDA(cudaEventElapsedTime(&elapsed, begin, end));
  CUDA(cudaEventDestroy(begin)); CUDA(cudaEventDestroy(end));
  std::cerr << "device_milliseconds=" << elapsed << '\n';
  CUDA(cudaFree(table));
  CUDA(cudaFree(result));
  CUDA(cudaFree(bad));
  for (int i = 0; i < 6; ++i) {
    const auto& c = observed[i];
    const unsigned long long n = (i % 2 ? 462 : 55) * N * N * S;
    if (c.entries != n || c.support_mismatches || (i / 2 == 1 ? c.nonzero != 0 : !c.nonzero))
      throw std::runtime_error("hook screen or mutation failed");
    std::cout << i / 2 << ' ' << (i % 2 ? 5 : 2) << ' ' << c.entries
              << ' ' << c.nonzero << '\n';
  }
  return 0;
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 2;
}
