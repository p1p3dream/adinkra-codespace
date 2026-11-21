// Exact spatial old-A3 residual sweep for the corrected W320 plus S32 candidate.
#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

constexpr int kOutputRows = 3840;
constexpr int kBFCells = 3;
constexpr int kRecordInts = 384;
constexpr int kVectorSpinorInts = 352;

__constant__ int16_t c_bf_index[kOutputRows * kBFCells];
__constant__ int8_t c_bf_value[kOutputRows * kBFCells];
__constant__ uint8_t c_s32_index[kOutputRows];
__constant__ int8_t c_s32_sign[kOutputRows];

#define CUDA_CHECK(call) do { \
  cudaError_t error = (call); \
  if (error != cudaSuccess) { \
    std::fprintf(stderr, "%s:%d CUDA error: %s\n", __FILE__, __LINE__, \
                 cudaGetErrorString(error)); \
    std::exit(2); \
  } \
} while (0)

__global__ void check_residuals(const int32_t* __restrict__ records,
                                uint64_t* bad_count,
                                unsigned int* first_bad,
                                uint64_t* max_abs,
                                int record_count) {
  int record = blockIdx.x;
  if (record >= record_count) return;
  __shared__ int32_t source[kRecordInts];
  for (int i = threadIdx.x; i < kRecordInts; i += blockDim.x) {
    source[i] = records[static_cast<size_t>(record) * kRecordInts + i];
  }
  __syncthreads();
  uint64_t local_bad = 0;
  uint64_t local_max = 0;
  unsigned int local_first = 0xffffffffu;
  for (int output = threadIdx.x; output < kOutputRows; output += blockDim.x) {
    int base = kBFCells * output;
    int64_t residual =
        static_cast<int64_t>(c_bf_value[base]) * source[c_bf_index[base]] +
        static_cast<int64_t>(c_bf_value[base + 1]) * source[c_bf_index[base + 1]] +
        static_cast<int64_t>(c_bf_value[base + 2]) * source[c_bf_index[base + 2]] +
        static_cast<int64_t>(c_s32_sign[output]) *
            source[kVectorSpinorInts + c_s32_index[output]];
    uint64_t magnitude = residual < 0 ? static_cast<uint64_t>(-residual)
                                      : static_cast<uint64_t>(residual);
    if (magnitude) {
      ++local_bad;
      unsigned int flat = static_cast<unsigned int>(record) * kOutputRows + output;
      if (flat < local_first) local_first = flat;
      if (magnitude > local_max) local_max = magnitude;
    }
  }
  // Warp reductions avoid a global atomic for each nonzero output cell.
  for (int delta = 16; delta; delta >>= 1) {
    local_bad += __shfl_down_sync(0xffffffffu, local_bad, delta);
    uint64_t other_max = __shfl_down_sync(0xffffffffu, local_max, delta);
    if (other_max > local_max) local_max = other_max;
    unsigned int other_first = __shfl_down_sync(0xffffffffu, local_first, delta);
    if (other_first < local_first) local_first = other_first;
  }
  if ((threadIdx.x & 31) == 0) {
    if (local_bad) atomicAdd(reinterpret_cast<unsigned long long*>(bad_count),
                             static_cast<unsigned long long>(local_bad));
    if (local_max) atomicMax(reinterpret_cast<unsigned long long*>(max_abs),
                             static_cast<unsigned long long>(local_max));
    if (local_first != 0xffffffffu) atomicMin(first_bad, local_first);
  }
}

template <typename T>
void read_exact(std::ifstream& stream, std::vector<T>& out, size_t count) {
  out.resize(count);
  stream.read(reinterpret_cast<char*>(out.data()), count * sizeof(T));
  if (!stream) {
    std::fprintf(stderr, "short support file\n");
    std::exit(2);
  }
}

int main(int argc, char** argv) {
  if (argc != 3) {
    std::fprintf(stderr, "usage: %s inputs.i32 outputs.bin\n", argv[0]);
    return 2;
  }
  std::ifstream input(argv[1], std::ios::binary | std::ios::ate);
  if (!input) { std::perror("input open"); return 2; }
  size_t bytes = static_cast<size_t>(input.tellg());
  if (bytes % (kRecordInts * sizeof(int32_t)) != 0) {
    std::fprintf(stderr, "input size is not an integer number of records\n");
    return 2;
  }
  int records = static_cast<int>(bytes / (kRecordInts * sizeof(int32_t)));
  if (records <= 0 || static_cast<uint64_t>(records) * kOutputRows >= 0xffffffffULL) {
    std::fprintf(stderr, "unsupported record count\n");
    return 2;
  }
  input.seekg(0);
  std::vector<int32_t> host_records(static_cast<size_t>(records) * kRecordInts);
  input.read(reinterpret_cast<char*>(host_records.data()), bytes);
  if (!input) { std::fprintf(stderr, "short input file\n"); return 2; }
  std::ifstream support(argv[2], std::ios::binary | std::ios::ate);
  if (!support) { std::perror("support open"); return 2; }
  const size_t expected_support =
      kOutputRows * (3 * sizeof(int16_t) + 3 * sizeof(int8_t) +
                     sizeof(uint8_t) + sizeof(int8_t));
  if (static_cast<size_t>(support.tellg()) != expected_support) {
    std::fprintf(stderr, "unexpected support size\n");
    return 2;
  }
  support.seekg(0);
  std::vector<int16_t> bf_index;
  std::vector<int8_t> bf_value;
  std::vector<uint8_t> s32_index;
  std::vector<int8_t> s32_sign;
  read_exact(support, bf_index, kOutputRows * kBFCells);
  read_exact(support, bf_value, kOutputRows * kBFCells);
  read_exact(support, s32_index, kOutputRows);
  read_exact(support, s32_sign, kOutputRows);
  for (int output = 0; output < kOutputRows; ++output) {
    if (s32_index[output] >= 32 || (s32_sign[output] != -1 && s32_sign[output] != 1)) {
      std::fprintf(stderr, "bad support at output %d\n", output);
      return 2;
    }
    for (int k = 0; k < 3; ++k) {
      int i = 3 * output + k;
      if (bf_index[i] < 0 || bf_index[i] >= 352 ||
          (bf_value[i] != -1 && bf_value[i] != 1)) {
        std::fprintf(stderr, "bad BF support at output %d\n", output);
        return 2;
      }
    }
  }
  CUDA_CHECK(cudaMemcpyToSymbol(c_bf_index, bf_index.data(), bf_index.size() * sizeof(int16_t)));
  CUDA_CHECK(cudaMemcpyToSymbol(c_bf_value, bf_value.data(), bf_value.size() * sizeof(int8_t)));
  CUDA_CHECK(cudaMemcpyToSymbol(c_s32_index, s32_index.data(), s32_index.size() * sizeof(uint8_t)));
  CUDA_CHECK(cudaMemcpyToSymbol(c_s32_sign, s32_sign.data(), s32_sign.size() * sizeof(int8_t)));
  int32_t* device_records = nullptr;
  uint64_t* device_bad = nullptr;
  uint64_t* device_max = nullptr;
  unsigned int* device_first = nullptr;
  CUDA_CHECK(cudaMalloc(&device_records, bytes));
  CUDA_CHECK(cudaMalloc(&device_bad, sizeof(uint64_t)));
  CUDA_CHECK(cudaMalloc(&device_max, sizeof(uint64_t)));
  CUDA_CHECK(cudaMalloc(&device_first, sizeof(unsigned int)));
  CUDA_CHECK(cudaMemcpy(device_records, host_records.data(), bytes, cudaMemcpyHostToDevice));
  cudaEvent_t start, stop;
  CUDA_CHECK(cudaEventCreate(&start));
  CUDA_CHECK(cudaEventCreate(&stop));
  uint64_t canonical_bad = 0;
  uint64_t canonical_max = 0;
  unsigned int canonical_first = 0xffffffffu;
  float total_ms = 0.0f;
  for (int mode = 0; mode < 4; ++mode) {
    CUDA_CHECK(cudaMemset(device_bad, 0, sizeof(uint64_t)));
    CUDA_CHECK(cudaMemset(device_max, 0, sizeof(uint64_t)));
    CUDA_CHECK(cudaMemset(device_first, 0xff, sizeof(unsigned int)));
    CUDA_CHECK(cudaEventRecord(start));
    check_residuals<<<records, 256>>>(device_records, device_bad,
                                      device_first, device_max, records);
    CUDA_CHECK(cudaGetLastError());
    CUDA_CHECK(cudaEventRecord(stop));
    CUDA_CHECK(cudaEventSynchronize(stop));
    float ms = 0.0f;
    CUDA_CHECK(cudaEventElapsedTime(&ms, start, stop));
    total_ms += ms;
    uint64_t bad = 0, max_abs = 0;
    unsigned int first = 0xffffffffu;
    CUDA_CHECK(cudaMemcpy(&bad, device_bad, sizeof(bad), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&max_abs, device_max, sizeof(max_abs), cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(&first, device_first, sizeof(first), cudaMemcpyDeviceToHost));
    if (mode == 0) {
      canonical_bad = bad;
      canonical_max = max_abs;
      canonical_first = first;
    } else if (bad != canonical_bad || max_abs != canonical_max || first != canonical_first) {
      std::fprintf(stderr, "mode mismatch\n");
      return 3;
    }
    std::printf("mode %d: bad=%llu max_abs=%llu first=%u kernel_ms=%.3f\n",
                mode, static_cast<unsigned long long>(bad),
                static_cast<unsigned long long>(max_abs), first, ms);
  }
  // Mutate one exact BF-support source cell and require the device to detect it.
  std::vector<int32_t> mutated(host_records.begin(), host_records.begin() + kRecordInts);
  mutated[bf_index[0]] += 1;
  CUDA_CHECK(cudaMemcpy(device_records, mutated.data(), kRecordInts * sizeof(int32_t),
                        cudaMemcpyHostToDevice));
  CUDA_CHECK(cudaMemset(device_bad, 0, sizeof(uint64_t)));
  CUDA_CHECK(cudaMemset(device_max, 0, sizeof(uint64_t)));
  CUDA_CHECK(cudaMemset(device_first, 0xff, sizeof(unsigned int)));
  check_residuals<<<1, 256>>>(device_records, device_bad,
                              device_first, device_max, 1);
  CUDA_CHECK(cudaGetLastError());
  CUDA_CHECK(cudaDeviceSynchronize());
  uint64_t mutation_bad = 0, mutation_max = 0;
  unsigned int mutation_first = 0xffffffffu;
  CUDA_CHECK(cudaMemcpy(&mutation_bad, device_bad, sizeof(mutation_bad),
                        cudaMemcpyDeviceToHost));
  CUDA_CHECK(cudaMemcpy(&mutation_max, device_max, sizeof(mutation_max),
                        cudaMemcpyDeviceToHost));
  CUDA_CHECK(cudaMemcpy(&mutation_first, device_first, sizeof(mutation_first),
                        cudaMemcpyDeviceToHost));
  if (mutation_bad == 0 || mutation_first == 0xffffffffu || mutation_max == 0) {
    std::fprintf(stderr, "mutation was not detected\n");
    return 4;
  }
  std::printf("mutation: bad=%llu max_abs=%llu first=%u\n",
              static_cast<unsigned long long>(mutation_bad),
              static_cast<unsigned long long>(mutation_max), mutation_first);
  if (canonical_first != 0xffffffffu) {
    unsigned int record = canonical_first / kOutputRows;
    unsigned int output = canonical_first % kOutputRows;
    const int32_t* row = host_records.data() + static_cast<size_t>(record) * kRecordInts;
    int64_t residual = 0;
    for (int k = 0; k < 3; ++k) {
      int i = 3 * output + k;
      residual += static_cast<int64_t>(bf_value[i]) * row[bf_index[i]];
    }
    residual += static_cast<int64_t>(s32_sign[output]) *
                row[kVectorSpinorInts + s32_index[output]];
    std::printf("first_witness: record=%u output=%u residual=%lld\n",
                record, output, static_cast<long long>(residual));
  }
  std::printf("summary: records=%d outputs=%d cells=%llu bad=%llu max_abs=%llu "
              "first=%u mutation_bad=%llu avg_kernel_ms=%.3f\n",
              records, kOutputRows,
              static_cast<unsigned long long>(records) * kOutputRows,
              static_cast<unsigned long long>(canonical_bad),
              static_cast<unsigned long long>(canonical_max), canonical_first,
              static_cast<unsigned long long>(mutation_bad), total_ms / 4.0f);
  CUDA_CHECK(cudaEventDestroy(start));
  CUDA_CHECK(cudaEventDestroy(stop));
  CUDA_CHECK(cudaFree(device_records));
  CUDA_CHECK(cudaFree(device_bad));
  CUDA_CHECK(cudaFree(device_max));
  CUDA_CHECK(cudaFree(device_first));
  return 0;
}
