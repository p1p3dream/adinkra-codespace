// Device-only canonical basis selection for q1 source-spinor weight DAGs.
// Candidate state coefficients remain resident.  Only ranks and original
// candidate ordinals cross PCIe.

#include <cuda_runtime.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>

namespace {

constexpr uint32_t kPrimes[3] = {1073741783u, 1073741723u, 1073741719u};
// Real q1 weight frontiers can contain more than the four synthetic canary
// states.  The transformation workspace is still quadratic only in this
// small frontier width and is independently capacity checked by the caller.
constexpr uint32_t kMaximumCandidates = 16384;
constexpr uint32_t kThreads = 256;

struct BasisSelectionStats {
  uint32_t candidates;
  uint32_t coordinates;
  uint32_t ranks[3];
  uint32_t pivot_count;
  uint32_t consensus;
  uint64_t input_bytes;
  uint64_t workspace_bytes;
  float residue_milliseconds;
  float elimination_milliseconds;
};
static_assert(sizeof(BasisSelectionStats) == 56);

void set_error(char* output, size_t capacity, const char* message) {
  if (output != nullptr && capacity != 0) std::snprintf(output, capacity, "%s", message);
}

bool checked(cudaError_t error, char* output, size_t capacity, const char* action) {
  if (error == cudaSuccess) return true;
  if (output != nullptr && capacity != 0)
    std::snprintf(output, capacity, "%s: %s", action, cudaGetErrorString(error));
  return false;
}

__device__ __forceinline__ uint32_t reduce_signed(int64_t value, uint32_t prime) {
  int64_t residual = value % int64_t(prime);
  if (residual < 0) residual += prime;
  return uint32_t(residual);
}

__device__ __forceinline__ uint32_t multiply(uint32_t left, uint32_t right,
                                             uint32_t prime) {
  return uint32_t(uint64_t(left) * right % prime);
}

__device__ uint32_t inverse(uint32_t value, uint32_t prime) {
  uint32_t result = 1, base = value, exponent = prime - 2;
  while (exponent != 0) {
    if (exponent & 1u) result = multiply(result, base, prime);
    base = multiply(base, base, prime);
    exponent >>= 1;
  }
  return result;
}

__global__ void convert_candidates(const int64_t* exact, uint64_t size,
                                   uint32_t prime, uint32_t* modular) {
  const uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (index < size) modular[index] = reduce_signed(exact[index], prime);
}

__global__ void eliminate_candidate(uint32_t* candidate, const uint32_t* basis,
                                    uint32_t coordinates, uint32_t pivot,
                                    uint32_t prime, const uint32_t* factor_pointer) {
  const uint32_t factor = *factor_pointer;
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= coordinates || factor == 0) return;
  const uint32_t sub = multiply(factor, basis[index], prime);
  const uint32_t value = candidate[index];
  candidate[index] = value >= sub ? value - sub : uint32_t(uint64_t(value) + prime - sub);
}

__global__ void copy_coordinate(const uint32_t* candidate, uint32_t pivot,
                                uint32_t* output) {
  if (blockIdx.x == 0 && threadIdx.x == 0) *output = candidate[pivot];
}

__global__ void initialize_transform(uint32_t* transform, uint32_t candidates) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index < candidates * candidates)
    transform[index] = index / candidates == index % candidates ? 1u : 0u;
}

__global__ void eliminate_transform(uint32_t* target, const uint32_t* basis,
                                    uint32_t candidates, uint32_t prime,
                                    const uint32_t* factor_pointer) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= candidates) return;
  const uint32_t sub = multiply(*factor_pointer, basis[index], prime);
  target[index] = target[index] >= sub ? target[index] - sub :
      uint32_t(uint64_t(target[index]) + prime - sub);
}

__global__ void find_first_nonzero(const uint32_t* candidate, uint32_t coordinates,
                                   uint32_t* pivot) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index < coordinates && candidate[index] != 0) atomicMin(pivot, index);
}

__global__ void compute_pivot_inverse(const uint32_t* candidate, uint32_t pivot,
                                      uint32_t prime, uint32_t* output) {
  if (blockIdx.x == 0 && threadIdx.x == 0) *output = inverse(candidate[pivot], prime);
}

__global__ void normalize_candidate(uint32_t* candidate, uint32_t coordinates,
                                    const uint32_t* inverse_pointer, uint32_t prime) {
  const uint32_t inverse_pivot = *inverse_pointer;
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index < coordinates)
    candidate[index] = multiply(candidate[index], inverse_pivot, prime);
}

__global__ void normalize_transform(uint32_t* transform, uint32_t candidates,
                                    const uint32_t* inverse_pointer,
                                    uint32_t prime) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index < candidates)
    transform[index] = multiply(transform[index], *inverse_pointer, prime);
}

}  // namespace

extern "C" int adynkra_q1_source_spinor_select_dense_basis(
    int device, const void* device_candidate_coefficients, uint32_t candidates,
    uint32_t coordinates, void* device_workspace, uint64_t workspace_capacity,
    uint32_t* host_consensus_pivots, uint32_t pivot_capacity,
    uint32_t* host_nullity_one_vectors, uint32_t nullity_vector_capacity,
    void* stats_output, void* stream_opaque, char* error, size_t error_capacity) {
  if (device_candidate_coefficients == nullptr || candidates == 0 ||
      candidates > kMaximumCandidates || coordinates == 0 ||
      device_workspace == nullptr || host_consensus_pivots == nullptr ||
      pivot_capacity < candidates || stats_output == nullptr ||
      (host_nullity_one_vectors != nullptr && nullity_vector_capacity < 3 * candidates)) {
    set_error(error, error_capacity, "invalid q1 source-spinor basis-selection input");
    return 1;
  }
  const uint64_t modular_entries = uint64_t(candidates) * coordinates;
  const uint64_t transform_entries = uint64_t(candidates) * candidates;
  const uint64_t required = (modular_entries + transform_entries) * sizeof(uint32_t) +
      sizeof(uint32_t);
  if (workspace_capacity < required) {
    set_error(error, error_capacity, "q1 source-spinor basis workspace is too small");
    return 1;
  }
  cudaStream_t stream = static_cast<cudaStream_t>(stream_opaque);
  uint8_t* bytes = static_cast<uint8_t*>(device_workspace);
  uint32_t* modular = reinterpret_cast<uint32_t*>(bytes);
  uint32_t* transform = reinterpret_cast<uint32_t*>(bytes + modular_entries * 4);
  uint32_t* device_pivot = transform + transform_entries;
  cudaEvent_t started = nullptr, gram_done = nullptr, finished = nullptr;
  if (!checked(cudaSetDevice(device), error, error_capacity, "select q1 source-spinor device") ||
      !checked(cudaEventCreate(&started), error, error_capacity, "create basis start event") ||
      !checked(cudaEventCreate(&gram_done), error, error_capacity, "create basis gram event") ||
      !checked(cudaEventCreate(&finished), error, error_capacity, "create basis finish event") ||
      !checked(cudaEventRecord(started, stream), error, error_capacity, "record basis start"))
    return 1;
  uint32_t host_ranks[3]{};
  uint32_t host_pivots[3][kMaximumCandidates]{};
  uint32_t coordinate_pivots[3][kMaximumCandidates]{};
  if (host_nullity_one_vectors != nullptr)
    std::fill(host_nullity_one_vectors, host_nullity_one_vectors + 3 * candidates, 0u);
  for (uint32_t slot = 0; slot < 3; ++slot) {
    const uint32_t prime = kPrimes[slot];
    convert_candidates<<<uint32_t((modular_entries + kThreads - 1) / kThreads),
                         kThreads, 0, stream>>>(
        static_cast<const int64_t*>(device_candidate_coefficients), modular_entries,
        prime, modular);
    initialize_transform<<<(candidates * candidates + kThreads - 1) / kThreads,
                           kThreads, 0, stream>>>(transform, candidates);
    if (!checked(cudaGetLastError(), error, error_capacity, "launch q1 residue conversion"))
      return 1;
    for (uint32_t candidate = 0; candidate < candidates; ++candidate) {
      uint32_t* working = modular + uint64_t(candidate) * coordinates;
      for (uint32_t basis = 0; basis < host_ranks[slot]; ++basis) {
        const uint32_t original = host_pivots[slot][basis];
        copy_coordinate<<<1, 1, 0, stream>>>(working,
            coordinate_pivots[slot][basis], device_pivot);
        eliminate_candidate<<<(coordinates + kThreads - 1) / kThreads, kThreads, 0, stream>>>(
            working, modular + uint64_t(original) * coordinates, coordinates,
            coordinate_pivots[slot][basis], prime, device_pivot);
        eliminate_transform<<<(candidates + kThreads - 1) / kThreads, kThreads, 0, stream>>>(
            transform + uint64_t(candidate) * candidates,
            transform + uint64_t(original) * candidates, candidates, prime,
            device_pivot);
      }
      if (!checked(cudaMemsetAsync(device_pivot, 0xff, 4, stream), error, error_capacity,
                   "clear q1 source pivot") ) return 1;
      find_first_nonzero<<<(coordinates + kThreads - 1) / kThreads, kThreads, 0, stream>>>(
          working, coordinates, device_pivot);
      uint32_t pivot = UINT32_MAX;
      if (!checked(cudaMemcpyAsync(&pivot, device_pivot, 4, cudaMemcpyDeviceToHost, stream),
                   error, error_capacity, "download q1 source coordinate pivot") ||
          !checked(cudaStreamSynchronize(stream), error, error_capacity,
                   "finish q1 source coordinate pivot")) return 1;
      if (pivot == UINT32_MAX) continue;
      compute_pivot_inverse<<<1, 1, 0, stream>>>(working, pivot, prime, device_pivot);
      normalize_candidate<<<(coordinates + kThreads - 1) / kThreads, kThreads, 0, stream>>>(
          working, coordinates, device_pivot, prime);
      normalize_transform<<<(candidates + kThreads - 1) / kThreads, kThreads, 0, stream>>>(
          transform + uint64_t(candidate) * candidates, candidates, device_pivot,
          prime);
      coordinate_pivots[slot][host_ranks[slot]] = pivot;
      host_pivots[slot][host_ranks[slot]] = candidate;
      ++host_ranks[slot];
    }
    if (host_nullity_one_vectors != nullptr && host_ranks[slot] + 1 == candidates) {
      uint32_t dependent = 0;
      while (dependent < candidates &&
             std::find(host_pivots[slot], host_pivots[slot] + host_ranks[slot], dependent) !=
                 host_pivots[slot] + host_ranks[slot])
        ++dependent;
      if (dependent == candidates ||
          !checked(cudaMemcpyAsync(host_nullity_one_vectors + slot * candidates,
                                   transform + uint64_t(dependent) * candidates,
                                   uint64_t(candidates) * 4, cudaMemcpyDeviceToHost,
                                   stream), error, error_capacity,
                   "download q1 nullity-one relation") ||
          !checked(cudaStreamSynchronize(stream), error, error_capacity,
                   "finish q1 nullity-one relation"))
        return 1;
    }
  }
  if (!checked(cudaEventRecord(gram_done, stream), error, error_capacity,
               "record residue finish") ||
      !checked(cudaEventRecord(finished, stream), error, error_capacity,
               "record elimination finish") ||
      !checked(cudaEventSynchronize(finished), error, error_capacity,
               "finish q1 source basis")) return 1;
  const bool consensus = host_ranks[0] == host_ranks[1] &&
      host_ranks[1] == host_ranks[2] &&
      std::equal(host_pivots[0], host_pivots[0] + host_ranks[0], host_pivots[1]) &&
      std::equal(host_pivots[0], host_pivots[0] + host_ranks[0], host_pivots[2]);
  if (!consensus) {
    set_error(error, error_capacity, "three-prime source-basis pivots disagree");
    return 1;
  }
  std::copy(host_pivots[0], host_pivots[0] + host_ranks[0], host_consensus_pivots);
  BasisSelectionStats stats{};
  stats.candidates = candidates; stats.coordinates = coordinates;
  std::copy(host_ranks, host_ranks + 3, stats.ranks);
  stats.pivot_count = host_ranks[0]; stats.consensus = 1;
  stats.input_bytes = uint64_t(candidates) * coordinates * sizeof(int64_t);
  stats.workspace_bytes = required;
  cudaEventElapsedTime(&stats.residue_milliseconds, started, gram_done);
  cudaEventElapsedTime(&stats.elimination_milliseconds, gram_done, finished);
  std::memcpy(stats_output, &stats, sizeof(stats));
  cudaEventDestroy(started); cudaEventDestroy(gram_done); cudaEventDestroy(finished);
  return 0;
}
