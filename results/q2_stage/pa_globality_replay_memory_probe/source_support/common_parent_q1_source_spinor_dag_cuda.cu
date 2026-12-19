// Device-native q1 source-spinor highest-weight construction.
//
// The host supplies only immutable exterior highest vectors and typed Dynkin
// labels.  Exterior weight bases, all relevant PBW frontiers, canonical
// multiplicity bases, tensor raising rows, three-prime RREF, primitive kernel
// reconstruction, the coupled sparse map, and the full exact residual gate are
// constructed on the device.  Only small descriptors, retained pivot rows,
// and the final canonical sparse payload cross PCIe.

#include <cuda_runtime.h>
#include <cub/cub.cuh>

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {

constexpr uint32_t HALF = 1u << 16;
constexpr uint32_t THREADS = 256;
constexpr uint32_t MAX_DOMAIN = 2048;
constexpr uint32_t SKETCH_ROWS = 512;
constexpr uint32_t SKETCHES = 3;
constexpr uint32_t PRIMES[3] = {1073741783u, 1073741723u, 1073741719u};
__device__ __constant__ int HODGE_PAIRING_SIGNS[32] = {
     1, -1,  1, -1, -1,  1, -1,  1,
     1, -1,  1, -1, -1,  1, -1,  1,
    -1,  1, -1,  1,  1, -1,  1, -1,
    -1,  1, -1,  1,  1, -1,  1, -1};
constexpr int ROOTS[5][5] = {
    {2, -2, 0, 0, 0}, {0, 2, -2, 0, 0}, {0, 0, 2, -2, 0},
    {0, 0, 0, 2, -2}, {0, 0, 0, 0, 2}};

__host__ __device__ constexpr int root_component(int root, int axis) {
  return root < 4 ? (axis == root ? 2 : (axis == root + 1 ? -2 : 0))
                  : (axis == 4 ? 2 : 0);
}

__host__ __device__ constexpr uint32_t prime_at(int slot) {
  return slot == 0 ? 1073741783u : (slot == 1 ? 1073741723u : 1073741719u);
}

struct SelectorStats {
  uint32_t candidates, coordinates, ranks[3], pivot_count, consensus;
  uint64_t input_bytes, workspace_bytes;
  float residue_milliseconds, elimination_milliseconds;
};
static_assert(sizeof(SelectorStats) == 56);

extern "C" int adynkra_q1_source_spinor_select_dense_basis(
    int device, const void* device_candidate_coefficients, uint32_t candidates,
    uint32_t coordinates, void* device_workspace, uint64_t workspace_capacity,
    uint32_t* host_consensus_pivots, uint32_t pivot_capacity,
    uint32_t* host_nullity_one_vectors, uint32_t nullity_vector_capacity,
    void* stats_output, void* stream_opaque, char* error, size_t error_capacity);

struct Weight {
  std::array<int, 5> value{};
  bool operator<(const Weight& other) const { return value < other.value; }
  bool operator==(const Weight& other) const { return value == other.value; }
};

struct Coordinate {
  std::array<uint8_t, 5> count{};
  uint32_t depth() const {
    return std::accumulate(count.begin(), count.end(), uint32_t(0));
  }
  bool operator<(const Coordinate& other) const { return count < other.count; }
  bool operator==(const Coordinate& other) const { return count == other.count; }
};

struct Word {
  std::vector<uint8_t> roots;
  bool operator<(const Word& other) const { return roots < other.roots; }
};

struct Space {
  Coordinate coordinate;
  Weight weight;
  uint32_t dimension = 0;
  uint32_t multiplicity = 0;
  uint32_t* masks = nullptr;
  int64_t* states = nullptr;  // basis-major, dense in masks
  std::vector<Word> words;
  uint64_t maximum_absolute = 0;
};

struct BasisWorkspace {
  uint64_t *left_keys = nullptr, *right_keys = nullptr;
  uint32_t *left_masks = nullptr, *right_masks = nullptr;
  uint32_t *counts = nullptr, *offsets = nullptr, *total = nullptr;
  void* temporary = nullptr;
  size_t temporary_bytes = 0;
  uint64_t resident = 0, high_water = 0;
};

struct OutputHeader {
  char magic[8];
  uint32_t version, degree, domain_dimension, rank, nullity, prime_count;
  uint32_t coupled_terms, weight_spaces, maximum_frontier_candidates;
  uint32_t exact_residuals[5], mutation_residuals[5];
  uint64_t maximum_absolute_coefficient, maximum_absolute_accumulator;
  uint64_t basis_microseconds, tensor_microseconds, peak_device_bytes;
  char source_label[8], target_label[8];
};

struct RetainedRow {
  uint64_t key = 0;
  std::vector<int64_t> exact;
};

struct RankState {
  uint32_t columns = 0;
  uint32_t* ranks = nullptr;
  uint32_t* modular_basis = nullptr;  // prime-major, columns x columns
  uint32_t* pivot_columns = nullptr;  // prime-major
  uint64_t* pivot_keys = nullptr;     // prime-major
  unsigned long long* nonzero_after_kernel = nullptr;
  std::vector<RetainedRow> retained;
};

void check(cudaError_t result, const char* action) {
  if (result != cudaSuccess)
    throw std::runtime_error(std::string(action) + ": " + cudaGetErrorString(result));
}

template <typename T> T* allocate(size_t count) {
  T* result = nullptr;
  const size_t bytes = std::max<size_t>(count, 1) * sizeof(T);
  const auto status = cudaMalloc(reinterpret_cast<void**>(&result), bytes);
  if (status != cudaSuccess) {
    size_t free_bytes=0,total_bytes=0;
    cudaMemGetInfo(&free_bytes,&total_bytes);
    throw std::runtime_error("allocation bytes=" + std::to_string(bytes) +
      " free_bytes=" + std::to_string(free_bytes) + " error=" + cudaGetErrorString(status));
  }
  return result;
}

uint64_t magnitude(int64_t value) {
  return value < 0 ? uint64_t(-(value + 1)) + 1 : uint64_t(value);
}

__host__ __device__ int spin_weight(int index, int axis) {
  return ((index >> (4 - axis)) & 1) == 0 ? 1 : -1;
}

__host__ __device__ uint64_t weight_key(int degree, const int weight[5]) {
  uint64_t key = uint64_t(degree);
  for (int axis = 0; axis < 5; ++axis) {
    if (weight[axis] < -32 || weight[axis] > 31) return ~0ull;
    key |= uint64_t(weight[axis] + 32) << (5 + 6 * axis);
  }
  return key;
}

__global__ void half_records(int offset, uint64_t* keys, uint32_t* masks) {
  const uint32_t mask = blockIdx.x * blockDim.x + threadIdx.x;
  if (mask >= HALF) return;
  int weight[5] = {};
  for (int bit = 0; bit < 16; ++bit)
    if ((mask >> bit) & 1u)
      for (int axis = 0; axis < 5; ++axis)
        weight[axis] += spin_weight(offset + bit, axis);
  keys[mask] = weight_key(__popc(mask), weight);
  masks[mask] = mask;
}

__device__ uint32_t lower_bound_u64(const uint64_t* values, uint32_t size,
                                    uint64_t key) {
  uint32_t left = 0, right = size;
  while (left < right) {
    const uint32_t middle = left + (right - left) / 2;
    if (values[middle] < key) left = middle + 1; else right = middle;
  }
  return left;
}

__device__ uint32_t upper_bound_u64(const uint64_t* values, uint32_t size,
                                    uint64_t key) {
  uint32_t left = 0, right = size;
  while (left < right) {
    const uint32_t middle = left + (right - left) / 2;
    if (values[middle] <= key) left = middle + 1; else right = middle;
  }
  return left;
}

__global__ void pair_counts(uint32_t degree, const int* target,
                            const uint64_t* right_keys,
                            const uint32_t* left_masks, uint32_t* counts) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= HALF) return;
  const uint32_t mask = left_masks[index];
  const int left_degree = __popc(mask);
  if (left_degree > int(degree) || int(degree) - left_degree > 16) {
    counts[index] = 0;
    return;
  }
  int left_weight[5]{};
  for (int bit = 0; bit < 16; ++bit)
    if ((mask >> bit) & 1u)
      for (int axis = 0; axis < 5; ++axis)
        left_weight[axis] += spin_weight(bit, axis);
  int needed[5];
  for (int axis = 0; axis < 5; ++axis) needed[axis] = target[axis] - left_weight[axis];
  const uint64_t key = weight_key(int(degree) - left_degree, needed);
  counts[index] = key == ~0ull ? 0 : upper_bound_u64(right_keys, HALF, key) -
                                      lower_bound_u64(right_keys, HALF, key);
}

__global__ void finish_count(const uint32_t* counts, const uint32_t* offsets,
                             uint32_t size, uint32_t* total) {
  if (blockIdx.x == 0 && threadIdx.x == 0)
    *total = offsets[size - 1] + counts[size - 1];
}

__global__ void emit_pairs(uint32_t degree, const int* target,
                           const uint64_t* right_keys,
                           const uint32_t* right_masks,
                           const uint32_t* left_masks,
                           const uint32_t* offsets, uint32_t* output) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= HALF) return;
  const uint32_t mask = left_masks[index];
  const int left_degree = __popc(mask);
  if (left_degree > int(degree) || int(degree) - left_degree > 16) return;
  int left_weight[5]{};
  for (int bit = 0; bit < 16; ++bit)
    if ((mask >> bit) & 1u)
      for (int axis = 0; axis < 5; ++axis)
        left_weight[axis] += spin_weight(bit, axis);
  int needed[5];
  for (int axis = 0; axis < 5; ++axis) needed[axis] = target[axis] - left_weight[axis];
  const uint64_t key = weight_key(int(degree) - left_degree, needed);
  if (key == ~0ull) return;
  uint32_t at = offsets[index];
  for (uint32_t right = lower_bound_u64(right_keys, HALF, key);
       right < upper_bound_u64(right_keys, HALF, key); ++right)
    output[at++] = mask | (right_masks[right] << 16);
}

__device__ int find_mask(const uint32_t* masks, uint32_t size, uint32_t key) {
  uint32_t left = 0, right = size;
  while (left < right) {
    const uint32_t middle = left + (right - left) / 2;
    if (masks[middle] < key) left = middle + 1; else right = middle;
  }
  return left < size && masks[left] == key ? int(left) : -1;
}

__device__ int hodge_inversion_sign(uint32_t mask, uint32_t complement) {
  uint32_t inversions = 0;
  for (uint32_t index = 0; index < 32; ++index)
    if ((mask >> index) & 1u)
      inversions += __popc(complement & ((uint32_t(1) << index) - 1u));
  return (inversions & 1u) ? -1 : 1;
}

// Invert the pinned B5-equivariant Lambda^15(S) -> Lambda^17(S) Hodge map.
// The forward sign is its own inverse because every coefficient is +/-1.
__global__ void inverse_hodge17_to15(
    const uint32_t* degree15_masks, uint32_t degree15_dimension,
    const uint32_t* degree17_masks, uint32_t degree17_dimension,
    const int64_t* degree17_coefficients, int64_t* degree15_coefficients,
    uint32_t* invalid_count) {
  const uint32_t ordinal = blockIdx.x * blockDim.x + threadIdx.x;
  if (ordinal >= degree15_dimension) return;
  const uint32_t source_mask = degree15_masks[ordinal];
  uint32_t paired = 0;
  int sign = -1;  // (-1)^(15*14/2)
  for (uint32_t index = 0; index < 32; ++index) {
    if (((source_mask >> index) & 1u) == 0) continue;
    paired |= uint32_t(1) << (31 - index);
    sign *= HODGE_PAIRING_SIGNS[index];
  }
  const uint32_t output_mask = ~paired;
  sign *= hodge_inversion_sign(paired, output_mask);
  const int source = find_mask(degree17_masks, degree17_dimension, output_mask);
  if (source < 0) {
    atomicAdd(invalid_count, 1u);
    degree15_coefficients[ordinal] = 0;
    return;
  }
  degree15_coefficients[ordinal] = sign * degree17_coefficients[source];
}

__device__ int replacement_sign(uint32_t mask, int from, int to) {
  const int low = min(from, to), high = max(from, to);
  const uint32_t interval = high == low + 1 ? 0u :
      (((1u << high) - 1u) ^ ((1u << (low + 1)) - 1u));
  return (__popc(mask & interval) & 1) ? -1 : 1;
}

__device__ int shifted_spinor(int index, int root, int direction) {
  int desired[5];
  for (int axis = 0; axis < 5; ++axis)
    desired[axis] = spin_weight(index, axis) + direction * root_component(root, axis);
  for (int candidate = 0; candidate < 32; ++candidate) {
    bool equal = true;
    for (int axis = 0; axis < 5; ++axis)
      equal &= spin_weight(candidate, axis) == desired[axis];
    if (equal) return candidate;
  }
  return -1;
}

int shifted_spinor_host(int index, int root, int direction) {
  int desired[5];
  for (int axis = 0; axis < 5; ++axis)
    desired[axis] = spin_weight(index, axis) + direction * ROOTS[root][axis];
  for (int candidate = 0; candidate < 32; ++candidate) {
    bool equal = true;
    for (int axis = 0; axis < 5; ++axis)
      equal &= spin_weight(candidate, axis) == desired[axis];
    if (equal) return candidate;
  }
  return -1;
}

__global__ void lower_states(const uint32_t* source_masks,
                             const int64_t* source, uint32_t source_dimension,
                             uint32_t source_basis, const uint32_t* target_masks,
                             uint32_t target_dimension, int root,
                             uint32_t target_basis, int64_t* target) {
  const uint64_t flat = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t total = uint64_t(source_basis) * source_dimension;
  if (flat >= total) return;
  const uint32_t basis = flat / source_dimension;
  const uint32_t coordinate = flat % source_dimension;
  const int64_t coefficient = source[flat];
  if (coefficient == 0) return;
  const uint32_t mask = source_masks[coordinate];
  for (int upper = 0; upper < 32; ++upper) {
    if (((mask >> upper) & 1u) == 0) continue;
    const int lower = shifted_spinor(upper, root, -1);
    if (lower < 0 || ((mask >> lower) & 1u)) continue;
    const uint32_t output = (mask ^ (1u << upper)) | (1u << lower);
    const int destination = find_mask(target_masks, target_dimension, output);
    if (destination >= 0)
      atomicAdd(reinterpret_cast<unsigned long long*>(
                    target + uint64_t(target_basis + basis) * target_dimension + destination),
                static_cast<unsigned long long>(
                    coefficient * replacement_sign(mask, upper, lower)));
  }
}

__global__ void raise_states_into_matrix(
    const uint32_t* source_masks, const int64_t* source,
    uint32_t source_dimension, uint32_t source_basis,
    const uint32_t* target_masks, uint32_t target_dimension, int root,
    const uint32_t* global_columns, uint32_t total_columns, int64_t* matrix) {
  const uint64_t flat = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t total = uint64_t(source_basis) * source_dimension;
  if (flat >= total) return;
  const uint32_t basis = flat / source_dimension;
  const uint32_t coordinate = flat % source_dimension;
  const int64_t coefficient = source[flat];
  if (coefficient == 0) return;
  const uint32_t mask = source_masks[coordinate];
  const uint32_t column = global_columns[basis];
  if (column >= total_columns) return;
  for (int lower = 0; lower < 32; ++lower) {
    if (((mask >> lower) & 1u) == 0) continue;
    const int upper = shifted_spinor(lower, root, 1);
    if (upper < 0 || ((mask >> upper) & 1u)) continue;
    const uint32_t output = (mask ^ (1u << lower)) | (1u << upper);
    const int destination = find_mask(target_masks, target_dimension, output);
    if (destination >= 0)
      atomicAdd(reinterpret_cast<unsigned long long*>(
                    matrix + uint64_t(column) * target_dimension + destination),
                static_cast<unsigned long long>(
                    coefficient * replacement_sign(mask, lower, upper)));
  }
}

__global__ void add_states_into_matrix(const int64_t* source,
                                       uint32_t dimension, uint32_t basis,
                                       const uint32_t* global_columns,
                                       uint32_t total_columns, int64_t* matrix) {
  const uint64_t flat = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t total = uint64_t(basis) * dimension;
  if (flat >= total) return;
  const uint32_t local = flat / dimension;
  const uint32_t coordinate = flat % dimension;
  const uint32_t column = global_columns[local];
  if (column < total_columns && source[flat] != 0)
    atomicAdd(reinterpret_cast<unsigned long long*>(
                  matrix + uint64_t(column) * dimension + coordinate),
              static_cast<unsigned long long>(source[flat]));
}

__global__ void max_absolute_kernel(const int64_t* values, uint64_t count,
                                    unsigned long long* maximum) {
  const uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (index >= count) return;
  const int64_t value = values[index];
  const unsigned long long absolute = value < 0 ?
      static_cast<unsigned long long>(-(value + 1)) + 1ull :
      static_cast<unsigned long long>(value);
  atomicMax(maximum, absolute);
}

__global__ void candidate_maxima_kernel(const int64_t* values,
                                        uint32_t candidates,
                                        uint32_t coordinates,
                                        unsigned long long* maxima) {
  const uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t count = uint64_t(candidates) * coordinates;
  if (index >= count) return;
  const int64_t value = values[index];
  const unsigned long long absolute = value < 0 ?
      static_cast<unsigned long long>(-(value + 1)) + 1ull :
      static_cast<unsigned long long>(value);
  atomicMax(maxima + index / coordinates, absolute);
}

__device__ uint32_t mod_signed(int64_t value, uint32_t prime) {
  int64_t result = value % int64_t(prime);
  if (result < 0) result += prime;
  return uint32_t(result);
}

__device__ uint32_t mul_mod(uint32_t a, uint32_t b, uint32_t p) {
  return uint32_t(uint64_t(a) * b % p);
}

__device__ uint32_t pow_mod(uint32_t a, uint32_t e, uint32_t p) {
  uint32_t r = 1;
  while (e) { if (e & 1u) r = mul_mod(r, a, p); a = mul_mod(a, a, p); e >>= 1; }
  return r;
}

// One deterministic block processes canonical exterior coordinates.  Until
// rank n-1 it retains echelon rows.  Afterwards it checks the implied kernel
// on every remaining row, avoiding an expensive rank reduction per coordinate.
__global__ void consume_tensor_rows(const int64_t* matrix, uint32_t rows,
                                    uint32_t columns, uint64_t row_key_base,
                                    uint32_t* basis, uint32_t* pivots,
                                    uint64_t* pivot_keys, uint32_t* ranks,
                                    unsigned long long* residual_counts) {
  if (blockIdx.x != 0 || threadIdx.x != 0) return;
  for (uint32_t prime_slot = 0; prime_slot < 3; ++prime_slot) {
    const uint32_t prime = prime_at(prime_slot);
    uint32_t* prime_basis = basis + uint64_t(prime_slot) * columns * columns;
    uint32_t* prime_pivots = pivots + prime_slot * columns;
    uint64_t* prime_keys = pivot_keys + uint64_t(prime_slot) * columns;
    uint32_t rank = ranks[prime_slot];
    for (uint32_t row_index = 0; row_index < rows; ++row_index) {
      uint32_t row[MAX_DOMAIN];
      for (uint32_t column = 0; column < columns; ++column)
        row[column] = mod_signed(matrix[uint64_t(column) * rows + row_index], prime);
      for (uint32_t at = 0; at < rank; ++at) {
        const uint32_t pivot = prime_pivots[at];
        const uint32_t factor = row[pivot];
        if (factor == 0) continue;
        const uint32_t* retained = prime_basis + uint64_t(at) * columns;
        for (uint32_t column = pivot; column < columns; ++column) {
          const uint32_t sub = mul_mod(factor, retained[column], prime);
          row[column] = row[column] >= sub ? row[column] - sub : row[column] + prime - sub;
        }
      }
      uint32_t pivot = columns;
      for (uint32_t column = 0; column < columns; ++column)
        if (row[column] != 0) { pivot = column; break; }
      if (pivot == columns) continue;
      if (rank + 1 >= columns) {
        atomicAdd(residual_counts + prime_slot, 1ull);
        continue;
      }
      const uint32_t inverse = pow_mod(row[pivot], prime - 2, prime);
      uint32_t* retained = prime_basis + uint64_t(rank) * columns;
      for (uint32_t column = pivot; column < columns; ++column)
        retained[column] = mul_mod(row[column], inverse, prime);
      prime_pivots[rank] = pivot;
      prime_keys[rank] = row_key_base + row_index;
      ++rank;
    }
    ranks[prime_slot] = rank;
  }
}

__global__ void exact_kernel_residual(
    const int64_t* matrix, uint32_t rows, uint32_t columns,
    const int64_t* kernel, unsigned long long* count,
    unsigned long long* maximum) {
  const uint32_t row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= rows) return;
  int64_t total = 0;
  for (uint32_t column = 0; column < columns; ++column)
    total += matrix[uint64_t(column) * rows + row] * kernel[column];
  if (total != 0) {
    atomicAdd(count, 1ull);
    const unsigned long long absolute = total < 0 ?
        static_cast<unsigned long long>(-(total + 1)) + 1ull : uint64_t(total);
    atomicMax(maximum, absolute);
  }
}

__global__ void nonzero_row_flags(const int64_t* matrix, uint32_t rows,
                                  uint32_t columns, uint8_t* flags,
                                  uint32_t* indices) {
  const uint32_t row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row >= rows) return;
  bool nonzero = false;
  for (uint32_t column = 0; column < columns && !nonzero; ++column)
    nonzero = matrix[uint64_t(column) * rows + row] != 0;
  flags[row] = nonzero;
  indices[row] = row;
}

__global__ void gather_exact_rows(const int64_t* matrix, uint32_t rows,
                                  uint32_t columns,
                                  const uint32_t* selected_indices,
                                  uint32_t selected_offset,
                                  uint32_t selected_count,
                                  uint32_t candidate_offset,
                                  int64_t* candidates) {
  const uint64_t flat = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t count = uint64_t(selected_count) * columns;
  if (flat >= count) return;
  const uint32_t selected = flat / columns;
  const uint32_t column = flat % columns;
  const uint32_t row = selected_indices[selected_offset + selected];
  candidates[uint64_t(candidate_offset + selected) * columns + column] =
      matrix[uint64_t(column) * rows + row];
}

__device__ uint64_t mix64(uint64_t value) {
  value ^= value >> 30;
  value *= 0xbf58476d1ce4e5b9ull;
  value ^= value >> 27;
  value *= 0x94d049bb133111ebull;
  return value ^ (value >> 31);
}

__global__ void accumulate_exact_sketches(
    const int64_t* matrix, uint32_t rows, uint32_t columns,
    uint64_t row_key_base, int64_t* sketches) {
  const uint64_t flat = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t count = uint64_t(rows) * columns;
  if (flat >= count) return;
  const uint32_t column = flat / rows;
  const uint32_t row = flat % rows;
  const int64_t value = matrix[flat];
  if (value == 0) return;
  for (uint32_t sketch = 0; sketch < SKETCHES; ++sketch) {
    const uint64_t hash = mix64(row_key_base + row +
        0x9e3779b97f4a7c15ull * uint64_t(sketch + 1));
    const uint32_t bucket = uint32_t(hash) & (SKETCH_ROWS - 1);
    const int64_t signed_value = (hash >> 63) ? -value : value;
    atomicAdd(reinterpret_cast<unsigned long long*>(
        sketches + (uint64_t(sketch) * SKETCH_ROWS + bucket) * columns + column),
        static_cast<unsigned long long>(signed_value));
  }
}

__global__ void combine_states(const int64_t* states, uint32_t basis,
                               uint32_t dimension, const int64_t* coefficients,
                               int64_t* output) {
  const uint32_t coordinate = blockIdx.x * blockDim.x + threadIdx.x;
  if (coordinate >= dimension) return;
  int64_t total = 0;
  for (uint32_t state = 0; state < basis; ++state)
    total += states[uint64_t(state) * dimension + coordinate] * coefficients[state];
  output[coordinate] = total;
}

void reserve_temp(BasisWorkspace& workspace, size_t bytes) {
  if (bytes <= workspace.temporary_bytes) return;
  if (workspace.temporary) cudaFree(workspace.temporary);
  workspace.temporary = allocate<uint8_t>(bytes);
  workspace.temporary_bytes = bytes;
  workspace.high_water = std::max(workspace.high_water,
                                   workspace.resident + uint64_t(bytes));
}

void initialize_workspace(BasisWorkspace& workspace) {
  workspace.left_keys = allocate<uint64_t>(HALF);
  workspace.right_keys = allocate<uint64_t>(HALF);
  workspace.left_masks = allocate<uint32_t>(HALF);
  workspace.right_masks = allocate<uint32_t>(HALF);
  workspace.counts = allocate<uint32_t>(HALF);
  workspace.offsets = allocate<uint32_t>(HALF);
  workspace.total = allocate<uint32_t>(1);
  workspace.resident = uint64_t(HALF) * 32 + 4;
  workspace.high_water = workspace.resident;
  uint64_t *left_keys2 = allocate<uint64_t>(HALF),
           *right_keys2 = allocate<uint64_t>(HALF);
  uint32_t *left_masks2 = allocate<uint32_t>(HALF),
           *right_masks2 = allocate<uint32_t>(HALF);
  half_records<<<256, 256>>>(0, workspace.left_keys, workspace.left_masks);
  half_records<<<256, 256>>>(16, workspace.right_keys, workspace.right_masks);
  size_t bytes = 0;
  cub::DeviceRadixSort::SortPairs(nullptr, bytes, workspace.left_keys, left_keys2,
                                  workspace.left_masks, left_masks2, HALF);
  reserve_temp(workspace, bytes);
  cub::DeviceRadixSort::SortPairs(workspace.temporary, bytes, workspace.left_keys,
                                  left_keys2, workspace.left_masks, left_masks2, HALF);
  cub::DeviceRadixSort::SortPairs(workspace.temporary, bytes, workspace.right_keys,
                                  right_keys2, workspace.right_masks, right_masks2, HALF);
  cudaFree(workspace.left_keys); cudaFree(workspace.left_masks);
  cudaFree(workspace.right_keys); cudaFree(workspace.right_masks);
  workspace.left_keys = left_keys2; workspace.left_masks = left_masks2;
  workspace.right_keys = right_keys2; workspace.right_masks = right_masks2;
  check(cudaDeviceSynchronize(), "initialize canonical half bases");
}

uint32_t* build_masks(uint32_t degree, const Weight& weight,
                      BasisWorkspace& workspace, uint32_t& dimension) {
  int* device_weight = allocate<int>(5);
  check(cudaMemcpy(device_weight, weight.value.data(), 20, cudaMemcpyHostToDevice),
        "upload weight");
  pair_counts<<<256, 256>>>(degree, device_weight, workspace.right_keys,
                            workspace.left_masks, workspace.counts);
  size_t bytes = 0;
  cub::DeviceScan::ExclusiveSum(nullptr, bytes, workspace.counts,
                                workspace.offsets, HALF);
  reserve_temp(workspace, bytes);
  cub::DeviceScan::ExclusiveSum(workspace.temporary, bytes, workspace.counts,
                                workspace.offsets, HALF);
  finish_count<<<1, 1>>>(workspace.counts, workspace.offsets, HALF, workspace.total);
  check(cudaMemcpy(&dimension, workspace.total, 4, cudaMemcpyDeviceToHost),
        "download weight dimension");
  uint32_t* unsorted = allocate<uint32_t>(dimension);
  uint32_t* sorted = allocate<uint32_t>(dimension);
  emit_pairs<<<256, 256>>>(degree, device_weight, workspace.right_keys,
                           workspace.right_masks, workspace.left_masks,
                           workspace.offsets, unsorted);
  cub::DeviceRadixSort::SortKeys(nullptr, bytes, unsorted, sorted, dimension);
  reserve_temp(workspace, bytes);
  cub::DeviceRadixSort::SortKeys(workspace.temporary, bytes, unsorted, sorted, dimension);
  cudaFree(unsorted); cudaFree(device_weight);
  return sorted;
}

Weight highest_weight(const std::string& label) {
  if (label.size() != 5) throw std::runtime_error("invalid Dynkin label");
  Weight result;
  for (int axis = 0; axis < 5; ++axis) {
    int sum = 0;
    for (int at = axis; at < 4; ++at) sum += label[at] - '0';
    result.value[axis] = 2 * sum + label[4] - '0';
  }
  return result;
}

Weight subtract_roots(const Weight& highest, const Coordinate& coordinate) {
  Weight result = highest;
  for (int root = 0; root < 5; ++root)
    for (int axis = 0; axis < 5; ++axis)
      result.value[axis] -= int(coordinate.count[root]) * ROOTS[root][axis];
  return result;
}

bool lowering_coordinate(const Weight& upper, const Weight& lower,
                         Coordinate& output) {
  int previous = 0;
  for (int axis = 0; axis < 5; ++axis) {
    const int difference = upper.value[axis] - lower.value[axis];
    const int numerator = difference + 2 * previous;
    if (numerator < 0 || (numerator & 1)) return false;
    const int value = numerator / 2;
    if (value > 255) return false;
    output.count[axis] = uint8_t(value);
    previous = value;
  }
  return true;
}

std::map<Coordinate, int> endpoint_coordinates(const Weight& source,
                                                const Weight& target) {
  std::map<Coordinate, int> result;
  for (int spinor = 0; spinor < 32; ++spinor) {
    Weight wanted = target;
    for (int axis = 0; axis < 5; ++axis)
      wanted.value[axis] -= spin_weight(spinor, axis);
    Coordinate coordinate;
    if (lowering_coordinate(source, wanted, coordinate)) result.emplace(coordinate, spinor);
  }
  return result;
}

bool relevant_coordinate(const Coordinate& coordinate,
                         const std::map<Coordinate, int>& endpoints) {
  for (const auto& [endpoint, _] : endpoints) {
    bool contained = true;
    for (int root = 0; root < 5; ++root)
      contained &= coordinate.count[root] <= endpoint.count[root];
    if (contained) return true;
  }
  return false;
}

void destroy_space(Space& space) {
  if (space.masks) cudaFree(space.masks);
  if (space.states) cudaFree(space.states);
  space.masks = nullptr; space.states = nullptr;
}

uint64_t device_max_absolute(const int64_t* values, uint64_t count) {
  unsigned long long* device_maximum = allocate<unsigned long long>(1);
  check(cudaMemset(device_maximum, 0, 8), "clear maximum");
  max_absolute_kernel<<<uint32_t((count + THREADS - 1) / THREADS), THREADS>>>(
      values, count, device_maximum);
  unsigned long long result = 0;
  check(cudaMemcpy(&result, device_maximum, 8, cudaMemcpyDeviceToHost),
        "download maximum");
  cudaFree(device_maximum);
  return result;
}

Space make_highest(uint32_t degree, const Weight& source_weight,
                   const std::vector<int64_t>& coefficients,
                   BasisWorkspace& workspace) {
  Space highest;
  highest.weight = source_weight;
  highest.dimension = 0;
  highest.masks = build_masks(degree, source_weight, workspace, highest.dimension);
  if (highest.dimension != coefficients.size())
    throw std::runtime_error("highest fixture dimension mismatch");
  highest.states = allocate<int64_t>(highest.dimension);
  check(cudaMemcpy(highest.states, coefficients.data(), uint64_t(highest.dimension) * 8,
                   cudaMemcpyHostToDevice), "upload exact highest vector");
  highest.multiplicity = 1;
  highest.words = {Word{}};
  highest.maximum_absolute = 0;
  for (int64_t value : coefficients)
    highest.maximum_absolute = std::max(highest.maximum_absolute, magnitude(value));
  uint32_t* device_column = allocate<uint32_t>(1);
  const uint32_t column = 0;
  check(cudaMemcpy(device_column, &column, 4, cudaMemcpyHostToDevice),
        "upload highest-state validation column");
  for (uint32_t root = 0; root < 5; ++root) {
    Weight raised_weight = source_weight;
    for (uint32_t axis = 0; axis < 5; ++axis)
      raised_weight.value[axis] += ROOTS[root][axis];
    uint32_t raised_dimension = 0;
    uint32_t* raised_masks = build_masks(degree, raised_weight, workspace,
                                         raised_dimension);
    int64_t* residual = allocate<int64_t>(raised_dimension);
    check(cudaMemset(residual, 0, uint64_t(raised_dimension) * 8),
          "clear highest-state raising residual");
    raise_states_into_matrix<<<
        uint32_t((uint64_t(highest.dimension) + THREADS - 1) / THREADS),
        THREADS>>>(highest.masks, highest.states, highest.dimension, 1,
                   raised_masks, raised_dimension, root, device_column, 1,
                   residual);
    check(cudaDeviceSynchronize(), "finish highest-state raising validation");
    if (device_max_absolute(residual, raised_dimension) != 0)
      throw std::runtime_error("input exterior fixture is not highest weight");
    cudaFree(raised_masks);
    cudaFree(residual);
  }
  cudaFree(device_column);
  return highest;
}

struct CandidateSource {
  const Space* parent;
  uint32_t basis;
  uint8_t root;
  Word word;
};

Space build_child(uint32_t degree, const Coordinate& coordinate,
                  const Weight& source_highest,
                  const std::vector<CandidateSource>& ordered_candidates,
                  BasisWorkspace& workspace, uint64_t& selector_microseconds,
                  uint32_t& maximum_candidates) {
  if (ordered_candidates.empty()) throw std::runtime_error("empty real DAG frontier");
  if (ordered_candidates.size() > MAX_DOMAIN)
    throw std::runtime_error("real DAG frontier exceeds device selector capacity");
  Space child;
  child.coordinate = coordinate;
  child.weight = subtract_roots(source_highest, coordinate);
  child.masks = build_masks(degree, child.weight, workspace, child.dimension);
  const uint32_t candidates = uint32_t(ordered_candidates.size());
  maximum_candidates = std::max(maximum_candidates, candidates);
  int64_t* candidate_states = allocate<int64_t>(uint64_t(candidates) * child.dimension);
  check(cudaMemset(candidate_states, 0, uint64_t(candidates) * child.dimension * 8),
        "clear real DAG candidates");
  for (uint32_t candidate = 0; candidate < candidates; ++candidate) {
    const CandidateSource& source = ordered_candidates[candidate];
    if (source.parent->maximum_absolute > uint64_t(INT64_MAX) / degree)
      throw std::runtime_error("real DAG lowering coefficient bound exceeds i64");
    lower_states<<<uint32_t((uint64_t(source.parent->dimension) + THREADS - 1) / THREADS),
                   THREADS>>>(source.parent->masks,
                              source.parent->states + uint64_t(source.basis) * source.parent->dimension,
                              source.parent->dimension, 1, child.masks, child.dimension,
                              source.root, candidate, candidate_states);
  }
  check(cudaDeviceSynchronize(), "finish real DAG candidate lowering");
  unsigned long long* device_maxima = allocate<unsigned long long>(candidates);
  check(cudaMemset(device_maxima, 0, uint64_t(candidates) * 8),
        "clear real DAG candidate maxima");
  candidate_maxima_kernel<<<uint32_t((uint64_t(candidates) * child.dimension +
                                      THREADS - 1) / THREADS), THREADS>>>(
      candidate_states, candidates, child.dimension, device_maxima);
  std::vector<unsigned long long> maxima(candidates);
  check(cudaMemcpy(maxima.data(), device_maxima, uint64_t(candidates) * 8,
                   cudaMemcpyDeviceToHost), "download real DAG candidate maxima");
  cudaFree(device_maxima);
  std::vector<uint32_t> nonzero;
  for (uint32_t candidate = 0; candidate < candidates; ++candidate)
    if (maxima[candidate] != 0) nonzero.push_back(candidate);
  if (nonzero.empty()) {
    cudaFree(candidate_states); cudaFree(child.masks); child.masks = nullptr;
    return child;
  }
  if (nonzero.size() != candidates) {
    int64_t* compact = allocate<int64_t>(uint64_t(nonzero.size()) * child.dimension);
    for (uint32_t at = 0; at < nonzero.size(); ++at)
      check(cudaMemcpy(compact + uint64_t(at) * child.dimension,
                       candidate_states + uint64_t(nonzero[at]) * child.dimension,
                       uint64_t(child.dimension) * 8, cudaMemcpyDeviceToDevice),
            "compact nonzero real DAG candidate");
    cudaFree(candidate_states); candidate_states = compact;
  }
  const uint32_t active_candidates = uint32_t(nonzero.size());
  const uint64_t workspace_bytes =
      (uint64_t(active_candidates) * child.dimension +
       uint64_t(active_candidates) * active_candidates) * 4 + 4;
  void* selector_workspace = allocate<uint8_t>(workspace_bytes);
  std::vector<uint32_t> pivots(active_candidates, UINT32_MAX);
  SelectorStats stats{};
  char error[512]{};
  const auto started = std::chrono::steady_clock::now();
  const int rc = adynkra_q1_source_spinor_select_dense_basis(
      0, candidate_states, active_candidates, child.dimension, selector_workspace,
      workspace_bytes, pivots.data(), active_candidates, nullptr, 0, &stats, nullptr,
      error, sizeof(error));
  selector_microseconds += uint64_t(std::chrono::duration<double, std::micro>(
      std::chrono::steady_clock::now() - started).count());
  cudaFree(selector_workspace);
  if (rc != 0 || !stats.consensus || stats.pivot_count == 0)
    throw std::runtime_error(std::string("real DAG basis selection failed: ") + error);
  child.multiplicity = stats.pivot_count;
  child.states = allocate<int64_t>(uint64_t(child.multiplicity) * child.dimension);
  child.words.reserve(child.multiplicity);
  for (uint32_t basis = 0; basis < child.multiplicity; ++basis) {
    const uint32_t compact_original = pivots[basis];
    const uint32_t original = nonzero[compact_original];
    check(cudaMemcpy(child.states + uint64_t(basis) * child.dimension,
                     candidate_states + uint64_t(compact_original) * child.dimension,
                     uint64_t(child.dimension) * 8, cudaMemcpyDeviceToDevice),
          "retain canonical real DAG state");
    child.words.push_back(ordered_candidates[original].word);
  }
  child.maximum_absolute = device_max_absolute(
      child.states, uint64_t(child.multiplicity) * child.dimension);
  cudaFree(candidate_states);
  return child;
}

std::map<Coordinate, Space> build_next_frontier(
    uint32_t degree, const Weight& source_highest,
    const std::map<Coordinate, Space>& current,
    const std::map<Coordinate, int>& endpoints, BasisWorkspace& workspace,
    uint64_t& selector_microseconds, uint32_t& maximum_candidates) {
  std::map<Coordinate, std::vector<CandidateSource>> grouped;
  for (const auto& [coordinate, parent] : current) {
    for (uint8_t root = 0; root < 5; ++root) {
      Coordinate child = coordinate;
      ++child.count[root];
      if (!relevant_coordinate(child, endpoints)) continue;
      for (uint32_t basis = 0; basis < parent.multiplicity; ++basis) {
        Word word = parent.words[basis];
        word.roots.push_back(root);
        grouped[child].push_back(CandidateSource{&parent, basis, root, std::move(word)});
      }
    }
  }
  std::map<Coordinate, Space> next;
  for (auto& [coordinate, candidates] : grouped) {
    std::sort(candidates.begin(), candidates.end(),
              [](const CandidateSource& left, const CandidateSource& right) {
                return left.word.roots < right.word.roots;
              });
    candidates.erase(std::unique(candidates.begin(), candidates.end(),
        [](const CandidateSource& a, const CandidateSource& b) {
          return a.word.roots == b.word.roots;
        }), candidates.end());
    Space child = build_child(degree, coordinate, source_highest, candidates,
                              workspace, selector_microseconds,
                              maximum_candidates);
    if (child.multiplicity != 0) next.emplace(coordinate, std::move(child));
  }
  return next;
}

void destroy_frontier(std::map<Coordinate, Space>& frontier) {
  for (auto& [_, space] : frontier) destroy_space(space);
  frontier.clear();
}

std::vector<int64_t> read_fixture(const std::string& path, uint32_t width) {
  std::ifstream input(path, std::ios::binary | std::ios::ate);
  if (!input) throw std::runtime_error("cannot open highest fixture");
  const size_t bytes = size_t(input.tellg());
  if (bytes == 0 || bytes % width != 0 || (width != 2 && width != 8))
    throw std::runtime_error("invalid highest fixture width");
  input.seekg(0);
  std::vector<uint8_t> payload(bytes);
  input.read(reinterpret_cast<char*>(payload.data()), bytes);
  std::vector<int64_t> result(bytes / width);
  for (size_t index = 0; index < result.size(); ++index) {
    if (width == 2) {
      int16_t value;
      std::memcpy(&value, payload.data() + index * 2, 2);
      result[index] = value;
    } else {
      std::memcpy(&result[index], payload.data() + index * 8, 8);
    }
  }
  return result;
}

uint32_t inverse_host(uint32_t value, uint32_t prime) {
  uint64_t result = 1, base = value;
  uint32_t exponent = prime - 2;
  while (exponent) {
    if (exponent & 1) result = result * base % prime;
    base = base * base % prime;
    exponent >>= 1;
  }
  return uint32_t(result);
}

std::vector<int64_t> reconstruct_kernel(const RankState& rank) {
  const uint32_t n = rank.columns;
  std::vector<uint32_t> bases(uint64_t(3) * n * n), pivots(3 * n);
  check(cudaMemcpy(bases.data(), rank.modular_basis, bases.size() * 4,
                   cudaMemcpyDeviceToHost), "download tensor echelon");
  check(cudaMemcpy(pivots.data(), rank.pivot_columns, pivots.size() * 4,
                   cudaMemcpyDeviceToHost), "download tensor pivots");
  uint32_t ranks[3];
  check(cudaMemcpy(ranks, rank.ranks, 12, cudaMemcpyDeviceToHost),
        "download tensor ranks");
  if (ranks[0] + 1 != n || ranks[1] != ranks[0] || ranks[2] != ranks[0])
    throw std::runtime_error("source-spinor tensor system is not nullity one");
  std::vector<std::vector<uint32_t>> modular(3, std::vector<uint32_t>(n));
  for (uint32_t slot = 0; slot < 3; ++slot) {
    const uint32_t prime = PRIMES[slot];
    std::set<uint32_t> pivot_set;
    for (uint32_t row = 0; row < ranks[slot]; ++row)
      pivot_set.insert(pivots[slot * n + row]);
    uint32_t free = 0;
    while (pivot_set.count(free)) ++free;
    modular[slot][free] = 1;
    for (int row = int(ranks[slot]) - 1; row >= 0; --row) {
      const uint32_t pivot = pivots[slot * n + row];
      uint64_t sum = 0;
      for (uint32_t column = pivot + 1; column < n; ++column)
        sum = (sum + uint64_t(bases[(uint64_t(slot) * n + row) * n + column]) *
                     modular[slot][column]) % prime;
      const uint32_t value = uint32_t(sum);
      modular[slot][pivot] = value == 0 ? 0 : prime - value;
    }
  }
  using U128 = unsigned __int128;
  const U128 m0 = PRIMES[0], m1 = PRIMES[1], m2 = PRIMES[2];
  const U128 m01 = m0 * m1, modulus = m01 * m2;
  const uint32_t inv01 = inverse_host(PRIMES[0] % PRIMES[1], PRIMES[1]);
  const uint32_t inv012 = inverse_host(uint32_t(m01 % PRIMES[2]), PRIMES[2]);
  std::vector<std::pair<int64_t, int64_t>> rationals;
  for (uint32_t column = 0; column < n; ++column) {
    U128 value = modular[0][column];
    const uint32_t t1 = uint32_t((uint64_t(
        (modular[1][column] + PRIMES[1] - uint32_t(value % m1)) % PRIMES[1]) *
        inv01) % PRIMES[1]);
    value += m0 * t1;
    const uint32_t t2 = uint32_t((uint64_t(
        (modular[2][column] + PRIMES[2] - uint32_t(value % m2)) % PRIMES[2]) *
        inv012) % PRIMES[2]);
    value += m01 * t2;
    __int128 old_r = __int128(modulus), r = __int128(value);
    __int128 old_s = 0, s = 1;
    // sqrt(M/2) is below 2^46 for the pinned primes.
    const __int128 bound = __int128(1) << 46;
    while (r > bound) {
      const __int128 q = old_r / r;
      const __int128 next_r = old_r - q * r;
      const __int128 next_s = old_s - q * s;
      old_r = r; r = next_r; old_s = s; s = next_s;
    }
    if (s == 0 || r > INT64_MAX || s > INT64_MAX || s < -INT64_MAX)
      throw std::runtime_error("source-spinor rational reconstruction failed");
    int64_t numerator = int64_t(r), denominator = int64_t(s);
    if (denominator < 0) { numerator = -numerator; denominator = -denominator; }
    const int64_t divisor = std::gcd(std::llabs(numerator), denominator);
    numerator /= divisor; denominator /= divisor;
    rationals.emplace_back(numerator, denominator);
  }
  // Recover the primitive integer vector without ever materializing the LCM.
  // Individual rational reconstruction is bounded by 2^46, so exact prime
  // valuations of the numerators and denominators suffice.  Subtracting the
  // componentwise minimum valuation cancels the potentially enormous common
  // denominator before any integer product is formed.
  using Factors = std::map<uint64_t, uint32_t>;
  auto factor = [](uint64_t value) {
    Factors result;
    while ((value & 1u) == 0 && value != 0) {
      ++result[2]; value >>= 1;
    }
    for (uint64_t divisor = 3; divisor <= value / divisor; divisor += 2)
      while (value % divisor == 0) {
        ++result[divisor]; value /= divisor;
      }
    if (value > 1) ++result[value];
    return result;
  };
  Factors denominator_lcm;
  std::vector<Factors> numerator_factors(n), denominator_factors(n);
  std::set<uint64_t> all_primes;
  for (uint32_t column = 0; column < n; ++column) {
    numerator_factors[column] = factor(magnitude(rationals[column].first));
    denominator_factors[column] = factor(uint64_t(rationals[column].second));
    for (const auto& [prime, exponent] : numerator_factors[column])
      all_primes.insert(prime);
    for (const auto& [prime, exponent] : denominator_factors[column]) {
      denominator_lcm[prime] = std::max(denominator_lcm[prime], exponent);
      all_primes.insert(prime);
    }
  }
  std::vector<Factors> coefficient_factors(n);
  for (uint32_t column = 0; column < n; ++column) {
    if (rationals[column].first == 0) continue;
    coefficient_factors[column] = denominator_lcm;
    for (const auto& [prime, exponent] : denominator_factors[column])
      coefficient_factors[column][prime] -= exponent;
    for (const auto& [prime, exponent] : numerator_factors[column])
      coefficient_factors[column][prime] += exponent;
  }
  Factors common_factors;
  for (uint64_t prime : all_primes) {
    uint32_t minimum = UINT32_MAX;
    for (uint32_t column = 0; column < n; ++column) {
      if (rationals[column].first == 0) continue;
      const auto found = coefficient_factors[column].find(prime);
      minimum = std::min(minimum, found == coefficient_factors[column].end()
                                      ? 0u : found->second);
    }
    if (minimum != UINT32_MAX && minimum != 0) common_factors[prime] = minimum;
  }
  std::vector<int64_t> exact(n);
  for (uint32_t column = 0; column < n; ++column) {
    if (rationals[column].first == 0) continue;
    unsigned __int128 absolute = 1;
    for (const auto& [prime, exponent] : coefficient_factors[column]) {
      const uint32_t cancelled = common_factors.count(prime)
                                     ? common_factors.at(prime) : 0;
      for (uint32_t power = cancelled; power < exponent; ++power) {
        absolute *= prime;
        if (absolute > uint64_t(INT64_MAX))
          throw std::runtime_error("primitive kernel coefficient exceeds i64");
      }
    }
    exact[column] = rationals[column].first < 0 ? -int64_t(absolute)
                                                : int64_t(absolute);
  }
  const auto first = std::find_if(exact.begin(), exact.end(),
                                  [](int64_t value){ return value != 0; });
  if (first == exact.end()) throw std::runtime_error("zero reconstructed kernel");
  if (*first < 0) for (int64_t& value : exact) value = -value;
  return exact;
}

__global__ void make_sparse_flags(const uint32_t* masks, const int64_t* values,
                                  uint32_t count, uint32_t free_spinor,
                                  uint8_t* flags, uint64_t* keys) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= count) return;
  flags[index] = values[index] != 0;
  keys[index] = (uint64_t(free_spinor) << 32) | masks[index];
}

std::vector<std::pair<uint64_t, int64_t>> compact_state(
    const Space& space, uint32_t free_spinor,
    const std::vector<int64_t>& local_coefficients) {
  int64_t* device_local = allocate<int64_t>(local_coefficients.size());
  int64_t* combined = allocate<int64_t>(space.dimension);
  check(cudaMemcpy(device_local, local_coefficients.data(),
                   local_coefficients.size() * 8, cudaMemcpyHostToDevice),
        "upload primitive local coefficients");
  combine_states<<<(space.dimension + THREADS - 1) / THREADS, THREADS>>>(
      space.states, space.multiplicity, space.dimension, device_local, combined);
  uint8_t* flags = allocate<uint8_t>(space.dimension);
  uint64_t *keys = allocate<uint64_t>(space.dimension),
           *selected_keys = allocate<uint64_t>(space.dimension);
  int64_t* selected_values = allocate<int64_t>(space.dimension);
  uint32_t *key_count = allocate<uint32_t>(1), *value_count = allocate<uint32_t>(1);
  make_sparse_flags<<<(space.dimension + THREADS - 1) / THREADS, THREADS>>>(
      space.masks, combined, space.dimension, free_spinor, flags, keys);
  size_t key_temp_bytes = 0, value_temp_bytes = 0;
  cub::DeviceSelect::Flagged(nullptr, key_temp_bytes, keys, flags, selected_keys,
                             key_count, space.dimension);
  cub::DeviceSelect::Flagged(nullptr, value_temp_bytes, combined, flags, selected_values,
                             value_count, space.dimension);
  void* temporary = allocate<uint8_t>(std::max(key_temp_bytes, value_temp_bytes));
  cub::DeviceSelect::Flagged(temporary, key_temp_bytes, keys, flags, selected_keys,
                             key_count, space.dimension);
  cub::DeviceSelect::Flagged(temporary, value_temp_bytes, combined, flags, selected_values,
                             value_count, space.dimension);
  uint32_t count = 0, other = 0;
  check(cudaMemcpy(&count, key_count, 4, cudaMemcpyDeviceToHost),
        "download sparse key count");
  check(cudaMemcpy(&other, value_count, 4, cudaMemcpyDeviceToHost),
        "download sparse value count");
  if (count != other) throw std::runtime_error("device sparse compaction count drift");
  std::vector<uint64_t> host_keys(count);
  std::vector<int64_t> host_values(count);
  check(cudaMemcpy(host_keys.data(), selected_keys, uint64_t(count) * 8,
                   cudaMemcpyDeviceToHost), "download sparse keys");
  check(cudaMemcpy(host_values.data(), selected_values, uint64_t(count) * 8,
                   cudaMemcpyDeviceToHost), "download sparse values");
  cudaFree(device_local); cudaFree(combined); cudaFree(flags); cudaFree(keys);
  cudaFree(selected_keys); cudaFree(selected_values); cudaFree(key_count);
  cudaFree(value_count); cudaFree(temporary);
  std::vector<std::pair<uint64_t, int64_t>> result(count);
  for (uint32_t index = 0; index < count; ++index)
    result[index] = {host_keys[index], host_values[index]};
  return result;
}

struct Inventory {
  std::map<Coordinate, uint32_t> multiplicities;
  uint32_t weight_spaces = 0;
  uint32_t maximum_frontier_candidates = 0;
  uint64_t selector_microseconds = 0;
};

Inventory inventory_pass(uint32_t degree, const Weight& source,
                         const std::vector<int64_t>& highest_coefficients,
                         const std::map<Coordinate, int>& endpoints,
                         BasisWorkspace& workspace) {
  Inventory inventory;
  std::map<Coordinate, Space> current;
  current.emplace(Coordinate{}, make_highest(degree, source, highest_coefficients, workspace));
  const uint32_t maximum_depth = std::max_element(
      endpoints.begin(), endpoints.end(), [](const auto& a, const auto& b) {
        return a.first.depth() < b.first.depth();
      })->first.depth();
  auto last_heartbeat = std::chrono::steady_clock::now();
  for (uint32_t depth = 0; depth <= maximum_depth; ++depth) {
    inventory.weight_spaces += uint32_t(current.size());
    for (const auto& [coordinate, space] : current)
      if (endpoints.count(coordinate)) inventory.multiplicities[coordinate] = space.multiplicity;
    std::map<Coordinate, Space> next;
    if (depth < maximum_depth)
      next = build_next_frontier(degree, source, current, endpoints, workspace,
                                 inventory.selector_microseconds,
                                 inventory.maximum_frontier_candidates);
    const auto now = std::chrono::steady_clock::now();
    if (now - last_heartbeat >= std::chrono::seconds(5) || depth == maximum_depth) {
      std::cout << "heartbeat stage=dag_inventory depth=" << depth << "/" << maximum_depth
                << " active_weights=" << current.size()
                << " selected_spaces=" << inventory.weight_spaces << std::endl;
      last_heartbeat = now;
    }
    destroy_frontier(current);
    current = std::move(next);
  }
  if (inventory.multiplicities.size() != endpoints.size())
    throw std::runtime_error("real DAG did not reach every typed source weight");
  return inventory;
}

struct Domain {
  uint32_t dimension = 0;
  std::array<uint32_t, 32> offsets{}, multiplicities{};
  std::map<Coordinate, int> endpoints;
};

Domain make_domain(const Inventory& inventory,
                   const std::map<Coordinate, int>& endpoints) {
  Domain domain;
  domain.endpoints = endpoints;
  std::array<const Coordinate*, 32> by_spinor{};
  for (const auto& [coordinate, spinor] : endpoints) by_spinor[spinor] = &coordinate;
  for (uint32_t spinor = 0; spinor < 32; ++spinor) {
    domain.offsets[spinor] = domain.dimension;
    if (by_spinor[spinor]) {
      domain.multiplicities[spinor] = inventory.multiplicities.at(*by_spinor[spinor]);
      domain.dimension += domain.multiplicities[spinor];
    }
  }
  if (domain.dimension == 0 || domain.dimension > MAX_DOMAIN)
    throw std::runtime_error("typed product domain " +
                             std::to_string(domain.dimension) +
                             " exceeds device capacity " +
                             std::to_string(MAX_DOMAIN));
  return domain;
}

int64_t* make_tensor_group(const Space* source_child, uint32_t source_column,
                           const Space* free_parent, uint32_t free_column,
                           const Space& output, uint32_t root,
                           const Domain& domain) {
  const uint64_t entries = uint64_t(domain.dimension) * output.dimension;
  int64_t* matrix = allocate<int64_t>(entries);
  check(cudaMemset(matrix, 0, entries * 8), "clear tensor group");
  if (source_child) {
    std::vector<uint32_t> columns(source_child->multiplicity);
    std::iota(columns.begin(), columns.end(), source_column);
    uint32_t* device_columns = allocate<uint32_t>(columns.size());
    check(cudaMemcpy(device_columns, columns.data(), columns.size() * 4,
                     cudaMemcpyHostToDevice), "upload source tensor columns");
    const uint64_t work = uint64_t(source_child->multiplicity) * source_child->dimension;
    raise_states_into_matrix<<<uint32_t((work + THREADS - 1) / THREADS), THREADS>>>(
        source_child->masks, source_child->states, source_child->dimension,
        source_child->multiplicity, output.masks, output.dimension, root,
        device_columns, domain.dimension, matrix);
    cudaFree(device_columns);
  }
  if (free_parent) {
    std::vector<uint32_t> columns(free_parent->multiplicity);
    std::iota(columns.begin(), columns.end(), free_column);
    uint32_t* device_columns = allocate<uint32_t>(columns.size());
    check(cudaMemcpy(device_columns, columns.data(), columns.size() * 4,
                     cudaMemcpyHostToDevice), "upload free tensor columns");
    const uint64_t work = uint64_t(free_parent->multiplicity) * output.dimension;
    add_states_into_matrix<<<uint32_t((work + THREADS - 1) / THREADS), THREADS>>>(
        free_parent->states, output.dimension, free_parent->multiplicity,
        device_columns, domain.dimension, matrix);
    cudaFree(device_columns);
  }
  check(cudaDeviceSynchronize(), "finish tensor group");
  return matrix;
}

uint32_t select_group_rows(const int64_t* matrix, uint32_t rows,
                           uint64_t row_key_base, RankState& rank) {
  if (rank.retained.size() + 1 >= rank.columns) return uint32_t(rank.retained.size());
  uint8_t* flags = allocate<uint8_t>(rows);
  uint32_t *indices = allocate<uint32_t>(rows), *selected = allocate<uint32_t>(rows),
           *selected_count = allocate<uint32_t>(1);
  nonzero_row_flags<<<(rows + THREADS - 1) / THREADS, THREADS>>>(
      matrix, rows, rank.columns, flags, indices);
  size_t temporary_bytes = 0;
  cub::DeviceSelect::Flagged(nullptr, temporary_bytes, indices, flags, selected,
                             selected_count, rows);
  void* temporary = allocate<uint8_t>(temporary_bytes);
  cub::DeviceSelect::Flagged(temporary, temporary_bytes, indices, flags, selected,
                             selected_count, rows);
  uint32_t count = 0;
  check(cudaMemcpy(&count, selected_count, 4, cudaMemcpyDeviceToHost),
        "download nonzero tensor row count");
  uint32_t offset = 0;
  while (offset < count && rank.retained.size() + 1 < rank.columns) {
    const uint32_t old_rank = uint32_t(rank.retained.size());
    const uint32_t capacity = MAX_DOMAIN - old_rank;
    const uint32_t take = std::min<uint32_t>({capacity, 128u, count - offset});
    const uint32_t candidates = old_rank + take;
    int64_t* exact = allocate<int64_t>(uint64_t(candidates) * rank.columns);
    for (uint32_t at = 0; at < old_rank; ++at)
      check(cudaMemcpy(exact + uint64_t(at) * rank.columns,
                       rank.retained[at].exact.data(), uint64_t(rank.columns) * 8,
                       cudaMemcpyHostToDevice), "upload retained tensor row");
    gather_exact_rows<<<uint32_t((uint64_t(take) * rank.columns + THREADS - 1) /
                                 THREADS), THREADS>>>(
        matrix, rows, rank.columns, selected, offset, take, old_rank, exact);
    const uint64_t workspace_bytes =
        (uint64_t(candidates) * rank.columns + uint64_t(candidates) * candidates) * 4 + 4;
    void* selector_workspace = allocate<uint8_t>(workspace_bytes);
    std::vector<uint32_t> pivots(candidates, UINT32_MAX);
    SelectorStats stats{};
    char error[512]{};
    const int rc = adynkra_q1_source_spinor_select_dense_basis(
        0, exact, candidates, rank.columns, selector_workspace, workspace_bytes,
        pivots.data(), candidates, nullptr, 0, &stats, nullptr, error, sizeof(error));
    if (rc != 0 || !stats.consensus || stats.pivot_count < old_rank)
      throw std::runtime_error(std::string("device tensor row selection failed: ") + error);
    std::vector<uint32_t> host_indices(take);
    check(cudaMemcpy(host_indices.data(), selected + offset, uint64_t(take) * 4,
                     cudaMemcpyDeviceToHost), "download retained tensor indices");
    for (uint32_t pivot_at = old_rank; pivot_at < stats.pivot_count; ++pivot_at) {
      const uint32_t original = pivots[pivot_at];
      if (original < old_rank || original >= candidates)
        throw std::runtime_error("device tensor selector changed retained prefix");
      RetainedRow row;
      row.key = row_key_base + host_indices[original - old_rank];
      row.exact.resize(rank.columns);
      check(cudaMemcpy(row.exact.data(), exact + uint64_t(original) * rank.columns,
                       uint64_t(rank.columns) * 8, cudaMemcpyDeviceToHost),
            "download new exact tensor pivot row");
      rank.retained.push_back(std::move(row));
    }
    cudaFree(exact); cudaFree(selector_workspace);
    offset += take;
  }
  cudaFree(flags); cudaFree(indices); cudaFree(selected); cudaFree(selected_count);
  cudaFree(temporary);
  return uint32_t(rank.retained.size());
}

struct Construction {
  RankState rank;
  uint64_t tensor_microseconds = 0;
  uint64_t rows_visited = 0;
};

Construction rank_pass(uint32_t degree, const Weight& source, const Weight& target,
                       const std::vector<int64_t>& highest_coefficients,
                       const std::map<Coordinate, int>& endpoints,
                       const Domain& domain, BasisWorkspace& workspace) {
  Construction result;
  result.rank.columns = domain.dimension;
  const uint64_t basis_entries = uint64_t(3) * domain.dimension * domain.dimension;
  result.rank.modular_basis = allocate<uint32_t>(basis_entries);
  result.rank.pivot_columns = allocate<uint32_t>(uint64_t(3) * domain.dimension);
  result.rank.pivot_keys = allocate<uint64_t>(uint64_t(3) * domain.dimension);
  result.rank.ranks = allocate<uint32_t>(3);
  result.rank.nonzero_after_kernel = allocate<unsigned long long>(3);
  check(cudaMemset(result.rank.modular_basis, 0, basis_entries * 4), "clear tensor basis");
  check(cudaMemset(result.rank.pivot_columns, 0xff, uint64_t(3) * domain.dimension * 4),
        "clear tensor pivots");
  check(cudaMemset(result.rank.pivot_keys, 0xff, uint64_t(3) * domain.dimension * 8),
        "clear tensor pivot keys");
  check(cudaMemset(result.rank.ranks, 0, 12), "clear tensor ranks");
  check(cudaMemset(result.rank.nonzero_after_kernel, 0, 24), "clear tensor residuals");
  std::map<Coordinate, Space> current;
  current.emplace(Coordinate{}, make_highest(degree, source, highest_coefficients, workspace));
  const uint32_t maximum_depth = std::max_element(
      endpoints.begin(), endpoints.end(), [](const auto& a, const auto& b) {
        return a.first.depth() < b.first.depth();
      })->first.depth();
  uint64_t selector_us = 0, row_base = 0;
  uint32_t ignored_max = 0;
  int64_t* sketches = allocate<int64_t>(
      uint64_t(SKETCHES) * SKETCH_ROWS * domain.dimension);
  check(cudaMemset(sketches, 0,
                   uint64_t(SKETCHES) * SKETCH_ROWS * domain.dimension * 8),
        "clear exact tensor sketches");
  __int128 sketch_absolute_bound = 0;
  auto last_heartbeat = std::chrono::steady_clock::now();
  const auto started = last_heartbeat;
  for (uint32_t depth = 0; depth <= maximum_depth; ++depth) {
    std::map<Coordinate, Space> next;
    if (depth < maximum_depth)
      next = build_next_frontier(degree, source, current, endpoints, workspace,
                                 selector_us, ignored_max);
    for (uint32_t root = 0; root < 5; ++root) {
      for (uint32_t output_spinor = 0; output_spinor < 32; ++output_spinor) {
        Weight output_weight = target;
        for (int axis = 0; axis < 5; ++axis)
          output_weight.value[axis] += ROOTS[root][axis] - spin_weight(output_spinor, axis);
        Coordinate output_coordinate;
        if (!lowering_coordinate(source, output_weight, output_coordinate) ||
            output_coordinate.depth() != depth) continue;
        const auto output_at = current.find(output_coordinate);
        if (output_at == current.end()) continue;
        const Space* source_child = nullptr;
        uint32_t source_column = 0;
        Coordinate child_coordinate = output_coordinate;
        ++child_coordinate.count[root];
        const auto child_at = next.find(child_coordinate);
        const auto child_endpoint = endpoints.find(child_coordinate);
        if (child_at != next.end() && child_endpoint != endpoints.end() &&
            child_endpoint->second == int(output_spinor)) {
          source_child = &child_at->second;
          source_column = domain.offsets[output_spinor];
        }
        const int free_spinor = shifted_spinor_host(output_spinor, root, -1);
        const Space* free_parent = nullptr;
        uint32_t free_column = 0;
        const auto parent_endpoint = endpoints.find(output_coordinate);
        if (free_spinor >= 0 && parent_endpoint != endpoints.end() &&
            parent_endpoint->second == free_spinor) {
          free_parent = &output_at->second;
          free_column = domain.offsets[free_spinor];
        }
        if (!source_child && !free_parent) continue;
        const auto group_started = std::chrono::steady_clock::now();
        int64_t* matrix = make_tensor_group(source_child, source_column, free_parent,
                                            free_column, output_at->second, root, domain);
        const uint64_t group_maximum = device_max_absolute(
            matrix, uint64_t(domain.dimension) * output_at->second.dimension);
        sketch_absolute_bound += __int128(group_maximum) * domain.dimension *
                                 output_at->second.dimension;
        if (sketch_absolute_bound > INT64_MAX)
          throw std::runtime_error("exact tensor sketch absolute bound exceeds i64");
        const uint64_t sketch_entries =
            uint64_t(domain.dimension) * output_at->second.dimension;
        accumulate_exact_sketches<<<uint32_t((sketch_entries + THREADS - 1) /
                                             THREADS), THREADS>>>(
            matrix, output_at->second.dimension, domain.dimension, row_base, sketches);
        check(cudaDeviceSynchronize(), "accumulate exact tensor sketches");
        result.tensor_microseconds += uint64_t(std::chrono::duration<double, std::micro>(
            std::chrono::steady_clock::now() - group_started).count());
        row_base += output_at->second.dimension;
        result.rows_visited += output_at->second.dimension;
        cudaFree(matrix);
      }
    }
    const auto now = std::chrono::steady_clock::now();
    if (now - last_heartbeat >= std::chrono::seconds(5) || depth == maximum_depth) {
      std::cout << "heartbeat stage=tensor_rank depth=" << depth << "/" << maximum_depth
                << " sketch_rows=" << SKETCH_ROWS
                << " rows=" << result.rows_visited
                << " elapsed_s=" << std::chrono::duration<double>(now - started).count()
                << std::endl;
      last_heartbeat = now;
    }
    destroy_frontier(current);
    current = std::move(next);
  }
  // Each exact signed hash-bucket sketch is a left multiple of the full
  // tensor matrix, so its rank is a rigorous lower bound.  Rank n-1 plus the
  // full exact replay below certifies the unique kernel without a dense host
  // construction.
  // A single CountSketch can lose rank through bucket collisions.  Retain a
  // canonical exact basis across all three independent sketches instead of
  // discarding a deficient sketch.  Every retained row remains an exact left
  // multiple of the complete tensor matrix.  Candidate batches are capped at
  // MAX_DOMAIN, while the already independent prefix is replayed first.
  bool selected_sketch = false;
  for (uint32_t sketch = 0; sketch < SKETCHES && !selected_sketch; ++sketch) {
    uint32_t offset = 0;
    while (offset < SKETCH_ROWS && result.rank.retained.size() + 1 < domain.dimension) {
      const uint32_t old_rank = uint32_t(result.rank.retained.size());
      const uint32_t take = std::min<uint32_t>(
          {128u, SKETCH_ROWS - offset, MAX_DOMAIN - old_rank});
      const uint32_t candidates = old_rank + take;
      int64_t* exact = allocate<int64_t>(uint64_t(candidates) * domain.dimension);
      for (uint32_t at = 0; at < old_rank; ++at)
        check(cudaMemcpy(exact + uint64_t(at) * domain.dimension,
                         result.rank.retained[at].exact.data(),
                         uint64_t(domain.dimension) * 8, cudaMemcpyHostToDevice),
              "upload retained exact sketch row");
      check(cudaMemcpy(exact + uint64_t(old_rank) * domain.dimension,
                       sketches + (uint64_t(sketch) * SKETCH_ROWS + offset) *
                           domain.dimension,
                       uint64_t(take) * domain.dimension * 8,
                       cudaMemcpyDeviceToDevice),
            "append exact sketch candidate rows");
      const uint64_t workspace_bytes =
          (uint64_t(candidates) * domain.dimension +
           uint64_t(candidates) * candidates) * 4 + 4;
      void* selector_workspace = allocate<uint8_t>(workspace_bytes);
      std::vector<uint32_t> pivots(candidates, UINT32_MAX);
      SelectorStats stats{};
      char error[512]{};
      const int rc = adynkra_q1_source_spinor_select_dense_basis(
          0, exact, candidates, domain.dimension, selector_workspace,
          workspace_bytes, pivots.data(), candidates, nullptr, 0, &stats,
          nullptr, error, sizeof(error));
      cudaFree(selector_workspace);
      if (rc != 0 || !stats.consensus)
        throw std::runtime_error(std::string("exact tensor sketch selection failed: ") + error);
      if (stats.pivot_count > domain.dimension - 1)
        throw std::runtime_error("exact tensor sketch rank exceeds expected rank");
      for (uint32_t at = 0; at < old_rank; ++at)
        if (pivots[at] != at)
          throw std::runtime_error("exact tensor sketch changed retained pivot prefix");
      for (uint32_t at = old_rank; at < stats.pivot_count; ++at) {
        const uint32_t original = pivots[at];
        if (original < old_rank || original >= candidates)
          throw std::runtime_error("exact tensor sketch returned invalid new pivot");
        RetainedRow row;
        row.key = (uint64_t(sketch) << 32) | (offset + original - old_rank);
        row.exact.resize(domain.dimension);
        check(cudaMemcpy(row.exact.data(),
                         exact + uint64_t(original) * domain.dimension,
                         uint64_t(domain.dimension) * 8, cudaMemcpyDeviceToHost),
              "download exact tensor sketch pivot");
        result.rank.retained.push_back(std::move(row));
      }
      cudaFree(exact);
      offset += take;
    }
    std::cout << "heartbeat stage=sketch_rank sketch=" << sketch
              << "/" << SKETCHES << " retained=" << result.rank.retained.size()
              << " expected=" << domain.dimension - 1 << std::endl;
    selected_sketch = result.rank.retained.size() + 1 == domain.dimension;
  }
  cudaFree(sketches);
  if (!selected_sketch)
    throw std::runtime_error("three exact tensor sketches did not reach expected rank");
  // Build the final compact three-prime echelon only from the retained exact
  // witness rows.  This also supplies the modular kernel reconstruction data.
  int64_t* retained_matrix = allocate<int64_t>(
      uint64_t(domain.dimension) * result.rank.retained.size());
  std::vector<int64_t> transposed(uint64_t(domain.dimension) * result.rank.retained.size());
  for (uint32_t row = 0; row < result.rank.retained.size(); ++row)
    for (uint32_t column = 0; column < domain.dimension; ++column)
      transposed[uint64_t(column) * result.rank.retained.size() + row] =
          result.rank.retained[row].exact[column];
  check(cudaMemcpy(retained_matrix, transposed.data(), transposed.size() * 8,
                   cudaMemcpyHostToDevice), "upload retained tensor minor");
  consume_tensor_rows<<<1, 1>>>(retained_matrix, uint32_t(result.rank.retained.size()),
                                domain.dimension, 0, result.rank.modular_basis,
                                result.rank.pivot_columns, result.rank.pivot_keys,
                                result.rank.ranks, result.rank.nonzero_after_kernel);
  check(cudaDeviceSynchronize(), "finalize retained tensor minor");
  cudaFree(retained_matrix);
  uint64_t residuals[3];
  check(cudaMemcpy(residuals, result.rank.nonzero_after_kernel, 24,
                   cudaMemcpyDeviceToHost), "download modular overflow ranks");
  if (residuals[0] || residuals[1] || residuals[2])
    throw std::runtime_error("tensor system exceeded expected nullity-one rank");
  return result;
}

struct Replay {
  std::array<uint32_t, 5> residuals{}, mutation_residuals{};
  uint64_t maximum = 0;
  std::vector<std::pair<uint64_t, int64_t>> coupled;
};

Replay replay_pass(uint32_t degree, const Weight& source, const Weight& target,
                   const std::vector<int64_t>& highest_coefficients,
                   const std::map<Coordinate, int>& endpoints,
                   const Domain& domain, const std::vector<int64_t>& primitive,
                   BasisWorkspace& workspace) {
  Replay replay;
  std::vector<int64_t> mutation = primitive;
  ++mutation[0];
  int64_t *device_primitive = allocate<int64_t>(primitive.size()),
          *device_mutation = allocate<int64_t>(mutation.size());
  check(cudaMemcpy(device_primitive, primitive.data(), primitive.size() * 8,
                   cudaMemcpyHostToDevice), "upload primitive kernel");
  check(cudaMemcpy(device_mutation, mutation.data(), mutation.size() * 8,
                   cudaMemcpyHostToDevice), "upload mutation kernel");
  std::map<Coordinate, Space> current;
  current.emplace(Coordinate{}, make_highest(degree, source, highest_coefficients, workspace));
  const uint32_t maximum_depth = std::max_element(
      endpoints.begin(), endpoints.end(), [](const auto& a, const auto& b) {
        return a.first.depth() < b.first.depth();
      })->first.depth();
  uint64_t selector_us = 0;
  uint32_t ignored_max = 0;
  for (uint32_t depth = 0; depth <= maximum_depth; ++depth) {
    std::map<Coordinate, Space> next;
    if (depth < maximum_depth)
      next = build_next_frontier(degree, source, current, endpoints, workspace,
                                 selector_us, ignored_max);
    for (const auto& [coordinate, spinor] : endpoints) {
      if (coordinate.depth() != depth) continue;
      const auto found = current.find(coordinate);
      if (found == current.end()) throw std::runtime_error("replay endpoint missing");
      std::vector<int64_t> local(found->second.multiplicity);
      std::copy_n(primitive.begin() + domain.offsets[spinor],
                  found->second.multiplicity, local.begin());
      auto terms = compact_state(found->second, spinor, local);
      replay.coupled.insert(replay.coupled.end(), terms.begin(), terms.end());
    }
    for (uint32_t root = 0; root < 5; ++root) {
      for (uint32_t output_spinor = 0; output_spinor < 32; ++output_spinor) {
        Weight output_weight = target;
        for (int axis = 0; axis < 5; ++axis)
          output_weight.value[axis] += ROOTS[root][axis] - spin_weight(output_spinor, axis);
        Coordinate output_coordinate;
        if (!lowering_coordinate(source, output_weight, output_coordinate) ||
            output_coordinate.depth() != depth) continue;
        const auto output_at = current.find(output_coordinate);
        if (output_at == current.end()) continue;
        const Space* source_child = nullptr;
        uint32_t source_column = 0;
        Coordinate child_coordinate = output_coordinate;
        ++child_coordinate.count[root];
        const auto child_at = next.find(child_coordinate);
        const auto child_endpoint = endpoints.find(child_coordinate);
        if (child_at != next.end() && child_endpoint != endpoints.end() &&
            child_endpoint->second == int(output_spinor)) {
          source_child = &child_at->second;
          source_column = domain.offsets[output_spinor];
        }
        const int free_spinor = shifted_spinor_host(output_spinor, root, -1);
        const Space* free_parent = nullptr;
        uint32_t free_column = 0;
        const auto parent_endpoint = endpoints.find(output_coordinate);
        if (free_spinor >= 0 && parent_endpoint != endpoints.end() &&
            parent_endpoint->second == free_spinor) {
          free_parent = &output_at->second;
          free_column = domain.offsets[free_spinor];
        }
        if (!source_child && !free_parent) continue;
        int64_t* matrix = make_tensor_group(source_child, source_column, free_parent,
                                            free_column, output_at->second, root, domain);
        // A global absolute bound proves every signed i64 dot accumulation.
        const uint64_t matrix_max = device_max_absolute(
            matrix, uint64_t(domain.dimension) * output_at->second.dimension);
        __int128 bound = 0, mutation_bound = 0;
        for (uint32_t column = 0; column < domain.dimension; ++column) {
          bound += __int128(std::llabs(primitive[column])) * matrix_max;
          mutation_bound += __int128(std::llabs(mutation[column])) * matrix_max;
        }
        if (bound > INT64_MAX || mutation_bound > INT64_MAX)
          throw std::runtime_error("exact tensor replay bound exceeds i64");
        unsigned long long *count = allocate<unsigned long long>(1),
                           *maximum = allocate<unsigned long long>(1);
        check(cudaMemset(count, 0, 8), "clear exact residual count");
        check(cudaMemset(maximum, 0, 8), "clear exact residual maximum");
        exact_kernel_residual<<<(output_at->second.dimension + THREADS - 1) / THREADS,
                                THREADS>>>(
            matrix, output_at->second.dimension, domain.dimension,
            device_primitive, count, maximum);
        unsigned long long found = 0, root_maximum = 0;
        check(cudaMemcpy(&found, count, 8, cudaMemcpyDeviceToHost),
              "download exact residual count");
        check(cudaMemcpy(&root_maximum, maximum, 8, cudaMemcpyDeviceToHost),
              "download exact residual maximum");
        replay.residuals[root] += uint32_t(found);
        replay.maximum = std::max(replay.maximum, uint64_t(root_maximum));
        check(cudaMemset(count, 0, 8), "clear mutation residual count");
        exact_kernel_residual<<<(output_at->second.dimension + THREADS - 1) / THREADS,
                                THREADS>>>(
            matrix, output_at->second.dimension, domain.dimension,
            device_mutation, count, maximum);
        check(cudaMemcpy(&found, count, 8, cudaMemcpyDeviceToHost),
              "download mutation residual count");
        replay.mutation_residuals[root] += uint32_t(found);
        cudaFree(count); cudaFree(maximum); cudaFree(matrix);
      }
    }
    destroy_frontier(current);
    current = std::move(next);
  }
  cudaFree(device_primitive); cudaFree(device_mutation);
  std::sort(replay.coupled.begin(), replay.coupled.end());
  if (std::adjacent_find(replay.coupled.begin(), replay.coupled.end(),
      [](const auto& a, const auto& b){ return a.first == b.first; }) != replay.coupled.end())
    throw std::runtime_error("coupled output contains duplicate canonical keys");
  return replay;
}

void write_payload(const std::string& path, uint32_t degree,
                   const std::string& source_label,
                   const std::string& target_label,
                   const Inventory& inventory, const Domain& domain,
                   const Construction& construction,
                   const std::vector<int64_t>& primitive, const Replay& replay,
                   uint64_t basis_microseconds, uint64_t peak_device_bytes) {
  OutputHeader header{};
  std::memcpy(header.magic, "ADQ1SSD1", 8);
  header.version = 1; header.degree = degree;
  header.domain_dimension = domain.dimension; header.rank = domain.dimension - 1;
  header.nullity = 1; header.prime_count = 3;
  header.coupled_terms = uint32_t(replay.coupled.size());
  header.weight_spaces = inventory.weight_spaces;
  header.maximum_frontier_candidates = inventory.maximum_frontier_candidates;
  std::copy(replay.residuals.begin(), replay.residuals.end(), header.exact_residuals);
  std::copy(replay.mutation_residuals.begin(), replay.mutation_residuals.end(),
            header.mutation_residuals);
  for (int64_t value : primitive)
    header.maximum_absolute_coefficient = std::max(header.maximum_absolute_coefficient,
                                                   magnitude(value));
  header.maximum_absolute_accumulator = replay.maximum;
  header.basis_microseconds = basis_microseconds;
  header.tensor_microseconds = construction.tensor_microseconds;
  header.peak_device_bytes = peak_device_bytes;
  std::memcpy(header.source_label, source_label.data(), source_label.size());
  std::memcpy(header.target_label, target_label.data(), target_label.size());
  const std::string temporary = path + ".tmp";
  std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
  output.write(reinterpret_cast<const char*>(&header), sizeof(header));
  output.write(reinterpret_cast<const char*>(PRIMES), sizeof(PRIMES));
  output.write(reinterpret_cast<const char*>(primitive.data()), primitive.size() * 8);
  for (const RetainedRow& row : construction.rank.retained) {
    output.write(reinterpret_cast<const char*>(&row.key), 8);
    output.write(reinterpret_cast<const char*>(row.exact.data()), row.exact.size() * 8);
  }
  for (const auto& [key, coefficient] : replay.coupled) {
    output.write(reinterpret_cast<const char*>(&key), 8);
    output.write(reinterpret_cast<const char*>(&coefficient), 8);
    uint32_t residues[3];
    for (int slot = 0; slot < 3; ++slot)
      residues[slot] = uint32_t((coefficient % int64_t(PRIMES[slot]) + PRIMES[slot]) %
                                PRIMES[slot]);
    output.write(reinterpret_cast<const char*>(residues), sizeof(residues));
  }
  output.flush();
  if (!output) throw std::runtime_error("source-spinor DAG output write failed");
  output.close();
  if (std::rename(temporary.c_str(), path.c_str()) != 0)
    throw std::runtime_error("source-spinor DAG atomic rename failed");
}

void write_exact_fixture(const std::string& path,
                         const std::vector<int64_t>& coefficients) {
  const std::string temporary = path + ".tmp";
  std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
  output.write(reinterpret_cast<const char*>(coefficients.data()),
               std::streamsize(coefficients.size() * sizeof(int64_t)));
  output.flush();
  if (!output) throw std::runtime_error("inverse-Hodge fixture write failed");
  output.close();
  if (std::rename(temporary.c_str(), path.c_str()) != 0)
    throw std::runtime_error("inverse-Hodge fixture atomic rename failed");
}

void write_retained_matrix(const std::string& path, const RankState& rank) {
  const std::string temporary = path + ".tmp";
  std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
  const uint32_t rows = uint32_t(rank.retained.size());
  output.write("ADQ1RMX1", 8);
  output.write(reinterpret_cast<const char*>(&rows), 4);
  output.write(reinterpret_cast<const char*>(&rank.columns), 4);
  for (const RetainedRow& row : rank.retained) {
    output.write(reinterpret_cast<const char*>(&row.key), 8);
    output.write(reinterpret_cast<const char*>(row.exact.data()),
                 std::streamsize(row.exact.size() * sizeof(int64_t)));
  }
  output.flush();
  if (!output) throw std::runtime_error("retained matrix checkpoint write failed");
  output.close();
  if (std::rename(temporary.c_str(), path.c_str()) != 0)
    throw std::runtime_error("retained matrix checkpoint atomic rename failed");
}

void convert_inverse_hodge_fixture(const std::string& source_label,
                                   const std::string& input_path,
                                   uint32_t input_width,
                                   const std::string& output_path) {
  if (source_label.size() != 5 || (input_width != 2 && input_width != 8))
    throw std::runtime_error("invalid inverse-Hodge fixture request");
  const Weight weight = highest_weight(source_label);
  const std::vector<int64_t> degree17 = read_fixture(input_path, input_width);
  BasisWorkspace workspace;
  initialize_workspace(workspace);
  uint32_t degree15_dimension = 0, degree17_dimension = 0;
  uint32_t* degree15_masks = build_masks(15, weight, workspace,
                                         degree15_dimension);
  uint32_t* degree17_masks = build_masks(17, weight, workspace,
                                         degree17_dimension);
  if (degree17.size() != degree17_dimension ||
      degree15_dimension != degree17_dimension)
    throw std::runtime_error("inverse-Hodge weight-space dimension mismatch");
  int64_t* device_degree17 = allocate<int64_t>(degree17_dimension);
  int64_t* device_degree15 = allocate<int64_t>(degree15_dimension);
  uint32_t* invalid_count = allocate<uint32_t>(1);
  check(cudaMemcpy(device_degree17, degree17.data(), uint64_t(degree17_dimension) * 8,
                   cudaMemcpyHostToDevice), "upload degree17 Hodge fixture");
  check(cudaMemset(invalid_count, 0, 4), "clear inverse-Hodge invalid count");
  inverse_hodge17_to15<<<
      (degree15_dimension + THREADS - 1) / THREADS, THREADS>>>(
      degree15_masks, degree15_dimension, degree17_masks, degree17_dimension,
      device_degree17, device_degree15, invalid_count);
  check(cudaDeviceSynchronize(), "finish device inverse-Hodge conversion");
  uint32_t invalid = 0;
  check(cudaMemcpy(&invalid, invalid_count, 4, cudaMemcpyDeviceToHost),
        "download inverse-Hodge invalid count");
  if (invalid != 0)
    throw std::runtime_error("inverse-Hodge complement lookup failed");
  std::vector<int64_t> degree15(degree15_dimension);
  check(cudaMemcpy(degree15.data(), device_degree15, uint64_t(degree15_dimension) * 8,
                   cudaMemcpyDeviceToHost), "download inverse-Hodge fixture");
  cudaFree(device_degree17);
  cudaFree(device_degree15);
  cudaFree(invalid_count);
  cudaFree(degree15_masks);
  cudaFree(degree17_masks);

  // The production adapter is accepted only after all five raising operators
  // annihilate the converted vector exactly on the device.
  Space verified = make_highest(15, weight, degree15, workspace);
  destroy_space(verified);
  write_exact_fixture(output_path, degree15);
  std::cout << "inverse_hodge17_to15 source=" << source_label
            << " input_dimension=" << degree17_dimension
            << " output_dimension=" << degree15_dimension
            << " raising_residuals=[0,0,0,0,0] output=\""
            << output_path << "\"" << std::endl;
}

}  // namespace

#ifndef ADYNKRA_Q1_SOURCE_SPINOR_DAG_NO_MAIN
int main(int argc, char** argv) {
  try {
    if (argc == 6 && std::string(argv[1]) == "--inverse-hodge17") {
      check(cudaSetDevice(0), "select inverse-Hodge device");
      convert_inverse_hodge_fixture(argv[2], argv[3],
                                    uint32_t(std::stoul(argv[4])), argv[5]);
      return 0;
    }
    if (argc != 7) {
      std::cerr << "usage: q1_source_spinor_dag DEGREE SOURCE TARGET FIXTURE WIDTH OUTPUT\n"
                   "   or: q1_source_spinor_dag --inverse-hodge17 SOURCE INPUT WIDTH OUTPUT\n";
      return 2;
    }
    const uint32_t degree = uint32_t(std::stoul(argv[1]));
    const std::string source_label = argv[2], target_label = argv[3];
    const std::string fixture_path = argv[4], output_path = argv[6];
    const uint32_t width = uint32_t(std::stoul(argv[5]));
    if (degree < 1 || degree > 31 || source_label.size() != 5 || target_label.size() != 5)
      throw std::runtime_error("invalid typed source-spinor problem");
    check(cudaSetDevice(0), "select q1 source-spinor device");
    cudaDeviceProp properties{};
    check(cudaGetDeviceProperties(&properties, 0), "read q1 source-spinor device");
    const Weight source = highest_weight(source_label);
    const Weight target = highest_weight(target_label);
    const auto endpoints = endpoint_coordinates(source, target);
    if (endpoints.empty()) throw std::runtime_error("typed spinor channel has no product weights");
    const auto highest = read_fixture(fixture_path, width);
    BasisWorkspace workspace;
    initialize_workspace(workspace);
    const auto basis_started = std::chrono::steady_clock::now();
    Inventory inventory = inventory_pass(degree, source, highest, endpoints, workspace);
    const Domain domain = make_domain(inventory, endpoints);
    const uint64_t basis_us = uint64_t(std::chrono::duration<double, std::micro>(
        std::chrono::steady_clock::now() - basis_started).count());
    std::cout << "dag_inventory source=" << source_label << " target=" << target_label
              << " domain=" << domain.dimension << " endpoints=" << endpoints.size()
              << " weight_spaces=" << inventory.weight_spaces
              << " max_candidates=" << inventory.maximum_frontier_candidates << std::endl;
    Construction construction = rank_pass(degree, source, target, highest, endpoints,
                                            domain, workspace);
    write_retained_matrix(output_path + ".retained.bin", construction.rank);
    std::vector<int64_t> primitive = reconstruct_kernel(construction.rank);
    Replay replay = replay_pass(degree, source, target, highest, endpoints, domain,
                                primitive, workspace);
    if (replay.residuals != std::array<uint32_t, 5>{0, 0, 0, 0, 0} ||
        std::accumulate(replay.mutation_residuals.begin(), replay.mutation_residuals.end(),
                        uint64_t(0)) == 0)
      throw std::runtime_error("exact source-spinor DAG replay or mutation gate failed");
    write_payload(output_path, degree, source_label, target_label, inventory, domain,
                  construction, primitive, replay, basis_us,
                  workspace.high_water);
    std::cout << "source_spinor_dag device=\"" << properties.name << "\" source="
              << source_label << " target=" << target_label << " domain="
              << domain.dimension << " rank=" << domain.dimension - 1
              << " nullity=1 terms=" << replay.coupled.size()
              << " basis_ms=" << basis_us / 1000.0
              << " tensor_ms=" << construction.tensor_microseconds / 1000.0
              << " peak_bytes=" << workspace.high_water << std::endl;
    cudaFree(construction.rank.modular_basis);
    cudaFree(construction.rank.pivot_columns);
    cudaFree(construction.rank.pivot_keys);
    cudaFree(construction.rank.ranks);
    cudaFree(construction.rank.nonzero_after_kernel);
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "error: " << error.what() << std::endl;
    return 1;
  }
}
#endif
