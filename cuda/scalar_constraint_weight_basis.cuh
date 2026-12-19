// Canonical GPU exterior weight-basis routines extracted from the bound source DAG.
#pragma once
#include <cuda_runtime.h>
#include <cub/cub.cuh>
#include <array>
#include <algorithm>
#include <cstdint>
#include <stdexcept>
#include <string>
namespace scalar_constraint_probe {
constexpr uint32_t HALF=1u<<16;
__host__ __device__ constexpr int root_component(int root, int axis) {
  return root < 4 ? (axis == root ? 2 : (axis == root + 1 ? -2 : 0))
                  : (axis == 4 ? 2 : 0);
}

struct Weight {
  std::array<int, 5> value{};
  bool operator<(const Weight& other) const { return value < other.value; }
  bool operator==(const Weight& other) const { return value == other.value; }
};

struct BasisWorkspace {
  uint64_t *left_keys = nullptr, *right_keys = nullptr;
  uint32_t *left_masks = nullptr, *right_masks = nullptr;
  uint32_t *counts = nullptr, *offsets = nullptr, *total = nullptr;
  void* temporary = nullptr;
  size_t temporary_bytes = 0;
  uint64_t resident = 0, high_water = 0;
};

void check(cudaError_t result, const char* action) {
  if (result != cudaSuccess)
    throw std::runtime_error(std::string(action) + ": " + cudaGetErrorString(result));
}

template <typename T> T* allocate(size_t count) {
  T* result = nullptr;
  check(cudaMalloc(reinterpret_cast<void**>(&result),
                   std::max<size_t>(count, 1) * sizeof(T)), "cudaMalloc");
  return result;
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

}
