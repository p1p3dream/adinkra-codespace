#pragma once
#include <cstddef>
#include <cstdint>

struct Q2RecouplerFactorV1 {
  uint32_t kind, degree, dim, stride;
};
struct Q2RecouplerDescV1 {
  uint32_t factors, ambient;
  Q2RecouplerFactorV1 factor[4];
  int highest[5];
};
struct Q2RecouplerPairV1 {
  uint32_t sym, state;
};
struct Q2RecouplerSparseStatsV1 {
  uint32_t columns, rows;
  uint64_t raw_entries, reduced_entries, resident_bytes;
  uint32_t ranks[3], converged_lanes[3], rounds, invalid;
  float build_milliseconds, solve_milliseconds;
};

extern "C" int adynkra_q2_recoupler_sparse_kernel_v1(
    int device, Q2RecouplerDescV1 descriptor,
    const Q2RecouplerPairV1* device_pairs, uint32_t columns,
    const int64_t* device_states, uint64_t raw_entry_capacity,
    uint32_t expected_nullity, uint32_t* host_three_prime_kernel,
    uint64_t host_kernel_capacity, Q2RecouplerSparseStatsV1* stats,
    char* error, size_t error_capacity);
