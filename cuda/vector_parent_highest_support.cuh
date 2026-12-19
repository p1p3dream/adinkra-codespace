// Vector-only adaptation. No old target plan is used by the new producer.
// Factorized Clebsch projectors for the PA-globality Hom spaces.
//
// A source irrep is never expanded in a natural tensor ambient.  Its exact
// Lambda^degree(S) highest fixture is lowered only through the weight corridor
// required by Sym^q(V) tensor S -> target.  The output is the exact highest
// kernel together with canonical source and target lowering plans.  This is a
// complete factorized map, not a Cartesian expansion.
#define ADYNKRA_Q1_SOURCE_SPINOR_DAG_NO_MAIN
#include "vector_parent_source_dag.cu"
#undef ADYNKRA_Q1_SOURCE_SPINOR_DAG_NO_MAIN

#include <cub/cub.cuh>
#include <filesystem>

namespace pa_globality_streamed_projector {
__device__ unsigned vp_arithmetic_bad;
__device__ void vp_checked_add(int64_t* location,int64_t value){
  auto* p=reinterpret_cast<unsigned long long*>(location);
  unsigned long long seen=atomicCAS(p,0ull,0ull);
  for(;;){int64_t old=int64_t(seen);
    if((value>0 && old>INT64_MAX-value)||(value<0 && old < -INT64_MAX-value)){
      atomicAdd(&vp_arithmetic_bad,1u);return;}
    auto next=static_cast<unsigned long long>(old+value);
    auto actual=atomicCAS(p,seen,next);if(actual==seen)return;seen=actual;
  }
}


constexpr uint32_t PA_BUCKETS = 16384;
constexpr uint32_t PA_SKETCHES = 3;
constexpr uint32_t PA_ROWS = PA_BUCKETS * PA_SKETCHES;
constexpr uint32_t PA_HASH_CAPACITY = 1u << 28;
constexpr uint32_t PA_MAX_REPLAY_PARTITIONS = 256;
#ifndef PA_PROJECTOR_MAX_DOMAIN
#define PA_PROJECTOR_MAX_DOMAIN 32768
#endif
constexpr uint32_t PA_MAX_DOMAIN = PA_PROJECTOR_MAX_DOMAIN;
static_assert(PA_MAX_DOMAIN < 65536, "selector grid-y capacity exceeded");
#ifndef PA_ENDPOINT_SHARD_SIZE
#define PA_ENDPOINT_SHARD_SIZE 4
#endif
constexpr uint32_t PA_ENDPOINT_SHARD = PA_ENDPOINT_SHARD_SIZE;
static_assert(PA_ENDPOINT_SHARD >= 1, "endpoint shard must be nonempty");
#ifndef PA_STREAM_SKETCH_SLABS
#define PA_STREAM_SKETCH_SLABS 0
#endif
constexpr bool PA_SPOOL_SKETCHES = PA_STREAM_SKETCH_SLABS != 0;
#ifndef PA_PARK_REPLAY_TABLE
#define PA_PARK_REPLAY_TABLE 0
#endif
constexpr bool PA_STAGE_REPLAY = PA_PARK_REPLAY_TABLE != 0;
constexpr uint32_t PA_SELECTOR_MIN_ROWS = 4096;

struct EndpointUse {
  Coordinate coordinate;
  uint8_t momentum;
  uint8_t spinor;
};

#pragma pack(push, 1)
struct CandidateRecord {
  uint8_t momentum, spinor, word_size;
  uint8_t coordinate[5];
  uint32_t source_basis;
  uint32_t word_offset;
};
struct ProjectorHeader {
  char magic[8];
  uint32_t version, q, exterior_degree, target_sector;
  uint32_t source_copies, selected_copy, target_dimension;
  uint32_t domain, rank, nullity, endpoint_weights;
  uint32_t source_weight_spaces, maximum_frontier_candidates;
  uint32_t ranks[3], exact_residuals, mutation_residuals, overflow;
  uint64_t corridor_peak_bytes, sketch_bytes, replay_table_bytes;
  uint64_t basis_microseconds, solve_microseconds;
  char source_label[8], target_label[8];
  uint8_t target_plan_sha256[32];
};
#pragma pack(pop)
static_assert(sizeof(CandidateRecord) == 16);

struct RetainedEndpoints {
  std::map<Coordinate, Space> spaces;
  uint32_t weight_spaces = 0;
  uint32_t maximum_candidates = 0;
  uint64_t selector_us = 0;
};

__host__ __device__ int pa_vector_weight(int index, int axis) {
  if (index == 10) return 0;
  return index / 2 == axis ? ((index & 1) ? -2 : 2) : 0;
}

__host__ __device__ int pa_shift_vector(int index, int root, int direction,
                                        int* coefficient) {
  int wanted[5];
  for (int axis = 0; axis < 5; ++axis)
    wanted[axis] = pa_vector_weight(index, axis) +
                   direction * root_component(root, axis);
  for (int candidate = 0; candidate < 11; ++candidate) {
    bool equal = true;
    for (int axis = 0; axis < 5; ++axis)
      equal &= pa_vector_weight(candidate, axis) == wanted[axis];
    if (equal) {
      *coefficient = root == 4 && index == 10 ? 2 : 1;
      return candidate;
    }
  }
  return -1;
}

uint32_t target_dimension(const std::string& label) {
  if (label == "00001") return 32;
  if (label == "00011") return 5280;
  if (label == "00101") return 3520;
  if (label == "01001") return 1408;
  if (label == "10001") return 320;
  throw std::runtime_error("target is not a certified DG4 PBW sector");
}

uint32_t target_sector(const std::string& label) {
  if (label == "00001") return 0;
  if (label == "00011") return 1;
  if (label == "00101") return 2;
  if (label == "01001") return 3;
  if (label == "10001") return 4;
  throw std::runtime_error("target is not a certified DG4 PBW sector");
}

std::vector<EndpointUse> product_endpoints(const Weight& source,
                                           const Weight& target) {
  std::vector<EndpointUse> result;
  for (int momentum = 0; momentum < 11; ++momentum)
    for (int spinor = 0; spinor < 1; ++spinor) {
      Weight wanted = target;
      for (int axis = 0; axis < 5; ++axis)
        wanted.value[axis] -= pa_vector_weight(momentum, axis);
      Coordinate coordinate;
      if (lowering_coordinate(source, wanted, coordinate))
        result.push_back({coordinate, uint8_t(momentum), uint8_t(spinor)});
    }
  std::sort(result.begin(), result.end(), [](const EndpointUse& a,
                                              const EndpointUse& b) {
    return std::tie(a.momentum, a.spinor, a.coordinate.count) <
           std::tie(b.momentum, b.spinor, b.coordinate.count);
  });
  return result;
}

std::map<Coordinate, int> endpoint_set(const std::vector<EndpointUse>& uses) {
  std::map<Coordinate, int> result;
  for (const auto& use : uses) result.emplace(use.coordinate, 0);
  return result;
}

RetainedEndpoints retain_endpoint_spaces(
    uint32_t degree, const Weight& source,
    const std::vector<int64_t>& highest_coefficients,
    const std::map<Coordinate, int>& endpoints, BasisWorkspace& workspace) {
  RetainedEndpoints result;
  std::map<Coordinate, Space> current;
  current.emplace(Coordinate{}, make_highest(degree, source,
                                              highest_coefficients, workspace));
  const uint32_t maximum_depth = std::max_element(
      endpoints.begin(), endpoints.end(), [](const auto& a, const auto& b) {
        return a.first.depth() < b.first.depth();
      })->first.depth();
  auto heartbeat = std::chrono::steady_clock::now();
  for (uint32_t depth = 0; depth <= maximum_depth; ++depth) {
    result.weight_spaces += uint32_t(current.size());
    for (const auto& [coordinate, space] : current) if (endpoints.count(coordinate)) {
      Space copy;
      copy.coordinate = coordinate;
      copy.weight = space.weight;
      copy.dimension = space.dimension;
      copy.multiplicity = space.multiplicity;
      copy.words = space.words;
      copy.maximum_absolute = space.maximum_absolute;
      copy.masks = allocate<uint32_t>(copy.dimension);
      copy.states = allocate<int64_t>(uint64_t(copy.dimension) * copy.multiplicity);
      check(cudaMemcpy(copy.masks, space.masks, uint64_t(copy.dimension) * 4,
                       cudaMemcpyDeviceToDevice), "retain endpoint masks");
      check(cudaMemcpy(copy.states, space.states,
                       uint64_t(copy.dimension) * copy.multiplicity * 8,
                       cudaMemcpyDeviceToDevice), "retain endpoint states");
      result.spaces.emplace(coordinate, std::move(copy));
    }
    std::map<Coordinate, Space> next;
    if (depth < maximum_depth)
      next = build_next_frontier(degree, source, current, endpoints, workspace,
                                 result.selector_us,
                                 result.maximum_candidates);
    const auto now = std::chrono::steady_clock::now();
    if (now - heartbeat >= std::chrono::seconds(5) || depth == maximum_depth) {
      std::cout << "heartbeat stage=source_corridor depth=" << depth << "/"
                << maximum_depth << " active=" << current.size()
                << " retained=" << result.spaces.size() << std::endl;
      heartbeat = now;
    }
    destroy_frontier(current);
    current = std::move(next);
  }
  return result;
}

__device__ uint64_t pa_mix(uint64_t value) {
  value += 0x9e3779b97f4a7c15ull;
  value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ull;
  value = (value ^ (value >> 27)) * 0x94d049bb133111ebull;
  return value ^ (value >> 31);
}

__device__ uint64_t raised_key(uint32_t root, uint32_t mask,
                               uint32_t momentum, uint32_t spinor) {
  return (((uint64_t(root) * 32 + spinor) * 11 + momentum) << 32) | mask;
}

__device__ void add_sketch(uint64_t key, uint32_t column,
                           uint32_t sketch_rows,
                           int64_t value, int64_t* sketches) {
  if (!value) return;
  const uint32_t buckets = sketch_rows / PA_SKETCHES;
  for (uint32_t sketch = 0; sketch < PA_SKETCHES; ++sketch) {
    const uint64_t hash = pa_mix(key + 0x9e3779b97f4a7c15ull * (sketch + 1));
    const uint32_t bucket = uint32_t(hash % buckets);
    const int64_t signed_value = (hash >> 63) ? -value : value;
    vp_checked_add(sketches + uint64_t(column) * sketch_rows + bucket * PA_SKETCHES + sketch, signed_value);
  }
}

__global__ void sketch_candidate(const uint32_t* masks, const int64_t* state,
                                 uint32_t dimension, uint32_t momentum,
                                 uint32_t spinor, uint32_t column,
                                 uint32_t sketch_rows, int64_t* sketches) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= dimension) return;
  const int64_t coefficient = state[index];
  if (!coefficient) return;
  if (coefficient > INT64_MAX/18 || coefficient < -INT64_MAX/18) { atomicAdd(&vp_arithmetic_bad,1u); return; }
  const uint32_t mask = masks[index];
  for (uint32_t root = 0; root < 5; ++root) {
    for (int from = 0; from < 32; ++from) if (mask & (1u << from)) {
      const int to = shifted_spinor(from, root, 1);
      if (to < 0 || (mask & (1u << to))) continue;
      const uint32_t output = (mask ^ (1u << from)) | (1u << to);
      add_sketch(raised_key(root, output, momentum, spinor), column, sketch_rows,
                 coefficient * replacement_sign(mask, from, to), sketches);
    }
    int vector_factor = 1;
    const int moved_momentum = pa_shift_vector(momentum, root, 1,
                                                &vector_factor);
    if (moved_momentum >= 0)
      add_sketch(raised_key(root, mask, moved_momentum, spinor), column,
                 sketch_rows, coefficient * vector_factor, sketches);
    const int moved_spinor = -1; // No additional free spinor factor.
    if (moved_spinor >= 0)
      add_sketch(raised_key(root, mask, momentum, moved_spinor), column,
                 sketch_rows, coefficient, sketches);
  }
}

__global__ void append_free_constraints(const int64_t* source,
                                        uint32_t columns, uint32_t rows,
                                        const uint32_t* free_columns,
                                        uint32_t nullity, uint32_t keep,
                                        int64_t* output) {
  const uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t total = uint64_t(columns) * (rows + nullity - 1);
  if (index >= total) return;
  const uint32_t column = index / (rows + nullity - 1);
  const uint32_t row = index % (rows + nullity - 1);
  if (row < rows) output[index] = source[uint64_t(column) * rows + row];
  else {
    uint32_t ordinal = row - rows;
    uint32_t constrained = ordinal >= keep ? ordinal + 1 : ordinal;
    output[index] = column == free_columns[constrained] ? 1 : 0;
  }
}

__device__ __forceinline__ uint32_t pa_selector_multiply(
    uint32_t left, uint32_t right, uint32_t prime) {
  return uint32_t(uint64_t(left) * right % prime);
}

__global__ void pa_selector_convert(const int64_t* exact, uint32_t columns,
                                    uint32_t rows, uint32_t selected_rows,
                                    uint32_t prime, uint32_t* modular) {
  const uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t count = uint64_t(columns) * selected_rows;
  if (index >= count) return;
  const uint32_t column = uint32_t(index / selected_rows);
  const uint32_t selected = uint32_t(index % selected_rows);
  int64_t value = exact[uint64_t(column) * rows + selected] % int64_t(prime);
  if (value < 0) value += prime;
  modular[index] = uint32_t(value);
}

__global__ void pa_selector_identity(uint32_t* transform, uint32_t columns) {
  const uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t count = uint64_t(columns) * columns;
  if (index < count)
    transform[index] = uint32_t(index / columns == index % columns);
}

__global__ void pa_selector_first_nonzero(const uint32_t* row, uint32_t width,
                                          uint32_t* pivot) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index < width && row[index]) atomicMin(pivot, index);
}

__global__ void pa_selector_inverse(const uint32_t* row, uint32_t pivot,
                                    uint32_t prime, uint32_t* output) {
  if (blockIdx.x || threadIdx.x) return;
  uint32_t result = 1, base = row[pivot], exponent = prime - 2;
  while (exponent) {
    if (exponent & 1u) result = pa_selector_multiply(result, base, prime);
    base = pa_selector_multiply(base, base, prime);
    exponent >>= 1;
  }
  *output = result;
}

__global__ void pa_selector_normalize(uint32_t* row, uint32_t width,
                                      const uint32_t* inverse,
                                      uint32_t prime) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index < width)
    row[index] = pa_selector_multiply(row[index], *inverse, prime);
}

__global__ void pa_selector_gather_factors(const uint32_t* matrix,
                                           uint32_t width, uint32_t first,
                                           uint32_t rows, uint32_t pivot,
                                           uint32_t* factors) {
  const uint32_t offset = blockIdx.x * blockDim.x + threadIdx.x;
  if (offset < rows)
    factors[offset] = matrix[uint64_t(first + offset) * width + pivot];
}

__global__ void pa_selector_eliminate_rows(uint32_t* matrix, uint32_t width,
                                           uint32_t first, uint32_t rows,
                                           const uint32_t* basis,
                                           const uint32_t* factors,
                                           uint32_t prime) {
  const uint32_t coordinate = blockIdx.x * blockDim.x + threadIdx.x;
  const uint32_t row = blockIdx.y;
  if (row >= rows || coordinate >= width) return;
  const uint32_t factor = factors[row];
  if (!factor) return;
  uint32_t& value = matrix[uint64_t(first + row) * width + coordinate];
  const uint32_t sub = pa_selector_multiply(factor, basis[coordinate], prime);
  value = value >= sub ? value - sub : uint32_t(uint64_t(value) + prime - sub);
}

struct PaSelectorResult {
  uint32_t rows = 0;
  uint32_t ranks[3]{};
  std::vector<uint32_t> pivots;
  std::vector<uint32_t> modular;
  uint64_t workspace_bytes = 0;
  double milliseconds = 0;
};

PaSelectorResult pa_select_streamed_kernel(const int64_t* exact,
                                           uint32_t columns,
                                           uint32_t exact_rows,
                                           uint32_t selected_rows,
                                           uint32_t expected_nullity) {
  PaSelectorResult result;
  result.rows = selected_rows;
  result.modular.resize(uint64_t(expected_nullity) * 3 * columns);
  const uint64_t matrix_entries = uint64_t(columns) * selected_rows;
  const uint64_t transform_entries = uint64_t(columns) * columns;
  result.workspace_bytes = (matrix_entries + transform_entries) * 4 +
                           uint64_t(columns) * 4 + 8;
  uint32_t* modular = allocate<uint32_t>(matrix_entries);
  uint32_t* transform = allocate<uint32_t>(transform_entries);
  uint32_t* factors = allocate<uint32_t>(columns);
  uint32_t* device_pivot = allocate<uint32_t>(1);
  uint32_t* device_inverse = allocate<uint32_t>(1);
  std::array<std::vector<uint32_t>, 3> prime_pivots, coordinate_pivots,
                                               dependent_columns;
  const auto started = std::chrono::steady_clock::now();
  for (uint32_t slot = 0; slot < 3; ++slot) {
    const uint32_t prime = prime_at(slot);
    pa_selector_convert<<<(matrix_entries + THREADS - 1) / THREADS, THREADS>>>(
        exact, columns, exact_rows, selected_rows, prime, modular);
    pa_selector_identity<<<(transform_entries + THREADS - 1) / THREADS,
                            THREADS>>>(transform, columns);
    check(cudaGetLastError(), "launch streamed selector initialization");
    auto heartbeat = std::chrono::steady_clock::now();
    for (uint32_t candidate = 0; candidate < columns; ++candidate) {
      check(cudaMemset(device_pivot, 0xff, 4), "clear streamed selector pivot");
      pa_selector_first_nonzero<<<(selected_rows + THREADS - 1) / THREADS,
                                  THREADS>>>(
          modular + uint64_t(candidate) * selected_rows, selected_rows,
          device_pivot);
      uint32_t pivot = UINT32_MAX;
      check(cudaMemcpy(&pivot, device_pivot, 4, cudaMemcpyDeviceToHost),
            "download streamed selector pivot");
      if (pivot == UINT32_MAX) {
        dependent_columns[slot].push_back(candidate);
      } else {
        prime_pivots[slot].push_back(candidate);
        coordinate_pivots[slot].push_back(pivot);
        pa_selector_inverse<<<1, 1>>>(
            modular + uint64_t(candidate) * selected_rows, pivot, prime,
            device_inverse);
        pa_selector_normalize<<<(selected_rows + THREADS - 1) / THREADS,
                                THREADS>>>(
            modular + uint64_t(candidate) * selected_rows, selected_rows,
            device_inverse, prime);
        pa_selector_normalize<<<(columns + THREADS - 1) / THREADS, THREADS>>>(
            transform + uint64_t(candidate) * columns, columns,
            device_inverse, prime);
        const uint32_t future = columns - candidate - 1;
        if (future) {
          pa_selector_gather_factors<<<(future + THREADS - 1) / THREADS,
                                       THREADS>>>(
              modular, selected_rows, candidate + 1, future, pivot, factors);
          const dim3 matrix_grid((selected_rows + THREADS - 1) / THREADS,
                                 future);
          pa_selector_eliminate_rows<<<matrix_grid, THREADS>>>(
              modular, selected_rows, candidate + 1, future,
              modular + uint64_t(candidate) * selected_rows, factors, prime);
          const dim3 transform_grid((columns + THREADS - 1) / THREADS, future);
          pa_selector_eliminate_rows<<<transform_grid, THREADS>>>(
              transform, columns, candidate + 1, future,
              transform + uint64_t(candidate) * columns, factors, prime);
        }
      }
      const auto now = std::chrono::steady_clock::now();
      if (now - heartbeat >= std::chrono::seconds(5) || candidate + 1 == columns) {
        check(cudaDeviceSynchronize(), "streamed selector heartbeat");
        std::cout << "heartbeat stage=projector_selector prime=" << slot + 1
                  << "/3 candidate=" << candidate + 1 << "/" << columns
                  << " rank=" << prime_pivots[slot].size()
                  << " rows=" << selected_rows << std::endl;
        heartbeat = std::chrono::steady_clock::now();
      }
    }
    result.ranks[slot] = uint32_t(prime_pivots[slot].size());
    if (dependent_columns[slot].size() == expected_nullity) {
      for (uint32_t copy = 0; copy < expected_nullity; ++copy)
        check(cudaMemcpy(
                  result.modular.data() +
                      (uint64_t(copy) * 3 + slot) * columns,
                  transform + uint64_t(dependent_columns[slot][copy]) * columns,
                  uint64_t(columns) * 4, cudaMemcpyDeviceToHost),
              "serialize streamed modular projector kernel");
    }
  }
  check(cudaDeviceSynchronize(), "finish streamed projector selector");
  result.milliseconds = std::chrono::duration<double, std::milli>(
                            std::chrono::steady_clock::now() - started)
                            .count();
  const bool consensus = prime_pivots[0] == prime_pivots[1] &&
                         prime_pivots[1] == prime_pivots[2] &&
                         coordinate_pivots[0] == coordinate_pivots[1] &&
                         coordinate_pivots[1] == coordinate_pivots[2] &&
                         dependent_columns[0] == dependent_columns[1] &&
                         dependent_columns[1] == dependent_columns[2];
  if (!consensus) {
    cudaFree(device_inverse); cudaFree(device_pivot); cudaFree(factors);
    cudaFree(transform); cudaFree(modular);
    throw std::runtime_error("streamed selector three-prime echelon drift");
  }
  result.pivots = prime_pivots[0];
  cudaFree(device_inverse); cudaFree(device_pivot); cudaFree(factors);
  cudaFree(transform); cudaFree(modular);
  return result;
}

__device__ uint32_t pa_prime(uint32_t slot) {
  return slot == 0 ? 1073741783u :
         (slot == 1 ? 1073741723u : 1073741719u);
}
__device__ uint32_t pa_power(uint32_t value, uint32_t exponent, uint32_t prime) {
  uint64_t result = 1, base = value;
  while (exponent) {
    if (exponent & 1u) result = result * base % prime;
    base = base * base % prime;
    exponent >>= 1;
  }
  return uint32_t(result);
}
__device__ uint64_t pa_gcd(uint64_t a, uint64_t b) {
  while (b) { uint64_t z = a % b; a = b; b = z; }
  return a;
}
__device__ uint64_t pa_magnitude(int64_t v) {
  return v < 0 ? uint64_t(-(v + 1)) + 1 : uint64_t(v);
}
__device__ uint32_t pa_signed_mod(int64_t v, uint32_t prime) {
  int64_t r = v % int64_t(prime);
  return r < 0 ? uint32_t(r + prime) : uint32_t(r);
}

__global__ void reconstruct_primitive(const uint32_t* modular,
                                      uint32_t columns, uint32_t nullity,
                                      int64_t* numerators,
                                      uint64_t* denominators,
                                      uint32_t* invalid) {
  const uint64_t index = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  const uint64_t count = uint64_t(nullity) * columns;
  if (index >= count) return;
  constexpr uint64_t p0 = 1073741783ull, p1 = 1073741723ull,
                     p2 = 1073741719ull, m01 = 1152921352135512109ull,
                     bound = 24879105234250ull;
  const uint32_t copy = index / columns, column = index % columns;
  const uint64_t r0 = modular[(uint64_t(copy) * 3 + 0) * columns + column];
  const uint64_t r1 = modular[(uint64_t(copy) * 3 + 1) * columns + column];
  const uint64_t r2 = modular[(uint64_t(copy) * 3 + 2) * columns + column];
  const uint64_t delta = (r1 + p1 - r0 % p1) % p1;
  const uint64_t r01 = r0 + p0 * (delta * 232644040ull % p1);
  const uint64_t t = ((r2 + p2 - r01 % p2) % p2) * 910163879ull % p2;
  unsigned __int128 modulus = (unsigned __int128)m01 * p2;
  unsigned __int128 residue = (unsigned __int128)r01 + (unsigned __int128)m01 * t;
  if (!residue) { numerators[index] = 0; denominators[index] = 1; return; }
  unsigned __int128 old_r = modulus, current_r = residue;
  signed __int128 old_s = 0, current_s = 1;
  while (current_r > bound) {
    const unsigned __int128 quotient = old_r / current_r;
    const unsigned __int128 next_r = old_r - quotient * current_r;
    const signed __int128 next_s = old_s -
        static_cast<signed __int128>(quotient) * current_s;
    old_r = current_r; current_r = next_r;
    old_s = current_s; current_s = next_s;
    if (!current_r || !current_s) break;
  }
  signed __int128 n128 = static_cast<signed __int128>(current_r), d128 = current_s;
  if (d128 < 0) { n128 = -n128; d128 = -d128; }
  bool valid = d128 > 0 && d128 <= static_cast<signed __int128>(bound) &&
               n128 <= static_cast<signed __int128>(bound) &&
               n128 >= -static_cast<signed __int128>(bound);
  int64_t numerator = valid ? int64_t(n128) : 0;
  uint64_t denominator = valid ? uint64_t(d128) : 1;
  const uint64_t divisor = pa_gcd(pa_magnitude(numerator), denominator);
  if (divisor) { numerator /= int64_t(divisor); denominator /= divisor; }
  for (uint32_t slot = 0; slot < 3 && valid; ++slot) {
    const uint32_t prime = pa_prime(slot);
    const uint32_t expected = modular[(uint64_t(copy) * 3 + slot) * columns + column];
    valid &= uint64_t(pa_signed_mod(numerator, prime)) *
             pa_power(uint32_t(denominator % prime), prime - 2, prime) % prime == expected;
  }
  if (!valid) atomicAdd(invalid, 1u);
  numerators[index] = valid ? numerator : 0;
  denominators[index] = valid ? denominator : 1;
}

__global__ void primitive_scale(const int64_t* numerators,
                                const uint64_t* denominators,
                                uint32_t columns, uint32_t nullity,
                                int64_t* exact, uint32_t* invalid) {
  const uint32_t copy = threadIdx.x;
  if (blockIdx.x || copy >= nullity) return;
  uint64_t lcm = 1;
  for (uint32_t column = 0; column < columns; ++column) {
    const uint64_t d = denominators[uint64_t(copy) * columns + column];
    const uint64_t g = pa_gcd(lcm, d);
    if (lcm / g > uint64_t(INT64_MAX) / d) { atomicAdd(invalid, 1u); return; }
    lcm = lcm / g * d;
  }
  uint64_t common = 0;
  for (uint32_t column = 0; column < columns; ++column) {
    const uint64_t index = uint64_t(copy) * columns + column;
    const uint64_t scale = lcm / denominators[index];
    const uint64_t a = pa_magnitude(numerators[index]);
    if (a && scale > uint64_t(INT64_MAX) / a) { atomicAdd(invalid, 1u); return; }
    exact[index] = numerators[index] * int64_t(scale);
    common = pa_gcd(common, a * scale);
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

__device__ void table_add(uint64_t semantic_key, int64_t value,
                          uint64_t* keys, int64_t* values,
                          uint32_t* invalid) {
  if (!value) return;
  const uint64_t stored = semantic_key + 1;
  uint32_t slot = uint32_t(pa_mix(stored)) & (PA_HASH_CAPACITY - 1);
  for (uint32_t probe = 0; probe < 2048; ++probe) {
    auto* address = reinterpret_cast<unsigned long long*>(keys + slot);
    const uint64_t seen = atomicCAS(address, 0ull, stored);
    if (seen == 0 || seen == stored) {
      atomicAdd(reinterpret_cast<unsigned long long*>(values + slot),
                static_cast<unsigned long long>(value));
      return;
    }
    slot = (slot + 1) & (PA_HASH_CAPACITY - 1);
  }
  atomicAdd(invalid, 1u);
}

__device__ void table_add_partitioned(
    uint64_t semantic_key, int64_t value, uint32_t replay_partition,
    uint32_t replay_partitions, uint64_t* keys, int64_t* values,
    uint32_t* invalid) {
  if (!value) return;
  const uint64_t stored = semantic_key + 1;
  const uint64_t mixed = pa_mix(stored);
  if (replay_partitions > 1 &&
      (uint32_t(mixed >> 32) & (replay_partitions - 1)) != replay_partition)
    return;
  uint32_t slot = uint32_t(mixed) & (PA_HASH_CAPACITY - 1);
  for (uint32_t probe = 0; probe < 2048; ++probe) {
    auto* address = reinterpret_cast<unsigned long long*>(keys + slot);
    const uint64_t seen = atomicCAS(address, 0ull, stored);
    if (seen == 0 || seen == stored) {
      atomicAdd(reinterpret_cast<unsigned long long*>(values + slot),
                static_cast<unsigned long long>(value));
      return;
    }
    slot = (slot + 1) & (PA_HASH_CAPACITY - 1);
  }
  atomicAdd(invalid, 1u);
}

__global__ void replay_candidate(const uint32_t* masks, const int64_t* state,
                                 uint32_t dimension, uint32_t momentum,
                                 uint32_t spinor, int64_t primitive,
                                 uint32_t mutate, uint32_t candidate,
                                 uint64_t* keys, int64_t* values,
                                 uint32_t* invalid) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= dimension) return;
  if (mutate && candidate == 0) ++primitive;
  const int64_t coefficient = state[index] * primitive;
  if (!coefficient) return;
  const uint32_t mask = masks[index];
  for (uint32_t root = 0; root < 5; ++root) {
    for (int from = 0; from < 32; ++from) if (mask & (1u << from)) {
      const int to = shifted_spinor(from, root, 1);
      if (to < 0 || (mask & (1u << to))) continue;
      const uint32_t output = (mask ^ (1u << from)) | (1u << to);
      table_add(raised_key(root, output, momentum, spinor),
                coefficient * replacement_sign(mask, from, to),
                keys, values, invalid);
    }
    int vector_factor = 1;
    const int moved_momentum = pa_shift_vector(momentum, root, 1,
                                                &vector_factor);
    if (moved_momentum >= 0)
      table_add(raised_key(root, mask, moved_momentum, spinor),
                coefficient * vector_factor, keys, values, invalid);
    const int moved_spinor = -1; // No additional free spinor factor.
    if (moved_spinor >= 0)
      table_add(raised_key(root, mask, momentum, moved_spinor),
                coefficient, keys, values, invalid);
  }
}

__global__ void replay_candidate_one(
    const uint32_t* masks, const int64_t* state, uint32_t dimension,
    uint32_t momentum, uint32_t spinor, const int64_t* primitive,
    uint32_t candidate, uint32_t columns, uint32_t copy,
    uint32_t replay_partition, uint32_t replay_partitions,
    uint64_t* exact_keys, int64_t* exact_values, uint32_t* invalid) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= dimension) return;
  const int64_t state_value = state[index];
  if (!state_value) return;
  const uint32_t mask = masks[index];
  const int64_t coefficient = primitive[uint64_t(copy) * columns + candidate];
  for (uint32_t root = 0; root < 5; ++root) {
    for (int from = 0; from < 32; ++from) if (mask & (1u << from)) {
      const int to = shifted_spinor(from, root, 1);
      if (to < 0 || (mask & (1u << to))) continue;
      const uint32_t output = (mask ^ (1u << from)) | (1u << to);
      const int sign = replacement_sign(mask, from, to);
      const uint64_t key = raised_key(root, output, momentum, spinor);
      table_add_partitioned(key, state_value * coefficient * sign,
                            replay_partition, replay_partitions, exact_keys,
                            exact_values, invalid);
    }
    int vector_factor = 1;
    const int moved_momentum = pa_shift_vector(momentum, root, 1,
                                                &vector_factor);
    if (moved_momentum >= 0) {
      const uint64_t key = raised_key(root, mask, moved_momentum, spinor);
      table_add_partitioned(key, state_value * coefficient * vector_factor,
                            replay_partition, replay_partitions, exact_keys,
                            exact_values, invalid);
    }
    const int moved_spinor = -1; // No additional free spinor factor.
    if (moved_spinor >= 0) {
      const uint64_t key = raised_key(root, mask, momentum, moved_spinor);
      table_add_partitioned(key, state_value * coefficient, replay_partition,
                            replay_partitions, exact_keys, exact_values,
                            invalid);
    }
  }
}

__global__ void sketch_mutation_witness(const int64_t* sketches,
                                        uint32_t rows, uint32_t* nonzero) {
  const uint32_t row = blockIdx.x * blockDim.x + threadIdx.x;
  if (row < rows && sketches[row]) atomicAdd(nonzero, 1u);
}

__global__ void table_stats(const uint64_t* keys, const int64_t* values,
                            uint32_t* occupied, uint32_t* nonzero,
                            unsigned long long* maximum) {
  const uint32_t index = blockIdx.x * blockDim.x + threadIdx.x;
  if (index >= PA_HASH_CAPACITY) return;
  if (keys[index]) atomicAdd(occupied, 1u);
  const int64_t value = values[index];
  if (value) {
    atomicAdd(nonzero, 1u);
    atomicMax(maximum, pa_magnitude(value));
  }
}

std::array<uint8_t, 32> frozen_target_plan_sha() {
  constexpr char text[] =
      "76325a4ff0cfac00b0ad12e77739a0d31e8f55e194529533ad0d6616ba02946d";
  std::array<uint8_t, 32> result{};
  for (uint32_t i = 0; i < 32; ++i) {
    auto nibble = [](char c) -> uint8_t { return c <= '9' ? c - '0' : c - 'a' + 10; };
    result[i] = uint8_t((nibble(text[2*i]) << 4) | nibble(text[2*i+1]));
  }
  return result;
}

void write_factorized(const std::string& path, const ProjectorHeader& header,
                      const std::vector<CandidateRecord>& records,
                      const std::vector<uint8_t>& words,
                      const std::vector<int64_t>& primitive) {
  const std::string temporary = path + ".tmp." + std::to_string(::getpid());
  std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
  if (!output) throw std::runtime_error("cannot create factorized projector");
  output.write(reinterpret_cast<const char*>(&header), sizeof(header));
  const uint32_t word_bytes = uint32_t(words.size());
  output.write(reinterpret_cast<const char*>(&word_bytes), 4);
  output.write(reinterpret_cast<const char*>(records.data()),
               std::streamsize(records.size() * sizeof(CandidateRecord)));
  output.write(reinterpret_cast<const char*>(words.data()), words.size());
  output.write(reinterpret_cast<const char*>(primitive.data()),
               std::streamsize(primitive.size() * 8));
  output.flush();
  if (!output) throw std::runtime_error("factorized projector write failed");
  output.close();
  if (std::rename(temporary.c_str(), path.c_str()) != 0)
    throw std::runtime_error("factorized projector rename failed");
}

}  // namespace pa_globality_streamed_projector
