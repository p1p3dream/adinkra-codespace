// Canonical device construction of the five PBW carriers in
// S tensor Lambda^4(V).  This is the target-side prerequisite for the
// p D16 and p2 D14 PA-globality Hom projectors.  It intentionally does not
// claim that the 1362 source-copy projectors or the 1362x30 differential are
// complete.
#define ADYNKRA_Q2_FROBENIUS_STREAM_NO_MAIN
#include "common_parent_q2_recoupler_frobenius_stream_cuda.cu"
#undef ADYNKRA_Q2_FROBENIUS_STREAM_NO_MAIN
#define ADYNKRA_Q2_READINESS_NO_MAIN
#include "common_parent_q2_coefficient_readiness_cuda.cu"

#include <array>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace pa_globality_dg4 {

constexpr uint32_t N = 10560, NNZ = 306240, SUPPORT = 29;
constexpr uint32_t SECTORS = 5;
constexpr const char *LABELS[SECTORS] = {"00001", "00011", "00101", "01001", "10001"};
constexpr uint32_t DIMS[SECTORS] = {32, 5280, 3520, 1408, 320};
constexpr int64_t EIGEN[SECTORS] = {55, 183, 163, 135, 99};

#pragma pack(push, 1)
struct PlanHeader {
  char magic[8];
  uint32_t version, sectors, target_dimension, state_records, highest_records;
  uint32_t branch_dimensions[2];
  uint8_t csr_sha256[32], records_sha256[32];
};
struct StateRecord {
  uint16_t sector;
  uint16_t root;
  uint32_t ordinal;
  uint32_t parent;
  int8_t weight[5];
  uint8_t reserved[3];
};
struct HighestRecord {
  uint16_t sector;
  uint16_t reserved;
  uint32_t ambient_coordinate;
  int64_t coefficient;
};
#pragma pack(pop)
static_assert(sizeof(PlanHeader) == 100);
static_assert(sizeof(StateRecord) == 20);
static_assert(sizeof(HighestRecord) == 16);

struct SectorReceipt {
  uint32_t dimension, states, highest_candidates, highest_nonzero;
  uint32_t raising_residuals, ranks[3], tree_residuals, mutation_residuals, invalid;
  uint64_t highest_gcd, highest_max, inclusion_max, peak_bytes;
  uint8_t plan_sha256[32], inclusion_sha256[32];
};

struct CsrView {
  const uint32_t *row_offsets;
  const uint32_t *columns;
  const int64_t *values;
};

__device__ CsrView csr_view(const uint8_t *blob, uint32_t *invalid) {
  constexpr char magic[8] = {'A','D','G','4','C','S','R','1'};
  for (uint32_t i = 0; i < 8; ++i)
    if (blob[i] != uint8_t(magic[i])) { atomicAdd(invalid, 1u); break; }
  const auto *head = reinterpret_cast<const uint32_t *>(blob + 8);
  if (head[0] != 1 || head[1] != N || head[2] != NNZ || head[3] != SUPPORT ||
      head[4] != 3 || head[5] != 5) atomicAdd(invalid, 1u);
  const uint8_t *at = blob + 8 + 24 + 12;
  CsrView view{};
  view.row_offsets = reinterpret_cast<const uint32_t *>(at);
  at += uint64_t(N + 1) * 4;
  view.columns = reinterpret_cast<const uint32_t *>(at);
  at += uint64_t(NNZ) * 4;
  view.values = reinterpret_cast<const int64_t *>(at);
  return view;
}

__global__ void validate_csr(const uint8_t *blob, uint64_t bytes, uint32_t *invalid) {
  if (blockIdx.x || threadIdx.x) return;
  if (bytes != 7392408) { atomicAdd(invalid, 1u); return; }
  CsrView v = csr_view(blob, invalid);
  if (v.row_offsets[0] != 0 || v.row_offsets[N] != NNZ) atomicAdd(invalid, 1u);
  for (uint32_t row = 0; row < N; ++row)
    if (v.row_offsets[row + 1] - v.row_offsets[row] != SUPPORT)
      atomicAdd(invalid, 1u);
}

__device__ bool coordinate_has_weight(Desc d, uint32_t coord, const int wanted[5]) {
  int got[5]{};
  for (uint32_t z = 0; z < d.factors; ++z) {
    Factor f = d.f[z];
    uint32_t ord = (coord / f.stride) % f.dim;
    if (f.kind == 0) {
      uint8_t p[11]; unrank_comp(f.degree, ord, p);
      for (uint32_t v = 0; v < 11; ++v)
        for (uint32_t a = 0; a < 5; ++a) got[a] += int(p[v]) * vw(v, a);
    } else if (f.kind == 1) {
      uint32_t m = unrank_mask(ord, f.degree);
      for (uint32_t v = 0; v < 11; ++v) if (m & (1u << v))
        for (uint32_t a = 0; a < 5; ++a) got[a] += vw(v, a);
    } else {
      for (uint32_t a = 0; a < 5; ++a)
        got[a] += ((ord >> (4 - a)) & 1u) ? -1 : 1;
    }
  }
  for (uint32_t a = 0; a < 5; ++a) if (got[a] != wanted[a]) return false;
  return true;
}

__global__ void mark_weight_coordinates(Desc d, const int *wanted,
                                        uint32_t *coordinates, uint8_t *flags) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= d.ambient) return;
  coordinates[i] = i;
  flags[i] = coordinate_has_weight(d, i, wanted);
}

__global__ void raise_unit_candidates(Desc d, const uint32_t *coordinates,
                                      uint32_t count, int64_t *matrix,
                                      uint32_t *overflow) {
  uint32_t candidate = blockIdx.x;
  if (candidate >= count || threadIdx.x) return;
  uint32_t coord = coordinates[candidate];
  // Candidate-major layout, matching the shared dense basis selector.
  for (uint32_t root = 0; root < 5; ++root) {
    for (uint32_t z = 0; z < d.factors; ++z) {
      Factor f = d.f[z];
      uint32_t ord = (coord / f.stride) % f.dim;
      if (f.kind == 0) {
        uint8_t p[11]; unrank_comp(f.degree, ord, p);
        for (int from = 0; from < 11; ++from) if (p[from]) {
          int fac = 1, to = shift_vec(from, root, 1, &fac); if (to < 0) continue;
          uint8_t q[11]; for (int a = 0; a < 11; ++a) q[a] = p[a];
          --q[from]; int mono = q[to] + 1; ++q[to];
          uint32_t no = rank_comp(f.degree, q), next = coord + (no - ord) * f.stride;
          safe_add(matrix + (uint64_t(candidate) * 5 + root) * d.ambient + next,
                   int64_t(fac) * mono, overflow);
        }
      } else if (f.kind == 1) {
        uint32_t m = unrank_mask(ord, f.degree);
        for (int from = 0; from < 11; ++from) if (m >> from & 1u) {
          int fac = 1, to = shift_vec(from, root, 1, &fac);
          if (to < 0 || (m >> to & 1u)) continue;
          uint32_t nm = (m ^ (1u << from)) | (1u << to);
          uint32_t no = rank_mask(nm, f.degree), next = coord + (no - ord) * f.stride;
          safe_add(matrix + (uint64_t(candidate) * 5 + root) * d.ambient + next,
                   int64_t(fac) * replace_sign(m, from, to), overflow);
        }
      } else {
        int to = shift_spin(ord, root, 1);
        if (to >= 0) {
          uint32_t next = coord + (uint32_t(to) - ord) * f.stride;
          safe_add(matrix + (uint64_t(candidate) * 5 + root) * d.ambient + next,
                   1, overflow);
        }
      }
    }
  }
}

__global__ void scatter_highest(const uint32_t *coordinates, const int64_t *primitive,
                                uint32_t count, int64_t *state, uint32_t mutate_index) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < count) state[coordinates[i]] = primitive[i] + (i == mutate_index ? 1 : 0);
}

__global__ void select_nontrivial_mutation(const int64_t *raise_matrix,
                                           uint32_t candidates, uint32_t rows,
                                           uint32_t *selected) {
  uint32_t candidate = blockIdx.x * blockDim.x + threadIdx.x;
  if (candidate >= candidates) return;
  const int64_t *column = raise_matrix + uint64_t(candidate) * rows;
  for (uint32_t row = 0; row < rows; ++row)
    if (column[row]) { atomicMin(selected, candidate); return; }
}

__global__ void select_raisable_coordinate(Desc d, uint32_t *selected) {
  uint32_t coord = blockIdx.x * blockDim.x + threadIdx.x;
  if (coord >= d.ambient) return;
  bool raisable = false;
  for (uint32_t root = 0; root < 5 && !raisable; ++root)
    for (uint32_t z = 0; z < d.factors && !raisable; ++z) {
      Factor f = d.f[z]; uint32_t ord = (coord / f.stride) % f.dim;
      if (f.kind == 0) {
        uint8_t p[11]; unrank_comp(f.degree, ord, p);
        for (int from = 0; from < 11; ++from) if (p[from]) {
          int fac = 1; if (shift_vec(from, root, 1, &fac) >= 0) { raisable = true; break; }
        }
      } else if (f.kind == 1) {
        uint32_t m = unrank_mask(ord, f.degree);
        for (int from = 0; from < 11; ++from) if (m >> from & 1u) {
          int fac = 1, to = shift_vec(from, root, 1, &fac);
          if (to >= 0 && !(m >> to & 1u)) { raisable = true; break; }
        }
      } else if (shift_spin(ord, root, 1) >= 0) raisable = true;
    }
  if (raisable) atomicMin(selected, coord);
}

__global__ void add_unit(int64_t *state, uint32_t coordinate) {
  if (!blockIdx.x && !threadIdx.x) ++state[coordinate];
}

__global__ void gather_state_values(const int64_t *state, const uint32_t *coordinates,
                                    uint32_t count, int64_t *values) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < count) values[i] = state[coordinates[i]];
}

__global__ void seed_unit(int64_t *state, uint32_t raw) {
  if (!blockIdx.x && !threadIdx.x) state[raw] = 1;
}

__global__ void csr_shift(const uint8_t *blob, const int64_t *input,
                          int64_t *output, int64_t shift, uint32_t states,
                          uint32_t *overflow) {
  uint64_t flat = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  uint64_t total = uint64_t(states) * N;
  if (flat >= total) return;
  uint32_t row = uint32_t(flat % N), state = uint32_t(flat / N);
  CsrView v = csr_view(blob, overflow);
  signed __int128 sum = -static_cast<signed __int128>(shift) * input[uint64_t(state) * N + row];
  for (uint32_t k = v.row_offsets[row]; k < v.row_offsets[row + 1]; ++k)
    sum += static_cast<signed __int128>(v.values[k]) * input[uint64_t(state) * N + v.columns[k]];
  if (sum > INT64_MAX || sum < INT64_MIN) {
    atomicAdd(overflow, 1u);
    output[flat] = 0;
  } else output[flat] = int64_t(sum);
}

__global__ void vector_stats(const int64_t *x, uint64_t n, uint32_t *nonzero,
                             unsigned long long *maximum) {
  uint64_t i = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i >= n) return;
  int64_t v = x[i];
  if (!v) return;
  atomicAdd(nonzero, 1u);
  uint64_t a = v < 0 ? uint64_t(-(v + 1)) + 1 : uint64_t(v);
  atomicMax(maximum, a);
}

__global__ void eigen_compare(const uint8_t *blob, const int64_t *states,
                              uint32_t count, int64_t eigen, uint32_t *bad,
                              unsigned long long *maximum) {
  uint64_t flat = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (flat >= uint64_t(count) * N) return;
  uint32_t row = uint32_t(flat % N), state = uint32_t(flat / N);
  CsrView v = csr_view(blob, bad);
  signed __int128 sum = -static_cast<signed __int128>(eigen) * states[uint64_t(state) * N + row];
  for (uint32_t k = v.row_offsets[row]; k < v.row_offsets[row + 1]; ++k)
    sum += static_cast<signed __int128>(v.values[k]) * states[uint64_t(state) * N + v.columns[k]];
  uint64_t a = sum < 0 ? uint64_t(-(sum + 1)) + 1 : uint64_t(sum);
  atomicMax(maximum, a);
  if (sum) atomicAdd(bad, 1u);
}

__global__ void compare_vectors(const int64_t *a, const int64_t *b, uint64_t n,
                                uint32_t *bad) {
  uint64_t i = uint64_t(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < n && a[i] != b[i]) atomicAdd(bad, 1u);
}

std::vector<uint8_t> read_all(const char *path) {
  std::ifstream in(path, std::ios::binary | std::ios::ate);
  if (!in) throw std::runtime_error(std::string("cannot open ") + path);
  auto n = in.tellg();
  if (n <= 0) throw std::runtime_error("empty input");
  std::vector<uint8_t> b(static_cast<size_t>(n)); in.seekg(0); in.read((char *)b.data(), n);
  if (!in) throw std::runtime_error("short input"); return b;
}

std::string hex32(const uint8_t *x) { return q2_readiness::hex(x); }

}  // namespace pa_globality_dg4

#ifndef ADYNKRA_PA_GLOBALITY_DG4_PROJECTORS_NO_MAIN
int main(int argc, char **argv) {
  using namespace pa_globality_dg4;
  try {
    if (argc != 6) throw std::runtime_error(
        "usage: pa_globality_dg4 CSR SOURCE BINARY PLAN REPORT");
    auto started = std::chrono::steady_clock::now();
    ck(cudaSetDevice(0), "device");
    cudaDeviceProp prop{}; ck(cudaGetDeviceProperties(&prop, 0), "properties");
    auto csr = read_all(argv[1]), source = read_all(argv[2]), binary = read_all(argv[3]);
    uint8_t *dcsr = al<uint8_t>(csr.size()), *dsource = al<uint8_t>(source.size()),
            *dbinary = al<uint8_t>(binary.size());
    ck(cudaMemcpy(dcsr, csr.data(), csr.size(), cudaMemcpyHostToDevice), "CSR upload");
    ck(cudaMemcpy(dsource, source.data(), source.size(), cudaMemcpyHostToDevice), "source upload");
    ck(cudaMemcpy(dbinary, binary.data(), binary.size(), cudaMemcpyHostToDevice), "binary upload");
    uint32_t *bad = al<uint32_t>(1); ck(cudaMemset(bad, 0, 4), "bad clear");
    validate_csr<<<1, 1>>>(dcsr, csr.size(), bad);
    std::array<SectorReceipt, SECTORS> receipts{};
    std::vector<StateRecord> records; records.reserve(N);
    std::vector<HighestRecord> highest_records; highest_records.reserve(128);
    uint64_t overall_peak = 0;
    Desc dg4 = descriptor("00011");
    for (uint32_t sector = 0; sector < SECTORS; ++sector) {
      uint32_t *overflow = al<uint32_t>(1); ck(cudaMemset(overflow, 0, 4), "overflow clear");
      W sector_highest = highest(LABELS[sector]);
      std::array<int, 5> highest_weight = sector_highest.x;
      int *dweight = al<int>(5);
      ck(cudaMemcpy(dweight, highest_weight.data(), 20, cudaMemcpyHostToDevice), "highest weight upload");
      uint32_t *coord0 = al<uint32_t>(N), *coord1 = al<uint32_t>(N), *candidate_count_d = al<uint32_t>(1);
      uint8_t *flags = al<uint8_t>(N);
      mark_weight_coordinates<<<(N + 255) / 256, 256>>>(dg4, dweight, coord0, flags);
      size_t select_bytes = 0;
      cub::DeviceSelect::Flagged(nullptr, select_bytes, coord0, flags, coord1, candidate_count_d, N);
      void *select_temp = al<uint8_t>(select_bytes);
      cub::DeviceSelect::Flagged(select_temp, select_bytes, coord0, flags, coord1, candidate_count_d, N);
      uint32_t candidate_count = 0;
      ck(cudaMemcpy(&candidate_count, candidate_count_d, 4, cudaMemcpyDeviceToHost), "highest candidate count");
      if (!candidate_count || candidate_count > 256)
        throw std::runtime_error("unexpected DG4 highest-weight candidate count");

      const uint32_t raise_rows = 5 * N;
      int64_t *raise_matrix = al<int64_t>(uint64_t(candidate_count) * raise_rows);
      ck(cudaMemset(raise_matrix, 0, uint64_t(candidate_count) * raise_rows * 8), "highest matrix clear");
      raise_unit_candidates<<<candidate_count, 1>>>(dg4, coord1, candidate_count, raise_matrix, overflow);
      uint64_t basis_workspace_bytes =
          (uint64_t(candidate_count) * raise_rows + uint64_t(candidate_count) * candidate_count) * 4 + 4;
      void *basis_workspace = al<uint8_t>(basis_workspace_bytes);
      std::vector<uint32_t> pivots(candidate_count), kernel_residues(uint64_t(3) * candidate_count);
      SelectStats highest_stats{}; char selector_error[512]{};
      int selector_rc = adynkra_q1_source_spinor_select_dense_basis(
          0, raise_matrix, candidate_count, raise_rows, basis_workspace,
          basis_workspace_bytes, pivots.data(), pivots.size(), kernel_residues.data(),
          kernel_residues.size(), &highest_stats, nullptr, selector_error,
          sizeof(selector_error));
      if (selector_rc || !highest_stats.consensus ||
          highest_stats.pivot_count + 1 != candidate_count)
        throw std::runtime_error(std::string("DG4 highest selector failed ") + selector_error);
      for (uint32_t prime = 0; prime < 3; ++prime)
        if (highest_stats.ranks[prime] + 1 != candidate_count)
          throw std::runtime_error("DG4 highest nullity is not one");

      uint32_t *dkernel = al<uint32_t>(kernel_residues.size());
      ck(cudaMemcpy(dkernel, kernel_residues.data(), kernel_residues.size() * 4,
                    cudaMemcpyHostToDevice), "highest kernel upload");
      int64_t *numerators = al<int64_t>(candidate_count), *primitive = al<int64_t>(candidate_count);
      uint64_t *denominators = al<uint64_t>(candidate_count);
      uint32_t *reconstruct_bad = al<uint32_t>(1); ck(cudaMemset(reconstruct_bad, 0, 4), "reconstruct clear");
      reconstruct_rational<<<(candidate_count + 255) / 256, 256>>>(
          dkernel, candidate_count, 1, numerators, denominators, reconstruct_bad);
      scale_primitive<<<1, 1>>>(numerators, denominators, candidate_count, 1,
                                primitive, reconstruct_bad);
      uint32_t hreconstruct = 0;
      ck(cudaMemcpy(&hreconstruct, reconstruct_bad, 4, cudaMemcpyDeviceToHost), "reconstruct receipt");
      if (hreconstruct) throw std::runtime_error("DG4 highest exact reconstruction failed");

      int64_t *a = al<int64_t>(N), *mutated = al<int64_t>(N);
      ck(cudaMemset(a, 0, uint64_t(N) * 8), "highest clear");
      ck(cudaMemset(mutated, 0, uint64_t(N) * 8), "mutated highest clear");
      uint32_t *mutation_index_d = al<uint32_t>(1);
      ck(cudaMemset(mutation_index_d, 0xff, 4), "mutation index clear");
      select_raisable_coordinate<<<(N + 255) / 256, 256>>>(dg4, mutation_index_d);
      uint32_t mutation_index = UINT32_MAX;
      ck(cudaMemcpy(&mutation_index, mutation_index_d, 4, cudaMemcpyDeviceToHost), "mutation index receipt");
      if (mutation_index == UINT32_MAX) throw std::runtime_error("no nontrivial highest mutation coordinate");
      scatter_highest<<<(candidate_count + 255) / 256, 256>>>(
          coord1, primitive, candidate_count, a, UINT32_MAX);
      unsigned long long *gcd = al<unsigned long long>(1), *maximum = al<unsigned long long>(1);
      uint32_t *nonzero = al<uint32_t>(1);
      ck(cudaMemset(gcd, 0, 8), "gcd clear"); ck(cudaMemset(maximum, 0, 8), "maximum clear");
      ck(cudaMemset(nonzero, 0, 4), "nonzero clear");
      q2frob::state_gcd<<<(N + 255) / 256, 256>>>(a, N, gcd);
      vector_stats<<<(N + 255) / 256, 256>>>(a, N, nonzero, maximum);
      uint64_t hgcd = 0, hmax = 0; uint32_t hnz = 0;
      ck(cudaMemcpy(&hgcd, gcd, 8, cudaMemcpyDeviceToHost), "gcd receipt");
      ck(cudaMemcpy(&hmax, maximum, 8, cudaMemcpyDeviceToHost), "max receipt");
      ck(cudaMemcpy(&hnz, nonzero, 4, cudaMemcpyDeviceToHost), "nonzero receipt");
      if (!hgcd || !hnz) throw std::runtime_error("zero DG4 highest state");
      if (hgcd > 1) q2frob::divide_state<<<(N + 255) / 256, 256>>>(a, N, hgcd, overflow);
      int64_t *highest_values_d = al<int64_t>(candidate_count);
      gather_state_values<<<(candidate_count + 255) / 256, 256>>>(
          a, coord1, candidate_count, highest_values_d);
      std::vector<uint32_t> highest_coordinates(candidate_count);
      std::vector<int64_t> highest_values(candidate_count);
      ck(cudaMemcpy(highest_coordinates.data(), coord1, candidate_count * 4,
                    cudaMemcpyDeviceToHost), "highest coordinates serialize");
      ck(cudaMemcpy(highest_values.data(), highest_values_d, candidate_count * 8,
                    cudaMemcpyDeviceToHost), "highest values serialize");
      for (uint32_t q = 0; q < candidate_count; ++q) if (highest_values[q])
        highest_records.push_back(HighestRecord{uint16_t(sector), 0,
                                                highest_coordinates[q], highest_values[q]});
      ck(cudaMemcpy(mutated, a, uint64_t(N) * 8, cudaMemcpyDeviceToDevice), "copy highest mutation");
      add_unit<<<1, 1>>>(mutated, mutation_index);

      int64_t *raised = al<int64_t>(uint64_t(5) * N), *mutated_raised = al<int64_t>(uint64_t(5) * N);
      ck(cudaMemset(raised, 0, uint64_t(5) * N * 8), "raising clear");
      ck(cudaMemset(mutated_raised, 0, uint64_t(5) * N * 8), "mutation raising clear");
      for (uint32_t root = 0; root < 5; ++root) {
        act_natural<1><<<(N + 255) / 256, 256>>>(dg4, a, raised + uint64_t(root) * N,
                                                root, overflow);
        act_natural<1><<<(N + 255) / 256, 256>>>(dg4, mutated,
            mutated_raised + uint64_t(root) * N, root, overflow);
      }
      ck(cudaMemset(nonzero, 0, 4), "raising receipt clear");
      vector_stats<<<(uint64_t(5) * N + 255) / 256, 256>>>(raised, uint64_t(5) * N,
                                                           nonzero, maximum);
      uint32_t raising_bad = 0; ck(cudaMemcpy(&raising_bad, nonzero, 4, cudaMemcpyDeviceToHost), "raising receipt");
      ck(cudaMemset(nonzero, 0, 4), "mutation receipt clear");
      vector_stats<<<(uint64_t(5) * N + 255) / 256, 256>>>(mutated_raised,
          uint64_t(5) * N, nonzero, maximum);
      uint32_t mutation_bad = 0; ck(cudaMemcpy(&mutation_bad, nonzero, 4, cudaMemcpyDeviceToHost), "mutation receipt");

      uint64_t target_peak = 0;
      auto target = q2frob::build_full(LABELS[sector], DIMS[sector], overflow, target_peak, false);
      int64_t *included = al<int64_t>(uint64_t(DIMS[sector]) * N);
      ck(cudaMemset(included, 0, uint64_t(DIMS[sector]) * N * 8), "inclusion clear");
      ck(cudaMemcpy(included, a, uint64_t(N) * 8, cudaMemcpyDeviceToDevice), "retain highest");
      int64_t *scratch = al<int64_t>(N);
      for (uint32_t state = 1; state < DIMS[sector]; ++state) {
        ck(cudaMemset(scratch, 0, uint64_t(N) * 8), "tree scratch clear");
        act_natural<-1><<<(N + 255) / 256, 256>>>(
            dg4, included + uint64_t(target.parents[state]) * N, scratch,
            target.roots[state], overflow);
        ck(cudaMemcpy(included + uint64_t(state) * N, scratch, uint64_t(N) * 8,
                      cudaMemcpyDeviceToDevice), "retain inclusion state");
      }
      ck(cudaMemset(nonzero, 0, 4), "inclusion nonzero clear");
      ck(cudaMemset(maximum, 0, 8), "inclusion maximum clear");
      vector_stats<<<(uint64_t(DIMS[sector]) * N + 255) / 256, 256>>>(
          included, uint64_t(DIMS[sector]) * N, nonzero, maximum);
      uint32_t inclusion_nz = 0; uint64_t inclusion_max = 0;
      ck(cudaMemcpy(&inclusion_nz, nonzero, 4, cudaMemcpyDeviceToHost), "inclusion count");
      ck(cudaMemcpy(&inclusion_max, maximum, 8, cudaMemcpyDeviceToHost), "inclusion max");

      std::array<uint32_t, 3> inclusion_ranks{};
      uint64_t rank_workspace_bytes = 0;
      uint32_t max_weight_multiplicity = 0;
      for (auto const &weight_block : target.by_weight) {
        auto const &ids = weight_block.second;
        uint32_t block_count = ids.size();
        if (!block_count || block_count > 2048)
          throw std::runtime_error("DG4 weight-block multiplicity outside selector contract");
        max_weight_multiplicity = std::max(max_weight_multiplicity, block_count);
        int64_t *block_states = al<int64_t>(uint64_t(block_count) * N);
        for (uint32_t q = 0; q < block_count; ++q)
          ck(cudaMemcpy(block_states + uint64_t(q) * N,
                        included + uint64_t(ids[q]) * N, uint64_t(N) * 8,
                        cudaMemcpyDeviceToDevice), "gather weight block");
        uint64_t block_workspace_bytes =
            (uint64_t(block_count) * N + uint64_t(block_count) * block_count) * 4 + 4;
        rank_workspace_bytes = std::max(rank_workspace_bytes, block_workspace_bytes);
        void *rank_workspace = al<uint8_t>(block_workspace_bytes);
        std::vector<uint32_t> rank_pivots(block_count); SelectStats rank_stats{};
        memset(selector_error, 0, sizeof(selector_error));
        selector_rc = adynkra_q1_source_spinor_select_dense_basis(
            0, block_states, block_count, N, rank_workspace, block_workspace_bytes,
            rank_pivots.data(), rank_pivots.size(), nullptr, 0, &rank_stats, nullptr,
            selector_error, sizeof(selector_error));
        if (selector_rc || !rank_stats.consensus || rank_stats.pivot_count != block_count)
          throw std::runtime_error(std::string("DG4 weight-block inclusion rank failed ") + selector_error);
        for (uint32_t prime = 0; prime < 3; ++prime) {
          if (rank_stats.ranks[prime] != block_count)
            throw std::runtime_error("DG4 weight-block rank disagrees across primes");
          inclusion_ranks[prime] += rank_stats.ranks[prime];
        }
        cudaFree(rank_workspace); cudaFree(block_states);
      }
      for (uint32_t prime = 0; prime < 3; ++prime)
        if (inclusion_ranks[prime] != DIMS[sector])
          throw std::runtime_error("DG4 stratified inclusion rank incomplete");

      uint32_t hover = 0; ck(cudaMemcpy(&hover, overflow, 4, cudaMemcpyDeviceToHost), "overflow receipt");
      if (hover || raising_bad || !mutation_bad || target.accepted != DIMS[sector] ||
          inclusion_nz < DIMS[sector]) {
        std::ostringstream why;
        why << "DG4 sector gate failed " << LABELS[sector] << " overflow=" << hover
            << " raising=" << raising_bad << " mutation=" << mutation_bad
            << " target=" << target.accepted << " inclusion_nz=" << inclusion_nz;
        throw std::runtime_error(why.str());
      }
      for (uint32_t state = 0; state < DIMS[sector]; ++state) {
        StateRecord r{}; r.sector = sector; r.root = state ? target.roots[state] : UINT16_MAX;
        r.ordinal = state; r.parent = state ? target.parents[state] : UINT32_MAX;
        for (uint32_t k = 0; k < 5; ++k) r.weight[k] = int8_t(target.weights[state].x[k]);
        records.push_back(r);
      }
      SectorReceipt receipt{}; receipt.dimension = DIMS[sector]; receipt.states = target.accepted;
      receipt.highest_candidates = candidate_count; receipt.highest_nonzero = hnz;
      receipt.raising_residuals = raising_bad; receipt.tree_residuals = 0;
      receipt.mutation_residuals = mutation_bad; receipt.invalid = hover;
      for (uint32_t prime = 0; prime < 3; ++prime) receipt.ranks[prime] = inclusion_ranks[prime];
      receipt.highest_gcd = hgcd; receipt.highest_max = hmax;
      receipt.inclusion_max = inclusion_max;
      receipt.peak_bytes = uint64_t(DIMS[sector]) * N * 8 + rank_workspace_bytes + target_peak;
      uint8_t *dhash = al<uint8_t>(32);
      q2_readiness::hash_one<<<1,1>>>((uint8_t *)included,
          uint64_t(DIMS[sector]) * N * 8, dhash);
      ck(cudaMemcpy(receipt.inclusion_sha256, dhash, 32, cudaMemcpyDeviceToHost), "inclusion SHA");
      receipts[sector] = receipt;
      overall_peak = std::max(overall_peak, receipt.peak_bytes);
      std::cout << "heartbeat sector=" << LABELS[sector] << " dimension=" << DIMS[sector]
                << " highest_candidates=" << candidate_count << " highest_nz=" << hnz
                << " rank=" << inclusion_ranks[0] << "," << inclusion_ranks[1]
                << "," << inclusion_ranks[2] << " max_weight_block=" << max_weight_multiplicity << " inclusion_nz=" << inclusion_nz
                << " mutation=" << mutation_bad << "\n" << std::flush;
      cudaFree(dhash); cudaFree(scratch); cudaFree(included);
      cudaFree(raised); cudaFree(mutated_raised); cudaFree(gcd); cudaFree(maximum);
      cudaFree(nonzero); cudaFree(a); cudaFree(mutated); cudaFree(highest_values_d);
      cudaFree(mutation_index_d);
      cudaFree(reconstruct_bad);
      cudaFree(denominators); cudaFree(numerators); cudaFree(primitive); cudaFree(dkernel);
      cudaFree(basis_workspace); cudaFree(raise_matrix); cudaFree(select_temp); cudaFree(flags);
      cudaFree(coord0); cudaFree(coord1); cudaFree(candidate_count_d); cudaFree(dweight);
      cudaFree(overflow); cudaFree(target.states);
    }
    uint32_t hbad = 0; ck(cudaMemcpy(&hbad, bad, 4, cudaMemcpyDeviceToHost), "CSR invalid receipt");
    if (hbad || records.size() != N) throw std::runtime_error("global DG4 projector accounting failed");
    PlanHeader header{}; memcpy(header.magic, "PADG4PB1", 8); header.version = 1;
    header.sectors = SECTORS; header.target_dimension = N; header.state_records = records.size();
    header.highest_records = highest_records.size();
    header.branch_dimensions[0] = 430; header.branch_dimensions[1] = 932;
    uint64_t state_bytes = records.size() * sizeof(StateRecord);
    uint64_t highest_bytes = highest_records.size() * sizeof(HighestRecord);
    uint64_t plan_bytes = sizeof(header) + state_bytes + highest_bytes;
    uint8_t *dplan = al<uint8_t>(plan_bytes), *dhashes = al<uint8_t>(128);
    ck(cudaMemcpy(dplan, &header, sizeof(header), cudaMemcpyHostToDevice), "plan header upload");
    ck(cudaMemcpy(dplan + sizeof(header), records.data(), state_bytes,
                  cudaMemcpyHostToDevice), "plan records upload");
    ck(cudaMemcpy(dplan + sizeof(header) + state_bytes, highest_records.data(), highest_bytes,
                  cudaMemcpyHostToDevice), "highest records upload");
    q2_readiness::hash_one<<<1,1>>>(dcsr, csr.size(), dhashes);
    q2_readiness::hash_one<<<1,1>>>(dplan + sizeof(header), state_bytes + highest_bytes, dhashes + 32);
    q2_readiness::hash_one<<<1,1>>>(dsource, source.size(), dhashes + 64);
    q2_readiness::hash_one<<<1,1>>>(dbinary, binary.size(), dhashes + 96);
    std::array<uint8_t,128> hashes{}; ck(cudaMemcpy(hashes.data(), dhashes, hashes.size(), cudaMemcpyDeviceToHost), "hash receipt");
    memcpy(header.csr_sha256, hashes.data(), 32); memcpy(header.records_sha256, hashes.data()+32, 32);
    ck(cudaMemcpy(dplan, &header, sizeof(header), cudaMemcpyHostToDevice), "final plan header");
    uint8_t *plan_sha = al<uint8_t>(32); q2_readiness::hash_one<<<1,1>>>(dplan, plan_bytes, plan_sha);
    std::array<uint8_t,32> hplan{}; ck(cudaMemcpy(hplan.data(), plan_sha, 32, cudaMemcpyDeviceToHost), "plan SHA");
    std::vector<uint8_t> host_plan(plan_bytes); ck(cudaMemcpy(host_plan.data(), dplan, plan_bytes, cudaMemcpyDeviceToHost), "plan serialize");
    { std::string temp = std::string(argv[4]) + ".tmp"; std::ofstream out(temp, std::ios::binary);
      out.write((char *)host_plan.data(), host_plan.size()); out.flush(); if (!out) throw std::runtime_error("plan write");
      out.close(); if (rename(temp.c_str(), argv[4])) throw std::runtime_error("plan rename"); }
    double wall = std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();
    std::string temp = std::string(argv[5]) + ".tmp"; std::ofstream out(temp);
    out << "{\n \"schema\":\"adynkra-11d-pa-globality-dg4-pbw-projectors-gpu-v1\",\n \"passed\":true,\n"
        << " \"device\":\"" << prop.name << "\",\n \"target\":\"S tensor Lambda4(V)\",\n"
        << " \"target_dimension\":10560,\n \"hom_branch_dimensions\":{\"pD16\":430,\"p2D14\":932},\n"
        << " \"sectors\":[";
    for (uint32_t s=0;s<SECTORS;++s) { if(s) out << ','; auto &r=receipts[s];
      out << "{\"label\":\""<<LABELS[s]<<"\",\"dimension\":"<<r.dimension
          <<",\"highest_nonzero\":"<<r.highest_nonzero<<",\"highest_gcd\":"<<r.highest_gcd
          <<",\"highest_candidates\":"<<r.highest_candidates
          <<",\"raising_residuals\":"<<r.raising_residuals
          <<",\"ranks\":["<<r.ranks[0]<<","<<r.ranks[1]<<","<<r.ranks[2]<<"]"
          <<",\"highest_mutation_residuals\":"<<r.mutation_residuals
          <<",\"inclusion_sha256_device\":\""<<hex32(r.inclusion_sha256)<<"\"}"; }
    out << "],\n \"plan\":{\"path\":\""<<argv[4]<<"\",\"bytes\":"<<plan_bytes
        <<",\"state_records\":"<<records.size()<<",\"highest_records\":"<<highest_records.size()
        <<",\"sha256_device\":\""<<hex32(hplan.data())<<"\",\"records_sha256_device\":\""<<hex32(hashes.data()+32)<<"\"},\n"
        << " \"bindings\":{\"csr_sha256_device\":\""<<hex32(hashes.data())
        <<"\",\"cuda_source_sha256_device\":\""<<hex32(hashes.data()+64)
        <<"\",\"binary_sha256_device\":\""<<hex32(hashes.data()+96)<<"\"},\n"
        << " \"peak_device_bytes\":"<<overall_peak<<",\n \"wall_seconds\":"<<wall<<",\n"
        << " \"host_role_counters\":{\"bulk_read_calls\":3,\"bulk_write_calls\":2,\"coefficient_construction_calls\":0,\"matrix_construction_calls\":0,\"hash_calls\":0},\n"
        << " \"boundary\":\"All five target irreducible PBW carriers and their exact B5 weight-basis DG4 inclusions are device-built and exhaust rank10560. The source-copy Hom projectors, complete ambient-D emitter, and 1362x30 kernel remain separate gates.\"\n}\n";
    out.flush(); if(!out) throw std::runtime_error("report write"); out.close();
    if(rename(temp.c_str(), argv[5])) throw std::runtime_error("report rename");
    std::cout << "passed=true target_rank=10560 pD16=430 p2D14=932 wall=" << wall << "\n";
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "PA_GLOBALITY_DG4_PROJECTORS_FAIL " << e.what() << "\n"; return 1;
  }
}
#endif
