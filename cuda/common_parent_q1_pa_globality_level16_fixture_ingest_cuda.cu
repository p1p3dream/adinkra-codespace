// Device authority ingest for the 52 exact level-16 PA-globality fixtures.
// The host performs manifest routing, bulk I/O, transfers, and JSON
// serialization only. Structure, primitive-vector checks, exact-container
// equality, and every SHA-256 computation execute on the device.
#define main adynkra_pa_level16_embedded_ingest_main
#include "common_parent_q2_ambient_d_factorized_ingest_cuda.cu"
#undef main

#include <sstream>

namespace pa_level16_fixture_ingest {

constexpr uint32_t FILES = 52;

struct Descriptor {
  uint64_t raw_offset, raw_size, exact_offset, exact_size;
  uint32_t ordinal, copy, copies, reserved;
  char label[8];
};

struct FileReceipt {
  uint32_t columns, rank, nullity, copy;
  uint64_t coefficients, nonzero, mismatch, common;
  uint32_t invalid, reserved;
  uint8_t sha[32];
};

struct CanonicalReceipt {
  uint32_t ordinal, columns, copy, copies;
  uint64_t bytes;
  char label[8];
  uint8_t sha[32];
};

struct Aggregate {
  uint64_t files, bytes, coefficients, nonzero;
  uint32_t systems, invalid;
  uint8_t manifest_sha[32], ordered_sha[32], source_sha[32], binary_sha[32];
};

__device__ bool equal_bytes(const char* left, const char* right, uint32_t count) {
  for (uint32_t i = 0; i < count; ++i)
    if (left[i] != right[i]) return false;
  return true;
}

__device__ uint32_t little_u32(const uint8_t* value) {
  return uint32_t(value[0]) | uint32_t(value[1]) << 8 |
         uint32_t(value[2]) << 16 | uint32_t(value[3]) << 24;
}

__device__ int64_t little_i64(const uint8_t* value) {
  union Bits { uint64_t unsigned_value; int64_t signed_value; } bits{};
  for (uint32_t i = 0; i < 8; ++i)
    bits.unsigned_value |= uint64_t(value[i]) << (8 * i);
  return bits.signed_value;
}

__device__ uint64_t magnitude64(int64_t value) {
  return value < 0 ? uint64_t(-(value + 1)) + 1 : uint64_t(value);
}

__device__ uint64_t gcd64(uint64_t left, uint64_t right) {
  while (right) {
    const uint64_t next = left % right;
    left = right;
    right = next;
  }
  return left;
}

__global__ void validate_files(const uint8_t* raw_arena,
                               const uint8_t* exact_arena,
                               const Descriptor* descriptors,
                               FileReceipt* receipts) {
  const uint32_t ordinal = blockIdx.x;
  if (ordinal >= FILES || threadIdx.x) return;
  const Descriptor& descriptor = descriptors[ordinal];
  FileReceipt result{};
  result.copy = descriptor.copy;
  if (descriptor.ordinal != ordinal || descriptor.reserved ||
      descriptor.copy < 1 || descriptor.copy > descriptor.copies ||
      descriptor.exact_size < 32) {
    ++result.invalid;
    receipts[ordinal] = result;
    return;
  }
  const uint8_t* container = exact_arena + descriptor.exact_offset;
  result.columns = little_u32(container + 16);
  result.nullity = little_u32(container + 20);
  result.rank = little_u32(container + 24);
  const uint32_t entries = little_u32(container + 28);
  const uint64_t vector_offset = 32 + uint64_t(result.nullity) * 4 +
                                 uint64_t(result.columns) * 4 +
                                 uint64_t(descriptor.copy - 1) * result.columns * 8;
  const uint64_t expected_container = 32 + uint64_t(result.nullity) * 4 +
                                      uint64_t(result.columns) * 4 +
                                      uint64_t(result.nullity) * result.columns * 8;
  if (!equal_bytes(reinterpret_cast<const char*>(container), "ADQ2EXQ1", 8) ||
      little_u32(container + 8) != 1 || little_u32(container + 12) != 16 ||
      !result.columns || result.nullity != descriptor.copies ||
      result.rank + result.nullity != result.columns ||
      entries != result.nullity * result.columns ||
      descriptor.raw_size != uint64_t(result.columns) * 8 ||
      descriptor.exact_size != expected_container ||
      vector_offset + descriptor.raw_size > descriptor.exact_size) {
    ++result.invalid;
    receipts[ordinal] = result;
    return;
  }
  const uint8_t* raw = raw_arena + descriptor.raw_offset;
  const uint8_t* exact = container + vector_offset;
  int first_sign = 0;
  for (uint32_t column = 0; column < result.columns; ++column) {
    const int64_t value = little_i64(raw + uint64_t(column) * 8);
    result.mismatch += value != little_i64(exact + uint64_t(column) * 8);
    if (!value) continue;
    ++result.nonzero;
    result.common = gcd64(result.common, magnitude64(value));
    if (!first_sign) first_sign = value < 0 ? -1 : 1;
  }
  result.coefficients = result.columns;
  if (result.mismatch || !result.nonzero || result.common != 1 || first_sign != 1)
    ++result.invalid;
  receipts[ordinal] = result;
}

__device__ void file_sha256(const uint8_t* input, uint64_t size, uint8_t* output) {
  uint32_t state[8] = {0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                       0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
  const uint64_t padded = ((size + 72) / 64) * 64;
  uint8_t block[64];
  for (uint64_t base = 0; base < padded; base += 64) {
    for (uint32_t offset = 0; offset < 64; ++offset) {
      const uint64_t position = base + offset;
      uint8_t value = position < size ? input[position] :
                      (position == size ? 0x80 : 0);
      if (position > size && position >= padded - 8) {
        const uint32_t shift = uint32_t((padded - 1 - position) * 8);
        value = uint8_t((size * 8) >> shift);
      }
      block[offset] = value;
    }
    sha_block(state, block);
  }
  for (uint32_t i = 0; i < 8; ++i) {
    output[4*i] = state[i] >> 24;
    output[4*i+1] = state[i] >> 16;
    output[4*i+2] = state[i] >> 8;
    output[4*i+3] = state[i];
  }
}

__global__ void hash_files(const uint8_t* arena, const Descriptor* descriptors,
                           FileReceipt* receipts) {
  const uint32_t ordinal = blockIdx.x;
  if (ordinal < FILES && !threadIdx.x)
    file_sha256(arena + descriptors[ordinal].raw_offset,
                descriptors[ordinal].raw_size, receipts[ordinal].sha);
}

__global__ void make_canonical(const Descriptor* descriptors,
                               const FileReceipt* receipts,
                               CanonicalReceipt* canonical) {
  const uint32_t ordinal = blockIdx.x * blockDim.x + threadIdx.x;
  if (ordinal >= FILES) return;
  CanonicalReceipt result{};
  result.ordinal = ordinal;
  result.columns = receipts[ordinal].columns;
  result.copy = descriptors[ordinal].copy;
  result.copies = descriptors[ordinal].copies;
  result.bytes = descriptors[ordinal].raw_size;
  for (uint32_t i = 0; i < 8; ++i) result.label[i] = descriptors[ordinal].label[i];
  for (uint32_t i = 0; i < 32; ++i) result.sha[i] = receipts[ordinal].sha[i];
  canonical[ordinal] = result;
}

__global__ void aggregate_receipts(const Descriptor* descriptors,
                                   const FileReceipt* receipts,
                                   Aggregate* aggregate) {
  if (blockIdx.x || threadIdx.x) return;
  Aggregate result{};
  result.files = FILES;
  for (uint32_t ordinal = 0; ordinal < FILES; ++ordinal) {
    result.bytes += descriptors[ordinal].raw_size;
    result.coefficients += receipts[ordinal].coefficients;
    result.nonzero += receipts[ordinal].nonzero;
    result.invalid += receipts[ordinal].invalid;
    if (!ordinal || !equal_bytes(descriptors[ordinal-1].label,
                                 descriptors[ordinal].label, 5))
      ++result.systems;
  }
  for (uint32_t i = 0; i < 32; ++i) {
    result.manifest_sha[i] = aggregate->manifest_sha[i];
    result.ordered_sha[i] = aggregate->ordered_sha[i];
    result.source_sha[i] = aggregate->source_sha[i];
    result.binary_sha[i] = aggregate->binary_sha[i];
  }
  *aggregate = result;
}

std::string hex_string(const uint8_t* bytes) {
  static const char* digits = "0123456789abcdef";
  std::string result;
  result.reserve(64);
  for (uint32_t i = 0; i < 32; ++i) {
    result.push_back(digits[bytes[i] >> 4]);
    result.push_back(digits[bytes[i] & 15]);
  }
  return result;
}

}  // namespace pa_level16_fixture_ingest

int main(int argc, char** argv) {
  using namespace pa_level16_fixture_ingest;
  try {
    if (argc != 5)
      throw std::runtime_error("usage: level16_fixture_ingest MANIFEST REPORT SOURCE BINARY");
    const auto manifest = read_all(argv[1]);
    const auto source = read_all(argv[3]);
    const auto binary = read_all(argv[4]);
    std::istringstream lines(std::string(reinterpret_cast<const char*>(manifest.data()),
                                         manifest.size()));
    std::string line;
    std::getline(lines, line);
    if (line != "ADPAL16F1 1 15 52") throw std::runtime_error("manifest header drift");
    std::vector<Descriptor> descriptors;
    std::vector<std::string> raw_paths, exact_paths;
    uint64_t raw_bytes = 0, exact_bytes = 0;
    while (std::getline(lines, line)) {
      if (line.empty()) continue;
      std::istringstream row(line);
      std::string tag, label, exact_path, raw_path;
      uint32_t ordinal, copy, copies;
      if (!(row >> tag >> ordinal >> label >> copy >> copies >> exact_path >> raw_path) ||
          tag != "F" || ordinal != descriptors.size() || label.size() != 5)
        throw std::runtime_error("manifest row drift");
      std::ifstream raw(raw_path, std::ios::binary | std::ios::ate);
      std::ifstream exact(exact_path, std::ios::binary | std::ios::ate);
      if (!raw || !exact) throw std::runtime_error("manifest payload missing");
      Descriptor descriptor{};
      descriptor.raw_offset = raw_bytes;
      descriptor.raw_size = uint64_t(raw.tellg());
      descriptor.exact_offset = exact_bytes;
      descriptor.exact_size = uint64_t(exact.tellg());
      descriptor.ordinal = ordinal;
      descriptor.copy = copy;
      descriptor.copies = copies;
      std::memcpy(descriptor.label, label.data(), 5);
      raw_bytes += descriptor.raw_size;
      exact_bytes += descriptor.exact_size;
      descriptors.push_back(descriptor);
      raw_paths.push_back(raw_path);
      exact_paths.push_back(exact_path);
    }
    if (descriptors.size() != FILES) throw std::runtime_error("manifest file count drift");
    std::vector<uint8_t> raw_arena(raw_bytes), exact_arena(exact_bytes);
    for (uint32_t i = 0; i < FILES; ++i) {
      const auto raw = read_all(raw_paths[i].c_str());
      const auto exact = read_all(exact_paths[i].c_str());
      std::memcpy(raw_arena.data() + descriptors[i].raw_offset,
                  raw.data(), raw.size());
      std::memcpy(exact_arena.data() + descriptors[i].exact_offset,
                  exact.data(), exact.size());
    }
    check(cudaSetDevice(0), "select level16 ingest device");
    cudaDeviceProp properties{};
    check(cudaGetDeviceProperties(&properties, 0), "level16 ingest properties");
    uint8_t *device_raw=nullptr, *device_exact=nullptr, *device_manifest=nullptr,
            *device_source=nullptr, *device_binary=nullptr;
    Descriptor* device_descriptors=nullptr;
    FileReceipt* device_receipts=nullptr;
    CanonicalReceipt* device_canonical=nullptr;
    Aggregate* device_aggregate=nullptr;
    check(cudaMalloc(&device_raw, raw_arena.size()), "level16 raw arena");
    check(cudaMalloc(&device_exact, exact_arena.size()), "level16 exact arena");
    check(cudaMalloc(&device_manifest, manifest.size()), "level16 manifest");
    check(cudaMalloc(&device_source, source.size()), "level16 source");
    check(cudaMalloc(&device_binary, binary.size()), "level16 binary");
    check(cudaMalloc(&device_descriptors, FILES*sizeof(Descriptor)), "level16 descriptors");
    check(cudaMalloc(&device_receipts, FILES*sizeof(FileReceipt)), "level16 receipts");
    check(cudaMalloc(&device_canonical, FILES*sizeof(CanonicalReceipt)), "level16 canonical");
    check(cudaMalloc(&device_aggregate, sizeof(Aggregate)), "level16 aggregate");
    check(cudaMemcpy(device_raw, raw_arena.data(), raw_arena.size(), cudaMemcpyHostToDevice),
          "upload level16 raw arena");
    check(cudaMemcpy(device_exact, exact_arena.data(), exact_arena.size(), cudaMemcpyHostToDevice),
          "upload level16 exact arena");
    check(cudaMemcpy(device_manifest, manifest.data(), manifest.size(), cudaMemcpyHostToDevice),
          "upload level16 manifest");
    check(cudaMemcpy(device_source, source.data(), source.size(), cudaMemcpyHostToDevice),
          "upload level16 source");
    check(cudaMemcpy(device_binary, binary.data(), binary.size(), cudaMemcpyHostToDevice),
          "upload level16 binary");
    check(cudaMemcpy(device_descriptors, descriptors.data(), FILES*sizeof(Descriptor),
                     cudaMemcpyHostToDevice), "upload level16 descriptors");
    check(cudaMemset(device_receipts, 0, FILES*sizeof(FileReceipt)), "clear level16 receipts");
    check(cudaMemset(device_aggregate, 0, sizeof(Aggregate)), "clear level16 aggregate");
    validate_files<<<FILES,1>>>(device_raw,device_exact,device_descriptors,device_receipts);
    hash_files<<<FILES,1>>>(device_raw,device_descriptors,device_receipts);
    sha256_kernel<<<1,1>>>(device_manifest,manifest.size(),device_aggregate->manifest_sha);
    sha256_kernel<<<1,1>>>(device_source,source.size(),device_aggregate->source_sha);
    sha256_kernel<<<1,1>>>(device_binary,binary.size(),device_aggregate->binary_sha);
    make_canonical<<<1,128>>>(device_descriptors,device_receipts,device_canonical);
    check(cudaDeviceSynchronize(), "level16 first ingest stage");
    sha256_kernel<<<1,1>>>(reinterpret_cast<const uint8_t*>(device_canonical),
                           FILES*sizeof(CanonicalReceipt),device_aggregate->ordered_sha);
    check(cudaDeviceSynchronize(), "level16 ordered digest");
    aggregate_receipts<<<1,1>>>(device_descriptors,device_receipts,device_aggregate);
    Aggregate aggregate{};
    std::vector<FileReceipt> receipts(FILES);
    check(cudaMemcpy(&aggregate,device_aggregate,sizeof(aggregate),cudaMemcpyDeviceToHost),
          "download level16 aggregate receipt");
    check(cudaMemcpy(receipts.data(),device_receipts,FILES*sizeof(FileReceipt),
                     cudaMemcpyDeviceToHost), "download level16 file receipts");
    if (aggregate.invalid || aggregate.files != FILES || aggregate.systems != 15)
      throw std::runtime_error("device level16 fixture receipt failed invalid=" +
                               std::to_string(aggregate.invalid));
    const std::string temporary = std::string(argv[2]) + ".tmp";
    std::ofstream output(temporary, std::ios::trunc);
    output << "{\n  \"schema\": \"adynkra-11d-pa-globality-level16-fixture-device-ingest-v1\",\n"
           << "  \"passed\": true,\n  \"device\": \"" << properties.name << "\",\n"
           << "  \"systems\": " << aggregate.systems << ",\n"
           << "  \"fixture_copies\": " << aggregate.files << ",\n"
           << "  \"payload_bytes\": " << aggregate.bytes << ",\n"
           << "  \"coefficients\": " << aggregate.coefficients << ",\n"
           << "  \"nonzero_coefficients\": " << aggregate.nonzero << ",\n"
           << "  \"manifest_sha256_device\": \"" << hex_string(aggregate.manifest_sha) << "\",\n"
           << "  \"ordered_payload_sha256_device\": \"" << hex_string(aggregate.ordered_sha) << "\",\n"
           << "  \"source_sha256_device\": \"" << hex_string(aggregate.source_sha) << "\",\n"
           << "  \"binary_sha256_device\": \"" << hex_string(aggregate.binary_sha) << "\",\n"
           << "  \"files_device_sha256\": [\n";
    for (uint32_t i = 0; i < FILES; ++i)
      output << "    {\"ordinal\": " << i << ", \"label\": \""
             << std::string(descriptors[i].label,5) << "\", \"copy\": "
             << descriptors[i].copy << ", \"copies\": " << descriptors[i].copies
             << ", \"columns\": " << receipts[i].columns << ", \"sha256\": \""
             << hex_string(receipts[i].sha) << "\"}" << (i+1==FILES?"\n":",\n");
    output << "  ],\n  \"host_scientific_counters\": {\"coefficient_construction_calls\": 0, "
              "\"matrix_construction_calls\": 0, \"reduction_calls\": 0, "
              "\"rank_calls\": 0, \"sha256_calls\": 0}\n}\n";
    output.flush();
    if (!output) throw std::runtime_error("level16 report write failed");
    output.close();
    if (std::rename(temporary.c_str(), argv[2]))
      throw std::runtime_error("level16 report rename failed");
    std::cout << "passed=true systems=" << aggregate.systems
              << " fixture_copies=" << aggregate.files
              << " ordered_payload_sha=" << hex_string(aggregate.ordered_sha) << "\n";
    cudaFree(device_aggregate); cudaFree(device_canonical); cudaFree(device_receipts);
    cudaFree(device_descriptors); cudaFree(device_binary); cudaFree(device_source);
    cudaFree(device_manifest); cudaFree(device_exact); cudaFree(device_raw);
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "PA_LEVEL16_FIXTURE_INGEST_FAIL " << error.what() << "\n";
    return 1;
  }
}
