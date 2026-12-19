// Paired packing-to-resident timings, not a full cubic worker benchmark.
#include "fk_p3_i128_inplace.cuh"
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <vector>

using Clock = std::chrono::steady_clock;
using I128 = __int128;
using U128 = unsigned __int128;
constexpr uint32_t primes[] = {1073741783, 1073741723, 1073741719};

static void check(cudaError_t e) {
  if (e != cudaSuccess) throw std::runtime_error(cudaGetErrorString(e));
}

template <int Width>
static void run(std::vector<I128> raw, size_t actual) {
  constexpr int lanes = 3 * Width;
  // Exercise incomplete CUDA blocks, exact zeros at individual primes,
  // negative multiples, and the full signed two's-complement range.
  const auto add = [&](U128 x) {
    I128 v;
    std::memcpy(&v, &x, 16);
    raw.push_back(v);
  };
  for (int i = 0; i < 128; ++i) {
    for (int d = -3; d <= 3; ++d) {
      const U128 x = (U128(1) << i) + d;
      add(x);
      add(-x);
    }
  }
  for (uint32_t p : primes) {
    for (int j = -71; j <= 71; ++j) {
      add(U128(I128(j) * p));
      add(U128(I128(j) * p * p * p));
    }
  }
  while (raw.size() % Width) raw.push_back(0);
  while ((raw.size() / Width) % 256 != 1)
    for (int j = 0; j < Width; ++j) raw.push_back(0);
  const uint32_t keys = raw.size() / Width;
  const size_t slots = size_t(keys) * lanes;
  std::vector<uint32_t> cpu(slots), observed(slots);
  uint32_t *dev = nullptr, *counts = nullptr;
  check(cudaMalloc(&dev, raw.size() * sizeof(I128)));
  check(cudaMalloc(&counts, lanes * sizeof(uint32_t)));
  cudaStream_t stream;
  check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking));
  uint32_t expected_counts[lanes] = {}, got_counts[lanes] = {};
  const auto baseline = [&] {
    const auto start = Clock::now();
    std::memset(expected_counts, 0, sizeof(expected_counts));
    for (uint32_t i = 0; i < keys; ++i) {
      for (int j = 0; j < Width; ++j) {
        const I128 x = raw[size_t(i) * Width + j];
        for (int p = 0; p < 3; ++p) {
          const I128 z = x % primes[p];
          const uint32_t r = z < 0 ? z + primes[p] : z;
          cpu[size_t(i) * lanes + p * Width + j] = r;
          expected_counts[p * Width + j] += (r != 0);
        }
      }
    }
    check(cudaMemcpyAsync(dev, cpu.data(), slots * sizeof(uint32_t),
                          cudaMemcpyHostToDevice, stream));
    check(cudaStreamSynchronize(stream));
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
  };
  const auto candidate = [&] {
    const auto start = Clock::now();
    check(cudaMemcpyAsync(dev, raw.data(), raw.size() * sizeof(I128),
                          cudaMemcpyHostToDevice, stream));
    check(cudaMemsetAsync(counts, 0, sizeof(got_counts), stream));
    fk_p3_i128::pack<Width><<<(keys + 255) / 256, 256, 0, stream>>>(dev, keys, counts);
    check(cudaGetLastError());
    check(cudaMemcpyAsync(got_counts, counts, sizeof(got_counts),
                          cudaMemcpyDeviceToHost, stream));
    check(cudaStreamSynchronize(stream));
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
  };
  baseline();
  candidate();
  double cpu_ms[8], gpu_ms[8];
  for (int i = 0; i < 8; ++i) {
    if (i % 2 == 0) cpu_ms[i] = baseline();
    gpu_ms[i] = candidate();
    check(cudaMemcpy2D(observed.data(), lanes * sizeof(uint32_t),
                       dev, Width * sizeof(I128), lanes * sizeof(uint32_t),
                       keys, cudaMemcpyDeviceToHost));
    if (observed != cpu || std::memcmp(expected_counts, got_counts, sizeof(got_counts)))
      throw std::runtime_error("padded layout or exact count mismatch");
    if (i % 2 == 1) cpu_ms[i] = baseline();
  }
  uint64_t checksum = 1469598103934665603ULL;
  for (uint32_t x : observed) checksum = (checksum ^ x) * 1099511628211ULL;
  std::printf("{\"width\":%d,\"actual_records\":%zu,\"keys\":%u,\"residues\":%zu,"
              "\"checksum\":\"%016llx\",\"counts\":[",
              Width, actual, keys, slots, static_cast<unsigned long long>(checksum));
  for (int i = 0; i < lanes; ++i) std::printf("%s%u", i ? "," : "", got_counts[i]);
  std::printf("],\"cpu_to_resident_ms\":[");
  for (int i = 0; i < 8; ++i) std::printf("%s%.6f", i ? "," : "", cpu_ms[i]);
  std::printf("],\"gpu_to_resident_ms\":[");
  for (int i = 0; i < 8; ++i) std::printf("%s%.6f", i ? "," : "", gpu_ms[i]);
  std::printf("]}\n");
  check(cudaStreamDestroy(stream));
  check(cudaFree(counts));
  check(cudaFree(dev));
}

int main(int argc, char **argv) {
  try {
    if (argc != 4) throw std::runtime_error("usage: inplace CAPTURE LIMIT WIDTH");
    const size_t limit = std::stoull(argv[2]);
    if (!limit || limit > (1U << 22)) throw std::runtime_error("bad record limit");
    std::ifstream input(argv[1], std::ios::binary);
    if (!input) throw std::runtime_error("missing capture");
    std::vector<I128> raw;
    raw.reserve(limit + 4000);
    char record[23];
    while (raw.size() < limit && input.read(record, sizeof(record))) {
      I128 x;
      std::memcpy(&x, record + 7, sizeof(x));
      raw.push_back(x);
    }
    const size_t actual = raw.size();
    if (!actual || (input.gcount() && input.gcount() != sizeof(record)))
      throw std::runtime_error("empty or malformed capture");
    switch (std::stoi(argv[3])) {
      case 1: run<1>(std::move(raw), actual); break;
      case 2: run<2>(std::move(raw), actual); break;
      case 3: run<3>(std::move(raw), actual); break;
      default: throw std::runtime_error("bad width");
    }
    return 0;
  } catch (const std::exception &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
  }
}
