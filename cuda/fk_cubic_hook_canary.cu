#include "fk_cubic_hook_kernel.cuh"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace fk_cubic_hook;

void check(cudaError_t error) {
  if (error != cudaSuccess) throw std::runtime_error(cudaGetErrorString(error));
}

template <typename T> struct Device {
  T *ptr = nullptr;
  size_t count;
  explicit Device(size_t n) : count(n) { check(cudaMalloc(&ptr, n * sizeof(T))); }
  ~Device() { cudaFree(ptr); }
  void upload(const std::vector<T> &src) {
    if (src.size() != count) throw std::runtime_error("device input size mismatch");
    check(cudaMemcpy(ptr, src.data(), count * sizeof(T), cudaMemcpyHostToDevice));
  }
  void zero() { check(cudaMemset(ptr, 0, count * sizeof(T))); }
  std::vector<T> download() const {
    std::vector<T> result(count);
    check(cudaMemcpy(result.data(), ptr, count * sizeof(T), cudaMemcpyDeviceToHost));
    return result;
  }
};

template <typename T> void read(std::ifstream &in, T *dest, size_t n) {
  if (!in.read(reinterpret_cast<char *>(dest), n * sizeof(T))) {
    throw std::runtime_error("truncated fixture");
  }
}

int main(int argc, char **argv) try {
  if (argc != 2) throw std::runtime_error("usage: fk_cubic_hook_canary FIXTURE");
  std::ifstream in(argv[1], std::ios::binary);
  char magic[8];
  read(in, magic, 8);
  if (std::memcmp(magic, "ADCHGPU1", 8) != 0) throw std::runtime_error("unknown fixture");
  uint32_t sizes[5];
  read(in, sizes, 5);
  const auto [offset_count, entry_count, key_count, width, rows] = sizes;
  if (offset_count != kOffsets || entry_count == 0 || entry_count > 30'000'000 ||
      key_count == 0 || key_count > 8192 || width == 0 || width > 32 || rows != kRows) {
    throw std::runtime_error("invalid fixture size");
  }
  std::vector<uint32_t> offsets(offset_count), coefficients(size_t(key_count) * 3 * width);
  std::vector<Entry> entries(entry_count);
  std::vector<uint64_t> keys(key_count);
  std::vector<Gaussian> expected(size_t(3) * width * rows);
  read(in, offsets.data(), offsets.size());
  read(in, entries.data(), entries.size());
  for (size_t i = 0; i < key_count; ++i) {
    read(in, &keys[i], 1);
    read(in, coefficients.data() + i * 3 * width, 3 * width);
  }
  read(in, expected.data(), expected.size());
  if (in.peek() != std::char_traits<char>::eof()) throw std::runtime_error("trailing fixture bytes");
  if (offsets.front() != 0 || offsets.back() != entry_count ||
      !std::is_sorted(offsets.begin(), offsets.end())) {
    throw std::runtime_error("invalid offsets");
  }
  for (const Entry e : entries) {
    if (e.sector >= 2 || e.axis >= 11 ||
        e.coordinate >= (e.sector == 0 ? 605 : 5082) || (e.re == 0 && e.im == 0)) {
      throw std::runtime_error("invalid plan entry");
    }
  }
  for (unsigned i = 0; i < 3; ++i) {
    if (uint64_t(kDenominator) * kInverseDenominator[i] % kPrimes[i] != 1) {
      throw std::runtime_error("bad exact scale");
    }
  }
  Device<uint32_t> d_offsets(offset_count), d_coefficients(coefficients.size()), d_invalid(1);
  Device<Entry> d_entries(entry_count);
  Device<uint64_t> d_keys(key_count);
  Device<Gaussian> d_output(expected.size());
  d_offsets.upload(offsets);
  d_coefficients.upload(coefficients);
  d_entries.upload(entries);
  d_keys.upload(keys);
  d_output.zero();
  d_invalid.zero();
  cudaEvent_t start, stop;
  check(cudaEventCreate(&start));
  check(cudaEventCreate(&stop));
  check(cudaEventRecord(start));
  accumulate<<<dim3(key_count, 6), kThreads>>>(d_keys.ptr, d_coefficients.ptr, width,
      d_offsets.ptr, d_entries.ptr, d_output.ptr, d_invalid.ptr);
  check(cudaGetLastError());
  check(cudaEventRecord(stop));
  check(cudaEventSynchronize(stop));
  float ms = 0;
  check(cudaEventElapsedTime(&ms, start, stop));
  check(cudaEventDestroy(start));
  check(cudaEventDestroy(stop));
  if (d_invalid.download()[0]) throw std::runtime_error("kernel rejected source input");
  const auto actual = d_output.download();
  size_t nonzero = 0;
  for (size_t i = 0; i < actual.size(); ++i) {
    if (actual[i].re != expected[i].re || actual[i].im != expected[i].im) {
      std::cerr << "first mismatch at " << i << ": device (" << actual[i].re << ","
                << actual[i].im << "), oracle (" << expected[i].re << ","
                << expected[i].im << ")\n";
      return 2;
    }
    nonzero += actual[i].re != 0 || actual[i].im != 0;
  }
  std::cout << "{\"status\":\"matched\",\"entries\":" << entry_count
            << ",\"source_keys\":" << key_count << ",\"columns\":" << width
            << ",\"rows_per_column\":" << rows << ",\"compared_gaussians\":"
            << actual.size() << ",\"nonzero\":" << nonzero
            << ",\"kernel_ms\":" << ms << "}\n";
  return 0;
} catch (const std::exception &error) {
  std::cerr << error.what() << '\n';
  return 1;
}
