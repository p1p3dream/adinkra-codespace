# Paired CPU and RTX 4090 timings for exact physical F/K workloads

19 November 2026. Both paths ran on Stonkbot using identical certified input bytes. The Ryzen 9 7950X3D baseline used optimized C++ and OpenMP across 16 physical cores. A separate canonical cubic GPU worker remained active throughout; timings are concurrent workload measurements, not isolated device peak throughput. The GPU path includes CPU setup and orchestration. The timed wall intervals start from staged binary inputs, not from construction of the algebraic fixtures.

| Exact workload | CPU wall, seconds | RTX 4090 wall, seconds | RTX 4090 device time |
|---|---:|---:|---:|
| Full strict A3 gauge replay, all 165 output components and 75,289,830 PBW coefficients | 1.34, 1.34 | 0.45, 0.47 | 293.87, 301.54 ms |
| Same replay, deliberately changed scalar sign | 1.36, 1.34 | 0.45, 0.44 | 282.09, 305.97 ms |
| Primitive target ranks, 448 blocks at each of three primes | 0.14, 0.13 | 0.20, 0.22 | 20.82, 20.81 ms total |

The full strict A3 GPU replay was approximately 2.9 times faster end to end. CPU and GPU compared byte for byte against the certified 165-row summaries for both exact zero and injected error modes. The changed sign was detected in all 165 components with 29,139 nonzero coefficients. The OpenMP baseline uses the same PBW order and checked integer capacity, but gives each (form row, vector parameter) pair independent scratch to avoid CPU atomics.

The rank batch matched all 1,344 rank outputs byte for byte. CPU elimination took 117 to 127 ms with 16 threads, versus approximately 21 ms on-device during the concurrent run. The standalone GPU rank executable lost on this small batch once cold CUDA setup and input transfers were included. The CPU wall time was 0.23 seconds with eight threads and 1.69 seconds with one. A persistent GPU rank service was not benchmarked.

Raw timings, exact summaries, and CPU replay source are in the adjacent results archive physical-fk-cpu-gpu-paired-20261119. Input SHA-256 digests:

- Full A3 integer formal plan: 39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80
- Full A3 pinned gauge fixture: dc119591b22cca07d21cc6fb2001f2c647a5455a64099dfe6b4a2644824e57be
- Primitive rank bundle: 4181fb6b641b9861c9aa735a901b5ea37b4c2ec8ef108b78652784e91816167a

These are performance results for the recorded checks. They do not alter the mathematical scope of either certificate. In particular, the A3 replay belongs to the enlarged auxiliary source.
