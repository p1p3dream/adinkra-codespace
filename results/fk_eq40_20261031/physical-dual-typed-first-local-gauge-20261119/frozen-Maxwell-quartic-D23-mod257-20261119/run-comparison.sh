#!/bin/bash
set -euo pipefail
g++ -std=c++17 -O3 -march=native -I src src/replay_frozen_Maxwell_B5_endpoint.cc -o project-cpu
/usr/local/cuda/bin/nvcc -O3 -arch=sm_89 -std=c++17 src/fk_g27_cartan_rank.cu -lcublas -o rank353
mkdir -p comparison
for n in H0 H1 H2 H3; do
  for k in 0 1; do
    p="$n/$(printf '%03d' "$k").mod.plan"
    tag="comparison/$n.$k"
    if [ "$k" -eq 0 ]; then
      /usr/bin/time -f %e -o "$tag.cpu.wall" ./project-cpu "$p" "$tag.cpu.bin" > "$tag.cpu.json"
      /usr/bin/time -f %e -o "$tag.gpu.wall" ./project-transport-v2 "$p" 21 "$tag.gpu.bin" > "$tag.gpu.json"
    else
      /usr/bin/time -f %e -o "$tag.gpu.wall" ./project-transport-v2 "$p" 21 "$tag.gpu.bin" > "$tag.gpu.json"
      /usr/bin/time -f %e -o "$tag.cpu.wall" ./project-cpu "$p" "$tag.cpu.bin" > "$tag.cpu.json"
    fi
    cmp "$tag.cpu.bin" "$tag.gpu.bin"
    sha256sum "$tag.cpu.bin" "$tag.gpu.bin"
  done
done
touch comparison.done
