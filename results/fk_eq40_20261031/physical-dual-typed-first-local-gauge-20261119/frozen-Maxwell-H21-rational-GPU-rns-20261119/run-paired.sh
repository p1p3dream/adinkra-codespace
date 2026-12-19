#!/bin/bash
set -euo pipefail
g++ -std=c++17 -O3 -march=native -I src src/reconstruct_frozen_Maxwell_B5_endpoint.cc src/local-stream.cc -l:libgmp.so.10 -o project-gmp
for leg in 0 1; do
   dir="paired-$leg"
   mkdir -p "$dir"
   gmp(){
     /usr/bin/time -f %e -o "$dir/cpu.wall" ./project-gmp exact-input.plan "$dir/cpu.tsv" > "$dir/cpu.json" 2> "$dir/cpu.log"
   }
   rns(){
     cp rns-plan.json {65521,65519,65497,65479}.plan "$dir"
     /usr/bin/time -f %e -o "$dir/gpu.wall" bash -c '
       set -e; d="$1"; for p in 65521 65519 65497 65479; do
         ./project-rns "$d/$p.plan" 21 "$d/$p.projected.bin" > "$d/$p.json"
       done
       python3 scripts/verify_frozen_Maxwell_B5_rns_projection.py lift "$d" 248458129920000 "$d/lifted.tsv"
       ./project-gmp --verify-lift exact-input.plan "$d/lifted.tsv" > "$d/exact-raising.json"
     ' _ "$dir"
   }
   if [ "$leg" -eq 0 ]; then gmp; rns; else rns; gmp; fi
   python3 scripts/verify_frozen_Maxwell_B5_rns_projection.py compare "$dir/cpu.tsv" "$dir/lifted.tsv"
   paste "$dir/cpu.wall" "$dir/gpu.wall"
done
touch paired.done
