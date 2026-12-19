#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."

cat <<'GROUPS' | xargs -n 4 -P 3 bash -c '
  OPENBLAS_NUM_THREADS=1 timeout 3600 python3 -u \
    scripts/offshell11/direct_splitting_coupled_vector_320_t4_s1_grade3_joint_selected_group_v1.py \
    "$@"
' _
3 36 0 15
3 126 0 5
3 126 5 10
3 126 10 15
3 126 15 20
4 84n 0 3
4 84n 3 8
4 84n 8 12
4 84n 12 16
4 84n 16 20
4 84n 20 24
4 84n 24 28
4 84n 28 32
GROUPS
