#!/usr/bin/env python3
"""Bind the exact degree-ten projected-symbol witness and CUDA controls."""

import hashlib
import json
import re
from pathlib import Path

BASE = Path("results/direct_splitting_fourform330_d1_20261031")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bound(name):
    path = BASE / name
    data = json.loads(path.read_text())
    assert data["passed"], name
    return str(path), sha(path), data


matrix_path, matrix_hash, matrix = bound("theta10_full_symbol_rank.json")
matrix_audit_path, matrix_audit_hash, _ = bound("theta10_full_symbol_independent_audit.json")
source_path, source_hash, source = bound("theta10_19term_source_abi_independent_audit.json")
scalar_path, scalar_hash, scalar = bound("theta10_19term_scalar_physical_independent_audit.json")
pre_path, pre_hash, pre = bound("theta10_19term_gpu_preflight.json")
gpu_audit_path, gpu_audit_hash, gpu_audit = bound("theta10_19term_gpu_independent_audit.json")
output_path, output_hash, output = bound("theta10_19term_gpu_output_validate.json")
cpu_path, cpu_hash, cpu = bound("theta10_19term_gpu_selected_cpu_check.json")

assert matrix["source_columns"] == 650
assert matrix["target_real_rows"] == 1320
assert matrix["selected_symbol_rank"] == 597
assert matrix["plus_scalar_rank"] == 598
assert source["passed"] and scalar["passed"]
assert pre["gpu_hash_capacity"] == 2**25
assert [x["target_keys"] for x in output["grades"]] == [104896, 1655808, 9683520]
assert [x["nonzero_keys"] for x in output["grades"]] == [0, 0, 0]
for row in output["grades"]:
    path = BASE / f"j{row['grade']}_gpu_256.bin.gz"
    assert sha(path) == row["gzip_sha256"]
    assert gpu_audit["input_sha256"][str(path)] == row["gzip_sha256"]

log_path = BASE / "theta10_gpu_runner.log"
log = log_path.read_text()
assert log.count("ERROR SUMMARY: 0 errors") == 3
assert "RACECHECK SUMMARY: 0 hazards displayed (0 errors, 0 warnings)" in log
pattern = re.compile(r"^grade=(\d) records=(\d+) emissions=(\d+) batches=(\d+) "
                     r"target_keys=(\d+) nonzero=(\d+) first_key=(\d+) "
                     r"first_re=(-?\d+) first_im=(-?\d+) block=(\d+) "
                     r"sync=(\d) mutate=(\d) limit=(\d+)$", re.M)
rows = [tuple(map(int, match.groups())) for match in pattern.finditer(log)]
full = [row for row in rows if row[-1] == 0]
for grade, count, emissions, keys in [
    (0, 2139840, 27092736, 104896),
    (1, 37378368, 984327168, 1655808),
    (2, 35274432, 3104150016, 9683520),
]:
    normal = [r for r in full if r[0] == grade and r[9] == 256 and r[10] == 0 and r[11] == 0]
    mutation = [r for r in full if r[0] == grade and r[11] == 1]
    assert len(normal) == 2 and len(mutation) == 1
    assert all(r[1] == count and r[2] == emissions and r[4] == keys and r[5] == 0 for r in normal)
    assert mutation[0][5] > 0
assert any(r[0] == 0 and r[9] == 128 and r[5] == 0 for r in full)
assert any(r[0] == 1 and r[9] == 512 and r[5] == 0 for r in full)
assert any(r[0] == 2 and r[9] == 512 and r[5] == 0 for r in full)

runner = Path("scripts/offshell11/theta10_19term_gpu_runner.sh")
cuda = Path("scripts/offshell11/theta10_19term_full_symbol_cuda.cu")
assert "HOST=${HOST:-brandon@stonkbot}" in runner.read_text()
assert sha(cuda) == pre["bindings"][str(cuda)]
assert sha(BASE / "theta8_leading_projected_actions.bin") == pre["bindings"][str(BASE / "theta8_leading_projected_actions.bin")]
assert all(v["absolute_sum_i64_bound"] < 2**63 for v in pre["grades"].values())

out = {
    "schema": "direct-splitting-fourform330-theta10-p0-physical-binder-v1",
    "passed": True,
    "claim": "The displayed 19-term Spin9-invariant degree-ten source has P320 d_theta=0 on every physical target key at p=0 and nonzero L330 scalar.",
    "boundary": "No nonzero-momentum lift, C_sigma membership, Fhat valuation, odd16 head, or physical quotient is inferred. CUDA synccheck/racecheck/memcheck cover 1000-record prefixes only. The sync flag changes logging, since every batch synchronizes.",
    "proof": {
        "invariant_matrix": [matrix_path, matrix_hash, 650, 1320, 597, 598],
        "source_records": 37414272,
        "physical_target_keys": [104896, 1655808, 9683520],
        "physical_nonzero_keys": [0, 0, 0],
        "scalar_j0": 95800320,
        "mutation_nonzero_keys": {str(g): next(r[5] for r in full if r[0] == g and r[11] == 1) for g in range(3)},
        "absolute_i64_bounds": {k: v["absolute_sum_i64_bound"] for k, v in pre["grades"].items()},
    },
    "bindings": {
        matrix_path: matrix_hash,
        matrix_audit_path: matrix_audit_hash,
        source_path: source_hash,
        scalar_path: scalar_hash,
        pre_path: pre_hash,
        gpu_audit_path: gpu_audit_hash,
        output_path: output_hash,
        cpu_path: cpu_hash,
        str(log_path): sha(log_path),
        str(runner): sha(runner),
        str(cuda): sha(cuda),
        str(BASE / "theta10_gpu_remote_input.sha256"): sha(BASE / "theta10_gpu_remote_input.sha256"),
    },
}
path = BASE / "theta10_19term_p0_physical_binder.json"
path.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
print(path, sha(path))
