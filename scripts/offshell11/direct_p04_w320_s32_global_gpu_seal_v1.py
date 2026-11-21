#!/usr/bin/env python3
"""Bind the full CUDA old-A3 sweep to exact inputs and CPU controls."""

import hashlib
import json
import mmap
import random
import re
import struct
from array import array
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
FIXTURE = BASE / "p04_global_full_v1.fixture.json"
INPUT = Path("/tmp/p04_global_full_v1.inputs.i32")
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
GPU_LOG = BASE / "p04_global_full_v1.gpu.log"
SANITIZER_LOG = BASE / "p04_global_smoke_v1.sanitizer.log"
CUDA_SOURCE = ROOT / "cuda/direct_p04_w320_s32_global_a3_check_v1.cu"
SURVIVOR = BASE / "w320_s32_no_derivative_return_survivor_v1.json"
COVARIANCE = BASE / "old_a3_spin10_covariance_core_v1.json"
CYCLICITY = BASE / "old_a3_spatial_output_cyclicity_v1.json"
OUT = BASE / "w320_s32_global_spatial_a3_gpu_seal_v1.json"
GPU_BINARY_SHA256 = "ffaec11041bff8ff1be2e1fe23e6e97bd8a503b3936c0c5cf655b9c4b5bff61e"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_array(stream, typecode, count):
    result = array(typecode)
    result.fromfile(stream, count)
    return result


def main():
    assert not OUT.exists()
    fixture = json.loads(FIXTURE.read_text())
    assert fixture["passed"]
    assert fixture["reverse_inputs"] == 94368
    assert fixture["gauge_inputs"] == 32768
    assert fixture["output_rows"] == 3840
    assert sha(INPUT) == fixture["input_file_sha256"]
    assert sha(SUPPORT) == fixture["output_support_sha256"]
    assert sha(CUDA_SOURCE) == "0a1e7a4ab1da495170ad42d9a93832aec034ea8994faf7f224f365a91611df68"
    log = GPU_LOG.read_text()
    modes = [
        {"mode": int(mode), "bad": int(bad), "max_abs": int(max_abs),
         "first": int(first), "kernel_ms": float(ms)}
        for mode, bad, max_abs, first, ms in re.findall(
            r"mode (\d+): bad=(\d+) max_abs=(\d+) first=(\d+) kernel_ms=([\d.]+)",
            log)
    ]
    assert len(modes) == 4 and [item["mode"] for item in modes] == list(range(4))
    assert all(item["bad"] == item["max_abs"] == 0 and
               item["first"] == 0xffffffff for item in modes)
    match = re.search(
        r"summary: records=(\d+) outputs=(\d+) cells=(\d+) bad=(\d+) "
        r"max_abs=(\d+) first=(\d+) mutation_bad=(\d+) avg_kernel_ms=([\d.]+)",
        log)
    assert match
    records, outputs, cells, bad, max_abs, first, mutation_bad, average_ms = match.groups()
    assert (int(records), int(outputs), int(cells)) == (127136, 3840, 488202240)
    assert (int(bad), int(max_abs), int(first)) == (0, 0, 0xffffffff)
    assert int(mutation_bad) == 36
    sanitizer = SANITIZER_LOG.read_text()
    assert "ERROR SUMMARY: 0 errors" in sanitizer
    assert "mutation_bad=36" in sanitizer

    with SUPPORT.open("rb") as stream:
        bf_indices = read_array(stream, "h", 3840 * 3)
        bf_values = read_array(stream, "b", 3840 * 3)
        s32_indices = read_array(stream, "B", 3840)
        s32_signs = read_array(stream, "b", 3840)
        assert stream.read() == b""
    assert len(bf_indices) == len(bf_values) == 11520
    assert len(s32_indices) == len(s32_signs) == 3840
    assert max(map(abs, bf_values)) == max(map(abs, s32_signs)) == 1
    assert max(bf_indices) < 352 and max(s32_indices) < 32

    selected_records = list(range(100))
    selected_records += list(range(94368, 94468))
    selected_records += list(range(127036, 127136))
    rng = random.Random(20261101)
    random_pairs = [(rng.randrange(127136), output) for output in range(3840)]
    exhaustive_cells = 0
    random_cells = 0
    with INPUT.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        assert len(raw) == 127136 * 384 * 4

        def cell(record, output):
            base = record * 384 * 4
            indices = [bf_indices[3 * output + k] for k in range(3)]
            values = [bf_values[3 * output + k] for k in range(3)]
            residual = sum(value * struct.unpack_from(
                "<i", raw, base + 4 * index)[0]
                for index, value in zip(indices, values))
            residual += s32_signs[output] * struct.unpack_from(
                "<i", raw, base + 4 * (352 + s32_indices[output]))[0]
            return residual

        for record in selected_records:
            for output in range(3840):
                assert cell(record, output) == 0, (record, output)
                exhaustive_cells += 1
        for record, output in random_pairs:
            assert cell(record, output) == 0, (record, output)
            random_cells += 1
        # A host-side one-cell mutation must also change the first BF-supported output.
        assert cell(0, 0) + bf_values[0] != 0
    assert exhaustive_cells == 300 * 3840
    assert random_cells == 3840
    max_input = fixture["max_abs_input"]
    assert max_input == 3929600
    assert 4 * max_input < 2**63
    report = {
        "schema": "direct-p04-w320-s32-global-spatial-a3-gpu-seal-v1",
        "passed": True,
        "gpu": "NVIDIA GeForce RTX 4090",
        "cuda_arch": "sm_89",
        "cuda_compile_flags": "-O3 -std=c++17 -arch=sm_89",
        "gpu_binary_sha256": GPU_BINARY_SHA256,
        "gpu_modes": modes,
        "reverse_inputs": 94368,
        "gauge_inputs": 32768,
        "spatial_output_rows": 3840,
        "total_exact_device_cells_per_mode": 488202240,
        "four_modes_byte_identical_zero": True,
        "mutation_nonzero_cells": 36,
        "sanitizer_smoke_errors": 0,
        "cpu_complete_output_control_records": len(selected_records),
        "cpu_complete_output_control_cells": exhaustive_cells,
        "cpu_deterministic_random_output_control_cells": random_cells,
        "host_input_max_abs": max_input,
        "worst_case_four_term_abs_bound": 4 * max_input,
        "average_kernel_ms": float(average_ms),
        "fixture_sha256": sha(FIXTURE),
        "input_binary_sha256": sha(INPUT),
        "output_support_sha256": sha(SUPPORT),
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (FIXTURE, GPU_LOG, SANITIZER_LOG, CUDA_SOURCE,
                         SURVIVOR, COVARIANCE, CYCLICITY, Path(__file__))
        },
        "scope": "Complete exact GPU sweep over all 3840 spatial old-A3 output rows for 94368 selected reverse inputs and all 32768 minimal old-gauge coordinate triples at p=e0. It does not test old metric/gravitino outputs, new fermion equations, full supersymmetry closure, or irreducibility. Other auxiliary sectors and full momentum covariance require separate interpretation.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), cells, average_ms, exhaustive_cells, random_cells)


if __name__ == "__main__":
    main()
