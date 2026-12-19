#!/usr/bin/env python3
"""Extract the exact 32-spinor gauge graph in the new W320 plus S32 module."""

import hashlib
import json
import mmap
import struct
from array import array
from pathlib import Path

from direct_splitting_p04_w320_projected_gauge_rank_search import (
    insert_mod, projected,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
INPUT = Path("/tmp/p04_global_full_v1.inputs.i32")
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
FIXTURE = BASE / "p04_global_full_v1.fixture.json"
GPU_SEAL = BASE / "w320_s32_global_spatial_a3_gpu_seal_v1.json"
OLD_GAUGE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_full_e0.json"
OUT = BASE / "w320_s32_new_gauge_graph_v1.json"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    assert not OUT.exists()
    fixture = json.loads(FIXTURE.read_text())
    seal = json.loads(GPU_SEAL.read_text())
    old_gauge = json.loads(OLD_GAUGE.read_text())
    assert all(item["passed"] for item in (fixture, seal, old_gauge))
    assert old_gauge["all_transverse_zero"]
    assert sha(INPUT) == fixture["input_file_sha256"]
    assert sha(SUPPORT) == fixture["output_support_sha256"]
    p0_basis = []
    for spin in range(32):
        raw = [0] * 352
        raw[spin] = 1
        p0_basis.append(projected(raw))
    gauge_parameter_basis = {}
    first_basis_rows = []
    nonzero_rows = 0
    max_abs_parameter = 0
    first_nonzero = None
    with INPUT.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        assert len(raw) == 127136 * 384 * 4
        for gauge_index in range(32768):
            values = struct.unpack_from(
                "<384i", raw, (94368 + gauge_index) * 384 * 4)
            W = [0] * 352
            W[32:] = values[32:352]
            spin_trace = [0] * 32
            for u in range(1, 11):
                for source_spin, value in enumerate(W[32 * u:32 * u + 32]):
                    if value:
                        target, sign = gate.G[u][source_spin]
                        spin_trace[target] += sign * value
            for source_spin, value in enumerate(spin_trace):
                if value:
                    target, sign = gate.G[0][source_spin]
                    W[target] += sign * value
            assert all(value % 10 == 0 for value in W[:32])
            parameter = [value // 10 for value in W[:32]]
            if any(parameter):
                nonzero_rows += 1
                max_abs_parameter = max(max_abs_parameter,
                                        max(map(abs, parameter)))
                if first_nonzero is None:
                    first_nonzero = {
                        "gauge_flat_index": gauge_index,
                        "alpha_beta_epsilon": [gauge_index // 1024,
                                               (gauge_index // 32) % 32,
                                               gauge_index % 32],
                        "parameter_nonzero": [[spin, value] for spin, value
                                              in enumerate(parameter) if value],
                    }
            pivot = insert_mod(gauge_parameter_basis, parameter)
            if pivot is not None:
                first_basis_rows.append([gauge_index, pivot])
            expected_W = [0] * 352
            expected_S = [0] * 32
            for spin, value in enumerate(parameter):
                if not value:
                    continue
                for index, entry in enumerate(p0_basis[spin]):
                    expected_W[index] += value * entry
                target, sign = gate.G[0][spin]
                expected_S[target] -= 3 * value * sign
            assert W == expected_W, gauge_index
            assert list(values[352:]) == expected_S, gauge_index
    assert len(gauge_parameter_basis) == len(first_basis_rows) == 32
    assert nonzero_rows == 27392 and max_abs_parameter == 469248
    assert first_nonzero["gauge_flat_index"] == 0
    source_spin, source_value = first_nonzero["parameter_nonzero"][0]
    target_spin, target_sign = gate.G[0][source_spin]
    with INPUT.open("rb") as stream:
        stream.seek(94368 * 384 * 4 + (352 + target_spin) * 4)
        observed = struct.unpack("<i", stream.read(4))[0]
    expected = -3 * source_value * target_sign
    assert observed == expected
    mutation_detected = observed + 1 != expected
    assert mutation_detected

    with SUPPORT.open("rb") as stream:
        bf_indices = array("h")
        bf_indices.fromfile(stream, 3840 * 3)
        bf_values = array("b")
        bf_values.fromfile(stream, 3840 * 3)
        s32_indices = array("B")
        s32_indices.fromfile(stream, 3840)
        s32_signs = array("b")
        s32_signs.fromfile(stream, 3840)
        assert stream.read() == b""
    gauge_return_cells = 0
    for spin in range(32):
        W = p0_basis[spin]
        source_S = gate.G[0][spin]
        for output in range(3840):
            residual = sum(bf_values[3 * output + k] *
                           W[bf_indices[3 * output + k]]
                           for k in range(3))
            if s32_indices[output] == source_S[0]:
                residual -= 3 * source_S[1] * s32_signs[output]
            assert residual == 0, (spin, output, residual)
            gauge_return_cells += 1
    assert gauge_return_cells == 32 * 3840
    report = {
        "schema": "direct-p04-w320-s32-new-gauge-graph-v1",
        "passed": True,
        "gauge_coordinate_rows_checked": 32768,
        "nonzero_new_gauge_image_rows": nonzero_rows,
        "new_gauge_parameter_rank_mod_prime": len(gauge_parameter_basis),
        "new_W320_image_rank": 32,
        "new_S32_image_rank": 32,
        "joint_new_fermion_gauge_image_rank": 32,
        "max_abs_new_gauge_parameter": max_abs_parameter,
        "first_nonzero": first_nonzero,
        "first_rank_basis_rows": first_basis_rows,
        "exact_graph": "At p=e0, W320 component = (11 P320)(e0 tensor chi), S32 component = -3 Gamma0 chi, with chi reconstructed as W320 time-component divided by 10.",
        "all_spatial_A3_gauge_return_basis_cells_zero": gauge_return_cells,
        "one_cell_S32_mutation_detected": mutation_detected,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (FIXTURE, GPU_SEAL, OLD_GAUGE, Path(gate.__file__),
                         Path(projected.__code__.co_filename), Path(__file__))
        },
        "input_binary_sha256": sha(INPUT),
        "output_support_sha256": sha(SUPPORT),
        "scope": "Exact gauge-image graph at p=e0 for all 32768 minimal old-gauge coordinate triples, plus a separate 122880-cell check that its 32-spinor basis lies in the kernel of the complete spatial old-A3 return. It identifies a possible new-fermion gauge module, not a complete gauge complex or supersymmetry closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(gauge_parameter_basis), nonzero_rows,
          gauge_return_cells, first_nonzero)


if __name__ == "__main__":
    main()
