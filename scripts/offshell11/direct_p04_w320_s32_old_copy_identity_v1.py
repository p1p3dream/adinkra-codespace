#!/usr/bin/env python3
"""Certify that the W320+S32 old-A3 repair duplicates the old gravitino modulo gauge."""

import hashlib
import json
import mmap
import struct
from array import array
from pathlib import Path

from direct_splitting_p04_w320_projected_gauge_rank_search import insert_mod
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
INPUT = Path("/tmp/p04_global_full_v1.inputs.i32")
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
FIXTURE = BASE / "p04_global_full_v1.fixture.json"
GPU_SEAL = BASE / "w320_s32_global_spatial_a3_gpu_seal_v1.json"
GAUGE_GRAPH = BASE / "w320_s32_new_gauge_graph_v1.json"
OUT = BASE / "w320_s32_old_copy_identity_v1.json"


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
    gauge_graph = json.loads(GAUGE_GRAPH.read_text())
    assert all(item["passed"] for item in (fixture, seal, gauge_graph))
    assert sha(INPUT) == fixture["input_file_sha256"]
    assert sha(SUPPORT) == fixture["output_support_sha256"]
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

    bf_rank_basis = {}
    for output in range(3840):
        row = [0] * 352
        for k in range(3):
            row[bf_indices[3 * output + k]] = bf_values[3 * output + k]
        insert_mod(bf_rank_basis, row)
    # BF uses only the 320 spatial vector-spinor coordinates, so 320 is
    # also an exact upper bound. A 320 rank modulo a prime proves exact rank.
    assert len(bf_rank_basis) == 320
    assert all(index >= 32 for index in bf_rank_basis)

    return_identity_cells = 0
    for source_spin in range(32):
        j = [0] * 352
        for u in range(11):
            target, sign = gate.G[u][source_spin]
            j[32 * u + target] += gate.ETA[u] * sign
        for output in range(3840):
            bf_j = sum(bf_values[3 * output + k] *
                       j[bf_indices[3 * output + k]] for k in range(3))
            s_return = (s32_signs[output]
                        if s32_indices[output] == source_spin else 0)
            assert bf_j + 3 * s_return == 0, (source_spin, output)
            return_identity_cells += 1
    assert return_identity_cells == 122880

    spatial_cells = 0
    gauge_numerator_nonzero_rows = 0
    max_abs_gauge_numerator = 0
    first_gauge_numerator = None
    first_spatial_mutation_detected = False
    with INPUT.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        assert len(raw) == 127136 * 384 * 4
        for record in range(127136):
            values = struct.unpack_from("<384i", raw, record * 384 * 4)
            spinor = values[352:]
            j = [0] * 352
            for u in range(11):
                for source_spin, value in enumerate(spinor):
                    if not value:
                        continue
                    target, sign = gate.G[u][source_spin]
                    j[32 * u + target] += gate.ETA[u] * sign * value
            for index in range(32, 352):
                assert 3 * values[index] - j[index] == 0, (record, index)
                spatial_cells += 1
            numerator = [3 * values[index] - j[index] for index in range(32)]
            if any(numerator):
                gauge_numerator_nonzero_rows += 1
                max_abs_gauge_numerator = max(
                    max_abs_gauge_numerator, max(map(abs, numerator)))
                if first_gauge_numerator is None:
                    first_gauge_numerator = {
                        "record": record,
                        "kind": "reverse" if record < 94368 else "gauge",
                        "spinor_nonzero": [[spin, value] for spin, value
                                           in enumerate(numerator) if value],
                    }
            if not first_spatial_mutation_detected:
                first_spatial_mutation_detected = (
                    3 * (values[32] + 1) - j[32] != 0)
    assert spatial_cells == 127136 * 320
    assert first_spatial_mutation_detected
    report = {
        "schema": "direct-p04-w320-s32-old-copy-identity-v1",
        "passed": True,
        "old_spatial_A3_BF_rank_mod_prime": len(bf_rank_basis),
        "old_spatial_A3_BF_exact_rank": 320,
        "old_spatial_A3_BF_kernel": "The 32 time-vector-spinor coordinates, which are p tensor spinor at p=e0.",
        "BF_j_equals_minus_3_CGammaA_cells": return_identity_cells,
        "embedding": "iota(w,s)=w-(1/3)j(s), j(s)_u=eta_u Gamma_u s. The W320+S32 old-A3 return is BF_old composed with iota.",
        "input_records_checked": 127136,
        "reverse_records_checked": 94368,
        "gauge_records_checked": 32768,
        "spatial_old_copy_identity_cells": spatial_cells,
        "old_copy_identity": "For every input record, iota(M_new)+Y_old is longitudinal at p=e0; the exact integer test is 3*(Y_old+W320_new)-j(S32_new)=0 on all 320 spatial vector-spinor coordinates.",
        "longitudinal_numerator_nonzero_records": gauge_numerator_nonzero_rows,
        "max_abs_longitudinal_numerator": max_abs_gauge_numerator,
        "first_longitudinal_numerator": first_gauge_numerator,
        "one_spatial_cell_mutation_detected": first_spatial_mutation_detected,
        "new_gauge_graph_under_iota": "The new gauge graph ((11P320)(p tensor chi), -3 Gamma_p chi) maps to 11 p tensor chi at p=e0.",
        "input_binary_sha256": sha(INPUT),
        "output_support_sha256": sha(SUPPORT),
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (FIXTURE, GPU_SEAL, GAUGE_GRAPH, Path(gate.__file__),
                         Path(__file__))
        },
        "scope": "Exact old-three-form return factorization, BF spatial rank, and direct old-copy modulo-longitudinal identity for the tested P04 input family at p=e0. This proves the displayed repair is an old-gravitino duplicate on this interface, not that the entire enlarged multiplet is contractible or irreducible.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(bf_rank_basis), return_identity_cells,
          spatial_cells, gauge_numerator_nonzero_rows,
          first_gauge_numerator)


if __name__ == "__main__":
    main()
