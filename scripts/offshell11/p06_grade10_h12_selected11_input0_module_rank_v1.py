#!/usr/bin/env python3
"""Exact all-charge h12 target-module rank from one complete Fock input column."""

import hashlib
import json
import struct
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_h14_idx4_full_output_stream_v1 import full_pbw, output_hash
from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace, dot


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
CACHE = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
PIVOTS = (1, 2, 3, 10, 11, 12, 15, 17, 26)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_formal(entry):
    path = ROOT / entry["path"]
    assert sha(path) == entry["sha256"]
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14I1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == entry["formal_support"]
    assert len(blob) == 12 + 12 * count
    records = dict(struct.iter_unpack("<Iq", blob[12:]))
    assert len(records) == count
    return records


def main():
    assert not OUT.exists()
    cache, manifest, basis, image = [json.loads(path.read_text())
                                      for path in (CACHE, MANIFEST, BASIS, IMAGE)]
    assert all(receipt["passed"] for receipt in (cache, manifest, basis, image))
    entries = {entry["index"]: entry for entry in cache["entries"]}
    gamma_blob = GAMMA.read_bytes()
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    h = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(h[i, i]), int(h[i, 16 + i]), int(h[16 + i, i]), int(h[16 + i, 16 + i]))
             for i in range(16)]
    assert all(a * d - b * c == 2 for a, b, c, d in local)
    inverse_local = [(a, c, b, d) for a, b, c, d in local]
    pbw = fock.load_pbw()
    inverse_pbw = {state: index for index, state in enumerate(pbw[0])}
    assert len(inverse_pbw) == 65536
    right = right_q.right_charge_input(0)
    assert right == {32768: -1}
    channels = {}
    source_metadata = []
    for index in PIVOTS:
        entry = entries[index]
        item = manifest["ordered_columns"][index]
        assert entry["formal_degree"] == item["formal_degree"]
        formal = read_formal(entry)
        split = transform(formal, inverse_local, entry["radical_degree"])
        assert all(value % 2 == 0 for value in split.values())
        split = {mask: value // 2 for mask, value in split.items() if value}
        expanded = transform(split, local)
        divisor = 1 << (entry["formal_degree"] // 2)
        assert all(value % divisor == 0 for value in expanded.values())
        unit = {mask: value // divisor for mask, value in expanded.items() if value}
        assert all(-(1 << 63) <= value < (1 << 63) for value in unit.values())
        prepared = fock.terms(sorted(unit.items()))
        after = defaultdict(int)
        for state, factor in right.items():
            for output, value in fock.source_action(state, prepared).items():
                after[output] += factor * value
        after = {state: value for state, value in after.items() if value}
        full = full_pbw(after, pbw, inverse_pbw)
        assert all(isinstance(value, int) for value in full.values())
        channels[index] = full
        source_metadata.append({
            "source_index": index,
            "formal_degree": entry["formal_degree"],
            "radical_degree": entry["radical_degree"],
            "formal_support": len(formal),
            "split_support": len(split),
            "unit_support": len(unit),
            "after_t_support": len(after),
            "all_charge_full_output_support": len(full),
            "all_charge_full_output_sha256": output_hash(full),
            "absolute_charge_histogram": dict(sorted(Counter(abs(fock.charge(state))
                                                         for state in full).items())),
            "nonzero_control": [min(full), full[min(full)]],
        })
        print(index, len(formal), len(split), len(unit), len(full), flush=True)
    outputs = sorted(set().union(*(set(channel) for channel in channels.values())))
    channel_rows = [[channels[index].get(output, 0) for index in PIVOTS] for output in outputs]
    channel_rank = rank(channel_rows, len(PIVOTS))
    pivot_output_rows = []
    pivot_rows = []
    for output, row in zip(outputs, channel_rows):
        if rank(pivot_rows + [row], len(PIVOTS)) > len(pivot_rows):
            pivot_output_rows.append(output)
            pivot_rows.append(row)
    assert len(pivot_rows) == channel_rank
    branches = {}
    for sign in ("plus", "minus"):
        selected = [[Fraction(x) for x in vector]
                    for vector in basis["branches"][sign]["remaining_full38_source_basis"]]
        coordinate = [[vector[index] for vector in selected] for index in PIVOTS]
        assert rank(coordinate, 11) == 9
        projected = [[sum(Fraction(value) * coordinate[k][j]
                          for k, value in enumerate(row)) for j in range(11)]
                     for row in channel_rows]
        projected_rank = rank(projected, 11)
        kernel = nullspace(projected, 11)
        witness = [[Fraction(x) for x in row]
                   for row in image["branches"][sign]["image_witness_rows_on_selected11"]]
        image_rank = rank([[dot(row, vector) for vector in kernel]
                           for row in witness], len(kernel))
        branches[sign] = {
            "h12_actual_channel_coordinate_upper_rank": 9,
            "complete_input0_all_output_raw_target_rank": projected_rank,
            "input0_raw_kernel_dimension": len(kernel),
            "nonnull_fhat_rank_on_input0_raw_kernel": image_rank,
        }
    report = {
        "schema": "p06-grade10-h12-selected11-input0-module-rank-v1",
        "passed": True,
        "source_pivot_indices": list(PIVOTS),
        "complete_literal_input": 0,
        "all_output_charges_included": True,
        "full_output_state_union_count": len(outputs),
        "channel_target_rank_on_input0": channel_rank,
        "pivot_output_states": pivot_output_rows,
        "pivot_channel_rows": pivot_rows,
        "channel_metadata": source_metadata,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (CACHE, MANIFEST, BASIS, IMAGE, GAMMA, fock.PBW,
                                      *(ROOT / entries[index]["path"] for index in PIVOTS))},
        "scope": "Exact pair-factorized source-to-unit transport and complete unfiltered Fhat*T*right-Q output for literal input0 on nine independent h12 source-coordinate channels. All Fock output charges are included. These rows give a lower bound on the global h12 operator-valued raw target rank; the actual source-coordinate rank nine gives the upper bound. No ambient correction quotient, selector exclusion, or untested input claim follows if the input0 rank is below nine.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
