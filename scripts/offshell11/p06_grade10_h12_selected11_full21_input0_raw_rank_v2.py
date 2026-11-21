#!/usr/bin/env python3
"""Corrected complete 21-channel h12 target projection on selected11."""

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
FULL21_CANARIES = [
    BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-32771-dual-independent-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-33641-dual-v1.json",
    BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-872-dual-v1.json",
]
H14_ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
            for s, t in ((0, 296), (2452, 5259))]
RETRACTION = BASE / "actual-image-curvature-fourform-grade10-h12-nine-pivot-projection-retraction-v2.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-full21-input0-raw-rank-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_formal(entry):
    path = ROOT / entry["path"]
    assert sha(path) == entry["sha256"]
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14I1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == entry["formal_support"] and len(blob) == 12 + 12 * count
    records = dict(struct.iter_unpack("<Iq", blob[12:]))
    assert len(records) == count
    return records


def main():
    assert not OUT.exists()
    cache, manifest, basis, image, retraction = [json.loads(path.read_text())
                                                for path in (CACHE, MANIFEST, BASIS, IMAGE, RETRACTION)]
    assert all(receipt["passed"] for receipt in (cache, manifest, basis, image, retraction))
    entries = cache["entries"]
    indices = [entry["index"] for entry in entries]
    assert len(entries) == len(set(indices)) == 21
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
    metadata = []
    for entry in entries:
        index = entry["index"]
        item = manifest["ordered_columns"][index]
        assert entry["formal_degree"] == item["formal_degree"]
        formal = read_formal(entry)
        split = transform(formal, inverse_local, entry["radical_degree"])
        assert all(value % 2 == 0 for value in split.values())
        split = {mask: value // 2 for mask, value in split.items() if value}
        expanded = transform(split, local)
        divisor = 1 << (entry["formal_degree"] // 2)
        assert all(-(1 << 63) <= value < (1 << 63) for value in expanded.values())
        prepared = fock.terms(sorted(expanded.items()))
        after = defaultdict(int)
        for state, factor in right.items():
            for output, value in fock.source_action(state, prepared).items():
                after[output] += factor * value
        after = {state: value for state, value in after.items() if value}
        full_numerator = full_pbw(after, pbw, inverse_pbw)
        assert all(value % divisor == 0 for value in full_numerator.values()), index
        full = {state: value // divisor for state, value in full_numerator.items()}
        channels[index] = full
        metadata.append({
            "source_index": index,
            "formal_degree": entry["formal_degree"],
            "radical_degree": entry["radical_degree"],
            "formal_support": len(formal),
            "split_support": len(split),
            "unit_support": len(expanded),
            "unit_normalization_divisor": divisor,
            "all_charge_full_output_support": len(full),
            "all_charge_full_output_sha256": output_hash(full),
            "absolute_charge_histogram": dict(sorted(Counter(abs(fock.charge(state))
                                                         for state in full).items())),
        })
        print(index, len(formal), len(split), len(expanded), len(full), flush=True)
    canaries = {}
    for path in FULL21_CANARIES:
        receipt = json.loads(path.read_text())
        assert receipt["passed"]
        output = receipt.get("output")
        if output is None:
            output = receipt["unit_input_output"][1]
        rows = receipt["source_rows"]
        assert len(rows) == 21
        for row in rows:
            value = row.get("raw_row_value", row.get("raw_target_value"))
            assert channels[row["index"]].get(output, 0) == value, (output, row["index"])
        canaries[str(output)] = sha(path)
    outputs = sorted(set().union(*(set(channel) for channel in channels.values())))
    channel_rows = [[channels[index].get(output, 0) for index in indices] for output in outputs]
    branches = {}
    for sign in ("plus", "minus"):
        source_basis = [[Fraction(x) for x in vector]
                        for vector in basis["branches"][sign]["remaining_full38_source_basis"]]
        assert len(source_basis) == 11 and rank(source_basis, 38) == 11
        coordinate = [[vector[index] for vector in source_basis] for index in indices]
        assert rank(coordinate, 11) == 9
        projected = [[sum(Fraction(value) * coordinate[k][j]
                          for k, value in enumerate(row)) for j in range(11)]
                     for row in channel_rows]
        assert 2 in outputs and all(value == 0 for value in projected[outputs.index(2)])
        raw_rank = rank(projected, 11)
        pivots = []
        pivot_rows = []
        for output, row in zip(outputs, projected):
            if rank(pivot_rows + [row], 11) > len(pivot_rows):
                pivots.append(output)
                pivot_rows.append(row)
        assert len(pivots) == raw_rank
        witness = [[Fraction(x) for x in row]
                   for row in image["branches"][sign]["image_witness_rows_on_selected11"]]
        kernel = nullspace(pivot_rows, 11)
        image_rank = rank([[dot(row, vector) for vector in kernel]
                           for row in witness], len(kernel))
        h14 = [json.loads(path.read_text()) for path in H14_ROWS]
        h14_rows = [[dot([Fraction(x) for x in receipt["full38_raw_target_row"]], vector)
                     for vector in source_basis] for receipt in h14]
        joint_rank = rank(pivot_rows + h14_rows, 11)
        joint_kernel = nullspace(pivot_rows + h14_rows, 11)
        joint_image_rank = rank([[dot(row, vector) for vector in joint_kernel]
                                 for row in witness], len(joint_kernel))
        branches[sign] = {
            "complete_h12_source_coordinate_upper_rank": 9,
            "complete_input0_all_charge_h12_raw_rank": raw_rank,
            "complete_input0_h12_pivot_outputs": pivots,
            "complete_input0_h12_pivot_rows_on_selected11": [[str(x) for x in row] for row in pivot_rows],
            "h12_raw_kernel_dimension": len(kernel),
            "nonnull_fhat_rank_on_h12_raw_kernel": image_rank,
            "joint_with_two_h14_literal_rows_raw_rank": joint_rank,
            "joint_raw_kernel_dimension": len(joint_kernel),
            "nonnull_fhat_rank_on_joint_raw_kernel": joint_image_rank,
        }
    report = {
        "schema": "p06-grade10-h12-selected11-full21-input0-raw-rank-v2",
        "passed": True,
        "complete_h12_source_indices": indices,
        "literal_input": 0,
        "all_output_charges_included": True,
        "union_output_state_count": len(outputs),
        "complete_full21_row_canary_sha256": canaries,
        "channel_metadata": metadata,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (CACHE, MANIFEST, BASIS, IMAGE, RETRACTION, GAMMA,
                                      fock.PBW, *FULL21_CANARIES, *H14_ROWS,
                                      *(ROOT / entry["path"] for entry in entries))},
        "scope": "Corrected complete 21-channel common-parameter h12 raw target on literal Fock input zero and every output charge, projected onto the certified selected11 basis. All four archived full21 row canaries are checked channel by channel; row0 to2 vanishes on selected11 as a hard regression. This proves the rank of the input-zero raw target map, not a global all-input upper bound unless it attains the source-coordinate rank nine. The two h14 literal rows are raw only; ambient h11/h13 correction quotients and selector exclusion remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
