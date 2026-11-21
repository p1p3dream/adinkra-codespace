#!/usr/bin/env python3
"""Independent direct-Chevalley input-zero h12 module and joint h14 audit."""

from collections import Counter, defaultdict
from fractions import Fraction
import gc
import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade10_h12_full21_row0_2_dual_independent_v1 import transform
from p06_grade10_selected11_height_quotient_independent_v1 import rank, nullspace


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
FORMAL = BASE / "actual-image-curvature-fourform-grade10-h12-formal-source-cache-v1.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
IMAGE = BASE / "actual-image-curvature-fourform-grade10-selected11-image-quotient-preflight-v1.json"
H12_UPPER = BASE / "actual-image-curvature-fourform-grade10-h12-actual-jet-rank-selected14-v1.json"
H14_GLOBAL = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-independent-v1.json"
H14_ROWS = [BASE / f"actual-image-curvature-fourform-grade10-h14-full17-row{s}-{t}-dual-v1.json"
            for s, t in ((0, 296), (2452, 5259))]
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-global-rank-independent-v1.json"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_formal(path, expected_support):
    blob = path.read_bytes()
    assert blob[:8] == b"P06F14I1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == expected_support and len(blob) == 12 + 12 * count
    data = dict(struct.iter_unpack("<Iq", blob[12:]))
    assert len(data) == count
    return data


def output_hash(records):
    digest = hashlib.sha256()
    for state, value in sorted(records.items()):
        digest.update(f"{state}:{value}\n".encode())
    return digest.hexdigest()


def full_pbw(after, pbw, inverse):
    states, starts, sizes, offsets, matrix = pbw
    output = defaultdict(int)
    for state, coefficient in after.items():
        row = inverse[state]
        for shift in range(sizes[row]):
            target = starts[row] + shift
            value = matrix[offsets[row] + shift]
            assert value % 256 == 0
            value = value // 256 + (660 if target == row else 0)
            if value:
                output[states[target]] += coefficient * value
    return {state: value for state, value in output.items() if value}


def frac(value):
    return Fraction(value)


def multiply(left, right):
    return [[sum(a*b for a,b in zip(row, column)) for column in zip(*right)]
            for row in left]


def determinant(rows):
    a = [[Fraction(x) for x in row] for row in rows]
    n = len(a)
    assert all(len(row) == n for row in a)
    det = Fraction(1)
    for col in range(n):
        hit = next((i for i in range(col,n) if a[i][col]), None)
        if hit is None:
            return Fraction(0)
        if hit != col:
            a[col], a[hit] = a[hit], a[col]
            det = -det
        pivot = a[col][col]
        det *= pivot
        for i in range(col+1,n):
            if a[i][col]:
                factor = a[i][col] / pivot
                for j in range(col+1,n):
                    a[i][j] -= factor*a[col][j]
                a[i][col] = 0
    return det


def main():
    assert not OUT.exists()
    producer, formal, manifest, basis, image, upper, h14 = [json.loads(p.read_text())
        for p in (PRODUCER, FORMAL, MANIFEST, BASIS, IMAGE, H12_UPPER, H14_GLOBAL)]
    assert all(item["passed"] for item in (producer, formal, manifest, basis, image, upper, h14))
    for name, digest in producer["input_sha256"].items():
        assert sha(ROOT / name) == digest
    pivots = producer["source_pivot_indices"]
    assert pivots == [1, 2, 3, 10, 11, 12, 15, 17, 26]
    entries = {entry["index"]: entry for entry in formal["entries"]}
    gamma = np.frombuffer(GAMMA.read_bytes(), dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    matrix = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    local = [(int(matrix[i, i]), int(matrix[i, 16+i]),
              int(matrix[16+i, i]), int(matrix[16+i, 16+i])) for i in range(16)]
    assert all(a*d-b*c == 2 for a,b,c,d in local)
    inverse_local = [(a,c,b,d) for a,b,c,d in local]
    pbw = fock.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    assert len(inverse_pbw) == 65536
    right = right_q.right_charge_input(0)
    assert right == {32768: -1}
    outputs = {}
    metadata = []
    for index in pivots:
        entry = entries[index]
        assert entry["formal_degree"] == manifest["ordered_columns"][index]["formal_degree"]
        path = ROOT / entry["path"]
        assert sha(path) == entry["sha256"]
        source = read_formal(path, entry["formal_support"])
        split_numerator = transform(source, inverse_local, entry["radical_degree"])
        assert all(value % 2 == 0 for value in split_numerator.values())
        split = {mask: value // 2 for mask, value in split_numerator.items() if value}
        expanded = transform(split, local)
        divisor = 1 << (entry["formal_degree"] // 2)
        assert all(value % divisor == 0 for value in expanded.values())
        unit = {mask: value // divisor for mask, value in expanded.items() if value}
        after = defaultdict(int)
        hits = 0
        for mask, coefficient in unit.items():
            action, state = fock.direct_term_action(mask, 32768)
            if action:
                after[state] -= coefficient * action
                hits += 1
        after = {state: value for state, value in after.items() if value}
        full = full_pbw(after, pbw, inverse_pbw)
        prior = producer["channel_metadata"][pivots.index(index)]
        assert (len(source), len(split), len(unit), len(after), len(full)) == (
            prior["formal_support"], prior["split_support"], prior["unit_support"],
            prior["after_t_support"], prior["all_charge_full_output_support"])
        assert output_hash(full) == prior["all_charge_full_output_sha256"]
        assert dict(Counter(str(abs(fock.charge(state))) for state in full)) == prior["absolute_charge_histogram"]
        assert [min(full), full[min(full)]] == prior["nonzero_control"]
        outputs[index] = full
        metadata.append({"source_index": index, "unit_support": len(unit),
                         "direct_chevalley_nonzero_hits": hits,
                         "all_output_support": len(full), "all_output_sha256": output_hash(full),
                         "absolute_charge_histogram": prior["absolute_charge_histogram"]})
        del source, split_numerator, split, expanded, unit, after, full
        gc.collect()
    union = sorted(set().union(*(set(values) for values in outputs.values())))
    assert len(union) == producer["full_output_state_union_count"] == 188
    matrix9 = [[outputs[index].get(state, 0) for index in pivots] for state in union]
    assert rank(matrix9, 9) == 9
    states = producer["pivot_output_states"]
    assert len(states) == 9 and all(state in union for state in states)
    pivot = [[outputs[index].get(state, 0) for index in pivots] for state in states]
    assert pivot == producer["pivot_channel_rows"]
    pivot_determinant = determinant(pivot)
    assert pivot_determinant
    branches = {}
    h14_raw = [[frac(value) for value in json.loads(path.read_text())["full38_raw_target_row"]]
               for path in H14_ROWS]
    for sign in ("plus", "minus"):
        assert upper["branches"][sign]["full_h12_coordinate_upper_rank"] == 9
        assert upper["branches"][sign]["actual_h12_source_jet_rank_on_selected14"] == 9
        selected = [[frac(value) for value in row] for row in
                    basis["branches"][sign]["remaining_full38_source_basis"]]
        assert len(selected) == 11
        coordinates = [[row[index] for row in selected] for index in pivots]
        assert rank(coordinates, 11) == 9
        projected = multiply(pivot, coordinates)
        assert rank(projected, 11) == 9
        kernel = nullspace(projected, 11)
        assert len(kernel) == 2
        witness = [[frac(x) for x in row] for row in
                   image["branches"][sign]["image_witness_rows_on_selected11"]]
        assert all(len(row) == 11 for row in witness)
        fhat_rank = rank(multiply(witness, list(map(list, zip(*kernel)))), 2)
        assert fhat_rank == 2 == producer["branches"][sign]["nonnull_fhat_rank_on_input0_raw_kernel"]
        h14_rows = [[sum(row[i] * selected[j][i] for i in range(38))
                     for j in range(11)] for row in h14_raw]
        joint = projected + h14_rows
        assert rank(joint, 11) == 11
        joint_det = determinant(joint)
        assert joint_det
        branches[sign] = {"h12_input0_rank": 9, "h12_raw_kernel_dimension": 2,
                          "fhat_rank_on_h12_kernel": fhat_rank,
                          "joint_h12_h14_literal_row_rank": 11,
                          "joint_11x11_minor": str(joint_det)}
    report = {
        "schema": "p06-grade10-h12-selected11-input0-global-rank-independent-v1",
        "passed": True,
        "source_pivot_indices": pivots,
        "all_output_union_count": len(union),
        "all_output_charges_replayed": True,
        "input0_channel_rank": 9,
        "input0_9x9_determinant": str(pivot_determinant),
        "channel_replays": metadata,
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRODUCER, FORMAL, MANIFEST, BASIS, IMAGE, H12_UPPER, H14_GLOBAL,
                          GAMMA, fock.PBW, *H14_ROWS)},
        "scope": "Independent pair-factorized formal-to-unit transport and direct Chevalley action on every unit word in nine h12 channels, complete unfiltered input0 full-PBW outputs including all charges, exact 9x9 target minor, both selected11 branch projections, and a joint 11-row raw h12/h14 determinant. The prior actual h12 coordinate upper rank9 makes global raw h12 rank9 on selected11. Ambient correction quotient, selector and other heights remain open."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
