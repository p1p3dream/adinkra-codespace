#!/usr/bin/env python3
"""Independent pair-factorized rotor and one-cell h5 target witness."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

from p06_grade12_h15_h17_pair_rotor_independent_audit import ROOT, P06, pair_groups, source
from p06_grade14_h4_three_source_independent_audit import word_action
from p06_grade12_h15_source_jet_independent_audit import kernel, rank, row, read, FULL
from fractions import Fraction

MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h13-thirteen-formal-source-manifest.json"
SOURCE_OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-source-inverse-options.bin"
UNIT_OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h5-post-h13-global-target-rank.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h5-post-h13-target-independent-audit.json"
SOURCES = (("q3-theta18-20100-copy1", 5),
           ("q5-theta22-20100-copy1", 3),
           ("q7-theta26-20100-copy1", 1))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_payload(path, magic):
    data = path.read_bytes()
    assert data[:8] == magic
    n = struct.unpack_from("<I", data, 8)[0]
    assert len(data) == 12 + 12*n
    return dict(struct.iter_unpack("<Iq", data[12:]))


def local_options(path):
    data = path.read_bytes()
    assert len(data) == 512
    result = []
    for i in range(16):
        lo = struct.unpack_from("<iiii", data, 16*i)
        hi = struct.unpack_from("<iiii", data, 16*(16+i))
        assert lo[0] == hi[0] == i and lo[2] == hi[2] == i+16
        a, b, c, d = lo[1], lo[3], hi[1], hi[3]
        assert a*d-b*c == 2
        result.append((a,b,c,d))
    return result


def transform(src, options, radical_degree=None):
    out = {}
    group_count = slot_count = 0
    for (occupied, doubled), values in pair_groups(src).items():
        group_count += 1
        singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
        vec = [values.get(i, 0) for i in range(1 << len(singles))]
        slot_count += len(vec)
        factor = 1
        for i in range(16):
            if doubled >> i & 1:
                a,b,c,d = options[i]
                factor *= a*d-b*c
        for j, i in enumerate(singles):
            bit = 1 << j
            a,b,c,d = options[i]
            for base in range(len(vec)):
                if base & bit:
                    continue
                low, high = vec[base], vec[base|bit]
                vec[base] = a*low+c*high
                vec[base|bit] = b*low+d*high
        for packed, value in enumerate(vec):
            if not value:
                continue
            radical_count = doubled.bit_count()+len(singles)-packed.bit_count()
            if radical_degree is not None and radical_count != radical_degree:
                continue
            radical = active = doubled
            for j, i in enumerate(singles):
                if packed >> j & 1:
                    active |= 1 << i
                else:
                    radical |= 1 << i
            parity = sum((active >> i & 1) * ((radical >> (i+1)).bit_count())
                         for i in range(16)) & 1
            mask = radical | (active << 16)
            assert mask not in out
            out[mask] = -factor*value if parity else factor*value
    return out, {"input_terms": len(src), "pair_groups": group_count,
                 "dense_transform_slots": slot_count, "output_terms": len(out)}


def target_cell(unit, source_state=32772):
    outputs = {1641: 0, 2454: 0}
    hits = 0
    for mask, coefficient in unit.items():
        value, target = word_action(mask, source_state)
        if value and target in outputs:
            outputs[target] += value*coefficient
            hits += 1
    # Independently audited archived PBW reverse row: 1641:+660, 2454:-660.
    return 660*(outputs[1641]-outputs[2454]), outputs, hits


def independent_residual_h5_projection():
    full = json.loads(FULL.read_text())
    names = full["ordered_columns"]
    h3 = read("h3-six-source-dual-target-preflight")["rows"]
    h5 = read("h5-seven-source-dual-target-preflight")["rows"]
    h7 = read("h7-twelve-source-dual-target-preflight")["rows"]
    h9 = read("h9-fourteen-source-dual-target-preflight")["rows"]
    h11 = read("h11-twelve-source-dual-target-preflight")["rows"]
    h11more = read("h11-additional-source-dual-target-preflight")["rows"]
    h13 = read("h13-thirteen-source-dual-target-preflight")["rows"]
    h13more = read("h13-additional-source-dual-target-preflight")["rows"]
    selected = (h3[:4]+h5[:3]+h7[:2]+h9[:2]+
                [h11[1],h11more[0],h11more[2],h11more[3],
                 h13[2],h13more[0],h13more[1]])
    h5_manifest = json.loads((P06/"actual-image-curvature-fourform-grade12-h5-seven-source-manifest.json").read_text())
    h5_names = [entry["name"] for entry in h5_manifest["entries"]]
    output = {}
    for branch in ("plus", "minus"):
        equations = [list(map(int, entry["row"]))
                     for entry in full["branches"][branch]["C_witnesses"]]
        for i in (26,27,28):
            unit = [0]*29
            unit[i] = 1
            equations.append(unit)
        equations.extend(row(entry,names) for entry in selected)
        basis = kernel(equations,29)
        assert len(basis) == 5
        projection = [[vector[names.index(name)] for vector in basis]
                      for name in h5_names]
        assert rank(projection,5) == 1
        active = [name for name, coordinate in zip(h5_names,projection) if any(coordinate)]
        assert active == [name for name,_ in SOURCES]
        nonzero_col = next(i for i in range(5) if any(projection[j][i] for j in range(7)))
        triple = [projection[h5_names.index(name)][nonzero_col] for name,_ in SOURCES]
        ratios = [Fraction(value,expected) for value,expected in
                  zip(triple,(1049280,-39173120,3525580800))]
        assert ratios[0] == ratios[1] == ratios[2]
        output[branch] = {"basis_dimension":5,"h5_coordinate_rank":1,
                          "active_channels":active,
                          "nonzero_basis_column":nonzero_col,
                          "active_coordinate_triple":triple,
                          "ratio_to_primary_triple":[ratios[0].numerator,ratios[0].denominator]}
    return output


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    manifest = json.loads(MANIFEST.read_text())
    entries = {entry["name"]: entry for entry in manifest["entries"]}
    source_options, unit_options = local_options(SOURCE_OPTIONS), local_options(UNIT_OPTIONS)
    assert source_options != unit_options
    reports = []
    witness_values = []
    for name, radical in SOURCES:
        entry = entries[name]
        payload = ROOT / entry["formal_payload"]
        assert sha(payload) == entry["formal_payload_sha256"]
        formal = source(payload)
        split, split_stats = transform(formal, source_options, radical)
        split_saved = P06 / f"actual-image-curvature-fourform-grade12-h5-residual-{name}-split.bin"
        assert split == read_payload(split_saved, b"P06F14O1")
        unit, unit_stats = transform(split, unit_options)
        unit_saved = P06 / f"actual-image-curvature-fourform-grade12-h5-residual-{name}-unit.bin"
        assert unit == read_payload(unit_saved, b"P06F14O1")
        witness, direct_outputs, hits = target_cell(unit)
        target_saved = P06 / f"actual-image-curvature-fourform-grade12-h5-residual-{name}-target.bin"
        raw = target_saved.read_bytes()
        assert raw[:8] == b"P06H5TG1"
        n = struct.unpack_from("<I", raw, 8)[0]
        assert len(raw) == 12+12*n
        saved = {(inp, out): value for inp, out, value in struct.iter_unpack("<HHq", raw[12:])}
        assert saved.get((4,1641), 0) == witness
        reports.append({"name": name, "source_sha256": sha(payload),
                        "split_sha256": sha(split_saved), "unit_sha256": sha(unit_saved),
                        "target_sha256": sha(target_saved), "split": split_stats,
                        "unit": unit_stats, "direct_word_action_hits": hits,
                        "direct_intermediate_outputs": direct_outputs,
                        "witness_value": witness, "saved_target_cells": n})
        witness_values.append(witness)
        print(name, split_stats["output_terms"], unit_stats["output_terms"], witness, flush=True)
    weights = [16395, -2448320, 881395200]
    primitive = [3, -448, 161280]
    assert weights == [5465*x for x in primitive]
    combined = sum(a*b for a,b in zip(weights,witness_values))
    assert combined == -387193385779200
    assert primary["branches"]["plus"]["exact_nonzero_witness"] == {
        "input": 4, "output": 1641, "value": str(combined)}
    report = {
        "schema": "p06-grade12-h5-post-h13-target-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "independent_pair_factorized_source_to_split_and_split_to_unit": True,
        "all_three_split_and_unit_payloads_exact_cell_equal": True,
        "source_reports": reports,
        "right_Q_input4_preimage": [32772, 1],
        "Fhat_output1641_reverse_row": [[1641, 660], [2454, -660]],
        "four_times_normalized_combination": weights,
        "gcd_primitive_combination": primitive,
        "combined_witness_input4_output1641": str(combined),
        "independent_post_h13_h5_source_projection": independent_residual_h5_projection(),
        "exact_global_raw_target_rank_from_one_dimensional_source_projection_and_witness": 1,
        "scope": "Independent exact source rotor, unit rotor, direct Clifford-word witness, and rational 5D residual source-coordinate rank one. The full 65,536-input/120-coordinate target payload cell count is producer-only here; the nonzero witness plus source-coordinate upper bound proves global raw target rank one. Ambient h4 corrections remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
