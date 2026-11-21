#!/usr/bin/env python3
"""Independent all-input h7 target composition on the post-h5 four-plane."""
from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as fock
from p06_grade12_h15_source_jet_independent_audit import FULL, kernel, read, row
from p06_grade12_h5_post_h13_target_independent_audit import local_options, read_payload, transform
from p06_grade12_h15_h17_pair_rotor_independent_audit import P06, ROOT


MANIFEST = P06 / "actual-image-curvature-fourform-grade12-h7-twelve-source-manifest.json"
Q2_SPLIT = P06 / "actual-image-curvature-fourform-grade12-h7-post-h5-q2-n7-basis2-split-numerator.bin"
UNIT_OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-inverse-dual-options.bin"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h7-post-h5-global-target-identity.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h7-post-h5-global-target-independent-audit.json"
GEOMETRIC = (
    ("q2-theta16-00010", 1, 1),
    ("q4-theta20-00010", 3603710592, 4),
    ("q6-theta24-00010", -36899115264, 16),
    ("q8-theta28-00010", -190091286528, 64),
)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fhat_charge6() -> dict[int, list[tuple[int, int]]]:
    states, starts, sizes, offsets, matrix = fock.load_pbw()
    result = defaultdict(list)
    for i, middle in enumerate(states):
        for j in range(sizes[i]):
            outidx = starts[i] + j
            output = states[outidx]
            if abs(fock.charge(output)) != 6:
                continue
            raw = matrix[offsets[i] + j]
            assert raw % 256 == 0
            factor = raw // 256 + (660 if i == outidx else 0)
            if factor:
                result[middle].append((output, factor))
    assert len(result) == 240 and sum(map(len, result.values())) == 720
    return result


def right_preimages(state: int) -> list[tuple[int, int]]:
    result = []
    for generator, right_sign in ((0, 1), (16, -1)):
        bit = generator if generator < 16 else 31-generator
        candidate = state ^ (1 << bit)
        coefficient, output = fock.generator_action(generator, candidate)
        if coefficient:
            assert output == state
            result.append((candidate, right_sign*coefficient))
    return result


def target_map(unit: dict[int, int], fhat: dict[int, list[tuple[int, int]]]) -> tuple[dict[tuple[int, int], int], int]:
    image = defaultdict(int)
    hits = 0
    prepared = fock.terms(unit.items())
    assert len(prepared) == len(unit)
    # This is an independently arranged right-Q reverse lookup, rather than
    # a 65,536-column preimage table or occupancy-weight sampling.
    for (mask, coefficient), (ann, cre, parity, scale) in zip(unit.items(), prepared):
        free = 65535 & ~(ann | cre)
        subset = free
        while True:
            state = ann | subset
            middle = state ^ (ann | cre)
            if middle in fhat:
                action = -scale if (state & parity).bit_count() & 1 else scale
                if action:
                    for source, right in right_preimages(state):
                        for output, left in fhat[middle]:
                            image[source, output] += action*right*left
                    hits += 1
            if not subset:
                break
            subset = (subset-1) & free
    return {cell: value for cell, value in image.items() if value}, hits


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"]
    entries = {entry["name"]: entry for entry in manifest["entries"]}
    options = local_options(UNIT_OPTIONS)
    fhat = fhat_charge6()
    report = []
    maps = {}
    split = read_payload(Q2_SPLIT, b"P06F14O1")
    q2_unit, stats = transform(split, options)
    q2_target, hits = target_map(q2_unit, fhat)
    assert len(q2_target) == 1022
    maps["q2-basis2-combined"] = q2_target
    report.append({"name": "q2-basis2-combined-N7", "split_support": len(split),
                   "unit_support": len(q2_unit), "target_support": len(q2_target),
                   "action_hits": hits, "target_multiplier": 1})
    print(report[-1], flush=True)
    for name, coefficient, relative_scale in GEOMETRIC:
        entry = entries[name]
        path = ROOT / entry["payload"]
        assert sha(path) == entry["payload_sha256"]
        split = read_payload(path, b"P06H12J7")
        unit, stats = transform(split, options)
        target, hits = target_map(unit, fhat)
        maps[name] = target
        multiplier = coefficient*relative_scale
        report.append({"name": name, "split_support": len(split),
                       "unit_support": len(unit), "target_support": len(target),
                       "action_hits": hits, "target_multiplier": multiplier})
        print(report[-1], flush=True)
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
    h7_names = ["q2-theta16-00010", "q2-theta16-00010-extra", "q2-theta16-10100",
                "q4-theta20-00010", "q6-theta24-00010", "q8-theta28-00010"]
    branch_reports = {}
    for branch in ("plus", "minus"):
        equations = [list(map(int, entry["row"])) for entry in full["branches"][branch]["C_witnesses"]]
        for i in (26, 27, 28):
            vector = [0]*29
            vector[i] = 1
            equations.append(vector)
        equations.extend(row(entry, names) for entry in selected)
        basis = kernel(equations, 29)
        assert len(basis) == 5
        rows = []
        for j, vector in enumerate(basis[:4]):
            coefficient = {name: vector[names.index(name)] for name in h7_names}
            q2_triplet = [coefficient[name] for name in h7_names[:3]]
            if j == 2:
                factor = 1 if branch == "plus" else 21
                assert q2_triplet[1:] == [factor*x for x in (-8695908, 1534572)]
                geometric_adjustment = q2_triplet[0] - factor*(-573510017)
                aggregate = defaultdict(int, {cell: factor*value for cell, value in q2_target.items()})
                for cell, value in maps[h7_names[0]].items():
                    aggregate[cell] += geometric_adjustment*value
            else:
                assert q2_triplet[1:] == [0, 0]
                aggregate = defaultdict(int, {cell: q2_triplet[0]*value for cell, value in maps[h7_names[0]].items()})
            for name, relative in ((h7_names[3],4),(h7_names[4],16),(h7_names[5],64)):
                for cell, value in maps[name].items():
                    aggregate[cell] += coefficient[name]*relative*value
            nonzero = {cell: value for cell, value in aggregate.items() if value}
            assert not nonzero
            rows.append({"basis_index": j, "active_source_coordinates": coefficient,
                         "target_nonzero_cells": 0})
        branch_reports[branch] = rows
    if PRIMARY.exists():
        primary = json.loads(PRIMARY.read_text())
        assert primary["passed"]
    else:
        primary = None
    receipt = {
        "schema": "p06-grade12-h7-post-h5-global-target-independent-audit-v1",
        "passed": True,
        "source_basis_vectors": 4,
        "target_map_scale": "256 times normalized h7 target",
        "individual_target_maps": report,
        "q2_target_nonzero_control_cells": len(q2_target),
        "combined_target_nonzero_cells_per_basis": [0, 0, 0, 0],
        "branches": branch_reports,
        "all_65536_inputs_and_charge_six_outputs_zero": True,
        "scope": "Exact all-input charge-six Fhat·T·right-Q target identity on all four post-h5 source basis vectors in both branches, using independently reconstructed source kernel, pair-factorized source-to-unit transforms and reverse-Q composition. Ambient h6 correction and full selector remain separate.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (MANIFEST, Q2_SPLIT, UNIT_OPTIONS, fock.PBW, FULL,
                          *(ROOT / entries[name]["payload"] for name, _, _ in GEOMETRIC),
                          *((PRIMARY,) if primary is not None else ()))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
