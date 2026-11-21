#!/usr/bin/env python3
"""Independent local-pair exterior-rotor audit of grade-12 late source jets."""

from __future__ import annotations

import hashlib
import json
import struct
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OPTIONS = P06 / "actual-image-curvature-fourform-grade12-h7-forward-dual-options.bin"
OUT = P06 / "actual-image-curvature-fourform-grade12-h15-h17-pair-rotor-independent-audit.json"
EXE = ROOT / "results/p06_grade12_filtered_rotor_d18"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-post-h13-actual-jet-height-ceiling.json"
ACTIVE = {
    15: {"q2-theta16-00010", "q4-theta20-00010", "q6-theta24-00010",
         "q2-theta16-00010-extra", "q2-theta16-10100"},
    17: {"q1-theta14-00100", "q1-theta14-00100-extra",
         "q3-theta18-00100", "q3-theta18-00100-extra",
         "q5-theta22-00100", "q3-theta18-20100-copy1",
         "q5-theta22-20100-copy1"},
}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(path: Path) -> dict[int, int]:
    data = path.read_bytes()
    assert data[:8] == b"P06F14I1"
    n = struct.unpack_from("<I", data, 8)[0]
    assert len(data) == 12 + 12 * n
    return dict(struct.iter_unpack("<Iq", data[12:]))


def output_payload(path: Path) -> dict[int, int]:
    data = path.read_bytes()
    assert data[:8] == b"P06F14O1"
    n = struct.unpack_from("<I", data, 8)[0]
    assert len(data) == 12 + 12 * n
    return dict(struct.iter_unpack("<Iq", data[12:]))


def pair_data() -> list[int]:
    data = OPTIONS.read_bytes()
    assert len(data) == 32 * 16
    signs = []
    for i in range(16):
        lo = struct.unpack_from("<iiii", data, 16 * i)
        hi = struct.unpack_from("<iiii", data, 16 * (16 + i))
        assert (lo[0], lo[1], lo[2]) == (i, 1, 16 + i)
        assert (hi[0], hi[2], hi[3]) == (i, 16 + i, 1)
        assert hi[1] == -lo[3]
        signs.append(lo[3])
    return signs


def pair_groups(src: dict[int, int]):
    groups = defaultdict(dict)
    for mask, coeff in src.items():
        lo = mask & 0xFFFF
        hi = mask >> 16
        occupied, doubled = lo | hi, lo & hi
        singles = occupied ^ doubled
        high_single = hi & singles
        packed = 0
        for j, i in enumerate(i for i in range(16) if singles >> i & 1):
            packed |= ((high_single >> i) & 1) << j
        # Low-before-high input order to local pair-major order.
        parity = sum((hi >> i & 1) * ((lo >> (i + 1)).bit_count()) for i in range(16)) & 1
        value = -coeff if parity else coeff
        group = groups[(occupied, doubled)]
        group[packed] = group.get(packed, 0) + value
    return groups


def transformed_group(occupied: int, doubled: int, values: dict[int, int], signs: list[int]):
    singles = [i for i in range(16) if (occupied ^ doubled) >> i & 1]
    size = 1 << len(singles)
    vec = [values.get(i, 0) for i in range(size)]
    # Tensor product of [[1,-s_i],[s_i,1]] on each singly occupied pair.
    for j, i in enumerate(singles):
        bit = 1 << j
        s = signs[i]
        for base in range(size):
            if base & bit:
                continue
            low, high = vec[base], vec[base | bit]
            vec[base] = low - s * high
            vec[base | bit] = s * low + high
    factor = 1 << doubled.bit_count()
    return singles, [factor * v for v in vec]


def selected_radical(src: dict[int, int], degree: int, signs: list[int], materialize: bool = False):
    groups = pair_groups(src)
    out = {} if materialize else None
    nonzero = slots = 0
    first = None
    for (occupied, doubled), values in groups.items():
        singles, vec = transformed_group(occupied, doubled, values, signs)
        slots += len(vec)
        need = degree - doubled.bit_count()
        if not 0 <= need <= len(singles):
            continue
        for packed, value in enumerate(vec):
            if not value or len(singles) - packed.bit_count() != need:
                continue
            nonzero += 1
            if first is None:
                first = [occupied, doubled, packed, value]
            if materialize:
                active = doubled
                radical = doubled
                for j, i in enumerate(singles):
                    if packed >> j & 1:
                        active |= 1 << i
                    else:
                        radical |= 1 << i
                # Pair-major output order to radical-before-active order.
                parity = sum((active >> i & 1) * ((radical >> (i + 1)).bit_count()) for i in range(16)) & 1
                mask = radical | (active << 16)
                assert mask not in out
                out[mask] = -value if parity else value
    return {"groups": len(groups), "dense_slots": slots, "nonzero": nonzero, "first": first}, out


def main():
    signs = pair_data()
    result = {
        "schema": "p06.grade12.h15_h17.pair_rotor.independent.v1",
        "option_sha256": digest(OPTIONS),
        "local_pair_identity": "low=(R+sA), high=(-sR+A), low wedge high=2R wedge A",
        "source_groups_are_disjoint_after_rotor": True,
        "heights": {},
        "all_active_higher_blocks": [],
        "lower_controls": {},
    }
    src_by_name = {}
    entries_by_name = {}
    for height in (15, 17):
        path = P06 / f"actual-image-curvature-fourform-grade12-h{height}-eleven-formal-source-manifest.json"
        manifest = json.loads(path.read_text())
        entries = []
        for entry in manifest["entries"]:
            payload = ROOT / entry["formal_payload"]
            assert digest(payload) == entry["formal_payload_sha256"]
            src = source(payload)
            assert len(src) == entry["formal_support"]
            assert all(mask.bit_count() == entry["formal_degree"] for mask in src)
            report, _ = selected_radical(src, entry["radical_degree"], signs)
            report.update(name=entry["name"], source_sha256=digest(payload), radical_degree=entry["radical_degree"])
            entries.append(report)
            src_by_name[(height, entry["name"])] = src
            entries_by_name[(height, entry["name"])] = entry
            print("height", height, entry["name"], report["nonzero"], "groups", report["groups"], flush=True)
        result["heights"][str(height)] = {"manifest_sha256": digest(path), "entries": entries}
    for height in (15, 17):
        assert ACTIVE[height] <= {e["name"] for e in result["heights"][str(height)]["entries"]}
        for name in sorted(ACTIVE[height]):
            entry = entries_by_name[(height, name)]
            for radical in range(entry["radical_degree"], min(entry["formal_degree"], 16) + 1, 2):
                report, _ = selected_radical(src_by_name[(height, name)], radical, signs)
                report.update(initial_height=height, height=height + 2 * (radical - entry["radical_degree"]),
                              name=name, radical_degree=radical)
                result["all_active_higher_blocks"].append(report)
                print("active block", report["height"], name, radical, report["nonzero"], flush=True)
    assert len(result["all_active_higher_blocks"]) == 24
    assert {r["height"] for r in result["all_active_higher_blocks"]} == {15, 17, 19, 21, 23}
    for height, name, degree in [
        (15, "q4-theta20-00010", 7),
        (15, "q6-theta24-00010", 5),
        (15, "q2-theta16-00010-extra", 7),
        (17, "q1-theta14-00100-extra", 9),
    ]:
        report, _ = selected_radical(src_by_name[(height, name)], degree, signs)
        result["lower_controls"][f"h{height}:{name}:N{degree}"] = report
        print("control", height, name, degree, report["nonzero"], flush=True)
    with tempfile.TemporaryDirectory(prefix="p06-pair-rotor-audit-") as directory:
        comparisons = {}
        for height, name, degree in [(15, "q4-theta20-00010", 7),
                                     (15, "q6-theta24-00010", 5)]:
            path = ROOT / entries_by_name[(height, name)]["formal_payload"]
            output = Path(directory) / f"{name}.bin"
            subprocess.run([str(EXE), str(path), str(OPTIONS), str(output), str(degree)],
                           check=True, capture_output=True, text=True)
            _, factorized = selected_radical(src_by_name[(height, name)], degree, signs, materialize=True)
            assert factorized == output_payload(output)
            comparisons[name] = {"radical_degree": degree, "exact_output_cells": len(factorized),
                                 "cpp_output_sha256": digest(output)}
        result["small_full_rotor_crosschecks"] = comparisons
    mutations = {}
    for height, name, degree in [(15, "q2-theta16-00010-extra", 11),
                                 (17, "q1-theta14-00100-extra", 13)]:
        first_mask = next(iter(src_by_name[(height, name)]))
        report, _ = selected_radical({first_mask: 1}, degree, signs)
        assert report["nonzero"] > 0
        mutations[f"h{height}:{name}:N{degree}"] = {"source_mask": first_mask,
                                                      "output_cells": report["nonzero"]}
    result["single_word_mutation_controls"] = mutations
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and len(primary["all_active_higher_block_tests"]) == 24
    for branch in ("plus", "minus"):
        assert primary["branches"][branch]["post_h13_source_dimension"] == 5
        for height in (15, 17):
            assert set(primary["branches"][branch][f"h{height}_candidate_channels"]) == ACTIVE[height]
    independent_blocks = {(r["height"], r["name"], r["radical_degree"]): r
                          for r in result["all_active_higher_blocks"]}
    for row in primary["all_active_higher_block_tests"]:
        key = row["height"], row["name"], row["radical_degree"]
        assert key in independent_blocks
        assert independent_blocks[key]["nonzero"] == row["output"] == 0
    assert len(independent_blocks) == 24
    for label, height, name, degree in [
        ("h15_q2_single_word", 15, "q2-theta16-00010-extra", 11),
        ("h17_q1_single_word", 17, "q1-theta14-00100-extra", 13),
    ]:
        control = next(x for x in primary["positive_controls"] if x["label"] == label)
        own = result["single_word_mutation_controls"][f"h{height}:{name}:N{degree}"]
        assert (own["source_mask"], own["output_cells"]) == (control["mask"], control["output"])
    result["primary_sha256"] = digest(PRIMARY)
    result["passed"] = all(r["nonzero"] == 0 for r in result["all_active_higher_blocks"])
    result["scope"] = "Exactly the twelve post-h13-active source channels (five starting h15, seven starting h17) have zero filtered jets in all 24 allowed higher radical blocks, heights 15 through 23. Other formal channels can have nonzero jets but have zero coefficients on the prior residual five-space. Source-only ceiling; selector corrections and any independent later source family are not inferred."
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(digest(OUT))


if __name__ == "__main__":
    main()
