#!/usr/bin/env python3
"""Independent all-group Hodge-paired theta8 physical source ABI replay."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import struct
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
COMBINE = BASE / "theta8_leading_28term_abstract_combine.json"
OUT = BASE / "theta8_leading_28term_full_source_abi_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def check_group(key, item, spinor, form_ids):
    k, branch = key.split(":")
    label = item["external_type"]
    length = {"36": 2, "84": 3, "126": 4}[label]
    exts = list(itertools.combinations(range(9), length))
    index = {ext: i for i, ext in enumerate(exts)}
    mapped_forms = [None] * len(exts)
    for physical_ext in exts:
        paired, inverse_gram = image.inverse_form_metric(physical_ext)
        i = index[paired]
        assert mapped_forms[i] is None
        mapped_forms[i] = [(form_ids[form], image.gaussian(inverse_gram * coeff))
                           for form, coeff in image.vector_transport(physical_ext, branch).items()]
    assert all(x is not None for x in mapped_forms)
    abstract = ROOT / item["payload"]
    physical = BASE / f"theta8_leading_28term_physical_k{k}_{branch}.bin"
    assert sha(abstract) == item["payload_sha256"]
    with gzip.open(abstract, "rb") as source, physical.open("rb") as target:
        assert source.read(8) == b"TH8ABS01"
        count, dimension, scale = struct.unpack("<IIq", source.read(16))
        assert (count, dimension, scale) == (item["aggregate_support"], len(exts), 1)
        assert target.read(8) == b"TH8PHY01"
        total, = struct.unpack("<Q", target.read(8))
        seen = 0
        nonself = 0
        for _ in range(count):
            word, coeff = struct.unpack("<Qq", source.read(16))
            abstract_index = word >> 32
            radical, active = (word >> 16) & 65535, word & 65535
            mapped = [spinor[0][i] for i in bits(radical)] + [spinor[1][i] for i in bits(active)]
            labels = [i for i, _ in mapped]
            orientation = image.sign(labels)
            assert orientation
            mask = sum(1 << i for i in labels)
            phase = (orientation, 0)
            for _, value in mapped:
                phase = mul(phase, value)
            nonself += tuple(sorted(8-i for i in exts[abstract_index])) != exts[abstract_index]
            for form, ext_coeff in mapped_forms[abstract_index]:
                value = mul(phase, ext_coeff)
                expected = (form, mask, coeff*value[0], coeff*value[1])
                actual = struct.unpack("<IIii", target.read(16))
                assert actual == expected
                seen += 1
        assert seen == total and source.read(1) == target.read(1) == b""
    receipt = BASE / f"theta8_leading_28term_physical_{k}_{branch}.json"
    data = json.loads(receipt.read_text())
    assert data["passed"] and data["physical"]["sha256"] == sha(physical)
    assert data["physical"]["physical_records"] == seen
    return {"abstract_records": count, "physical_records": seen,
            "nonself_external_pairs": nonself,
            "abstract_sha256": sha(abstract), "physical_sha256": sha(physical),
            "receipt_sha256": sha(receipt)}


def main():
    combined = json.loads(COMBINE.read_text())
    assert combined["passed"] and set(combined["groups"]) == {
        "3:84p", "4:126", "4:36", "5:84n"}
    g, c, _ = scalar.frame()
    phase = json.loads((ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    spinor = image.spinor_maps(g, c, phase, cd.charge_dual())
    form_ids = {form: i for i, form in enumerate(itertools.combinations(range(11), 4))}
    groups = {}
    for key, item in combined["groups"].items():
        groups[key] = check_group(key, item, spinor, form_ids)
        print(key, groups[key]["physical_records"], flush=True)
    assert sum(x["physical_records"] for x in groups.values()) == 24411536
    report = {
        "schema": "direct-splitting-fourform330-theta8-full-source-abi-independent-audit-v1",
        "passed": True,
        "combine_sha256": sha(COMBINE),
        "groups": groups,
        "all_physical_source_records_exact": sum(x["physical_records"] for x in groups.values()),
        "scope": "All four groups of the fixed 28-term theta8 source: exact abstract-to-physical Hodge-paired external index, spinor phase and coefficient replay. Full projected-D reductions and scalar contraction are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
