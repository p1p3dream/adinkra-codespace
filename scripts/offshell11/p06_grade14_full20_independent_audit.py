#!/usr/bin/env python3
"""Independent typed-payload and all-row grade14 twenty-column rank replay."""

from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

from p06_grade14_partial11_independent_audit import (
    ROOT, BASE, RUN, read_sparse, exact_kernel, all_rows,
)

PRIMARY = BASE / "actual-image-curvature-fourform-grade14-full20-rank.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade14-regular-source-manifest.json"
WINDOW = BASE / "actual-image-curvature-fourform-engineering-grade-table.json"
OUT = BASE / "actual-image-curvature-fourform-grade14-full20-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_payload(path: Path, degree: int):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    count, = struct.unpack_from("<I", blob, 8)
    assert len(blob) == 12 + 12*count
    prior = -1
    first = None
    for i in range(count):
        mask, coeff = struct.unpack_from("<Iq", blob, 12+12*i)
        assert mask > prior and mask.bit_count() == degree and coeff
        if first is None:
            first = (mask, coeff)
        prior = mask
    return count, first


def main():
    primary = json.loads(PRIMARY.read_text())
    manifest = json.loads(MANIFEST.read_text())
    window = json.loads(WINDOW.read_text())
    assert primary["passed"] and primary["complete_grade14"]
    assert manifest["passed"] and manifest["source_family_dimension"] == 20
    grade = next(x for x in window["grade_slices"] if x["grade"] == 14)
    assert grade["regular_source_dimension"] == 20
    count = sum(x["multiplicity"] for x in manifest["channels_by_theta_q_s_irrep_multiplicity"])
    assert count == 20
    names = primary["ordered_columns"]
    assert len(names) == len(set(names)) == 20
    degrees = [x["formal_degree"] for x in manifest["geometric_calibration_columns"]] + [
        16, 14, 14, 12, 12, 8, 6, 10, 10, 10, 10, 8,
    ]
    assert len(degrees) == 20
    payloads = {}
    for name, degree in zip(names, degrees):
        path = BASE / f"actual-image-curvature-fourform-grade14-{name}-longitudinal.bin"
        support, first = read_payload(path, degree)
        payloads[name] = {"sha256": sha(path), "support": support, "first": first}
    cols = [read_sparse(RUN/f"{name}.bin", degree) for name,degree in zip(names,degrees)]
    modes = {}
    for name in list(primary["extra_four_modes"]):
        expected = sha(RUN/f"{name}.bin")
        for mode in ("replay", "memcheck", "synccheck"):
            assert sha(RUN/f"{name}-{mode}.bin") == expected
            assert sha(RUN/f"{name}-{mode}.json") == sha(RUN/f"{name}.json")
            if mode in ("memcheck", "synccheck"):
                assert (RUN/f"{name}-{mode}.log").read_text().strip().endswith(
                    "ERROR SUMMARY: 0 errors")
        assert sha(RUN/f"{name}-mutation.bin") != expected
        assert primary["extra_four_modes"][name]["primary"] == expected
        modes[name] = expected
    result = {}
    for branch, op in (("plus", 1), ("minus", 2)):
        b = primary["branches"][branch]
        cw = [x["row"] for x in b["C_witnesses"]]
        jw = cw + [x["row"] for x in b["image_witnesses"]]
        cr, ck = exact_kernel(cw, 20)
        jr, jk = exact_kernel(jw, 20)
        assert (cr, len(ck), jr, len(jk)) == (3, 17, 6, 14)
        assert ck == b["C_integer_kernel_basis"]
        crows = jrows = 0
        for _, _, row in all_rows(cols, (op, 3)):
            assert all(sum(a*v for a,v in zip(row,k)) == 0 for k in ck)
            crows += 1
        for _, _, row in all_rows(cols, (op, 3, 0)):
            assert all(sum(a*v for a,v in zip(row,k)) == 0 for k in jk)
            jrows += 1
        assert crows == b["C_rows_checked"] == 60612
        assert jrows == b["joint_rows_checked"] == 62888
        result[branch] = {"C_rank":cr,"C_nullity":len(ck),
                          "joint_rank":jr,"image_rank":jr-cr,
                          "C_rows":crows,"joint_rows":jrows}
    high = [json.loads((BASE/f"actual-image-curvature-fourform-grade14-{x}-source.json").read_text())
            for x in ("q4-theta22-30100", "q5-theta24-30010")]
    assert [x["opposite_invariant_pairing"] for x in high] == ["-9", "84"]
    assert [x["D5_path_count"] for x in high] == [35, 103]
    assert [x["D5_raising_rank"] for x in high] == [34, 102]
    assert all(x["payload_sha256"] == payloads[x["payload"].split("grade14-")[1].split("-longitudinal")[0]]["sha256"] for x in high)
    report = {
        "schema":"p06-grade14-full20-independent-audit-v1",
        "passed":True,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (PRIMARY, MANIFEST, WINDOW)},
        "source_manifest_multiplicity_sum":count,
        "all_20_typed_formal_payloads":payloads,
        "extra_four_mode_byte_identity_and_mutation":modes,
        "high_hook_nonzero_opposite_pairings":["-9","84"],
        "branches":result,
        "scope":"Independent sparse ABI, all-row rational rank and payload formal-degree checks for twenty grade14 strict regular-G4 source columns at p=z longitudinal120. High-hook nonzero field pairings and source completeness are bound to their producer proofs and finite source inventory, not independently rederived here. No null selector, generic polynomial C_sigma membership, cross-grade or off-shell conclusion.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2)+"\n")
    print(json.dumps({"receipt":str(OUT.relative_to(ROOT)),"sha256":sha(OUT),"branches":result}))


if __name__ == "__main__":
    main()
