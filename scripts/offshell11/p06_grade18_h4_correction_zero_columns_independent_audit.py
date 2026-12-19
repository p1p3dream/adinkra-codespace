#!/usr/bin/env python3
"""Exact two-column Morita correction screen for the grade18 h4 target."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade18_h3_84_nold_independent_audit as a84
import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = P06 / "actual-image-curvature-fourform-grade18-h3-type768-highest.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
SOURCE44 = P06 / "actual-image-curvature-fourform-grade18-h3-type768-44-physical-source.json"
KERNEL = P06 / "actual-image-curvature-fourform-grade18-h3-n3-full-correction-kernel.json"
TARGET = P06 / "actual-image-curvature-fourform-grade18-geometric-h4-preflight.json"
OUT = P06 / "actual-image-curvature-fourform-grade18-h4-correction-zero-columns-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def image(source: dict[int, tuple[int, int]], pbw, inverse_index) -> dict[int, tuple[int, int]]:
    real = {key: value[0] for key, value in source.items() if value[0]}
    imag = {key: value[1] for key, value in source.items() if value[1]}
    r, _ = fhat_api.left_f_after_t(real, pbw, inverse_index) if real else ({}, 0)
    i, _ = fhat_api.left_f_after_t(imag, pbw, inverse_index) if imag else ({}, 0)
    return {key: (r.get(key, 0), i.get(key, 0)) for key in set(r) | set(i)
            if r.get(key, 0) or i.get(key, 0)}


def main() -> None:
    highest = json.loads(HIGHEST.read_text())
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    source44 = json.loads(SOURCE44.read_text())
    kernel = json.loads(KERNEL.read_text())
    target = json.loads(TARGET.read_text())
    assert kernel["passed"] and target["passed"]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    seeds = [a84.source_records(seed, phases, triples)
             for seed in highest["envelopes"]["84"]["highest_vectors"]]
    source84 = defaultdict(complex)
    for key, value in seeds[1].items():
        source84[key] -= 13 * value
    for key, value in seeds[2].items():
        source84[key] += 9 * value
    source84 = {key: value for key, value in source84.items() if value}
    source44 = {(physical, a, b, c): complex(re, im)
                for physical, a, b, c, re, im in source44["source_records"]}
    _, inverse = cd.read_join()
    pbw = pbw_api.load_pbw()
    index = {state: j for j, state in enumerate(pbw[0])}
    diagnostics = []
    for state, target_cell in ((54817, 26898), (5864, 27070)):
        active, radial = state >> 8, state & 255
        outputs = []
        for label, records in (("84", source84), ("44", source44)):
            source = a84.fock_source(records, radial, inverse)
            projected = image(source, pbw, index)
            assert not projected
            outputs.append({"line": label, "source_support": len(source),
                            "Fhat_output_support": len(projected)})
        row = target["canary_rows"][f"{state}_to_{target_cell}"]
        assert any(row)
        diagnostics.append({"input_state": state, "active_input": active,
                            "radial_input": radial, "target_state": target_cell,
                            "geometric_h4_row": row, "corrections": outputs})
    a, b = (entry["geometric_h4_row"] for entry in diagnostics)
    minor = a[0] * b[1] - a[1] * b[0]
    assert minor != 0
    candidate = target["tested_block_kernel"]
    assert all(sum(x * y for x, y in zip(row, candidate)) == 0 for row in (a, b))
    report = {
        "schema": "p06-grade18-h4-correction-zero-columns-independent-audit-v1",
        "passed": True,
        "valid_full_selector_inference": False,
        "status": "UNDER_REVIEW",
        "literal_input_columns": diagnostics,
        "geometric_two_row_minor": minor,
        "geometric_kernel_on_these_rows": candidate,
        "morita_column_contract": "For a fixed right-active spectator covector y, inverse Morita sends an even left multiplicity a to a y^T. On input active u and radial v, its column is y(u) times the reduced a/r(v) column. Both tested reduced-left type768 candidate columns have exact zero Fhat image here, for every y. Other reduced-left types are not tested.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, PHASE, SOURCE44, KERNEL, TARGET, cd.JOIN,
                          pbw_api.PBW)},
        "scope": "Two exact rows modulo the four-copy reduced-left type768 N3 correction ansatz. They are not necessary equations for the full total-type768 correction space because other reduced-left types can couple to the right-active spectator. No global selector conclusion."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
