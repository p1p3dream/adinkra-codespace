#!/usr/bin/env python3
"""Transport one typed split N1 left16 source to unit Fock, all 256 duals."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_n1_left16_independent_audit as source_api
import p06_selector_split_to_unit_fock_adapter as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
SOURCE = BASE / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
ADAPTER = BASE / "actual-image-selector-split-to-unit-fock-adapter.json"
OUT = BASE / "actual-image-selector-n1-left16-unit-fhat-full256.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def digest_image(image: dict[int, int]) -> str:
    return hashlib.sha256(json.dumps(sorted(image.items()), separators=(",", ":")).encode()).hexdigest()


def main() -> None:
    source = json.loads(SOURCE.read_text())
    assert source["raw_abstract_and_split_arithmetic_passed"]
    assert json.loads(ADAPTER.read_text())["passed"]
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    seed = [(tuple(vectors), spinor, value)
            for vectors, spinor, value in source["highest_seed"]]
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    records = source_api.source_records(seed, phases, triples)
    _, inverse_join = split.read_join()
    h = adapter.load_h()
    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}

    @lru_cache(None)
    def unit_basis(active: int, radial: int) -> dict[int, int]:
        return adapter.basis(active, radial, h)

    columns = []
    nonzero_duals = []
    maximum_split_support = maximum_unit_support = maximum_image_support = 0
    for dual in range(256):
        split_source = source_api.fock_source(records, dual, inverse_join)
        unit_source: dict[int, list[int]] = defaultdict(lambda: [0, 0])
        for state, (real, imag) in split_source.items():
            for target, coefficient in unit_basis(state >> 8, state & 255).items():
                unit_source[target][0] += coefficient * real
                unit_source[target][1] += coefficient * imag
        unit_source = {state: value for state, value in unit_source.items()
                       if value != [0, 0]}
        images = []
        for part in (0, 1):
            component = {state: value[part] for state, value in unit_source.items()
                         if value[part]}
            image = fhat_api.left_f_after_t(component, pbw, inverse_pbw)[0] if component else {}
            images.append(image)
        if images[0] or images[1]:
            nonzero_duals.append(dual)
        maximum_split_support = max(maximum_split_support, len(split_source))
        maximum_unit_support = max(maximum_unit_support, len(unit_source))
        maximum_image_support = max(maximum_image_support, len(images[0]), len(images[1]))
        columns.append({"dual": dual, "split_support": len(split_source),
                        "unit_support": len(unit_source),
                        "fhat_real_support": len(images[0]),
                        "fhat_imag_support": len(images[1]),
                        "fhat_real_sha256": digest_image(images[0]),
                        "fhat_imag_sha256": digest_image(images[1]),
                        "selected_cells": {str(cell): [images[0].get(cell, 0), images[1].get(cell, 0)]
                                           for cell in (26898, 38433, 5739, 27070)}})
    assert len(columns) == 256 and columns[33]["dual"] == 33
    assert columns[33]["fhat_real_support"] == columns[33]["fhat_imag_support"] == 0
    receipt = {
        "schema": "p06-selector-n1-left16-unit-fhat-full256-v1",
        "passed": False,
        "valid_physical_fock_inference": False,
        "superseded_by": "actual-image-selector-split-to-unit-physical-adapter-audit.json",
        "unit_fock_image_only": True,
        "C_sigma_membership_from_this_receipt": False,
        "source_records": len(records),
        "dual_columns_checked": 256,
        "nonzero_unit_fhat_duals": nonzero_duals,
        "maximum_split_source_support": maximum_split_support,
        "maximum_unit_source_support": maximum_unit_support,
        "maximum_unit_fhat_support_per_part": maximum_image_support,
        "columns": columns,
        "scope": "Rejected U_cd transport diagnostic. U_cd is not the native split C_sigma tensor basis; the physical Fhat image requires U_phys. No selector inference follows.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, PHASE, ADAPTER, split.JOIN, pbw_api.PBW,
                                      Path(source_api.__file__))},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(nonzero_duals), maximum_unit_support, maximum_image_support)


if __name__ == "__main__":
    main()
