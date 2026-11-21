#!/usr/bin/env python3
"""Typed Morita selected-row screen for physical84 N1 total768 highest lines."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade18_h3_type768_highest as action
import p06_grade24_h3_type768_physical_source as physical
import p06_selector_n1_44_left576_128_source_screen as metric
import p06_selector_n1_84_left16_right84_unit_rows as wedge_api
import p06_selector_n1_128_live_total768_unit_rows as operator
import p06_selector_split_to_unit_fock_adapter as raw
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = BASE / "actual-image-selector-n1-84-all10-total768-highest.json"
PHASE = BASE / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "actual-image-selector-n1-84-all10-target-row.json"
UNIT_INPUT = 54817


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def symmetric_records(vectors, pairs):
    result = defaultdict(complex)
    for (j, a), (k, b) in itertools.product(
            physical.vector_numerators(vectors[0]),
            physical.vector_numerators(vectors[1])):
        result[(j, k)] += a * b
        result[(k, j)] += a * b
    return {pairs[key]: value for key, value in result.items()
            if key in pairs and value}


def main():
    highest = json.loads(HIGHEST.read_text())
    assert highest["passed"] and highest["total_highest_lines"] == 8
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    triples = {triple: index for index, triple in
               enumerate(itertools.combinations(range(9), 3))}
    pairs = metric.pair_index()
    rotor = raw.load_h()
    split_input = operator.inverse_phys(UNIT_INPUT, rotor)
    _, inverse_join = split.read_join()
    entries = []
    for item in highest["entries"]:
        kind = item["right_type"]
        for seed_index, seed in enumerate(item["highest_seeds"]):
            records = defaultdict(complex)
            for term in seed:
                left = wedge_api.wedge_records(term["left_threeform"], triples)
                right = (wedge_api.wedge_records(term["right_vectors"], triples)
                         if kind == "84" else
                         symmetric_records(term["right_vectors"], pairs))
                scalar = term["coefficient"] * phases[term["radical_spinor"]]
                for l, lv in left.items():
                    for r, rv in right.items():
                        records[(l, term["radical_spinor"], r)] += scalar * lv * rv
            typed = [[l, radial, r, *physical.gaussian(value)]
                     for (l, radial, r), value in sorted(records.items()) if value]
            assert typed
            ket = operator.contract(typed, split_input, inverse_join)
            control = None
            for l, radical, r, _, _ in typed:
                for active_label in inverse_join[r]:
                    active = active_label ^ 255
                    for dual in range(256):
                        if not split.prime_act(radical, dual)[0]:
                            continue
                        source = operator.contract(
                            typed, {(active, dual): Fraction(1)}, inverse_join)
                        if source:
                            control = [active, dual, len(source)]
                            break
                    if control:
                        break
                if control:
                    break
            assert control is not None
            entries.append({"right_type": kind, "seed_index": seed_index,
                            "abstract_support": len(seed),
                            "typed_records": len(typed),
                            "split_ket_support": len(ket),
                            "positive_split_control": control,
                            "first_split_ket": [min(ket), *ket[min(ket)]] if ket else None})
            print(kind, seed_index, len(typed), len(ket), flush=True)
    receipt = {
        "schema": "p06-selector-n1-84-all10-target-row-v1",
        "passed": True,
        "unit_input": UNIT_INPUT,
        "inverse_unit_input_split_support": len(split_input),
        "entries": entries,
        "scope": "All eight physical84-left by right84/44 total768 highest lines, typed through vector numerators, spinor phase and right C_F J^-1, tested on one literal unit-Fock input before Fhat. No C_sigma or null-DVR liftability claim.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (HIGHEST, PHASE, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [(e["right_type"], e["seed_index"],
                      e["split_ket_support"]) for e in entries])


if __name__ == "__main__":
    main()
