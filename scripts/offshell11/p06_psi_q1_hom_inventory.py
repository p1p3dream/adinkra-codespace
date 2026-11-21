#!/usr/bin/env python3
"""Complete first-derivative Lorentz Hom count for the theta19 psi correction."""

from __future__ import annotations

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "src/eleven_dimensional_prepotential.rs"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-psi-q1-hom-inventory.json"


def parse_level19():
    text = SOURCE.read_text().split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1]
    lines = text.split('];', 1)[0].strip().splitlines()
    if len(lines) != 17:
        raise AssertionError("inventory level count")
    # Hodge duality sends theta19 to the published theta13 inventory.
    tokens = lines[13].strip().strip(',').strip('"').split()
    result = {}
    for token in tokens:
        if '*' in token:
            number, label = token.split('*', 1)
            result[label] = result.get(label, 0) + int(number)
        else:
            result[token] = result.get(token, 0) + 1
    return result


def main():
    inventory = parse_level19()
    dimensions = {"00001": 32, "10001": 320, "01001": 1408, "20001": 1760}
    # V tensor V tensor S = Sym2(V) tensor S plus Lambda2(V) tensor S.
    # The exact B5 products are:
    symmetric = {"00001": 1, "10001": 1, "20001": 1}
    alternating = {"00001": 1, "10001": 1, "01001": 1}
    assert sum(dimensions[label] * count for label, count in symmetric.items()) == 66 * 32
    assert sum(dimensions[label] * count for label, count in alternating.items()) == 55 * 32
    assert sum(dimensions[label] * (symmetric.get(label, 0) + alternating.get(label, 0))
               for label in dimensions) == 11 * 11 * 32
    expected = {"00001": 1, "10001": 0, "01001": 2, "20001": 0}
    if {label: inventory.get(label, 0) for label in expected} != expected:
        raise AssertionError("theta19 multiplicity drift")
    symmetric_hom = sum(expected[label] * count for label, count in symmetric.items())
    alternating_hom = sum(expected[label] * count for label, count in alternating.items())
    if (symmetric_hom, alternating_hom) != (1, 3):
        raise AssertionError("q1 Hom count")
    report = {
        "schema": "p06-psi-q1-hom-inventory-v1",
        "source": "src/eleven_dimensional_prepotential.rs:LOWER_LEVEL_FIXTURES",
        "theta19_multiplicities": expected,
        "symmetric_vector_pair_channels": symmetric,
        "alternating_vector_pair_channels": alternating,
        "symmetric_input_dimension": 66 * 32,
        "alternating_input_dimension": 55 * 32,
        "complete_first_derivative_hom_dimension": symmetric_hom + alternating_hom,
        "gauge_active_symmetric_columns": symmetric_hom,
        "gauge_inert_alternating_columns": alternating_hom,
        "gauge_argument": "At psi=p tensor epsilon, the momentum and field-vector factors equal p; their alternating product vanishes identically.",
        "grading": "theta degree minus twice momentum degree = 17, so q1 belongs to theta19; the earlier theta15 count was inadmissible.",
        "boundary": "Count and gauge support only. No theta19 Clebsch maps, source-constraint residuals, or curvature image ranks are exported.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "hom": symmetric_hom + alternating_hom,
                      "gauge_active": symmetric_hom, "gauge_inert": alternating_hom}))


if __name__ == "__main__":
    main()
