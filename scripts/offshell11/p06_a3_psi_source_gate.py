#!/usr/bin/env python3
"""Exact first-stage dimensions for rank-120 three-form and gravitino bridges."""

import json
from math import comb
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
source = (ROOT / "src/eleven_dimensional_prepotential.rs").read_text()
start = source.index("const LOWER_LEVEL_FIXTURES")
end = source.index("\n];", start)
lines = [line.strip().rstrip(",").strip('"') for line in source[start:end].splitlines()[1:]]
assert len(lines) == 17


def multiplicity(level, label):
    terms = lines[min(level, 32 - level)].split()
    result = 0
    for term in terms:
        if "*" in term:
            n, name = term.split("*", 1)
            if name == label:
                result += int(n)
        elif term == label:
            result += 1
    return result


# At p=e0 the wedge gauge image is e0 wedge Lambda^2(V10), while
# the vector-spinor gauge image is e0 tensor S32. These are coordinate
# injections, so their ranks and quotient dimensions are exact over Q.
receipt = {
    "schema": "p06-a3-psi-source-gate-v1",
    "source_fixture": "src/eleven_dimensional_prepotential.rs:LOWER_LEVEL_FIXTURES",
    "three_form": {
        "lorentz_label": "00100",
        "source_theta16_multiplicity": multiplicity(16, "00100"),
        "field_dimension": comb(11, 3),
        "gauge_parameter_dimension": comb(11, 2),
        "gauge_rank_at_p_e0": comb(10, 2),
        "quotient_dimension_at_p_e0": comb(10, 3),
        "candidate_source_hom_dimension": multiplicity(16, "00100"),
    },
    "gravitino": {
        "lorentz_labels": {"gamma_trace": "00001", "gamma_traceless": "10001"},
        "source_theta17_multiplicities": {
            "gamma_trace": multiplicity(17, "00001"),
            "gamma_traceless": multiplicity(17, "10001"),
        },
        "field_dimension": 11 * 32,
        "gauge_parameter_dimension": 32,
        "gauge_rank_at_p_e0": 32,
        "quotient_dimension_at_p_e0": 10 * 32,
        "candidate_source_hom_dimension": multiplicity(17, "00001") + multiplicity(17, "10001"),
    },
    "scope": "Inventory and exact generic-nonnull gauge-quotient sizes only. No Fhat120 image, source-constraint, or null-fiber map is certified.",
}
assert receipt["three_form"]["source_theta16_multiplicity"] == 2
assert receipt["three_form"]["quotient_dimension_at_p_e0"] == 120
assert receipt["gravitino"]["source_theta17_multiplicities"] == {"gamma_trace": 2, "gamma_traceless": 1}
assert receipt["gravitino"]["quotient_dimension_at_p_e0"] == 320
print(json.dumps(receipt, indent=2, sort_keys=True))
