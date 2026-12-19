#!/usr/bin/env python3
"""Corrected null-radical and exact B5 Hom inventory for grade-16 metric lifts."""

from __future__ import annotations

import hashlib
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import SOURCE, decompose, dimension, sym_weights, tensor


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-metric-grade16-corrected-low-n-inventory.json"
A3 = ROOT / "docs/11d-offshell-work/P06/actual-image-a3-grade16-null-selector-parity.json"
ZERO = (0, 0, 0, 0, 0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixtures() -> list[Counter[str]]:
    lines = SOURCE.read_text().split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1].split('];', 1)[0].strip().splitlines()
    assert len(lines) == 17
    result = []
    for line in lines:
        inventory = Counter()
        for token in line.strip().strip(',').strip('"').split():
            if '*' in token:
                count, label = token.split('*', 1)
                inventory[label] += int(count)
            else:
                inventory[token] += 1
        result.append(inventory)
    return result


def main() -> None:
    a3 = json.loads(A3.read_text())
    assert a3["passed"] and a3["theta18_occupancy"] == [10, 8]
    assert a3["constant_null_radical_degree"] == [8, 6]
    # The theta-top has boost zero. Complementing a theta-n monomial of
    # boost +d reverses its boost in the formal k=32-n PBW word.
    assert 18 == 16 + 2 * 1 and 16 - 10 == (32 - 18) // 2 - 1 == 6

    h = sym_weights(2)
    h[ZERO] -= 1
    assert sum(h.values()) == 65 and decompose(h) == {"20000": 1}
    inventory = fixtures()
    rows = []
    expected = [
        {"20000": 1},
        {},
        {"00000": 1, "02000": 2, "40000": 1},
        {"31000": 1},
        {"00000": 1, "02000": 1, "22000": 1, "40000": 2},
    ]
    for degree in range(5):
        n = 16 + 2 * degree
        k = 32 - n
        char = decompose(tensor(sym_weights(degree), h))
        assert sum(dimension(label) * multiplicity for label, multiplicity in char.items()) == len(list(sym_weights(degree).elements())) * 65
        common = {label: char[label] * inventory[k][label] for label in char.keys() & inventory[k].keys()}
        assert common == expected[degree]
        theta_radical = n // 2 + degree
        formal_radical = 16 - theta_radical
        assert formal_radical == k // 2 - degree == 8 - 2 * degree
        rows.append({
            "momentum_degree": degree,
            "theta_level": n,
            "formal_degree": k,
            "source_boost_for_transverse_metric": degree,
            "theta_first_half_occupancy": theta_radical,
            "theta_second_half_occupancy": n - theta_radical,
            "formal_radical_degree": formal_radical,
            "hom_channels": common,
            "hom_dimension": sum(common.values()),
        })
    assert [row["formal_radical_degree"] for row in rows] == [8, 6, 4, 2, 0]

    report = {
        "schema": "p06-metric-grade16-corrected-null-inventory-v1",
        "passed": True,
        "correction": "At fixed p=v1, a transverse metric has boost 0 and a homogeneous degree-d theta source has boost +d. Cyclic-top complementation reverses boost: the formal PBW word has boost -d and N0=(32-n)/2-d, not plus d.",
        "explicit_canary": "The sealed A3 q1 theta18 source has first-half occupancy10, theta boost+1, and formal radical N6, contradicting the former plus-d formula which predicts N8.",
        "grade16_rows": rows,
        "q2_boundary": "At d=2, theta20 has 40000 once, 02000 twice and scalar once. The scalar contraction vanishes on p=v1, h=v2^2 because p^2=p.h=0. The non-scalar channels are not excluded, but N4 requires at least one power of s to reach the physical scalar line after radical operations, so this degree alone cannot furnish a unit scalar.",
        "first_reopened_unit_gate": "At d=3, theta22 has exactly one 31000 channel with N2. A single constant radical raising can reach N3; this is the first channel not dismissed by the corrected valuation bound. Its source membership and scalar row remain untested.",
        "q4_boundary": "At d=4, theta24 has five channels across four Lorentz types and N0. Three constant radical raisings can reach N3; this is a second finite gate.",
        "d_ge_5_boundary": "For d>=5 at grade16, the required theta source boost d exceeds the maximum source boost at theta n=16+2d; fixed transverse null evaluation therefore vanishes, regardless of any global Hom channels.",
        "scope": "Exact character and weight corrigendum. It retracts the prior all-degree metric no-go inference but does not construct a nonzero constrained correction, prove unit retention, or classify off-shell supergravity.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, A3)},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
