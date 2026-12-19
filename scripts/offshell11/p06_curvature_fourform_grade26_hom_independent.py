#!/usr/bin/env python3
"""Exact independent B5 Hom inventory for grade-26 A330 scalar-source lifts."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import SOURCE, VECTOR, add, decompose, dimension, sym_weights, tensor


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade26-hom-independent.json"


def fixture(level: int) -> Counter[str]:
    lines = SOURCE.read_text().split('const LOWER_LEVEL_FIXTURES: [&str; 17] = [', 1)[1].split('];', 1)[0].strip().splitlines()
    inventory = Counter()
    for token in lines[32 - level].strip().strip(',').strip('"').split():
        if '*' in token:
            count, label = token.split('*', 1)
            inventory[label] += int(count)
        else:
            inventory[token] += 1
    return inventory


def main() -> None:
    fourform = Counter(add(*(VECTOR[i] for i in indices)) for indices in itertools.combinations(range(11), 4))
    assert sum(fourform.values()) == 330 and decompose(fourform) == {"00010": 1}
    rows = []
    expected = [{"00010": 1}, {"00100": 1}, {"00010": 2}, {}]
    for q in range(4):
        theta = 26 + 2 * q
        source = decompose(tensor(sym_weights(q), fourform))
        assert sum(dimension(label) * mult for label, mult in source.items()) == sum(sym_weights(q).values()) * 330
        target = fixture(theta)
        channels = {label: source[label] * target[label] for label in source.keys() & target.keys()}
        assert channels == expected[q]
        rows.append({"momentum_degree": q, "theta_level": theta, "target_formal_degree": 32 - theta, "channels": channels, "hom_dimension": sum(channels.values())})
    assert sum(row["hom_dimension"] for row in rows) == 4
    report = {
        "schema": "p06-curvature-fourform-grade26-hom-independent-v1",
        "passed": True,
        "grade": "theta degree minus 2*momentum degree = 26",
        "channels": rows,
        "q2_geometric_basis": "p² A and p wedge i_p A span the two 00010 q2 channels; the second vanishes on transverse A at nonnull p and is needed for the longitudinal 120 test",
        "scope": "Complete Lorentz Hom inventory only. A transverse210 cancellation fixes only the p²A coefficient and does not prove the full unrestricted A330 source lies in either C_sigma.",
        "input_sha256": {str(SOURCE.relative_to(ROOT)): hashlib.sha256(SOURCE.read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
