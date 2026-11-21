#!/usr/bin/env python3
"""Independent dense-output replay of the eight-term first-descendant kernel canary."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PAYLOAD = ROOT / "results/scalar_gravitino_polynomial_lift_v1/device_report.json.bin"
CANARY = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-kerphi-sparse-canary.json"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-kerphi-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def form_value(indices: tuple[int, ...], source: tuple[int, ...]) -> int:
    if len(set(indices)) != 4 or sorted(indices) != list(source):
        return 0
    return -1 if sum(indices[i] > indices[j] for i in range(4) for j in range(i + 1, 4)) & 1 else 1


def physical_coefficient(output: tuple[int, ...], source: tuple[int, ...]) -> int:
    # P_G=epsilon iota with p^a=(1,1) and p_a=(-1,1).
    result = 0
    for slot, axis in enumerate(output):
        p_lower = -1 if axis == 0 else 1 if axis == 1 else 0
        if not p_lower:
            continue
        rest = output[:slot] + output[slot + 1:]
        contracted = sum(form_value((raised,) + rest, source) for raised in (0, 1))
        result += (-1 if slot & 1 else 1) * p_lower * contracted
    return result


def main() -> None:
    canary = json.loads(CANARY.read_text())
    assert canary["passed"]
    forms = list(itertools.combinations(range(11), 4))
    payload = PAYLOAD.read_bytes()
    assert payload[:8] == b"GRAVPOL1"
    offset = 8 + 55 * 55 * 32 * 8
    table = np.frombuffer(payload, dtype="<i4", count=55 * 330 * 32 * 2, offset=offset)
    table = table.reshape(55, 330, 32, 2)
    phi = np.zeros((55, 32), dtype=np.int64)
    physical = np.zeros((32, 330), dtype=np.int64)
    for term in canary["kappa_terms"]:
        form = term["form_index"]
        spin = term["spinor"]
        factor = term["coefficient"]
        assert tuple(term["four_form"]) == forms[form]
        pairs = table[:, form, spin, :]
        for pair in range(55):
            output_spin, value = map(int, pairs[pair])
            if value:
                phi[pair, output_spin] += factor * value
        for output_index, output in enumerate(forms):
            physical[spin, output_index] += factor * physical_coefficient(output, forms[form])
    assert np.count_nonzero(phi) == 0
    support = [[int(spin), *forms[int(form)], int(physical[spin, form])]
               for spin, form in zip(*np.nonzero(physical))]
    assert support == canary["p_g_kappa_support"]
    assert len(support) == 8
    receipt = {
        "schema": "p06-grade24-kerphi-independent-audit-v1",
        "passed": True,
        "scope": "The eight-term tensor lies in ker Phi and has nonzero P_G input at one null momentum; Q T P_G on that tensor is not tested.",
        "phi_output_cells_checked": 55 * 32,
        "phi_nonzero_cells": 0,
        "curvature_output_cells_checked": 32 * 330,
        "curvature_nonzero_cells": len(support),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (PAYLOAD, CANARY)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
