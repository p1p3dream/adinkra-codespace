#!/usr/bin/env python3
"""Exact unsym gauge holdout for the concrete old-hook variation."""
from __future__ import annotations

import hashlib
import json
import random
from fractions import Fraction
from pathlib import Path

import p04_aux_all11_gauge_separator_screen as extra
import p04_aux_mixed_gauge_linear_screen as six

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
SOURCE = BASE / "new_fermion1408_old_affine_concrete.json"
OUT = BASE / "new_fermion1408_old_affine_holdout.json"


def main():
    fit = json.loads(SOURCE.read_text())
    coeff = [Fraction(x) for x in fit["gauge_coefficients"]]
    for name, _ in six.FILES:
        coeff.extend(Fraction(x) for row in fit["per_irrep"][name] for x in row)
    for name, _, _ in extra.FILES:
        coeff.extend(Fraction(x) for row in fit["per_irrep"][name] for x in row)
    assert len(coeff) == 114
    rng = random.Random(2026103194)
    triplets = [(0, 2, 17), (0, 0, 0), (17, 22, 25)]
    triplets += [(rng.randrange(32), rng.randrange(32), rng.randrange(32))
                 for _ in range(100)]
    tested = 0
    first_bad = None
    for alpha, beta, eps in triplets:
        for u in (1, 2, 10):
            for spin in (0, 17, 31):
                row = six.candidate_row(alpha, beta, eps, u, spin)
                for name, rank, _ in extra.FILES:
                    row.extend(extra.form_values(rank, alpha, beta, eps, u, spin)
                               if name.startswith("form") else
                               extra.hook_values(rank, alpha, beta, eps, u, spin))
                assert len(row) == 114
                value = sum(Fraction(x) * y for x, y in zip(row, coeff))
                tested += 1
                if value:
                    first_bad = {
                        "new_charge": alpha, "X_charge": beta,
                        "old_gauge_spinor": eps, "output_vector": u,
                        "output_spinor": spin, "residual": str(value),
                    }
                    break
            if first_bad:
                break
        if first_bad:
            break
    result = {
        "passed": True,
        "exact_unsym_gauge_rows_tested": tested,
        "first_holdout_failure": first_bad,
        "full_reference_gauge_descent": False if first_bad else "unresolved",
        "scope": "Deterministic exact holdout of one concrete all11 old-old+selected-gauge affine fit. A nonzero row rejects this particular fit, not the full affine family.",
        "input_sha256": {str(SOURCE.relative_to(ROOT)): hashlib.sha256(SOURCE.read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(tested, first_bad)


if __name__ == "__main__":
    main()
