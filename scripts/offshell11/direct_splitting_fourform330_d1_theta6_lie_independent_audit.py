#!/usr/bin/env python3
"""Independent all-36 Cartesian Spin9 Lie audit of sextic scalar witness."""
from __future__ import annotations
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
import direct_splitting_fourform330_scalar_gate as scalar

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "theta6_full_witness_source.json.gz"
PRIMARY = BASE / "theta6_full_witness.json"
OUT = BASE / "theta6_full_witness_lie_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def swap_sign(form):
    if len(set(form)) != len(form):
        return 0
    return -1 if sum(form[i] > form[j] for i in range(len(form))
                     for j in range(i + 1, len(form))) & 1 else 1


def residual(rows, action, i, j):
    """Twice the Lie action, avoiding fractions in the spin generator."""
    x, y = 2 + i, 2 + j
    result = defaultdict(complex)
    for form, mask, value in rows:
        for pos, axis in enumerate(form):
            if axis != x and axis != y:
                continue
            moved = y if axis == x else x
            changed = list(form)
            changed[pos] = moved
            sign = swap_sign(changed)
            if sign:
                result[(tuple(sorted(changed)), mask)] += 2 * value * sign * (1 if axis == x else -1)
        for pos, beta in enumerate(i for i in range(32) if mask >> i & 1):
            old = mask ^ (1 << beta)
            for alpha, coefficient in action[beta]:
                if old >> alpha & 1:
                    continue
                creation = -1 if (old >> (alpha + 1)).bit_count() & 1 else 1
                result[(form, old | (1 << alpha))] += value * coefficient * (-1 if pos & 1 else 1) * creation
    return sum(bool(x) for x in result.values()), next(((k, v) for k, v in result.items() if v), None)


def main():
    receipt = json.loads(PRIMARY.read_text())
    assert sha(SOURCE) == receipt["source_payload_sha256"]
    with gzip.open(SOURCE, "rt") as handle:
        rows = [(tuple(form), mask, complex(real, imaginary))
                for form, mask, real, imaginary in json.load(handle)["rows"]]
    assert len(rows) == 471520
    _, _, h = scalar.frame()
    checks = {}
    for i, j in itertools.combinations(range(9), 2):
        spin = h[i] @ h[j]
        action = [[(alpha, complex(spin[alpha, beta]))
                   for alpha in range(32) if spin[alpha, beta]] for beta in range(32)]
        count, first = residual(rows, action, i, j)
        assert count == 0, (i, j, count, first)
        checks[f"{i},{j}"] = count
        print(i, j, flush=True)
    mutated = rows.copy()
    form, mask, value = mutated[0]
    mutated[0] = (form, mask, value + 1)
    spin = h[0] @ h[8]
    action = [[(alpha, complex(spin[alpha, beta]))
               for alpha in range(32) if spin[alpha, beta]] for beta in range(32)]
    mutation_count, mutation_first = residual(mutated, action, 0, 8)
    assert mutation_count > 0
    result = {"schema": "direct-splitting-fourform330-theta6-full-lie-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY),
              "source_payload_sha256": sha(SOURCE), "source_support": len(rows),
              "cartesian_spin9_generators_checked": len(checks),
              "all_lie_residuals_zero": True,
              "one_coefficient_mutation_nonzero_residuals": mutation_count,
              "one_coefficient_mutation_first": str(mutation_first),
              "scope": "All36 Cartesian Spin9 generators annihilate the sealed sextic source under dual external four-form and primal theta actions. This is source covariance, not generic-null P320 lifting."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), mutation_count)


if __name__ == "__main__":
    main()
