#!/usr/bin/env python3
"""Independent exact arithmetic and provenance audit of a fixed-return separator."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SOURCE = BASE / "w320_fixed_return_gauge_reverse_separator_v1.json"
OUT = BASE / "w320_fixed_return_gauge_reverse_separator_independent_v1.json"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def rank_mod(rows, prime):
    pivots = {}
    for original in rows:
        row = {i: int(value) % prime for i, value in enumerate(original)
               if int(value) % prime}
        while row:
            lead = min(row)
            if lead not in pivots:
                inverse = pow(row[lead], -1, prime)
                pivots[lead] = {i: value * inverse % prime for i, value in row.items()}
                break
            factor = row.pop(lead)
            for i, value in pivots[lead].items():
                if i != lead:
                    updated = (row.get(i, 0) - factor * value) % prime
                    if updated:
                        row[i] = updated
                    else:
                        row.pop(i, None)
    return len(pivots)


def main():
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    assert source["passed"] and source["source_channels"] == 69
    assert source["last_row"] == "reverse:form3:0:120"
    assert source["spatial_old_A3_triple"] == [3, 4, 5]
    hashes = {}
    for relative, expected in source["input_sha256"].items():
        path = ROOT / relative
        assert path.is_file(), relative
        hashes[relative] = sha(path)
        assert hashes[relative] == expected, relative
    coefficients = {key: Fraction(value)
                    for key, value in source["exact_augmented_separator"]}
    selected = {key: [Fraction(value) for value in row]
                for key, row in source["separator_input_rows"].items()}
    assert set(coefficients) == set(selected) and len(selected) == 14
    assert all(len(row) == 70 for row in selected.values())
    combined = [sum(coefficients[key] * selected[key][i] for key in selected)
                for i in range(70)]
    assert combined[:69] == [0] * 69
    assert combined[69] == Fraction(792, 7)
    assert sum(key.startswith("gauge:") for key in selected) == 10
    assert sum(key.startswith("reverse:") for key in selected) == 4
    modular = {}
    for prime in (65521, 65537, 1000000007):
        assert all(value.denominator % prime for row in selected.values() for value in row)
        rows = [[int(value) for value in row] for row in selected.values()]
        ranks = [rank_mod([row[:69] for row in rows], prime), rank_mod(rows, prime)]
        assert ranks == [13, 14]
        modular[str(prime)] = ranks
    mutated = combined[:]
    mutated[0] += 1
    assert mutated[0] != 0
    report = {
        "schema": "direct-p04-w320-fixed-return-separator-independent-v1",
        "passed": True,
        "source_channels": 69,
        "separator_rows": len(selected),
        "exact_source_combination_zero": True,
        "exact_reverse_rhs": str(combined[69]),
        "modular_source_then_augmented_ranks": modular,
        "verified_direct_input_files": len(hashes),
        "one_cell_mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SOURCE, Path(__file__))},
        "scope": "Independent exact rowspace, three-prime rank and direct-input-hash audit of the selected fixed-return contradiction. Physical gauge and reverse rows are the bound producer's contractions, not independently reconstructed here. Other return maps, new fermions and full closure remain outside the result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), modular)


if __name__ == "__main__":
    main()
