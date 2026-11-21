#!/usr/bin/env python3
"""Factor the coupled Morita scalar basis into small Spin9 Clebsch problems."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_morita_lowtype_size_v1 as size
import direct_splitting_fourform330_d1_320_higher_character as char

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SIZE = BASE / "coupled_vector_320_morita_lowtype_size_v1.json"
OUT = BASE / "coupled_vector_320_morita_factorized_scalar_v1.json"
ZERO = size.ZERO


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weyl_dimension(highest: tuple[int, int, int, int]) -> int:
    rho = (7, 5, 3, 1)
    shifted = [highest[i] + rho[i] for i in range(4)]
    value = Fraction(1)
    for i in range(4):
        value *= Fraction(shifted[i], rho[i])
        for j in range(i + 1, 4):
            value *= Fraction(shifted[i] ** 2 - shifted[j] ** 2,
                              rho[i] ** 2 - rho[j] ** 2)
    assert value.denominator == 1
    return value.numerator


def decompose(weights: Counter, rho, weyl) -> dict[tuple[int, ...], int]:
    result = {}
    for highest in weights:
        if (highest[0] >= highest[1] >= highest[2] >= highest[3] >= 0
                and len({coordinate & 1 for coordinate in highest}) == 1):
            count = char.multiplicity(weights, rho, weyl, highest)
            assert count >= 0
            if count:
                result[highest] = count
    assert sum(m * weyl_dimension(label) for label, m in result.items()) == sum(weights.values())
    return result


def entries(decomposition: dict[tuple[int, ...], int]) -> list[list[int]]:
    return [[*label, count] for label, count in sorted(decomposition.items())]


def spinor_minuscule_pairings(
    radial: dict[tuple[int, ...], int], external: dict[tuple[int, ...], int],
    spin_weights: list[tuple[int, ...]],
) -> tuple[int, int]:
    total = 0
    matching = set()
    for mu, radial_count in radial.items():
        for nu in spin_weights:
            lam = tuple(mu[i] + nu[i] for i in range(4))
            if lam[0] >= lam[1] >= lam[2] >= lam[3] >= 0 and lam in external:
                total += radial_count * external[lam]
                matching.add((mu, lam))
    return total, len(matching)


def main() -> None:
    assert not OUT.exists()
    sized = json.loads(SIZE.read_text())
    assert sized["passed"]
    spin = list(itertools.product((-1, 1), repeat=4))
    vector = [ZERO] + [tuple(2 * sign if j == i else 0 for j in range(4))
                       for i in range(4) for sign in (-1, 1)]
    v, s = Counter(vector), Counter(spin)
    ext9 = size.exterior(vector, 4)
    source_ext = ext9[2] + ext9[3] + ext9[3] + ext9[4] + v + Counter({ZERO: 2})
    symmetric2 = Counter()
    for i, x in enumerate(vector):
        for y in vector[i:]:
            symmetric2[tuple(x[j] + y[j] for j in range(4))] += 1
    symmetric2[ZERO] -= 1
    physical_even = +symmetric2 + ext9[3]
    physical_odd = size.convolution(v, s) - s
    target_ext = s + s
    nine_spin = size.convolution(v, s)
    target_ext.update(nine_spin)
    target_ext.update(nine_spin)
    factors = {
        "source_external_physical_even": size.convolution(source_ext, physical_even),
        "source_external_physical_odd": size.convolution(source_ext, physical_odd),
        "target_external_physical_even": size.convolution(target_ext, physical_even),
        "target_external_physical_odd": size.convolution(target_ext, physical_odd),
    }
    rho, weyl = char.weyl_signed_rho()
    decomposed = {key: decompose(weights, rho, weyl)
                  for key, weights in factors.items()}
    radical = size.exterior(spin, 16)
    radical_decomposed = [decompose(weights, rho, weyl) for weights in radical]
    assert all(max(d.values()) == 1 for d in radical_decomposed)
    rows = []
    for k, radial in enumerate(radical_decomposed):
        source_key = "source_external_physical_even" if k % 2 == 0 else "source_external_physical_odd"
        target_key = "target_external_physical_odd" if k % 2 == 0 else "target_external_physical_even"
        source = decomposed[source_key]
        target = decomposed[target_key]
        scalar_source = sum(source.get(irrep, 0) * count for irrep, count in radial.items())
        scalar_target = sum(target.get(irrep, 0) * count for irrep, count in radial.items())
        odd_source_key = "source_external_physical_odd" if k % 2 == 0 else "source_external_physical_even"
        odd_target_key = "target_external_physical_even" if k % 2 == 0 else "target_external_physical_odd"
        odd_source, odd_source_pairs = spinor_minuscule_pairings(
            radial, decomposed[odd_source_key], spin)
        odd_target, odd_target_pairs = spinor_minuscule_pairings(
            radial, decomposed[odd_target_key], spin)
        expected = sized["by_radical_degree"][k]
        assert scalar_source == expected["source_even_scalar"]
        assert scalar_target == expected["target_for_source_even_scalar"]
        assert odd_source == expected["source_odd_16"]
        assert odd_target == expected["target_for_source_odd_16"]
        rows.append({
            "radical_degree": k,
            "radical_irreps": entries(radial),
            "radical_irrep_count": len(radial),
            "radical_max_weight_space": max(radical[k].values()),
            "source_matching_irreps": sum(irrep in source for irrep in radial),
            "target_matching_irreps": sum(irrep in target for irrep in radial),
            "scalar_source_channels": scalar_source,
            "scalar_target_channels": scalar_target,
            "odd16_source_channels": odd_source,
            "odd16_target_channels": odd_target,
            "odd16_source_irrep_pairs": odd_source_pairs,
            "odd16_target_irrep_pairs": odd_target_pairs,
        })
    report = {
        "schema": "coupled-vector-320-morita-factorized-scalar-v1",
        "passed": True,
        "factor_decompositions": {key: entries(value)
                                  for key, value in decomposed.items()},
        "factor_irrep_counts": {key: len(value) for key, value in decomposed.items()},
        "factor_max_weight_space": {key: max(value.values())
                                    for key, value in factors.items()},
        "by_radical_degree": rows,
        "radical_multiplicity_free_all_degrees": True,
        "source_scalar_total": sum(row["scalar_source_channels"] for row in rows),
        "target_scalar_total": sum(row["scalar_target_channels"] for row in rows),
        "source_odd16_total": sum(row["odd16_source_channels"] for row in rows),
        "target_odd16_total": sum(row["odd16_target_channels"] for row in rows),
        "spinor16_minuscule_pairing_rule_checked_by_all_17_grade_counts": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SIZE, Path(size.__file__), Path(char.__file__), Path(__file__))},
        "boundary": "Exact factorized character and Weyl-dimension completeness audit only. Highest-weight vectors, Clebsch pairings, coupled operator entries, integral pivots, and physical-head maps are not constructed.",
    }
    assert (report["source_scalar_total"], report["target_scalar_total"]) == (393, 496)
    assert (report["source_odd16_total"], report["target_odd16_total"]) == (2040, 2560)
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "factor_irrep_counts": report["factor_irrep_counts"],
                      "max_radical_irreps": max(row["radical_irrep_count"] for row in rows),
                      "max_radical_weight_space": max(row["radical_max_weight_space"] for row in rows)}))


if __name__ == "__main__":
    main()
