#!/usr/bin/env python3
"""Exact Spin9 sizes of the complete coupled Morita low-type source blocks."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import direct_splitting_fourform330_d1_320_higher_character as char

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_morita_lowtype_size_v1.json"
ZERO = (0, 0, 0, 0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def convolution(first: Counter, second: Counter) -> Counter:
    out = Counter()
    for x, a in first.items():
        for y, b in second.items():
            out[tuple(x[i] + y[i] for i in range(4))] += a * b
    return +out


def exterior(weights: list[tuple[int, ...]], limit: int) -> list[Counter]:
    out = [Counter() for _ in range(limit + 1)]
    out[0][ZERO] = 1
    for weight in weights:
        for degree in range(limit, 0, -1):
            for old, count in list(out[degree - 1].items()):
                out[degree][tuple(old[i] + weight[i] for i in range(4))] += count
    return out


def counts(weights: Counter, rho, weyl) -> dict[str, int]:
    return {
        "dimension": sum(weights.values()),
        "weight_support": len(weights),
        "scalar": char.multiplicity(weights, rho, weyl, ZERO),
        "spinor16": char.multiplicity(weights, rho, weyl, (1, 1, 1, 1)),
    }


def main() -> None:
    assert not OUT.exists()
    spin = list(itertools.product((-1, 1), repeat=4))
    vector = [ZERO] + [tuple(2 * sign if j == i else 0 for j in range(4))
                       for i in range(4) for sign in (-1, 1)]
    spin_char = Counter(spin)
    vector_char = Counter(vector)
    ext9 = exterior(vector, 4)
    form4_decomposed = ext9[2] + ext9[3] + ext9[3] + ext9[4]
    form4_direct = exterior(vector + [ZERO, ZERO], 4)[4]
    assert form4_direct == form4_decomposed
    assert sum(form4_direct.values()) == 330
    ext_source = form4_direct + vector_char + Counter({ZERO: 2})
    assert sum(ext_source.values()) == 341
    # W320=(11 tensor 32)-32=2*16+2*(9 tensor 16).
    ext_target = spin_char + spin_char
    nine_spin = convolution(vector_char, spin_char)
    ext_target.update(nine_spin)
    ext_target.update(nine_spin)
    direct_target = convolution(vector_char + Counter({ZERO: 2}),
                                spin_char + spin_char)
    direct_target.subtract(spin_char + spin_char)
    assert ext_target == +direct_target and sum(ext_target.values()) == 320

    symmetric2 = Counter()
    for i, x in enumerate(vector):
        for y in vector[i:]:
            symmetric2[tuple(x[j] + y[j] for j in range(4))] += 1
    symmetric2[ZERO] -= 1  # traceless symmetric 44
    physical_even = +symmetric2 + ext9[3]
    physical_odd = nine_spin - spin_char  # gamma-traceless 128
    assert sum(physical_even.values()) == 128
    assert sum(physical_odd.values()) == 128
    radical = exterior(spin, 16)
    radical_even = Counter()
    radical_odd = Counter()
    for degree, component in enumerate(radical):
        (radical_odd if degree & 1 else radical_even).update(component)
    assert sum(radical_even.values()) == sum(radical_odd.values()) == 32768
    # The active Morita multiplicity is (44+84|128) tensor End(S_rad),
    # with End(S_rad) carrying the exterior character of the spinor 16.
    k_even = convolution(physical_even, radical_even) + convolution(physical_odd, radical_odd)
    k_odd = convolution(physical_even, radical_odd) + convolution(physical_odd, radical_even)
    assert sum(k_even.values()) == sum(k_odd.values()) == 8388608
    source_even = convolution(ext_source, k_even)
    source_odd = convolution(ext_source, k_odd)
    # The external W320 spinor has odd intrinsic parity, so the source-even
    # constraint block lands in the target with odd Morita parity.
    target_for_source_even = convolution(ext_target, k_odd)
    target_for_source_odd = convolution(ext_target, k_even)
    rho, weyl = char.weyl_signed_rho()
    scalar_by_external_channels = (
        char.multiplicity(k_even, rho, weyl, (2, 2, 0, 0)) +
        2 * char.multiplicity(k_even, rho, weyl, (2, 2, 2, 0)) +
        char.multiplicity(k_even, rho, weyl, (2, 2, 2, 2)) +
        2 * char.multiplicity(k_even, rho, weyl, ZERO) +
        char.multiplicity(k_even, rho, weyl, (2, 0, 0, 0)))
    scalar_target_by_external_channels = (
        4 * char.multiplicity(k_odd, rho, weyl, (1, 1, 1, 1)) +
        2 * char.multiplicity(k_odd, rho, weyl, (3, 1, 1, 1)))
    assert scalar_by_external_channels == char.multiplicity(source_even, rho, weyl, ZERO)
    assert scalar_target_by_external_channels == char.multiplicity(
        target_for_source_even, rho, weyl, ZERO)
    by_radical_degree = []
    for degree, component in enumerate(radical):
        physical_same = physical_even if degree % 2 == 0 else physical_odd
        physical_opposite = physical_odd if degree % 2 == 0 else physical_even
        even_piece = convolution(physical_same, component)
        odd_piece = convolution(physical_opposite, component)
        source_even_piece = convolution(ext_source, even_piece)
        target_even_piece = convolution(ext_target, odd_piece)
        source_odd_piece = convolution(ext_source, odd_piece)
        target_odd_piece = convolution(ext_target, even_piece)
        by_radical_degree.append({
            "radical_degree": degree,
            "source_even_scalar": char.multiplicity(
                source_even_piece, rho, weyl, ZERO),
            "target_for_source_even_scalar": char.multiplicity(
                target_even_piece, rho, weyl, ZERO),
            "source_odd_16": char.multiplicity(
                source_odd_piece, rho, weyl, (1, 1, 1, 1)),
            "target_for_source_odd_16": char.multiplicity(
                target_odd_piece, rho, weyl, (1, 1, 1, 1)),
            "source_even_weight_zero": source_even_piece[ZERO],
            "target_for_source_even_weight_zero": target_even_piece[ZERO],
            "source_odd_weight_spinor16": source_odd_piece[(1, 1, 1, 1)],
            "target_for_source_odd_weight_spinor16": target_odd_piece[(1, 1, 1, 1)],
        })
    report = {
        "schema": "coupled-vector-320-morita-lowtype-size-v1",
        "passed": True,
        "source_even": counts(source_even, rho, weyl),
        "source_odd": counts(source_odd, rho, weyl),
        "target_for_source_even": counts(target_for_source_even, rho, weyl),
        "target_for_source_odd": counts(target_for_source_odd, rho, weyl),
        "by_radical_degree": by_radical_degree,
        "external_form_character_decomposition_checked": "330=126+84+84+36",
        "external_target_character_decomposition_checked": "320=2*16+2*(9*16)",
        "source_scalar_independent_external_channel_sum": scalar_by_external_channels,
        "target_scalar_independent_external_channel_sum": scalar_target_by_external_channels,
        "active_morita_character": "(44+84|128) tensor exterior(16)",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (Path(char.__file__), Path(__file__))},
        "boundary": "Complete Spin9 character sizes only. No coupled matrix entries, integral rank, Smith valuation, Q map, null rotation, or physical-head conclusion. The raw isotypic blocks still require the active-Morita and radial-filtered operator construction before any determinant computation.",
    }
    assert report["source_even"]["dimension"] == 341 * 8388608
    assert report["target_for_source_even"]["dimension"] == 320 * 8388608
    assert sum(row["source_even_scalar"] for row in by_radical_degree) == report["source_even"]["scalar"]
    assert sum(row["target_for_source_even_scalar"] for row in by_radical_degree) == report["target_for_source_even"]["scalar"]
    assert sum(row["source_odd_16"] for row in by_radical_degree) == report["source_odd"]["spinor16"]
    assert sum(row["target_for_source_odd_16"] for row in by_radical_degree) == report["target_for_source_odd"]["spinor16"]
    assert all(by_radical_degree[k][label] == by_radical_degree[16 - k][label]
               for k in range(17)
               for label in ("source_even_scalar", "target_for_source_even_scalar",
                             "source_odd_16", "target_for_source_odd_16"))
    def band_cells(source_key: str, target_key: str) -> int:
        return sum(by_radical_degree[k][source_key] *
                   sum(by_radical_degree[j][target_key]
                       for j in range(max(0, k - 1), min(16, k + 1) + 1))
                   for k in range(17))
    scalar_band = band_cells("source_even_scalar", "target_for_source_even_scalar")
    odd_band = band_cells("source_odd_16", "target_for_source_odd_16")
    assert (scalar_band, odd_band) == (46888, 1324184)
    report["one_D_radical_band_candidate_cells"] = {
        "scalar": scalar_band,
        "odd16": odd_band,
        "allowed_target_degree_relative_to_source": [-1, 0, 1],
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "source_even_scalar": report["source_even"]["scalar"],
                      "target_even_scalar": report["target_for_source_even"]["scalar"],
                      "source_odd_16": report["source_odd"]["spinor16"],
                      "target_odd_16": report["target_for_source_odd"]["spinor16"]}))


if __name__ == "__main__":
    main()
