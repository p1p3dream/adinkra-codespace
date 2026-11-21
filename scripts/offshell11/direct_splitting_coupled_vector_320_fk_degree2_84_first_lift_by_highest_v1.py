#!/usr/bin/env python3
"""Representation-complete first-lift identity for both degree-two 84 leaders."""

import collections
import gzip
import hashlib
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
import p06_grade24_h3_type768_highest_gate as spin

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PAYLOAD = BASE / "coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json.gz"
BASIS = BASE / "coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1.json"
PREIMAGE = BASE / "coupled_vector_320_fk_degree2_84_preimage_v1.json"
RADICAL = BASE / "coupled_vector_320_radical_highest_k3_v1.json"
SOURCE = BASE / "coupled_vector_320_odd_factor_degree3_highest_v1.json"
FACTORS = BASE / "coupled_vector_320_fk_degree3_factor_block_v1.json"
LEADERS = BASE / "coupled_vector_320_fk_n0_third_lift_affine_obstruction_v1.json"
COVARIANCE = BASE / "coupled_vector_320_fk_128_even_covariance_v1.json"
RADICAL_FRAME = BASE / "coupled_vector_320_fk_radical_charge_split_v1.json"
OUT = BASE / "coupled_vector_320_fk_degree2_84_first_lift_by_highest_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    basis = json.loads(BASIS.read_text())
    assert basis["passed"] and sha(PAYLOAD) == basis["payload_sha256"]
    raw = gzip.decompress(PAYLOAD.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == basis["uncompressed_payload_sha256"]
    payload = json.loads(raw)
    preimage = json.loads(PREIMAGE.read_text())["cases"]
    radical = json.loads(RADICAL.read_text())["irreps"]
    source = json.loads(SOURCE.read_text())["source"]
    factors = json.loads(FACTORS.read_text())["blocks"]
    leaders = json.loads(LEADERS.read_text())["cases"][2:]
    assert json.loads(COVARIANCE.read_text())["passed"]
    assert json.loads(RADICAL_FRAME.read_text())["passed"]
    phase, _ = spin.phase_adapter(spin.read_gamma())
    expected = [[2688, 5376], [5376, 5376]]
    cases = []
    for case_index in range(2):
        assert (payload["cases"][case_index]["leading_case"] ==
                basis["cases"][case_index]["leading_case"] ==
                preimage[case_index]["leading_case"] ==
                leaders[case_index]["name"])
        channels = []
        for block in range(2):
            primitive = payload["cases"][case_index]["blocks"][block]["primitive_coefficients"]
            summary = basis["cases"][case_index]["blocks"][block]
            channel = preimage[case_index]["channels"][block]
            highest = radical[block]["basis_support"]
            source_highest = source[block]["basis"]
            factor = factors[block]
            target = leaders[case_index]["highest_projection_coordinates"][block]
            assert channel["target_highest_coordinates"] == target
            assert len(primitive) == summary["scalar_support"]
            ell = {tuple(sorted(15 - a for a in indices)):
                   -value * math.prod(phase[a] for a in indices)
                   for indices, value in highest}
            contraction = collections.defaultdict(int)
            for kind, axes, vector, spinor, radical_triple, value in primitive:
                contraction[(kind, tuple(axes), vector, spinor)] += (
                    value * ell.get(tuple(radical_triple), 0))
            contraction = {key: value for key, value in contraction.items() if value}
            denominator = summary["invariant_pairing_denominator"]
            seed = collections.defaultdict(int)
            for coefficient, line in zip(channel["source_highest_numerator"],
                                         source_highest):
                for kind, axes, vector, spinor, value in line:
                    seed[(kind, tuple(axes), vector, spinor)] += (
                        denominator * coefficient * value)
            seed = {key: value for key, value in seed.items() if value}
            assert contraction == seed
            matrix = [[imag for real, imag in row]
                      for row in factor["coefficient_numerators"]]
            assert all(real == 0 for row in factor["coefficient_numerators"]
                       for real, _ in row)
            scale = channel["source_highest_denominator"]
            assert all(sum(a * x for a, x in zip(row,
                       channel["source_highest_numerator"])) ==
                       scale * factor["coefficient_denominator"] * y
                       for row, y in zip(matrix, target))
            coefficient_denominator = 2 * denominator * scale
            assert coefficient_denominator == expected[case_index][block]
            # Leader source numerator /128 and degree-three source numerator
            # /64. The primitive source highest contraction is d*scale times
            # the factor preimage. Thus (i/(2*d*scale)) cancels every
            # highest coordinate exactly.
            assert all(Fraction(y, 128) -
                       Fraction(denominator * scale * y,
                                coefficient_denominator * 64) == 0
                       for y in target)
            channels.append({
                "weight_doubled": factor["weight_doubled"],
                "source_scalar_support": len(primitive),
                "highest_contraction_nonzero_terms": len(contraction),
                "highest_contraction_equals_scaled_source_seed": True,
                "target_highest_coordinates": target,
                "degree3_source_coefficient": f"i/{coefficient_denominator}",
                "highest_residual_after_correction_nonzero": 0,
            })
        cases.append({"leading_case": leaders[case_index]["name"],
                      "channels": channels})
    report = {
        "schema": "coupled-vector-320-fk-degree2-84-first-lift-by-highest-v1",
        "passed": True,
        "cases": cases,
        "proof_method": "Both source correction vectors are invariant, the coupled map is Spin9-equivariant, and radical degree three is exactly the multiplicity-free 128 plus 432. The invariant target is therefore determined by its two highest contractions. Exact contractions and factor matrices give zero in both types.",
        "raw_ambient_cell_replay": False,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PAYLOAD, BASIS, PREIMAGE, RADICAL, SOURCE, FACTORS,
                         LEADERS, COVARIANCE, RADICAL_FRAME,
                          Path(spin.__file__), Path(__file__))},
        "boundary": "Representation-complete first special-fibre lift for each of the two degree-two 84 leaders. This is an exact highest-contraction and covariance proof, not an independent raw-ambient-cell replay. Degree-four continuation, regular-DVR lift, physical readout, and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "coefficients": expected}))


if __name__ == "__main__":
    main()
