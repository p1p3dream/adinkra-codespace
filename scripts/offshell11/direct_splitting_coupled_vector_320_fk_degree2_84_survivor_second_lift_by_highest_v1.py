#!/usr/bin/env python3
"""Representation-complete second lift of the surviving degree-two 84 line."""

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
PAYLOAD = BASE / "coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json.gz"
BASIS = BASE / "coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1.json"
PREIMAGE = BASE / "coupled_vector_320_fk_degree2_84_survivor_grade4_preimage_v1.json"
RADICAL = BASE / "coupled_vector_320_radical_highest_k4_v1.json"
SOURCE = BASE / "coupled_vector_320_even_factor_degree4_highest_v1.json"
FACTORS = BASE / "coupled_vector_320_fk_degree4_factor_block_v1.json"
COVARIANCE = BASE / "coupled_vector_320_fk_even_128_covariance_v1.json"
RADICAL_FRAME = BASE / "coupled_vector_320_fk_radical_charge_split_v1.json"
OUT = BASE / "coupled_vector_320_fk_degree2_84_survivor_second_lift_by_highest_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    basis = json.loads(BASIS.read_text())
    assert basis["passed"] and sha(PAYLOAD) == basis["payload_sha256"]
    raw = gzip.decompress(PAYLOAD.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == basis["uncompressed_payload_sha256"]
    payload = json.loads(raw)
    preimage = json.loads(PREIMAGE.read_text())["channels"]
    radical = json.loads(RADICAL.read_text())["irreps"]
    source = json.loads(SOURCE.read_text())["source"]
    factors = json.loads(FACTORS.read_text())["blocks"]
    assert json.loads(COVARIANCE.read_text())["passed"]
    assert json.loads(RADICAL_FRAME.read_text())["passed"]
    assert len(radical) == len(factors) == 5
    phase, _ = spin.phase_adapter(spin.read_gamma())
    channels = []
    payload_index = 0
    for block, factor in enumerate(factors):
        channel = preimage[block]
        target = channel["target_highest_residual"]
        if not any(channel["source_highest_numerator"]):
            assert all(x == 0 for x in target)
            channels.append({"weight_doubled": factor["weight_doubled"],
                             "zero_residual_without_correction": True})
            continue
        summary = basis["blocks"][payload_index]
        primitive = payload["blocks"][payload_index]["primitive_coefficients"]
        payload_index += 1
        assert summary["weight_doubled"] == factor["weight_doubled"]
        assert len(primitive) == summary["scalar_support"]
        seed_index = summary["source_highest_basis_index"]
        numerator = channel["source_highest_numerator"][seed_index]
        denominator = summary["invariant_pairing_denominator"]
        common = summary["primitive_gcd"]
        assert common == 1 and numerator != 0
        ell = {tuple(sorted(15 - a for a in indices)):
               value * math.prod(phase[a] for a in indices)
               for indices, value in radical[block]["basis_support"]}
        contraction = collections.defaultdict(int)
        for kind, axes, physical_kind, physical_axes, radical_axes, value in primitive:
            contraction[(kind, tuple(axes), physical_kind,
                         tuple(physical_axes))] += value * ell.get(tuple(radical_axes), 0)
        contraction = {key: value for key, value in contraction.items() if value}
        seed = collections.defaultdict(int)
        for kind, axes, physical_kind, physical_axes, value in (
                source[block]["basis"][seed_index]):
            seed[(kind, tuple(axes), physical_kind,
                  tuple(physical_axes))] += denominator * value
        seed = {key: value for key, value in seed.items() if value}
        assert contraction == seed
        matrix = [[imag for real, imag in row]
                  for row in factor["coefficient_numerators"]]
        assert factor["coefficient_denominator"] == 1
        assert all(real == 0 for row in factor["coefficient_numerators"]
                   for real, _ in row)
        assert all(sum(a * x for a, x in zip(row,
                   channel["source_highest_numerator"])) == -64 * y
                   for row, y in zip(matrix, target))
        coefficient = Fraction(numerator, denominator * 172032)
        # The grade-three source numerator has denominator 64 and carries
        # i/5376. The grade-four source numerator has denominator 128.
        # After the highest contraction, its active image is
        # i*d*A_imag[:,seed_index]. The preimage identity makes the
        # normalized sum vanish in every coordinate.
        assert all(Fraction(y, 5376 * 64) -
                   coefficient * Fraction(denominator * 64 * y,
                                          numerator * 128) == 0
                   for y in target)
        channels.append({
            "weight_doubled": factor["weight_doubled"],
            "source_scalar_support": len(primitive),
            "highest_contraction_nonzero_terms": len(contraction),
            "highest_contraction_equals_scaled_source_seed": True,
            "source_coefficient": str(coefficient),
            "target_highest_residual": target,
            "highest_residual_after_correction_nonzero": 0,
        })
    assert payload_index == 4
    report = {
        "schema": "coupled-vector-320-fk-degree2-84-survivor-second-lift-by-highest-v1",
        "passed": True,
        "leading_combination": [4, -21],
        "degree3_homogeneous_shifts_used": [0, 0],
        "channels": channels,
        "proof_method": "All four source correction tensors are invariant and their radical highest contractions are exact. The coupled map is Spin9-equivariant, and radical degree four decomposes into precisely the five listed multiplicity-free types. Zero highest residual in each type determines zero in the full invariant target.",
        "raw_ambient_cell_replay": False,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PAYLOAD, BASIS, PREIMAGE, RADICAL, SOURCE, FACTORS,
                          COVARIANCE, RADICAL_FRAME, Path(spin.__file__),
                          Path(__file__))},
        "boundary": "Representation-complete second special-fibre lift for the unique degree-two 84 leading combination. This is an exact highest-contraction and covariance proof, not an independent raw-ambient-cell replay. Degree-five continuation, regular-DVR lift, physical readout, and irreducibility remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "coefficients": [x.get("source_coefficient") for x in channels]}))


if __name__ == "__main__":
    main()
