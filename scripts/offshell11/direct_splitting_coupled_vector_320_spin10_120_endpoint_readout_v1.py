#!/usr/bin/env python3
"""Exact unit-Fock scalar readout on the two extreme-charge 120 source channels."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_unit_column_join_v1 as primary
import direct_splitting_coupled_vector_320_unit_column_independent_v1 as independent
import direct_splitting_coupled_vector_320_external_d5_roots_v1 as roots
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_f1_probe as fock
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_endpoint_readout_v1.json"
BLOCK = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_block_v1.json"
FILTER = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json"
SPECTRUM = ROOT / "results/fock_little_group_scalar_spectrum_v2/device.json"
EXTERNAL_ROOTS = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_external_d5_roots_v1.json"
EXTERNAL = (0, 1, 2, 3)
STATES = (27030, 38505)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def projected_source_column(projected, state, transport):
    output = defaultdict(int)
    for axis, matrix in enumerate(projected):
        for alpha in range(32):
            for beta in range(32):
                value = matrix[alpha, beta]
                if not value:
                    continue
                assert value.imag == 0 and value.real == int(value.real)
                step, target = primary.apply_d(beta, state, transport)
                if step:
                    output[(axis, alpha, target)] += int(value.real) * step
    return {key: value for key, value in output.items() if value}


def highest_source_terms():
    return [
        ((0, 1 + bits[0], 3 + bits[1], 5 + bits[2]),
         -1 if (bits[1] + bits[2]) & 1 else 1)
        for bits in itertools.product((0, 1), repeat=3)
    ]


def fock_weight(state: int) -> tuple[int, ...]:
    weight = [state.bit_count() - 8, 0, 0, 0, 0]
    for bit in range(16):
        if state >> bit & 1:
            for axis in range(4):
                weight[axis + 1] += (
                    1 if ((bit >> (3 - axis)) & 1) == 0 else -1
                )
    return tuple(weight)


def main() -> None:
    assert not OUT.exists()
    block = json.loads(BLOCK.read_text())
    filtered = json.loads(FILTER.read_text())
    spectrum = json.loads(SPECTRUM.read_text())
    assert block["passed"] and filtered["passed"] and spectrum["passed"]
    assert json.loads(EXTERNAL_ROOTS.read_text())["passed"]
    assert {
        channel["q"]: channel["dimension"]
        for channel in spectrum["channels"] if abs(channel["q"]) == 8
    } == {-8: 1, 8: 1}
    g, c, _ = scalar.frame()
    gamma = [g[0]]
    metric = [1]
    for axis in range(1, 6):
        gamma.extend((g[axis] + g[axis + 5], g[axis] - g[axis + 5]))
        metric.extend((1, -1))
    dual = [c @ matrix @ (-c) for matrix in gamma]
    b, unprojected = jet.matrices(gamma, c, metric, EXTERNAL)
    projected, _ = jet.project(unprojected, dual, metric)
    assert np.array_equal(b, independent.b_form(gamma, c, EXTERNAL))
    transport = cd.charge_dual()
    pbw = fock.load_pbw()
    # The signed eight-term orthonormal combination is eight times the
    # coefficient-basis form (0,1,7,8) in the null frame. Form
    # coefficients are dual, so their raising matrix is -R_transpose.
    chosen_null_form = (0, 1, 7, 8)
    all_forms = list(itertools.combinations(range(11), 4))
    for pair in roots.ROOT_PAIRS:
        vector_action = roots.vector_root(g[pair[0]] @ g[pair[1]], g)
        assert not any(
            chosen_null_form in roots.raise_form(source, vector_action)
            for source in all_forms
        )
    primal_mutant = roots.vector_root(g[3] @ g[9], g)
    assert roots.raise_form(chosen_null_form, primal_mutant)
    results = []
    highest_results = []
    for state in STATES:
        q = fock.charge(state)
        assert abs(q) == 8
        scalar_primary = primary.scalar_action(b, state, transport)
        scalar_independent = independent.direct_weyl(b, state, transport)
        assert scalar_primary == scalar_independent and scalar_primary
        numerator, image_primary = primary.full_image(scalar_primary, pbw)
        image_independent, inspected = independent.target_image(
            scalar_independent, pbw
        )
        assert image_primary == image_independent and image_primary
        assert all(abs(fock.charge(target)) == 6 for target in image_primary)
        source_320 = projected_source_column(projected, state, transport)
        assert source_320
        assert all(fock.charge(key[2]) == q - (1 if q > 0 else -1)
                   for key in source_320)
        results.append({
            "input_state": state,
            "input_charge": q,
            "L330_output": [[target, value]
                            for target, value in sorted(scalar_primary.items())],
            "full_Fhat_output": [[target, value]
                                 for target, value in sorted(image_primary.items())],
            "projected_320_output_keys": len(source_320),
            "unfiltered_numerator_output_keys": len(numerator),
            "independent_PBW_cells_inspected": inspected,
        })
        highest_scalar = defaultdict(int)
        highest_projected = defaultdict(int)
        for external, sign in highest_source_terms():
            local_b, local_unprojected = jet.matrices(gamma, c, metric, external)
            local_projected, _ = jet.project(local_unprojected, dual, metric)
            assert np.array_equal(
                local_b, independent.b_form(gamma, c, external)
            )
            direct = primary.scalar_action(local_b, state, transport)
            assert direct == independent.direct_weyl(
                local_b, state, transport
            )
            for key, value in direct.items():
                highest_scalar[key] += sign * value
            for key, value in projected_source_column(
                local_projected, state, transport
            ).items():
                highest_projected[key] += sign * value
        highest_scalar = {
            key: value for key, value in highest_scalar.items() if value
        }
        highest_projected = {
            key: value for key, value in highest_projected.items() if value
        }
        _, highest_image = primary.full_image(highest_scalar, pbw)
        independent_image, _ = independent.target_image(
            highest_scalar, pbw
        )
        assert highest_image == independent_image
        assert highest_image and all(
            fock_weight(target) == (2, 2, 2, 0, 0)
            for target in highest_image
        )
        assert len(highest_projected) == 34
        assert all(fock.charge(key[2]) == q - (1 if q > 0 else -1)
                   for key in highest_projected)
        highest_results.append({
            "input_state": state,
            "input_charge": q,
            "L330_output": [[key, value]
                            for key, value in sorted(highest_scalar.items())],
            "full_Fhat_output": [[key, value]
                                 for key, value in sorted(highest_image.items())],
            "projected_320_output_keys": len(highest_projected),
            "projected_320_first_eight_keys": [
                [axis, alpha, target, value]
                for (axis, alpha, target), value in
                sorted(highest_projected.items())[:8]
            ],
        })
    assert [len(row["full_Fhat_output"]) for row in results] == [16, 16]
    assert highest_results[0]["L330_output"] == [[27039, 8]]
    assert highest_results[1]["L330_output"] == [[38511, 8]]
    assert highest_results[0]["full_Fhat_output"] == [
        [27039, 460301377536000], [38511, -460301377536000]
    ]
    assert highest_results[1]["full_Fhat_output"] == [
        [27039, -460301377536000], [38511, 460301377536000]
    ]
    # Each extreme-charge Fock line is Spin10 trivial. The longitudinal
    # external three-form is irreducible 120, so one nonzero vector detects
    # a nonzero equivariant readout on each corresponding source channel.
    report = {
        "schema": "coupled-vector-320-spin10-120-endpoint-readout-v1",
        "passed": True,
        "momentum": "p=e0",
        "external_fourform_axes": list(EXTERNAL),
        "extreme_charge_results": results,
        "selected_output_doubled_D5_weight": [2, 2, 2, 0, 0],
        "source_null_form_coefficient_basis": list(chosen_null_form),
        "source_dual_D5_raising_checks": 5,
        "wrong_primal_form_variance_mutation_detected": True,
        "source_highest_weight_certified": True,
        "selected_eight_source_terms": [[list(ext), sign]
                                        for ext, sign in highest_source_terms()],
        "selected_eight_term_results": highest_results,
        "independent_Weyl_word_and_full_filter_replay": True,
        "direct_readout_nonzero_on_both_extreme_charge_120_channels": True,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (
                BLOCK, FILTER, SPECTRUM, EXTERNAL_ROOTS, cd.GAMMA, fock.PBW,
                Path(primary.__file__), Path(independent.__file__),
                Path(jet.__file__), Path(scalar.__file__),
                Path(fock.__file__), Path(cd.__file__), Path(__file__)
            )
        },
        "boundary": "Two exact highest-weight source columns give opposite nonzero entries in the target highest-weight line. Neither column belongs to the coupled kernel; the complete 14-by-15 constraint matrix and augmented rank remain unknown.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "receipt": str(OUT.relative_to(ROOT)),
        "sha256": sha(OUT),
        "image_keys": [len(row["full_Fhat_output"]) for row in results],
        "projected_keys": [row["projected_320_output_keys"] for row in results],
    }))


if __name__ == "__main__":
    main()
