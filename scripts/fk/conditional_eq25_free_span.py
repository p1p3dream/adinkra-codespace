#!/usr/bin/env python3
"""Exact Q(i) span screen for scalar and derivative Lorentz Eq25 coordinates."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
import hashlib
import json

from eq40_nonzero_h_canary import ROOT, LAYOUT, SOURCE, coefficient, metric, permutation, product

FRAME_PATH = ROOT / "results/physical_curvature_antisymmetric_ddh_eq25_v2.json"
BASIS_PATH = ROOT / "results/fk_eq40_20261031/eq25-free-frame-basis.json"
OUTPUT = ROOT / "results/fk_eq40_20261031/conditional-eq25-free-span.json"
ZERO = Fraction(0)


def axpy(target, source, scalar):
    for index, value in source.items():
        changed = target.get(index, ZERO) + scalar * value
        if changed:
            target[index] = changed
        else:
            target.pop(index, None)


class ColumnEchelon:
    def __init__(self):
        self.basis = []

    def insert(self, column, label):
        vector = {key: Fraction(value) for key, value in column.items() if value}
        representation = {label: Fraction(1)}
        for pivot, basis_vector, basis_representation in self.basis:
            factor = vector.get(pivot, ZERO)
            if factor:
                axpy(vector, basis_vector, -factor)
                axpy(representation, basis_representation, -factor)
        if not vector:
            return False
        pivot = min(vector)
        scale = vector[pivot]
        self.basis.append((
            pivot,
            {key: value / scale for key, value in vector.items()},
            {key: value / scale for key, value in representation.items()},
        ))
        return True

    def solve(self, target):
        residual = {key: Fraction(value) for key, value in target.items() if value}
        representation = {}
        for pivot, basis_vector, basis_representation in self.basis:
            factor = residual.get(pivot, ZERO)
            if factor:
                axpy(residual, basis_vector, -factor)
                axpy(representation, basis_representation, factor)
        return representation, residual

    @property
    def rank(self):
        return len(self.basis)


def serialized_qi(real, imaginary):
    return {"real": str(real), "imaginary": str(imaginary)}


def gamma_pair_lower(gamma, a, b):
    sign = metric(a) * metric(b)
    if a > b:
        a, b = b, a
        sign = -sign
    return [(row, sign * entry_sign) for row, entry_sign in product(gamma[a], gamma[b])]


def curl(form, momentum):
    output = {}
    for axes in combinations(range(11), 4):
        value = ZERO
        for slot, axis in enumerate(axes):
            if axis == momentum:
                value += (-1) ** slot * form.get(axes[:slot] + axes[slot + 1:], ZERO)
        if value:
            output[axes] = value
    return output


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
        charge = permutation(stream.read(1024))
    source = json.loads(FRAME_PATH.read_text())
    basis = json.loads(BASIS_PATH.read_text())
    assert source["schema"] == "off11-antisymmetric-ddh-eq25-v2"
    assert source["gamma_trace_residual_cells"] == source["antisymmetric_perturbation_residual_cells"] == 0
    assert basis["schema"] == "fk-eq25-free-scalar-twoform-frame-basis-v1"
    assert len(basis["columns"]) == 1792
    masks = sorted(sum(1 << axis for axis in axes) for axes in combinations(range(11), 3))
    form_index = {mask: index for index, mask in enumerate(masks)}
    p40 = {entry["index"]: Fraction(*entry["real"]) for entry in source["d_psi_three_entries"]}
    assert all(entry["imaginary"] == [0, 1] for entry in source["d_psi_three_entries"])
    frame = {entry["index"]: (Fraction(*entry["real"]), Fraction(*entry["imaginary"]))
             for entry in source["full_frame_entries"]}

    triples = list(combinations(range(11), 3))
    potential_rows = {}
    left_potentials = {}
    for epsilon in (0, 16):
        potential_rows[epsilon] = {}
        left_potentials[epsilon] = {}
        for axes in triples:
            a, b, c = axes
            row = {}
            for x, y, vector in ((a, b, c), (b, c, a), (c, a, b)):
                action = product(charge, gamma_pair_lower(gamma, x, y))
                for spinor in range(32):
                    entry = coefficient(action, epsilon, spinor)
                    if entry:
                        coordinate = vector * 32 + spinor
                        row[coordinate] = row.get(coordinate, 0) + entry
            potential_rows[epsilon][axes] = {key: value for key, value in row.items() if value}
            left_value = p40.get(epsilon * 165 + form_index[sum(1 << axis for axis in axes)], ZERO)
            if left_value:
                left_potentials[epsilon][axes] = left_value

    rank_receipts = []
    shared_solution = None
    for momenta in ((0,), (2,), (0, 2)):
        rows = []
        targets = []
        for epsilon in (0, 16):
            for axes in triples:
                # Kernel of each wedge p contains precisely triples containing p.
                if all(axis in axes for axis in momenta):
                    continue
                rows.append(potential_rows[epsilon][axes])
                targets.append(48 * left_potentials[epsilon].get(axes, ZERO))
        columns = [dict() for _ in range(352)]
        for row_index, row in enumerate(rows):
            for coordinate, value in row.items():
                columns[coordinate][row_index] = value
        echelon = ColumnEchelon()
        for coordinate, column in enumerate(columns):
            echelon.insert(column, coordinate)
        witness, residual = echelon.solve({index: value for index, value in enumerate(targets) if value})
        assert not residual
        assert all(sum(row.get(coordinate, 0) * value for coordinate, value in witness.items()) == target
                   for row, target in zip(rows, targets))
        rank_receipts.append({
            "momenta": list(momenta),
            "potential_coordinates_after_wedge_kernel": len(rows),
            "exact_rank": echelon.rank,
            "exact_augmented_rank": echelon.rank,
            "span_hit_at_c_one": True,
        })
        if momenta == (0, 2):
            shared_solution = {coordinate: value / 48 for coordinate, value in witness.items()}
    assert shared_solution is not None
    assert shared_solution

    # Eq25 p=2 columns are i/32 times an integer frame matrix. Prove exact
    # surjectivity and construct a sparse Q(i) coordinate vector.
    p2_echelon = ColumnEchelon()
    p2_columns = {}
    for column in basis["columns"]:
        if column["kind"] != "d_psi_two":
            continue
        local = column["local_coordinate"]
        vector = {}
        for entry in column["response"]:
            assert entry["real"] == [0, 1]
            scaled = 32 * Fraction(*entry["imaginary"])
            assert scaled.denominator == 1
            vector[entry["index"]] = scaled
        p2_columns[local] = vector
        p2_echelon.insert(vector, local)
    assert len(p2_columns) == 1760
    assert p2_echelon.rank == 352

    target_real = {}
    target_imaginary = {}
    for coordinate in range(352):
        desired = shared_solution.get(coordinate, ZERO)
        baseline_real, baseline_imaginary = frame.get(coordinate, (ZERO, ZERO))
        # (i/32) M (q_real+i q_imag) = desired - baseline.
        if baseline_imaginary:
            target_real[coordinate] = -32 * baseline_imaginary
        if desired != baseline_real:
            target_imaginary[coordinate] = -32 * (desired - baseline_real)
    p2_real, residual_real = p2_echelon.solve(target_real)
    p2_imaginary, residual_imaginary = p2_echelon.solve(target_imaginary)
    assert not residual_real and not residual_imaginary
    p2_coordinates = {}
    for local in sorted(set(p2_real) | set(p2_imaginary)):
        real, imaginary = p2_real.get(local, ZERO), p2_imaginary.get(local, ZERO)
        if real or imaginary:
            p2_coordinates[local] = (real, imaginary)
    assert p2_coordinates

    corrected = dict(frame)
    for local, (real, imaginary) in p2_coordinates.items():
        for coordinate, value in p2_columns[local].items():
            old_real, old_imaginary = corrected.get(coordinate, (ZERO, ZERO))
            changed = (old_real - value * imaginary / 32,
                       old_imaginary + value * real / 32)
            if changed == (ZERO, ZERO):
                corrected.pop(coordinate, None)
            else:
                corrected[coordinate] = changed
    assert corrected == {coordinate: (value, ZERO) for coordinate, value in shared_solution.items()}

    curl_checks = []
    for momentum in (0, 2):
        for epsilon in (0, 16):
            right_potential = {
                axes: sum(value * corrected.get(coordinate, (ZERO, ZERO))[0]
                          for coordinate, value in potential_rows[epsilon][axes].items())
                for axes in triples
            }
            right_imaginary = {
                axes: sum(value * corrected.get(coordinate, (ZERO, ZERO))[1]
                          for coordinate, value in potential_rows[epsilon][axes].items())
                for axes in triples
            }
            assert not any(right_imaginary.values())
            left_curl = curl(left_potentials[epsilon], momentum)
            right_curl = curl(right_potential, momentum)
            assert left_curl == right_curl
            curl_checks.append({
                "momentum_axis": momentum,
                "epsilon_spinor": epsilon,
                "fourform_cells_checked": 330,
                "nonzero_curl_cells": len(left_curl),
                "exact_residual_cells": 0,
            })
    # A fixed +1 change to one real p=2 witness coefficient must break the
    # previously checked curl equations. Do not re-fit the other coordinates.
    mutation = None
    for local in sorted(p2_coordinates):
        delta_frame = {coordinate: Fraction(value, 32)
                       for coordinate, value in p2_columns[local].items()}
        residual_cells = 0
        for momentum in (0, 2):
            for epsilon in (0, 16):
                delta_potential = {
                    axes: sum(value * delta_frame.get(coordinate, ZERO)
                              for coordinate, value in potential_rows[epsilon][axes].items())
                    for axes in triples
                }
                residual_cells += len(curl(delta_potential, momentum))
        if residual_cells:
            mutation = {"local_coordinate": local, "plus_one_real_coefficient_residual_cells": residual_cells}
            break
    assert mutation is not None
    receipt = {
        "schema": "fk-conditional-eq25-free-span-v1",
        "boundary": "Conditional Q(i) coordinate span on one gamma-traceless antisymmetric jet; scalar and derivative Lorentz coordinates are independent formal inputs. The p=2 coordinates are gauge image, not physical auxiliary fields. A shared coefficient vector across momenta is an extra constant-section ansatz, not a source-fixed universal local operator.",
        "hypotheses": ["A3=c*P40", "psi=Eq25 frame plus free D Psi and p=2 derivative Lorentz coordinates"],
        "charge_and_gamma_convention": "bar epsilon=epsilon^T C_I; lower Gamma_ab; weighted 3*antisym=cyclic sum; d=p wedge",
        "frame_receipt_sha256": hashlib.sha256(FRAME_PATH.read_bytes()).hexdigest(),
        "basis_receipt_sha256": hashlib.sha256(BASIS_PATH.read_bytes()).hexdigest(),
        "clifford_payload_sha256": LAYOUT["sha256"],
        "scalar_columns_exported": 32,
        "p2_gauge_columns_exported": 1760,
        "p2_frame_exact_rank": p2_echelon.rank,
        "nonzero_common_c": "1",
        "scalar_coordinates_used": 0,
        "p2_coordinates_used": len(p2_coordinates),
        "p2_coordinate_witness": [
            {"local_coordinate": local, **serialized_qi(real, imaginary)}
            for local, (real, imaginary) in p2_coordinates.items()
        ],
        "corrected_frame_witness": [
            {"index": coordinate, **serialized_qi(real, ZERO)}
            for coordinate, real in sorted(shared_solution.items())
        ],
        "per_momentum_and_shared_exact_rank": rank_receipts,
        "curl_checks": curl_checks,
        "fixed_coefficient_mutation": mutation,
        "bounded_span_hit": True,
        "physical_bridge_proved": False,
    }
    OUTPUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUTPUT)
    print(json.dumps({
        "p2_frame_rank": p2_echelon.rank,
        "p2_coordinates_used": len(p2_coordinates),
        "ranks": rank_receipts,
        "curl_checks": curl_checks,
    }, indent=2))


if __name__ == "__main__":
    main()
