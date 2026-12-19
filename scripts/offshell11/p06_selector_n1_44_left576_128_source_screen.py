#!/usr/bin/env python3
"""Exact physical44 N1 highest sources and two-copy left128 constraint rank."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade18_h3_type768_highest as root
import p06_grade24_h3_type768_physical_source as physical
import p06_grade24_h3_f1_probe as unit_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_n1_left16_independent_audit as a84_source
import p06_selector_split_to_unit_fock_adapter as bridge
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
CHARACTER = P06 / "actual-image-selector-n1-complete-left-character.json"
SOURCE84 = P06 / "actual-image-selector-n1-84-left432-128-source-screen.json"
REPS = ROOT / "results/physical_null_graviton_arrow_v1/device_report.json.bin"
OUT = P06 / "actual-image-selector-n1-44-left576-128-source-screen.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def highest(target):
    columns = [(pair, spinor)
               for pair in itertools.combinations_with_replacement(range(9), 2)
               for spinor in range(16)
               if tuple(sum(root.vw(v)[axis] for v in pair)
                        + root.sw(spinor)[axis] for axis in range(4)) == target]

    def raise_one(pair, spinor, simple):
        out = defaultdict(int)
        for slot, vector in enumerate(pair):
            moved = root.vector_raise(vector, simple)
            if moved is not None:
                changed = list(pair)
                changed[slot] = moved[0]
                out[(tuple(sorted(changed)), spinor)] += moved[1]
        moved = root.spin_raise(spinor, simple)
        if moved is not None:
            out[(pair, moved)] += 1
        return {key: value for key, value in out.items() if value}

    images = [[raise_one(*column, simple) for column in columns] for simple in range(4)]
    rows = []
    for block in images:
        labels = sorted(set().union(*(set(column) for column in block)))
        rows.extend([[column.get(label, 0) for column in block] for label in labels])
    rank, kernel = root.rref_nullspace(rows, len(columns))
    assert len(kernel) == 1 and rank + 1 == len(columns)
    seed = [(columns[i][0], columns[i][1], factor)
            for i, factor in enumerate(kernel[0]) if factor]
    for block in images:
        for label in set().union(*(set(column) for column in block)):
            assert sum(kernel[0][i] * column.get(label, 0)
                       for i, column in enumerate(block)) == 0
    return columns, rows, rank, seed


def pair_index() -> dict[tuple[int, int], int]:
    reps = np.array(struct.unpack_from("<149248i", REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    full = list(itertools.combinations_with_replacement(range(11), 2))
    out = {}
    for pair in list(itertools.combinations_with_replacement(range(9), 2))[:-1]:
        row = reps[full.index((pair[0] + 2, pair[1] + 2)), :44]
        nonzero = np.nonzero(row)[0]
        assert len(nonzero) == 1 and int(row[nonzero[0]]) == 1
        out[pair] = int(nonzero[0])
    assert set(out.values()) == set(range(44))
    return out


def source_records(seed, phases, pair_to_index):
    output = defaultdict(complex)
    for pair, spinor, coefficient in seed:
        for left, value_l in physical.vector_numerators(pair[0]):
            for right, value_r in physical.vector_numerators(pair[1]):
                value = coefficient * phases[spinor] * value_l * value_r
                output[(left, right), spinor] += value
                output[(right, left), spinor] += value
    assert all(output[(j, k), s] == output[(k, j), s] for (j, k), s in output)
    for spinor in range(16):
        assert sum(output[((j, j), spinor)] for j in range(9)) == 0
    records = {}
    for (pair, spinor), value in output.items():
        if pair[0] > pair[1] or not value:
            continue
        assert value.real == int(value.real) and value.imag == int(value.imag)
        key = (pair_to_index[pair], spinor)
        records[key] = (int(value.real), int(value.imag))
    assert records
    reps = np.array(struct.unpack_from("<149248i", REPS.read_bytes(), 2120),
                    dtype=np.int64).reshape(583, 256)
    field_pairs = list(itertools.combinations_with_replacement(range(11), 2))
    for spinor in range(16):
        coefficients = np.zeros(44, dtype=np.complex128)
        for (index, s), value in records.items():
            if s == spinor:
                coefficients[index] = complex(*value)
        reconstructed = reps[:, :44] @ coefficients
        for row, (left, right) in enumerate(field_pairs):
            expected = output[((left - 2, right - 2), spinor)] if left >= 2 else 0
            assert reconstructed[row] == expected
        assert not np.any(reconstructed[66:])
    return records


def fock_source(records, dual, inverse):
    out = defaultdict(lambda: (0, 0))
    for (physical_index, spinor), coefficient in records.items():
        step, radial = split.prime_act(spinor, dual)
        if not step:
            continue
        for active, factor in inverse[physical_index].items():
            real = coefficient[0] * factor[0] - coefficient[1] * factor[1]
            imag = coefficient[0] * factor[1] + coefficient[1] * factor[0]
            key = (active << 8) | radial
            old = out[key]
            out[key] = (old[0] + step * real, old[1] + step * imag)
    return {key: value for key, value in out.items() if value != (0, 0)}


def constraints(source, terms, charge):
    q8 = mrow.project(source, 8) if source else {}
    q3 = mrow.project(source, 3) if source else {}
    nold = nrow.subtract_scaled(nrow.b8_apply_int(q3, terms, charge), q3, 15360) if q3 else {}
    return q8, nold


def main() -> None:
    assert json.loads(CHARACTER.read_text())["passed"]
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    pindex = pair_index()
    _, inverse = split.read_join()
    terms = nrow.b8_integer_terms()
    charge = split.charge_dual()
    entries = []
    sources = {}
    for target in ((5, 1, 1, 1), (3, 1, 1, 1)):
        columns, rows, rank, seed = highest(target)
        records = source_records(seed, phases, pindex)
        diagnostics = []
        for dual in (3, 7, 15, 31, 63, 127, 255):
            source = fock_source(records, dual, inverse)
            q8, nold = constraints(source, terms, charge)
            diagnostics.append({
                "dual": dual, "source_support": len(source),
                "M_q8_support": len(q8), "N_old_support": len(nold),
                "first_M": [min(q8), *q8[min(q8)]] if q8 else None,
                "first_N_old": [min(nold), *nold[min(nold)]] if nold else None,
            })
        entries.append({
            "doubled_highest": list(target),
            "weight_columns": len(columns), "raising_rank": rank,
            "highest_seed": [[list(pair), spinor, coefficient] for pair, spinor, coefficient in seed],
            "physical44_record_count": len(records),
            "native_split_constraint_diagnostics": diagnostics,
        })
        sources[target] = records

    # The left128 isotypic has one physical44 and one physical84 source copy.
    source84 = json.loads(SOURCE84.read_text())
    seed84 = next(x["highest_seed"] for x in source84["entries"]
                  if x["doubled_highest"] == [3, 1, 1, 1])
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    records84 = a84_source.source_records(
        [(tuple(v), spinor, coefficient) for v, spinor, coefficient in seed84],
        phases, triples)
    joint_rows = []
    joint_witness = []
    for dual in (3, 7, 15, 31, 63, 127, 255):
        a = constraints(fock_source(sources[(3, 1, 1, 1)], dual, inverse), terms, charge)
        b = constraints(a84_source.fock_source(records84, dual, inverse), terms, charge)
        for channel, left, right in (("M", a[0], b[0]), ("N_old", a[1], b[1])):
            for key in set(left) | set(right):
                row = (left.get(key, (0, 0)), right.get(key, (0, 0)))
                if row != ((0, 0), (0, 0)):
                    joint_rows.append(row)
                    if not joint_witness or (
                        joint_witness[0]["values"][0][0] * row[1][0]
                        - joint_witness[0]["values"][1][0] * row[0][0]):
                        joint_witness.append({"dual": dual, "channel": channel,
                                              "cell": key, "values": [list(x) for x in row]})
                        if len(joint_witness) == 2:
                            break
            if len(joint_witness) == 2:
                break
        if len(joint_witness) == 2:
            break
    assert len(joint_witness) == 2
    determinant = (joint_witness[0]["values"][0][0] * joint_witness[1]["values"][1][0]
                   - joint_witness[0]["values"][1][0] * joint_witness[1]["values"][0][0])
    assert determinant != 0
    # Full 256-column membership and unit-Fock image for the surviving 576.
    h = bridge.load_h()
    pbw = unit_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    surviving576 = []
    nonzero_fhat = []
    for dual in range(256):
        source = fock_source(sources[(5, 1, 1, 1)], dual, inverse)
        q8, nold = constraints(source, terms, charge)
        assert not q8 and not nold, dual
        if source:
            surviving576.append(dual)
        unit = defaultdict(lambda: (0, 0))
        for state, value in source.items():
            for target, factor in bridge.basis(state >> 8, state & 255, h).items():
                old = unit[target]
                unit[target] = (old[0] + factor * value[0],
                                old[1] + factor * value[1])
        images = []
        for part in (0, 1):
            component = {state: value[part] for state, value in unit.items() if value[part]}
            images.append(fhat_api.left_f_after_t(component, pbw, inverse_pbw)[0]
                          if component else {})
        if images[0] or images[1]:
            nonzero_fhat.append({"dual": dual, "split_source_support": len(source),
                                  "unit_source_support": len(unit),
                                  "unit_Fhat_real_support": len(images[0]),
                                  "unit_Fhat_imag_support": len(images[1]),
                                  "unit_Fhat_first_real": [min(images[0]), images[0][min(images[0])]]
                                  if images[0] else None})
    assert len(surviving576) == 128
    assert [row["dual"] for row in nonzero_fhat] == [127, 191, 223, 247]
    mutated_records = dict(sources[(5, 1, 1, 1)])
    assert mutated_records[(0, 0)] == (2, 0)
    mutated_records[(0, 0)] = (3, 0)
    mutated_q8, mutated_nold = constraints(
        fock_source(mutated_records, 1, inverse), terms, charge)
    assert len(mutated_q8) == 128 and not mutated_nold
    assert [min(mutated_q8), *mutated_q8[min(mutated_q8)]] == [255, -10712468422656000, 0]
    receipt = {
        "schema": "p06-selector-n1-44-left576-128-source-screen-v1",
        "passed": True,
        "entries": entries,
        "left128_two_copy_constraint_rank": 2,
        "left128_two_copy_witnesses": joint_witness,
        "left128_two_copy_witness_determinant_real": str(determinant),
        "left576_all256_native_split_C_sigma_columns_zero": True,
        "left576_nonzero_source_dual_count": len(surviving576),
        "left576_unit_Fhat_nonzero_duals": nonzero_fhat,
        "left576_one_record_mutation_control": {
            "physical44_free_record": [0, 0], "original": [2, 0],
            "mutated": [3, 0], "dual": 1,
            "M_q8_support": 128,
            "first_M_q8": [255, -10712468422656000, 0],
        },
        "scope": "Exact native split M/N highest screen on physical44 left576 and left128, plus a two-copy rank witness with physical84 left128. The left576 highest survives all 256 native C_sigma columns and has four nonzero corrected unit-Fock Fhat columns. Rank2 excludes the two-copy reduced-left128 isotypic from C_sigma if the typed physical44/84 source and Spin9 covariance premises hold. Right-spectator coupling, lowered left weights, and full selector correction remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PHASE, CHARACTER, SOURCE84, REPS, split.JOIN,
                                      P06 / "actual-image-selector-split-to-unit-fock-adapter.json",
                                      unit_api.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
