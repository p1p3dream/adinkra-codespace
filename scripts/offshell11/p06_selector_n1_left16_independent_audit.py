#!/usr/bin/env python3
"""Independent exact replay of the omitted N1 reduced-left type16 source."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade18_h3_84_nold_independent_audit as independent
import p06_grade18_h3_type768_character as spin9
import p06_grade18_h3_type768_highest as raising
import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = P06 / "actual-image-curvature-fourform-selector-n1-left16-probe.json"
PHASE = P06 / "actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = P06 / "actual-image-curvature-fourform-selector-n1-left16-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank_mod(rows, prime):
    basis = {}
    for original in rows:
        vector = {j: x % prime for j, x in enumerate(original) if x % prime}
        while vector:
            pivot = min(vector)
            old = basis.get(pivot)
            if old is None:
                inv = pow(vector[pivot], -1, prime)
                basis[pivot] = {j: x * inv % prime for j, x in vector.items()}
                break
            factor = vector[pivot]
            for j, x in old.items():
                value = (vector.get(j, 0) - factor * x) % prime
                if value:
                    vector[j] = value
                else:
                    vector.pop(j, None)
    return len(basis)


def source_records(seed, phases, triples):
    out = defaultdict(complex)
    for abstract_vectors, spinor, coefficient in seed:
        for choices in itertools.product(*(independent.vector(v) for v in abstract_vectors)):
            axes = [x for x, _ in choices]
            if len(set(axes)) != 3:
                continue
            parity = sum(axes[i] > axes[j] for i in range(3) for j in range(i + 1, 3))
            z = coefficient * phases[spinor] * (-1 if parity & 1 else 1)
            for _, value in choices:
                z *= value
            out[44 + triples[tuple(sorted(axes))], spinor] += z
    return {key: value for key, value in out.items() if value}


def fock_source(records, dual, inverse):
    out = defaultdict(lambda: [0, 0])
    for (physical, spinor), z in records.items():
        step, radial = cd.prime_act(spinor, dual)
        if not step:
            continue
        x, y = independent.gaussian(z)
        for active, (u, v) in inverse[physical].items():
            cell = out[(active << 8) | radial]
            cell[0] += step * (x * u - y * v)
            cell[1] += step * (x * v + y * u)
    return {key: tuple(value) for key, value in out.items() if value != [0, 0]}


def main() -> None:
    expected = json.loads(PRODUCER.read_text())
    assert expected["passed"]
    phases = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    seed = [(tuple(vectors), spinor, coefficient)
            for vectors, spinor, coefficient in expected["highest_seed"]]
    columns = [(vectors, spinor) for vectors in itertools.combinations(range(9), 3)
               for spinor in range(16)
               if tuple(sum(raising.vw(v)[i] for v in vectors) + raising.sw(spinor)[i]
                        for i in range(4)) == (1, 1, 1, 1)]
    assert len(columns) == 26 and len(seed) == 26
    row_labels = set()
    images = []
    for vectors, spinor in columns:
        by_root = []
        for root in range(4):
            terms = defaultdict(int)
            for slot, vector in enumerate(vectors):
                moved = raising.vector_raise(vector, root)
                if moved is not None:
                    changed = list(vectors)
                    changed[slot] = moved[0]
                    if len(set(changed)) == 3:
                        parity = sum(changed[i] > changed[j] for i in range(3)
                                     for j in range(i + 1, 3))
                        terms[tuple(sorted(changed)), spinor] += moved[1] * (-1 if parity & 1 else 1)
            moved = raising.spin_raise(spinor, root)
            if moved is not None:
                terms[vectors, moved] += 1
            result = {key: value for key, value in terms.items() if value}
            row_labels.update((root, key) for key in result)
            by_root.append(result)
        images.append(by_root)
    labels = sorted(row_labels)
    rows = [[images[j][root].get(key, 0) for j in range(26)] for root, key in labels]
    assert rank_mod(rows, 65519) == rank_mod(rows, 65521) == 25
    dense_seed = [next((value for vectors, spinor, value in seed
                        if (vectors, spinor) == column), 0) for column in columns]
    assert all(sum(a * b for a, b in zip(row, dense_seed)) == 0 for row in rows)
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    records = source_records(seed, phases, triples)
    assert len(records) == expected["typed_source_record_count"] == 84
    _, inverse = cd.read_join()
    pbw = pbw_api.load_pbw()
    index = {state: i for i, state in enumerate(pbw[0])}
    b8 = nrow.b8_integer_terms()
    charge = cd.charge_dual()
    nonzero = []
    for dual in range(256):
        source = fock_source(records, dual, inverse)
        q8 = mrow.project(source, 8) if source else {}
        q3 = mrow.project(source, 3) if source else {}
        residual = nrow.subtract_scaled(nrow.b8_apply_int(q3, b8, charge), q3, 15360) if q3 else {}
        assert not q8 and not residual
        image_parts = []
        for part in (0, 1):
            component = {state: value[part] for state, value in source.items() if value[part]}
            image_parts.append(fhat_api.left_f_after_t(component, pbw, index)[0] if component else {})
        if any(image_parts):
            nonzero.append(dual)
        if str(dual) in expected["selected_radial_Fhat_images"]:
            saved = expected["selected_radial_Fhat_images"][str(dual)]
            assert saved["source_support"] == len(source)
            assert saved["Fhat_real"] == [list(x) for x in sorted(image_parts[0].items())]
            assert saved["Fhat_imag"] == [list(x) for x in sorted(image_parts[1].items())]
    assert nonzero == expected["Fhat_nonzero_radial_duals"]
    assert len(nonzero) == 28
    assert not set((33, 104, 105, 232)) & set(nonzero)
    physical84 = spin9.exterior(spin9.VECTOR, 3)
    assert spin9.multiplicity(spin9.tensor({w: 1 for w in spin9.SPINOR}, physical84),
                              (3, 3, 3, 1)) == 1
    report = {
        "schema": "p06-selector-n1-left16-independent-audit-v1",
        "passed": False,
        "raw_split_to_unit_arithmetic_passed": True,
        "valid_Fhat_or_C_sigma_inference": False,
        "status": "REJECTED_FRAME_MISMATCH",
        "raising_rank_two_primes": {"65519": 25, "65521": 25},
        "source_record_count": len(records),
        "radial_columns_checked": 256,
        "M_plus_M_minus_N_old_all_zero": True,
        "Fhat_nonzero_radial_duals": nonzero,
        "right_spectator84_tensor_left16_contains_768": True,
        "selected_old_target_radials_Fhat_zero": [33, 104, 105, 232],
        "producer_sha256": sha(PRODUCER),
        "scope": "The exact highest vector and split-Morita records are checked. Applying unit-Fock M/N/Fhat directly to those split records omitted the sealed Spin rotor, so the apparent C_sigma membership and Fhat radial support are not physical certificates."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
