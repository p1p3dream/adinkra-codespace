#!/usr/bin/env python3
"""Typed N_old screen for all three physical84 N3 type768 sources."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as abstract
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_strict_source_m_row_exact as mrow
import vector_grade14_strict_source_n_row_exact as nrow
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
HIGHEST = BASE / "actual-image-curvature-fourform-grade18-h3-type768-highest.json"
OUT = BASE / "actual-image-curvature-fourform-grade18-h3-84-typed-nold.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value: complex) -> tuple[int, int]:
    assert value.real == int(value.real) and value.imag == int(value.imag)
    return int(value.real), int(value.imag)


def exterior_sign(values: tuple[int, ...]) -> int:
    return -1 if sum(values[i] > values[j] for i in range(len(values))
                 for j in range(i + 1, len(values))) & 1 else 1


def records(seed, phases):
    triples = {triple: i for i, triple in enumerate(itertools.combinations(range(9), 3))}
    out = defaultdict(complex)
    for vectors, spinors, coefficient in seed:
        spin_phase = phases[spinors[0]] * phases[spinors[1]] * phases[spinors[2]]
        for choice in itertools.product(*(adapter.vector_numerators(v) for v in vectors)):
            axes = tuple(x[0] for x in choice)
            if len(set(axes)) != 3:
                continue
            physical = 44 + triples[tuple(sorted(axes))]
            factor = coefficient * spin_phase * exterior_sign(axes)
            for _, z in choice:
                factor *= z
            out[(physical, *spinors)] += factor
    return {key: value for key, value in out.items() if value}


def fock_source(source_records, dual, inverse):
    result = {}
    for (physical, a, b, c), complex_coefficient in source_records.items():
        z = gaussian(complex_coefficient)
        radial = cd.radial_w3(a, b, c, dual)
        for r, factor in radial.items():
            for active, coefficient in inverse[physical].items():
                key = (active << 8) | r
                value = cd.zmul(z, coefficient)
                old = result.get(key, (0, 0))
                result[key] = old[0] + factor * value[0], old[1] + factor * value[1]
    return {key: value for key, value in result.items() if value != (0, 0)}


def main() -> None:
    highest = json.loads(HIGHEST.read_text())
    assert highest["passed"] and highest["envelopes"]["84"]["highest_multiplicity"] == 3
    phases = json.loads(abstract.OUT.read_text())["abstract_spinor_phase_from_physical"]
    _, inverse = cd.read_join()
    sources = [records(seed, phases) for seed in highest["envelopes"]["84"]["highest_vectors"]]
    assert len(sources) == 3 and all(source for source in sources)
    b8_terms = nrow.b8_integer_terms()
    charge = cd.charge_dual()
    diagnostics = {}
    residuals = {}
    dual_columns = (3, 7, 15, 31, 63, 127, 255)
    for dual in dual_columns:
        for index, source in enumerate(sources):
            fock = fock_source(source, dual, inverse)
            q8 = mrow.project(fock, 8) if fock else {}
            q3 = mrow.project(fock, 3) if fock else {}
            b8 = nrow.b8_apply_int(q3, b8_terms, charge) if q3 else {}
            nold = nrow.subtract_scaled(b8, q3, 15360)
            residuals[(dual, index)] = nold
            diagnostics[f"dual{dual}_seed{index}"] = {
                "typed_records": len(source), "fock_support": len(fock),
                "q8_support": len(q8), "q3_support": len(q3),
                "nold_support": len(nold),
                "nold_first": [min(nold), *nold[min(nold)]] if nold else None,
            }
    keys = sorted(set().union(*(set(x) for x in residuals.values())))
    rows = []
    for dual in dual_columns:
        for key in keys:
            rows.append((dual, key, [residuals[(dual, i)].get(key, (0, 0)) for i in range(3)]))
    # Nonzero-rank witness is extracted by rational elimination on real
    # and imaginary components; full all-row kernel is deferred to audit.
    from fractions import Fraction
    basis = []
    witnesses = []
    for dual, key, complex_row in rows:
        for part in (0, 1):
            original = [entry[part] for entry in complex_row]
            row = [Fraction(x) for x in original]
            for pivot, normalized in basis:
                factor = row[pivot]
                if factor:
                    row = [x - factor * y for x, y in zip(row, normalized)]
            pivot = next((i for i, value in enumerate(row) if value), None)
            if pivot is not None:
                factor = row[pivot]
                basis.append((pivot, [x / factor for x in row]))
                witnesses.append({"dual": dual, "key": key, "part": part, "row": original})
    receipt = {
        "schema": "p06-grade18-h3-84-typed-nold-v1", "passed": True,
        "highest_sha256": sha(HIGHEST),
        "source_record_supports": [len(x) for x in sources],
        "typed_radial_action": "cd.radial_w3 on formal r_a wedge r_b wedge r_c with g'=Pi g and exact B_r",
        "dual_diagnostics": diagnostics,
        "dual_columns": dual_columns,
        "nold_rank_lower_bound": len(basis), "nold_rank_witnesses": witnesses,
        "rows_screened": len(rows) * 2,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (HIGHEST, abstract.OUT, adapter.PHYS, cd.JOIN, cd.WEYL / "receipt.json")},
        "scope": "Typed physical84/N3 source and exact N_old row screen for three abstract type768 copies. Physical44 copy and full joint C_sigma kernel remain separate.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(basis), [len(x) for x in sources])


if __name__ == "__main__":
    main()
