#!/usr/bin/env python3
"""Exact one-arrow multiplicity-projector gate for the frozen P04 candidate."""
from __future__ import annotations

import hashlib
import json
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form  # noqa: E402

SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
OUT = ROOT / "results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def source_minor(rank, gamma, charge):
    form.RANK = rank
    form.TRIPLES = list(combinations(range(11), rank))
    first = None
    seen = 0
    for v in range(11):
        for spin in range(32):
            maps = [{(j, beta): value for j, beta, value in
                     form.source_coefficients(charge, gamma, kind, v, spin)}
                    for kind in (0, 1)]
            for cell in sorted(set(maps[0]) | set(maps[1])):
                row = (maps[0].get(cell, 0), maps[1].get(cell, 0))
                if row == (0, 0):
                    continue
                seen += 1
                record = {"input_vector": v, "input_spinor": spin,
                          "output_form_index": cell[0], "output_form_axes": list(form.TRIPLES[cell[0]]),
                          "output_charge": cell[1], "two_X_values": list(row)}
                if first is None:
                    first = record
                else:
                    d = det(first["two_X_values"], row)
                    if d:
                        return {"rank": rank, "first": first, "second": record,
                                "minor": d, "inspected_nonzero_cells": seen}
    raise AssertionError(f"two X channels dependent for form rank {rank}")


def full_source_rank_mod_prime(rank, gamma, charge, prime=65521):
    """All 11,264 charge/vector/spinor inputs, with two output copies."""
    form.RANK = rank
    form.TRIPLES = list(combinations(range(11), rank))
    dim = len(form.TRIPLES)
    rows = [dict() for _ in range(2 * dim)]
    entries = 0
    for vector in range(11):
        for spin in range(32):
            for copy in (0, 1):
                for j, beta, value in form.source_coefficients(
                        charge, gamma, copy, vector, spin):
                    assert value in (-1, 1)
                    col = beta * 352 + vector * 32 + spin
                    row = rows[copy * dim + j]
                    row[col] = (row.get(col, 0) + value) % prime
                    if not row[col]:
                        del row[col]
                    entries += 1
    basis = {}
    for row in rows:
        while row:
            pivot = min(row)
            if pivot in basis:
                old = basis[pivot]
                factor = row[pivot] * pow(old[pivot], -1, prime) % prime
                for col, value in old.items():
                    z = (row.get(col, 0) - factor * value) % prime
                    if z:
                        row[col] = z
                    else:
                        row.pop(col, None)
            else:
                basis[pivot] = row
                break
    assert len(basis) == 2 * dim
    return {"domain_dimension": 32 * 11 * 32, "target_dimension": 2 * dim,
            "prime": prime, "modular_rank": len(basis), "source_entries": entries,
            "pivot_column_count": len(basis),
            "pivot_column_sha256": hashlib.sha256(
                ",".join(map(str, sorted(basis))).encode()).hexdigest()}


def return_minor(rows):
    matrix = [[Fraction(z) for z in row] for row in rows]
    for i in range(len(matrix[0])):
        for j in range(i + 1, len(matrix[0])):
            d = det((matrix[0][i], matrix[1][i]),
                    (matrix[0][j], matrix[1][j]))
            if d:
                return {"columns": [i, j], "minor": str(d),
                        "values": [[str(matrix[0][i]), str(matrix[0][j])],
                                   [str(matrix[1][i]), str(matrix[1][j])]]}
    raise AssertionError("displayed return coefficient frame has rank below two")


def main():
    assert (form.X0V, form.X1V, form.CHARGE_DUAL) == (1, 0, 0)
    solution = json.loads(SOLUTION.read_text())
    assert solution["passed"] and solution["total_auxiliary_copies_for_this_solution"] == 10
    gamma, charge = form.gamma_data()
    rows = []
    for rank in (1, 2, 3):
        name = f"form{rank}"
        block = next(x for x in solution["per_irrep"] if x["irrep"] == name)
        assert block["X_hom"] == block["copies_for_this_solution"] == 2
        x = source_minor(rank, gamma, charge)
        full = [full_source_rank_mod_prime(rank, gamma, charge, prime)
                for prime in (65521, 65537)]
        y = return_minor(block["coefficient_matrix"])
        # The two physical X cells form an invertible 2 by 2 matrix W.
        # P W=t W therefore has the unique solution P=t I.  The same
        # coefficientwise argument applies to any polynomial in momentum.
        w0 = x["first"]["two_X_values"]
        w1 = x["second"]["two_X_values"]
        assert det(w0, w1) == x["minor"]
        mutated = (w0[0], w0[1]), (w1[0], w1[1])
        if w0[0] and w1[1]:
            mutated = (w0[0], w0[1]), (w1[0], 0)
        elif w0[1] and w1[0]:
            mutated = (w0[0], 0), (w1[0], w1[1])
        assert det(*mutated) != x["minor"]
        rows.append({"irrep": name, "dimension": block["dimension"],
                     "physical_source_X_minor": x,
                     "full_constant_X_surjection": full,
                     "displayed_return_frame_minor": y,
                     "one_entry_mutation_minor": det(*mutated),
                     "copy_commutant_dimension_with_scalar_old_action": 1})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    result = {"schema": "direct-splitting-p04-repeated-form-one-arrow-projector-v1",
              "passed": True, "source": str(SOLUTION.relative_to(ROOT)),
              "source_sha256": sha(SOLUTION),
              "gamma_source": str(form.SOURCE.relative_to(ROOT)),
              "gamma_source_sha256": sha(form.SOURCE),
              "script_sha256": sha(Path(__file__)), "blocks": rows,
              "consequence": "Each full constant X map onto its two-copy form target is surjective over Q, witnessed by full target ranks modulo 65521 and 65537. By Spin(11) semisimplicity, each source-isotypic form preimage maps only to the corresponding form auxiliary, so any momentum-polynomial auxiliary endomorphism on the entire candidate A satisfying P_A X_beta=t(p) X_beta for every charge beta has P_A equal to t(p) times inclusion on these three form blocks, even if P_A can mix form degrees and auxiliary irreps. If old action t is 0 or 1, no auxiliary-only complementary projector exists on these blocks.",
              "scope": "Frozen P04 constant old-fermion-to-auxiliary X arrow, form11/55/165 repeated-copy targets, and scalar action on the old-fermion input. Arbitrary polynomial derivative mixing in the auxiliary target is allowed because X is constant and surjective onto each listed block. Does not test a nonscalar old projector, gauge quotient, full auxiliary closure, or 11D irreducibility."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "source_minors": [x["physical_source_X_minor"]["minor"] for x in rows],
                      "return_minors": [x["displayed_return_frame_minor"]["minor"] for x in rows]}))


if __name__ == "__main__":
    main()
