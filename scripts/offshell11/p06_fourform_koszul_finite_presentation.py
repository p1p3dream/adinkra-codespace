#!/usr/bin/env python3
"""Exact character ranks and graded Koszul presentation for regular G4 maps."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import SOURCE, VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-koszul-finite-presentation.json"
E4 = P06 / "actual-image-curvature-fourform-source-hom-exact-inventory.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    e4_saved = json.loads(E4.read_text())
    assert e4_saved["passed"] and e4_saved["free_C_s_rank"] == 310
    targets = {n: fixture(max(n, 32 - n)) for n in range(33)}
    harmonics = {m: sym_weights(m) - sym_weights(m - 2) if m >= 2 else sym_weights(m)
                 for m in range(10)}
    data = {}
    for k in range(6):
        form = Counter(add(*(VECTOR[i] for i in positions))
                       for positions in itertools.combinations(range(11), k))
        rows = []
        for m in range(10):
            source = decompose(tensor(harmonics[m], form))
            by_level = {n: sum(source[label] * targets[n][label] for label in source)
                        for n in range(33)}
            rows.append({"m": m, "count": sum(by_level.values()),
                         "by_level": {str(n): c for n, c in by_level.items() if c},
                         "source_irreps": source})
        data[k] = rows
    ranks = {k: sum(row["count"] for row in rows) for k, rows in data.items()}
    assert ranks == {0: 35, 1: 61, 2: 103, 3: 231, 4: 310, 5: 296}
    assert [row["count"] for row in data[4]] == [row["generator_count"] for row in e4_saved["rows"]]

    def entry(k: int, n: int, m: int) -> int:
        if not 0 <= m < 10:
            return 0
        return data[k][m]["by_level"].get(str(n), 0)

    # Exact dual Koszul cochain: δ_k:E_k(n,q)->E_(k+1)(n,q+1).
    # At k=4, ker δ4=im δ3. Alternating exactness at E0..E3
    # determines the Hilbert numerator of this free C[s]-submodule.
    relation_primitive = {}
    for n in range(33):
        for q in range(14):
            value = (entry(3, n, q - 1) - entry(2, n, q - 2)
                     + entry(1, n, q - 3) - entry(0, n, q - 4))
            assert value >= 0, (n, q, value)
            if value:
                relation_primitive[(n, q)] = value
    by_q = {q: sum(c for (n, degree), c in relation_primitive.items() if degree == q)
            for q in range(14)}
    assert [by_q[q] for q in range(14)] == [0, 18, 21, 24, 40, 29, 13, 6, 3, 0, 0, 0, 0, 0]
    assert sum(by_q.values()) == 154

    def dim_e(k: int, n: int, q: int) -> int:
        if q < 0:
            return 0
        return sum(entry(k, n, m) for m in range(min(q, 9) + 1) if (q - m) % 2 == 0)

    def dim_d(n: int, q: int) -> int:
        if q < 0:
            return 0
        return sum(relation_primitive.get((n, m), 0)
                   for m in range(min(q, 13) + 1) if (q - m) % 2 == 0)

    grade_controls = {}
    for grade, expected_hom, expected_descent in ((20, 13, 6), (22, 9, 4),
                                                   (24, 6, 3), (26, 4, 2)):
        rows = []
        for q in range(max(0, -grade // 2), 17):
            n = grade + 2 * q
            if 0 <= n <= 32:
                rows.append({"q": q, "theta": n,
                             "hom": dim_e(4, n, q), "regular_descent": dim_d(n, q)})
        hom = sum(row["hom"] for row in rows)
        descent = sum(row["regular_descent"] for row in rows)
        assert hom == expected_hom and descent == expected_descent, (grade, rows, hom, descent)
        grade_controls[str(grade)] = {"hom": hom, "regular_descent": descent,
                                      "rows": rows}

    receipt = {
        "schema": "p06-fourform-regular-G4-Koszul-C[s]-presentation-v1",
        "passed": True,
        "coefficient_ring": "R=Q[p_0,...,p_10], s=p²; character counts are after complexification and carry the same split rational rank",
        "chain": "R tensor Lambda6(V) --i_p--> R tensor Lambda5(V) --i_p--> R tensor Lambda4(V) --i_p--> R tensor Lambda3(V)",
        "chain_square_zero": "i_p²=0 by antisymmetry",
        "chain_exactness": "The eleven momentum coordinates are a regular sequence. Their Koszul complex has H_k=0 for k>0, so ker(i_p:Lambda4->Lambda3)=im(i_p:Lambda5->Lambda4) over R.",
        "PG_kernel": "P_G=epsilon_p i_p. If P_G A=0, applying i_p gives s i_p A=0; s is a non-zero-divisor over R, hence ker P_G=ker i_p.",
        "dual_cochain": "E_k=Hom_R^Spin11(R tensor Lambda^k V,R tensor Lambda^*S), δ_k(T)=T∘i_p; δ_(k+1)δ_k=0, δ_k raises momentum degree q by one and source grade g=n−2q falls by two.",
        "dual_exactness": "The target is R-free, so Ext_R^k(R/(p),R tensor Lambda^*S)=0 for k<11. The dual Koszul cochain is exact there. Taking Spin11 invariants preserves graded exactness in characteristic zero. Thus ker δ4=im δ3 and ker δ3=im δ2.",
        "source_descent": "Every polynomial equivariant four-form source map T killing regular old relations has T=U∘i_p for a polynomial equivariant three-form map U. This is source-level factorization only; U itself need not obey C_sigma.",
        "free_C_s_ranks_E0_to_E5": {str(k): v for k, v in ranks.items()},
        "primitive_counts_E0_to_E5": {str(k): [row["count"] for row in data[k]] for k in data},
        "regular_G4_module_rank": 154,
        "regular_G4_primitive_counts_by_momentum_degree": {str(q): c for q, c in by_q.items() if c},
        "regular_G4_primitive_by_theta_and_momentum": [
            {"theta": n, "momentum_degree": q, "multiplicity": c}
            for (n, q), c in sorted(relation_primitive.items())],
        "grade_controls": grade_controls,
        "matrix_contract": "The finite exact cochain is E3(rank231) --δ3--> E4(rank310) --δ4--> E5(rank296) over Q[s], with δ4δ3=0 and imδ3=kerδ4. Exact CG coefficients for individual matrix columns, C_sigma, Fhat, and the intrinsic selector remain to be exported; the rank/graded presentation is complete.",
        "scope": "Complete regular polynomial source-relation presentation for the single four-form parent. No constrained-source, image-only, physical selector, or universal parent conclusion follows from Koszul exactness alone.",
        "input_sha256": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, E4)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
