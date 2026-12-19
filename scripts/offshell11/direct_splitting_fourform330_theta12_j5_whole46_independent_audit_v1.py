#!/usr/bin/env python3
"""Independent rational rank check of the guided j5 pullback on 46D."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from direct_splitting_fourform330_theta10_j4_scalar_46d_independent_audit_v1 import rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta12_j5_guided_whole46_independent_audit_v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def q(x):
    return Q(x[0], x[1])


def main():
    paths = [BASE / n for n in (
        "theta12_j5_guided_whole46_pullback_v1.json",
        "theta12_j5_guided_exact_v1.json",
        "theta12_j5_preadjoint_independent_audit_v1.json",
        "theta10_j3_scalar_46d_independent_audit_v1.json",
        "theta10_j3_scalar_46d_v1.json")]
    p, exact, action, j3ind, j3 = [json.loads(path.read_text()) for path in paths]
    assert all(x["passed"] for x in (p, exact, action, j3ind, j3))
    dual = [[q(z) for z in row] for row in p["guided_dual_rows_on_46"]]
    scalar = [[q(z) for z in row] for row in p["j3_scalar_rows_on_46"]]
    assert len(dual) == len(scalar) == 2
    assert all(len(row) == 46 for row in dual + scalar)
    assert scalar == [[q(z) for z in j3["j3_scalar_real_imag_rows_on_46"][i]] for i in (0, 2)]
    assert [[dual[i][j] for j in (6, 7)] for i in range(2)] == [
        [q(z) for z in item["pairings"]] for item in exact["two_target_duals"]]
    assert rank(dual) == 2 and rank(dual + scalar) == 4
    assert p["dual_pivot_columns"] == [6, 7]
    d = dual[0][6] * dual[1][7] - dual[0][7] * dual[1][6]
    assert d
    for item in p["first_scalar_positive_guided_kernel_sources"]:
        coeff = {int(i): q(z) for i, z in item["coefficients"]}
        assert all(sum(v * row[i] for i, v in coeff.items()) == 0 for row in dual)
        actual = [sum(v * row[i] for i, v in coeff.items()) for row in scalar]
        assert actual == [q(z) for z in item["j3_scalar"]] and any(actual)
    report = {
        "schema": "theta12-j5-guided-whole46-independent-audit-v1", "passed": True,
        "guided_dual_rank": 2, "dual_plus_j3_scalar_rank": 4,
        "j3_scalar_rank_on_guided_dual_kernel": 2,
        "explicit_scalar_positive_kernel_witnesses_checked": 2,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "Independent exact row-rank and explicit survivor replay of saved full-46D guided j5 dual pullback. The two 17-mask duals do not exclude every j3 scalar-positive leading symbol. Producer full-46D momentum adjoint coefficients are hash-bound rather than independently regenerated; all-k6 preadjoint zero and fixed-two-witness exact column gate have separate independent audits. Other j5 rows and full first lift remain open.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
