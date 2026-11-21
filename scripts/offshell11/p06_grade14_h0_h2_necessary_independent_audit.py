#!/usr/bin/env python3
"""Independent exact linear audit of the grade14 h0/h2 reduction."""
import hashlib
import json
from pathlib import Path

from fractions import Fraction

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade14-h0-h2-necessary-reduction.json"
FULL = P06 / "actual-image-curvature-fourform-grade14-full20-rank.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h0-h2-necessary-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    a = [[Fraction(x) for x in row] for row in rows]
    if not a:
        return 0
    nr, nc = len(a), len(a[0])
    piv = 0
    for col in range(nc):
        hit = next((r for r in range(piv, nr) if a[r][col]), None)
        if hit is None:
            continue
        a[piv], a[hit] = a[hit], a[piv]
        value = a[piv][col]
        a[piv] = [v / value for v in a[piv]]
        for r in range(piv + 1, nr):
            value = a[r][col]
            if value:
                a[r] = [u - value * v for u, v in zip(a[r], a[piv])]
        piv += 1
        if piv == nr:
            break
    return piv


def main():
    primary = json.loads(PRIMARY.read_text())
    full = json.loads(FULL.read_text())
    assert primary["passed"] and full["passed"]
    assert primary["input_sha256"][str(FULL.relative_to(ROOT))] == sha(FULL)
    for name, digest in primary["input_sha256"].items():
        path = ROOT / name
        assert sha(path) == digest
        assert json.loads(path.read_text())["passed"]
    names = full["ordered_columns"]
    assert len(names) == len(set(names)) == 20
    forced = ["q5-theta24-30010", "q4-theta22-20010-copy1",
              "q4-theta22-20010-copy2", "q4-theta22-20010-copy3",
              "q4-theta22-30100", "q6-theta26-20010-s1"]
    idx = [names.index(name) for name in forced]
    results = {}
    for branch in ("plus", "minus"):
        K = full["branches"][branch]["C_integer_kernel_basis"]
        assert len(K) == 17 and all(len(v) == 20 for v in K) and rank(K) == 17
        P = [[v[i] for v in K] for i in idx]
        assert len(P) == 6 and all(len(v) == 17 for v in P) and rank(P) == 6
        N = primary["branches"][branch]["remaining_source_basis"]
        assert len(N) == 11 and all(len(v) == 20 for v in N) and rank(N) == 11
        assert all(all(v[i] == 0 for i in idx) for v in N)
        assert rank(K + N) == 17
        assert primary["branches"][branch]["six_forced_source_coordinates"] == forced
        assert primary["branches"][branch]["necessary_remaining_dimension"] == 11
        results[branch] = {"C_kernel_rank": 17, "forced_projection_rank": 6,
                           "remaining_rank": 11, "forced_coordinates": forced}
    receipt = {"schema": "p06-grade14-h0-h2-necessary-independent-audit-v1",
               "passed": True, "primary_sha256": sha(PRIMARY),
               "full_source_sha256": sha(FULL), "branches": results,
               "scope": "Exact necessary 17 to 11 source-dimension reduction on the common physical84 input in both branches. The remaining 11 directions and later selector heights are open."}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
