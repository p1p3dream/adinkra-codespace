#!/usr/bin/env python3
"""Exact exterior and provenance screen for the strict 55 parent."""
import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_twoform55_lowtype_20261031/receipt.json"
SCALAR = ROOT / "results/direct_splitting_form165_strict_scalar_20261031/receipt.json"
HIGH = ROOT / "results/direct_splitting_form165_strict_odd16_leading_20261031/receipt.json"
AUDIT = ROOT / "docs/direct-splitting-threeform165-independent-audit-20261031.md"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_one(i, mask):
    if mask & (1 << i):
        return None
    sign = -1 if (mask & ((1 << i) - 1)).bit_count() & 1 else 1
    return mask | (1 << i), sign


def wedge_p(mask, s):
    result = {}
    for i, factor in ((0, 1), (1, s)):
        pair = wedge_one(i, mask)
        if pair:
            target, sign = pair
            result[target] = result.get(target, 0) + sign * factor
    return {k: v for k, v in result.items() if v}


def rank_mod(columns, prime):
    basis = {}
    for column in columns:
        work = {k: v % prime for k, v in column.items() if v % prime}
        while work:
            pivot = min(work)
            if pivot not in basis:
                inv = pow(work[pivot], -1, prime)
                basis[pivot] = {k: (v * inv) % prime for k, v in work.items()}
                break
            factor = work[pivot]
            for k, v in basis[pivot].items():
                value = (work.get(k, 0) - factor * v) % prime
                if value:
                    work[k] = value
                else:
                    work.pop(k, None)
    return len(basis)


def main():
    scalar = json.loads(SCALAR.read_text())
    high = json.loads(HIGH.read_text())
    assert scalar["passed"] and high["passed"]
    assert scalar["physical_leading_scalar_ratio_to_b"] == "-3/4"
    assert high["exact_rank2_minor"][4] != 0
    assert sha(AUDIT) == "ddea51c25034cefe31df8e036c14a8e626fc30736583e59fe9e640b8e4030d35"
    twoforms = [(1 << i) | (1 << j) for i, j in itertools.combinations(range(11), 2)]
    # B_i=w1 wedge H_i and B_ij=H_i wedge H_j. The p-wedges of these 45
    # twoforms are exactly the scalar and two incoming-spinor polarizations
    # in the certified strict 165 proof, up to orientation signs.
    witnesses = [((1 << 1) | (1 << i)) for i in range(2, 11)]
    witnesses += [((1 << i) | (1 << j)) for i, j in itertools.combinations(range(2, 11), 2)]
    assert len(witnesses) == 45
    ranks = {}
    for s in (0, 1, 2):
        all_columns = [wedge_p(mask, s) for mask in twoforms]
        witness_columns = [wedge_p(mask, s) for mask in witnesses]
        ranks[str(s)] = {
            str(p): {"all_55": rank_mod(all_columns, p), "witness_45": rank_mod(witness_columns, p)}
            for p in (65521, 65519)
        }
        assert all(v == {"all_55": 45, "witness_45": 45} for v in ranks[str(s)].values())
    # p(s) wedge (w1 wedge H_i)=v1 wedge w1 wedge H_i for every s.
    for i in range(2, 11):
        assert wedge_p((1 << 1) | (1 << i), 0) == wedge_p((1 << 1) | (1 << i), 2)
    # The high-channel p(s) wedge H_i wedge H_j differs from its certified
    # v1 leading polarization only by s times w1 wedge H_i wedge H_j.
    for i, j in itertools.combinations(range(2, 11), 2):
        mask = (1 << i) | (1 << j)
        leading = wedge_p(mask, 0)
        assert leading and wedge_p(mask, 2) != leading
    mutation_detected = not wedge_p((1 << 0) | (1 << 2), 0)
    assert mutation_detected
    report = {
        "schema": "direct-splitting-twoform55-lowtype-v1",
        "passed": True,
        "curve": "p(s)=v1+s*w1, p(s)^2=2s",
        "source_dimension": 55,
        "wedge_image_rank": 45,
        "wedge_kernel_rank": 10,
        "scalar_polarizations": 9,
        "incoming_high16_polarizations": 36,
        "ranks": ranks,
        "scalar_unit_inherited": "-3/4",
        "incoming_high16_rank_inherited": 2,
        "mutation_detected": mutation_detected,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (SCALAR, HIGH, AUDIT)},
        "scope": "Unique D-order2, momentum-order1 even map from a strict 55-valued parent to scalar U. It factors through p wedge B into the already certified strict 165 carrier. Same low-type scalar and incoming high16 witnesses imply no physical head over the split generic-null DVR, either source branch. Not a no-go for higher-grade 55 operators, changed source constraints, or gauge subquotients.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT), "rank": 45}))


if __name__ == "__main__":
    main()
