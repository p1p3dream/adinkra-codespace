#!/usr/bin/env python3
"""Exact bounded j7 quotient of two displayed j5-scalar source directions."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(*pair)


def rank(columns):
    basis = {}
    for source in columns:
        vector = list(source)
        for pivot in sorted(basis):
            factor = vector[pivot]
            if factor:
                vector = [x-factor*y for x,y in zip(vector,basis[pivot])]
        pivot = next((i for i,v in enumerate(vector) if v),None)
        if pivot is not None:
            head = vector[pivot]
            basis[pivot] = [x/head for x in vector]
    return len(basis)


def main():
    paths = []
    def read(name):
        path = BASE/name
        paths.append(path)
        data = json.loads(path.read_text())
        assert data["passed"]
        return data
    source = read("theta12_j7_j5scalar_12p_source_copy00_02_v1.json")
    correction = [
        read(f"theta12_j7_j5scalar_12p_correction_copy{start:02d}_{min(8,47-start):02d}_v1.json")
        for start in range(0,47,8)
    ]
    scalar = read("theta12_full_j5_exact_survivor_scalar_v1.json")
    masks = source["target_masks"]
    assert len(masks) == 44 and all(item["target_masks"] == masks for item in correction)
    scols = [[q(value) for row in col for value in row] for col in source["responses"]]
    ccols = [[q(value) for row in col for value in row]
             for item in correction for col in item["responses"]]
    assert len(scols) == 2 and len(ccols) == 47
    assert all(len(col) == 88 for col in scols+ccols)
    correction_rank = rank(ccols)
    joined_rank = rank(ccols+scols)
    idx = [scalar["source_kernel_free_relation_indices"].index(free)
           for free in (30,31)]
    rows = [[q(scalar["scalar_rows"][row][column]) for column in idx]
            for row in (14,16)]
    determinant = rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    assert determinant
    report = {
        "schema":"direct-splitting-fourform330-theta12-j7-j5scalar-selected-rank-v1",
        "passed":True,
        "target_masks":masks,
        "correction_columns":47,
        "correction_rank":correction_rank,
        "correction_plus_two_source_rank":joined_rank,
        "source_quotient_rank":joined_rank-correction_rank,
        "j5_scalar_two_source_minor":[determinant.numerator,determinant.denominator],
        "bindings":{str(path.relative_to(ROOT)):digest(path) for path in paths},
        "boundary":"Forty-four selected j7 physical masks, two displayed j5-scalar source directions and the 47 k7/84n correction channels. Not a whole42 source quotient or full first-lift verdict.",
    }
    out=BASE/"theta12_j7_j5scalar_selected_rank_12p_v1.json"
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(out.relative_to(ROOT)),"sha256":digest(out),
                      "correction_rank":correction_rank,"joined_rank":joined_rank,
                      "quotient_rank":joined_rank-correction_rank}))


if __name__=="__main__":
    main()
