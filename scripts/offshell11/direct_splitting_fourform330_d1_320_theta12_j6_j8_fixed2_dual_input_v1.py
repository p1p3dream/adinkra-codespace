#!/usr/bin/env python3
"""Select a modular pivot block and two separating target rows."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    path=BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json"
    source=json.loads(path.read_text());assert source["passed"]
    corrections=[[Fraction(n,d) for n,d in col]
                 for col in source["nuisance_columns"]]
    leading=[[Fraction(n,d) for n,d in col]
             for col in source["source_columns"]]
    assert len(corrections)==235 and len(leading)==2
    rows=list(range(0,428,2))
    assert all(not col[i] for col in corrections+leading
               for i in range(1,428,2))
    prime=65521
    def mod(value):
        assert value.denominator%prime
        return value.numerator*pow(value.denominator,-1,prime)%prime
    basis={};chosen=[]
    def reduce(column,insert=False,index=None):
        vec=[mod(column[i]) for i in rows]
        for pivot in sorted(basis):
            factor=vec[pivot]
            if factor:
                vec=[(a-factor*b)%prime for a,b in zip(vec,basis[pivot])]
        while any(vec):
            pivot=next(i for i,x in enumerate(vec) if x)
            if pivot not in basis:
                if insert:
                    inv=pow(vec[pivot],-1,prime)
                    basis[pivot]=[x*inv%prime for x in vec]
                    chosen.append(index)
                    return None
                return vec
            factor=vec[pivot]
            vec=[(a-factor*b)%prime for a,b in zip(vec,basis[pivot])]
        return vec
    for index,col in enumerate(corrections):reduce(col,True,index)
    assert len(basis)==len(chosen)==174
    residual=[reduce(col) for col in leading]
    assert any(residual[0]) and any(residual[1])
    rowpair=next(((a,b) for a in range(214) for b in range(a+1,214)
                  if (residual[0][a]*residual[1][b]-
                      residual[0][b]*residual[1][a])%prime),None)
    assert rowpair is not None
    target=[rows[i] for i in rowpair]
    pivots=[rows[i] for i in sorted(basis)]
    A=[[corrections[col][row] for row in pivots] for col in chosen]
    # A is the transpose of the pivot-row/pivot-column submatrix.
    rhs=[[corrections[col][row] for row in target] for col in chosen]
    input_path=BASE/"theta12_j6_j8_fixed2_dual_flint_input_v1.tsv"
    with input_path.open("w") as f:
        f.write(f"{len(chosen)} 2\n")
        for row,b in zip(A,rhs):
            f.write("\t".join(map(str,row+b))+"\n")
    receipt={
        "schema":"strict330-j6-j8-fixed2-dual-input-v1",
        "passed":True,
        "modulus":prime,
        "correction_rank_lower_bound":len(chosen),
        "pivot_target_rows":pivots,
        "pivot_correction_columns":chosen,
        "separating_target_rows":target,
        "source_residual_mod_pair":[[residual[k][i] for i in rowpair]
                                    for k in range(2)],
        "input_sha256":digest(input_path),
        "matrix_sha256":digest(path),
        "scope":"Modular pivot selection only. Rational target duals must be solved and checked against all 235 correction columns before a characteristic-zero conclusion.",
    }
    report_path=BASE/"theta12_j6_j8_fixed2_dual_input_v1.json"
    report_path.write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print(json.dumps({"receipt":str(report_path.relative_to(ROOT)),
                      "sha256":digest(report_path),
                      "input_sha256":digest(input_path),
                      "target_rows":target,
                      "source_minor_mod_prime":
                      (residual[0][rowpair[0]]*residual[1][rowpair[1]]-
                       residual[0][rowpair[1]]*residual[1][rowpair[0]])%prime}))


if __name__=="__main__":main()
