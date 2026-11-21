#!/usr/bin/env python3
"""Verify two rational target duals against every coupled correction column."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    matrix_path=BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json"
    input_receipt_path=BASE/"theta12_j6_j8_fixed2_dual_input_v1.json"
    input_path=BASE/"theta12_j6_j8_fixed2_dual_flint_input_v1.tsv"
    output_path=BASE/"theta12_j6_j8_fixed2_dual_flint_output_v1.tsv"
    cpp=ROOT/"scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j8_fixed2_dual_flint_v1.cpp"
    matrix=json.loads(matrix_path.read_text());assert matrix["passed"]
    pre=json.loads(input_receipt_path.read_text());assert pre["passed"]
    assert digest(matrix_path)==pre["matrix_sha256"]
    assert digest(input_path)==pre["input_sha256"]
    corrections=[[Fraction(n,d) for n,d in col]
                 for col in matrix["nuisance_columns"]]
    sources=[[Fraction(n,d) for n,d in col]
             for col in matrix["source_columns"]]
    assert len(corrections)==235 and len(sources)==2
    pivots=pre["pivot_target_rows"]
    selected=pre["separating_target_rows"]
    assert len(pivots)==174 and len(selected)==2
    lines=output_path.read_text().splitlines()
    assert lines[0]=="174 2" and len(lines)==175
    coefficients=[[Fraction(0)]*174 for _ in range(2)]
    for i,line in enumerate(lines[1:]):
        parts=line.split()
        assert len(parts)==2
        for k in range(2):coefficients[k][i]=Fraction(parts[k])
    duals=[]
    for k in range(2):
        row=[Fraction(0)]*428
        row[selected[k]]=1
        for i,pivot in enumerate(pivots):row[pivot]-=coefficients[k][i]
        assert row[selected[k]]==1 and len([x for x in row if x])<=175
        duals.append(row)
    correction_checks=0
    for column in corrections:
        for dual in duals:
            assert sum(a*b for a,b in zip(dual,column) if a and b)==0
            correction_checks+=1
    responses=[[sum(a*b for a,b in zip(dual,source) if a and b)
                for source in sources] for dual in duals]
    determinant=responses[0][0]*responses[1][1]-responses[0][1]*responses[1][0]
    assert determinant
    # An adversarial one-cell correction mutation is detected.
    mutated=list(corrections[0])
    probe=next(i for i in range(428) if duals[0][i])
    mutated[probe]+=1
    assert sum(a*b for a,b in zip(duals[0],mutated) if a and b)
    def pair(value):return [value.numerator,value.denominator]
    receipt={
        "schema":"strict330-j6-j8-fixed2-exact-target-duals-v1",
        "passed":True,
        "scope":"Two exact target-side duals annihilate all 235 allowed corrections on the selected 428 real/imag j6+j7+j8 rows and detect the two displayed leading sources independently. This excludes only their two-dimensional plane under this complete selected-row correction family, not every theta10 leading source or other target/constraint categories.",
        "target_rows":428,
        "nuisance_columns":235,
        "source_labels":[37,38],
        "dual_supports":[sum(bool(v) for v in dual) for dual in duals],
        "dual_sparse_rational_rows":[[[i,pair(v)] for i,v in enumerate(dual) if v]
                                     for dual in duals],
        "exact_correction_annihilation_checks":correction_checks,
        "source_response_matrix":[[pair(v) for v in row] for row in responses],
        "source_response_determinant":pair(determinant),
        "one_cell_mutation_detected":True,
        "bindings":{str(p.relative_to(ROOT)):digest(p)
                    for p in (matrix_path,input_receipt_path,input_path,
                              output_path,cpp,Path(__file__))},
    }
    out=BASE/"theta12_j6_j8_fixed2_exact_duals_v1.json"
    out.write_text(json.dumps(receipt,sort_keys=True,indent=2)+"\n")
    print(json.dumps({"receipt":str(out.relative_to(ROOT)),
                      "sha256":digest(out),
                      "dual_supports":receipt["dual_supports"],
                      "determinant":receipt["source_response_determinant"]}))


if __name__=="__main__":main()
