#!/usr/bin/env python3
"""Choose a modular pivot block for exact j6 scalar target duals."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    nuisance_path=BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json"
    source_path=BASE/"theta12_j6_j8_whole38_joint_matrix_v1.json"
    nuisance_data=json.loads(nuisance_path.read_text())
    source_data=json.loads(source_path.read_text())
    assert nuisance_data["passed"] and source_data["passed"]
    assert digest(nuisance_path)==source_data["nuisance_matrix_sha256"]
    nuisance=[[Fraction(n,d) for n,d in col]
              for col in nuisance_data["nuisance_columns"]]
    sources=[[Fraction(n,d) for n,d in col]
             for col in source_data["source_columns"]]
    scalar=[[Fraction(n,d) for n,d in row]
            for row in source_data["j6_scalar_rows"]]
    assert len(nuisance)==235 and len(sources)==len(scalar)==38
    assert all(not row[1] and not row[3] for row in scalar)
    columns=nuisance+sources
    functionals=[[Fraction(0)]*235+[row[0] for row in scalar],
                 [Fraction(0)]*235+[row[2] for row in scalar]]
    rows=list(range(0,428,2))
    assert all(not col[i] for col in columns for i in range(1,428,2))
    prime=65521
    basis={};selected=[]
    for index,col in enumerate(columns):
        vec=[v.numerator*pow(v.denominator,-1,prime)%prime
             for v in (col[i] for i in rows)]
        for pivot in sorted(basis):
            factor=vec[pivot]
            if factor:vec=[(a-factor*b)%prime for a,b in zip(vec,basis[pivot])]
        while any(vec):
            pivot=next(i for i,v in enumerate(vec) if v)
            if pivot not in basis:
                inv=pow(vec[pivot],-1,prime)
                basis[pivot]=[v*inv%prime for v in vec]
                selected.append(index)
                break
            factor=vec[pivot]
            vec=[(a-factor*b)%prime for a,b in zip(vec,basis[pivot])]
    assert len(basis)==len(selected)==194
    pivot_rows=[rows[i] for i in sorted(basis)]
    input_path=BASE/"theta12_j6_j8_whole38_scalar_dual_flint_input_v1.tsv"
    with input_path.open("w") as f:
        f.write("194 2\n")
        for col in selected:
            f.write("\t".join(map(str,[columns[col][row] for row in pivot_rows]
                                   +[functional[col] for functional in functionals]))+"\n")
    report={
        "schema":"strict330-j6-j8-whole38-scalar-dual-input-v1",
        "passed":True,
        "modulus":prime,
        "pivot_rank_lower_bound":194,
        "pivot_target_rows":pivot_rows,
        "pivot_domain_columns":selected,
        "scalar_detector_indices":[0,2],
        "nuisance_matrix_sha256":digest(nuisance_path),
        "source_matrix_sha256":digest(source_path),
        "input_sha256":digest(input_path),
        "scope":"Modular pivot selection only. Exact target-dual verification against all 273 domain columns is required.",
    }
    report_path=BASE/"theta12_j6_j8_whole38_scalar_dual_input_v1.json"
    report_path.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(report_path.relative_to(ROOT)),
                      "sha256":digest(report_path),
                      "input_sha256":digest(input_path),
                      "pivot_rank":194}))


if __name__=="__main__":main()
