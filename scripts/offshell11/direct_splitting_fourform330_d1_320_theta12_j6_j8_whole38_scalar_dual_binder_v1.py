#!/usr/bin/env python3
"""Verify exact target duals for both j6 scalar detector coordinates."""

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
    input_receipt_path=BASE/"theta12_j6_j8_whole38_scalar_dual_input_v1.json"
    input_path=BASE/"theta12_j6_j8_whole38_scalar_dual_flint_input_v1.tsv"
    output_path=BASE/"theta12_j6_j8_whole38_scalar_dual_flint_output_v1.tsv"
    cpp=ROOT/"scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j8_whole38_scalar_dual_flint_v1.cpp"
    nuisance_data=json.loads(nuisance_path.read_text())
    source_data=json.loads(source_path.read_text())
    pre=json.loads(input_receipt_path.read_text())
    assert nuisance_data["passed"] and source_data["passed"] and pre["passed"]
    assert digest(nuisance_path)==pre["nuisance_matrix_sha256"]
    assert digest(source_path)==pre["source_matrix_sha256"]
    assert digest(input_path)==pre["input_sha256"]
    nuisance=[[Fraction(n,d) for n,d in col]
              for col in nuisance_data["nuisance_columns"]]
    sources=[[Fraction(n,d) for n,d in col]
             for col in source_data["source_columns"]]
    scalars=[[Fraction(n,d) for n,d in row]
             for row in source_data["j6_scalar_rows"]]
    assert len(nuisance)==235 and len(sources)==len(scalars)==38
    pivot_rows=pre["pivot_target_rows"]
    selected=pre["pivot_domain_columns"]
    lines=output_path.read_text().splitlines()
    assert lines[0]=="194 2" and len(lines)==195
    coefficient=[[Fraction(0)]*194 for _ in range(2)]
    for i,line in enumerate(lines[1:]):
        parts=line.split();assert len(parts)==2
        for k in range(2):coefficient[k][i]=Fraction(parts[k])
    duals=[]
    for k in range(2):
        row=[Fraction(0)]*428
        for i,pivot in enumerate(pivot_rows):row[pivot]=coefficient[k][i]
        duals.append(row)
    checks=0
    for column in nuisance:
        for dual in duals:
            assert sum(a*b for a,b in zip(dual,column) if a and b)==0
            checks+=1
    for column,scalar in zip(sources,scalars):
        for k,scalar_index in enumerate((0,2)):
            assert sum(a*b for a,b in zip(duals[k],column) if a and b)==scalar[scalar_index]
            checks+=1
    assert all(not scalar[1] and not scalar[3] for scalar in scalars)
    # Characteristic-zero scalar rank two on the 38 source representatives.
    pair=next(((i,j) for i in range(38) for j in range(i+1,38)
               if scalars[i][0]*scalars[j][2]-scalars[i][2]*scalars[j][0]),None)
    assert pair is not None
    determinant=(scalars[pair[0]][0]*scalars[pair[1]][2]-
                 scalars[pair[0]][2]*scalars[pair[1]][0])
    assert determinant
    mutated=list(nuisance[0])
    row=next(i for i,v in enumerate(duals[0]) if v)
    mutated[row]+=1
    assert sum(a*b for a,b in zip(duals[0],mutated) if a and b)
    def pair_value(value):return [value.numerator,value.denominator]
    report={
        "schema":"strict330-j6-j8-whole38-scalar-target-duals-v1",
        "passed":True,
        "scope":"Two exact target duals annihilate all 235 selected-row nuisance columns and pull back to both j6 scalar detector rows on all 38 source directions. Therefore every source compatible with these necessary j6+j7+j8 rows has zero j6 scalar head. This is not a complete first-lift, higher-leading, generic-null quotient, or off-shell theorem.",
        "target_rows":428,
        "nuisance_columns":235,
        "source_directions":38,
        "dual_supports":[sum(bool(v) for v in dual) for dual in duals],
        "dual_sparse_rational_rows":[[[i,pair_value(v)]
                                      for i,v in enumerate(dual) if v]
                                     for dual in duals],
        "exact_nuisance_and_source_checks":checks,
        "j6_scalar_source_rank_two_minor_labels":list(pair),
        "j6_scalar_source_rank_two_minor":pair_value(determinant),
        "imaginary_scalar_rows_identically_zero":True,
        "one_entry_mutation_detected":True,
        "bindings":{str(p.relative_to(ROOT)):digest(p)
                    for p in (nuisance_path,source_path,input_receipt_path,
                              input_path,output_path,cpp,Path(__file__))},
    }
    output=BASE/"theta12_j6_j8_whole38_exact_scalar_duals_v1.json"
    output.write_text(json.dumps(report,sort_keys=True,indent=2)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),
                      "dual_supports":report["dual_supports"],
                      "checks":checks,"scalar_minor":report["j6_scalar_source_rank_two_minor"]}))


if __name__=="__main__":main()
