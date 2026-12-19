#!/usr/bin/env python3
"""Verify 18 exact selected-row solutions and their j7/j8 scalar responses."""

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
    input_path=BASE/"theta12_j6_j8_whole38_kernel_flint_input_v1.tsv"
    input_receipt_path=BASE/"theta12_j6_j8_whole38_kernel_input_v1.json"
    output_path=BASE/"theta12_j6_j8_whole38_kernel_flint_output_v1.tsv"
    cpp=ROOT/"scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j8_whole38_kernel_flint_v1.cpp"
    prior_scalar_path=BASE/"theta12_full_j5_exact_survivor_scalar_v1.json"
    prior_kernel_path=BASE/"theta12_j6_j7_full42_kernel_basis_v1.json"
    nu=json.loads(nuisance_path.read_text())
    so=json.loads(source_path.read_text())
    pre=json.loads(input_receipt_path.read_text())
    scalar=json.loads(prior_scalar_path.read_text())
    old_kernel=json.loads(prior_kernel_path.read_text())
    assert all(x["passed"] for x in (nu,so,pre,scalar,old_kernel))
    assert digest(input_path)==pre["input_sha256"]
    assert digest(nuisance_path)==pre["nuisance_matrix_sha256"]
    assert digest(source_path)==pre["source_matrix_sha256"]
    columns=[[Fraction(n,d) for n,d in col]
             for col in nu["nuisance_columns"]+so["source_columns"]]
    assert len(columns)==273
    lines=output_path.read_text().splitlines()
    assert lines[0]=="194 18" and len(lines)==195
    coefficients=[[Fraction(0)]*18 for _ in range(194)]
    for i,line in enumerate(lines[1:]):
        parts=line.split();assert len(parts)==18
        coefficients[i]=[Fraction(x) for x in parts]
    pivots=pre["pivot_domain_columns"]
    free=pre["free_source_domain_columns"]
    vectors=[]
    for k,free_column in enumerate(free):
        weights=[Fraction(0)]*273
        weights[free_column]=1
        for i,pivot in enumerate(pivots):weights[pivot]-=coefficients[i][k]
        assert all(sum(weights[j]*column[row]
                       for j,column in enumerate(columns) if weights[j])==0
                   for row in range(428))
        vectors.append(weights)
    # The source component of every vector is an exact leading solution.
    free_source=[[v[235+i] for i in range(38)] for v in vectors]
    assert len(vectors)==18 and all(v[235+f-235]==1
                                    for v,f in zip(vectors,free))
    # Pull back all remaining scalar coordinates through the archived 42->38 map.
    remaining=[]
    for vector in old_kernel["source_free_kernel_sparse_vectors"]:
        row=[]
        for grade in (22,23,24,25):
            row.append(sum(Fraction(*value)*Fraction(*scalar["scalar_rows"][grade][i-133])
                           for i,value in vector if i>=133))
        remaining.append(row)
    assert len(remaining)==38
    responses=[[sum(source[i]*remaining[i][grade] for i in range(38))
                for grade in range(4)] for source in free_source]
    assert all(not row[1] and not row[3] for row in responses)
    nonzero7=[i for i,row in enumerate(responses) if row[0]]
    nonzero8=[i for i,row in enumerate(responses) if row[2]]
    assert nonzero7 and nonzero8
    minor=next(((i,j,responses[i][0]*responses[j][2]-
                 responses[i][2]*responses[j][0])
                for i in range(18) for j in range(i+1,18)
                if responses[i][0]*responses[j][2]-responses[i][2]*responses[j][0]),None)
    assert minor is not None
    def pair(x):return [x.numerator,x.denominator]
    report={
        "schema":"strict330-j6-j8-whole38-exact-selected-kernel-v1",
        "passed":True,
        "scope":"Eighteen explicit rational source/correction vectors cancel all 428 selected target rows exactly. Their j7 and j8 scalar responses have rank two. This proves visibility of these two scalar directions on a necessary selected-row kernel, not full first-lift survival or completeness of the entire selected kernel.",
        "target_rows":428,
        "domain_columns":273,
        "exact_zero_checks":18*428,
        "free_source_labels":pre["free_source_labels"],
        "source_component_sparse_rows":[[[i,pair(v)] for i,v in enumerate(row) if v]
                                        for row in free_source],
        "j7_j8_scalar_responses":[[pair(v) for v in row] for row in responses],
        "j7_nonzero_vector_indices":nonzero7,
        "j8_nonzero_vector_indices":nonzero8,
        "scalar_rank_two_minor":{"vector_indices":list(minor[:2]),
                                 "determinant":pair(minor[2])},
        "full_domain_vector_sparse_rows":[[[i,pair(v)] for i,v in enumerate(row) if v]
                                          for row in vectors],
        "bindings":{str(p.relative_to(ROOT)):digest(p)
                    for p in (nuisance_path,source_path,input_path,
                              input_receipt_path,output_path,cpp,
                              prior_scalar_path,prior_kernel_path,Path(__file__))},
    }
    output=BASE/"theta12_j6_j8_whole38_exact_selected_kernel_v1.json"
    output.write_text(json.dumps(report,sort_keys=True,indent=2)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),
                      "j7_nonzero":nonzero7,
                      "j8_nonzero":nonzero8,
                      "minor":report["scalar_rank_two_minor"]}))


if __name__=="__main__":main()
