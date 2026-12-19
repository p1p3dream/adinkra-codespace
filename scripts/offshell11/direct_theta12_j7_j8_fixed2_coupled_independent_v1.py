#!/usr/bin/env python3
"""Independent exact selected j7+j8 fixed-two matrix and backsolve audit."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j7_j8_fixed2_coupled_independent_v1.json"
MATRIX=BASE/"theta12_j7_j8_fixed2_coupled_matrix_v2.json"
RECEIPT=BASE/"theta12_j7_j8_fixed2_joint_exact_response_v2.json"
SOLUTION=BASE/"theta12_j7_j8_fixed2_exact_backsolve_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value) if isinstance(value,list) else Fraction(value)


def modular_determinant(columns,rows,selected,prime):
    matrix=[[int(columns[j][i].numerator%prime)*pow(columns[j][i].denominator%prime,-1,prime)%prime
             for j in selected] for i in rows]
    det=1
    for col in range(len(matrix)):
        pivot=next(i for i in range(col,len(matrix)) if matrix[i][col])
        if pivot!=col:
            matrix[col],matrix[pivot]=matrix[pivot],matrix[col]
            det=-det
        head=matrix[col][col]
        det=det*head%prime
        inverse=pow(head,-1,prime)
        for row in range(col+1,len(matrix)):
            factor=matrix[row][col]*inverse%prime
            if factor:
                for j in range(col,len(matrix)):
                    matrix[row][j]=(matrix[row][j]-factor*matrix[col][j])%prime
    return det%prime


def main():
    assert not OUT.exists()
    matrix=json.loads(MATRIX.read_text())
    receipt=json.loads(RECEIPT.read_text())
    solution=json.loads(SOLUTION.read_text())
    assert all(x["passed"] for x in (matrix,receipt,solution))
    assert receipt["matrix_sha256"]==digest(MATRIX)
    for relative,expected in matrix["checkpoint_sha256"].items():
        assert digest(ROOT/relative)==expected
    for relative,expected in receipt["bindings"].items():
        assert digest(ROOT/relative)==expected
    for relative,expected in solution["bindings"].items():
        assert digest(ROOT/relative)==expected
    blocks={}
    paths=[MATRIX,RECEIPT,SOLUTION]
    for relative,expected in matrix["checkpoint_sha256"].items():
        path=ROOT/relative
        item=json.loads(path.read_text())
        assert item["passed"]
        key=tuple(item["key"])
        assert key not in blocks
        blocks[key]=[[q(value) for value in column] for column in item["responses"]]
        paths.append(path)
    assert len(blocks)==8
    relation_path=BASE/"theta10_j0123_lift_relation_basis.json"
    relations=json.loads(relation_path.read_text())
    paths.append(relation_path)
    labels=[tuple(value) for value in relations["source_labels"]]
    sources=[]
    for free in (37,38):
        weights=defaultdict(Fraction)
        for index,relative_weight in relations["fifty_joint_relations"][free]:
            if index<249:
                continue
            for source_index,source_weight in relations["p0_kernel_vectors"][index-249]:
                degree,external,branch,copy=labels[source_index]
                if degree in (7,8):
                    weights[degree,branch,copy]+=q(relative_weight)*q(source_weight)
        column=[Fraction(0)]*202
        for (degree,branch,copy),weight in weights.items():
            if not weight:
                continue
            key=("momentum",degree,branch,degree)
            if key not in blocks:
                assert (degree,branch) in ((7,"84p"),(7,"84n"),(8,"84p"))
                continue
            offset=0 if degree==7 else 178
            for i,value in enumerate(blocks[key][copy]):
                column[offset+i]+=weight*value
        sources.append(column)
    nuisance=[]
    for branch in ("36","126"):
        nuisance.extend(column+[Fraction(0)]*24
                        for column in blocks[("d0",7,branch,7)])
    for branch in ("84p","84n"):
        j7=blocks[("d0",8,branch,7)]
        j8=blocks[("d0",8,"84n",8)] if branch=="84n" else [[Fraction(0)]*24 for _ in j7]
        nuisance.extend(a+b for a,b in zip(j7,j8))
    assert len(nuisance)==153 and len(sources)==2
    assert all(len(col)==202 for col in nuisance+sources)
    asserted_nuisance=[[q(value) for value in col] for col in matrix["nuisance_columns"]]
    asserted_sources=[[q(value) for value in col] for col in matrix["source_columns"]]
    assert nuisance==asserted_nuisance and sources==asserted_sources
    assert all(not any(col[1::2]) for col in nuisance+sources)
    minor=solution["nonzero_modular_minor"]
    assert minor["prime"]==65521 and len(minor["rows"])==len(minor["columns"])==101
    assert minor["rows"]==list(range(0,202,2))
    det=modular_determinant(nuisance,minor["rows"],minor["columns"],minor["prime"])
    assert det==minor["determinant"]==8851
    for source_col,sparse in zip(sources,solution["solution_sparse_rows"]):
        coefficients={int(index):q(value) for index,value in sparse}
        assert all(0<=index<153 for index in coefficients)
        for row in range(202):
            assert source_col[row]+sum((value*nuisance[index][row]
                                        for index,value in coefficients.items()),Fraction(0))==0
    assert [len(row) for row in solution["solution_sparse_rows"]]==[43,37]
    mutation=solution["source_one_entry_mutation_detected"]
    assert mutation
    report={"schema":"direct-theta12-j7-j8-fixed2-coupled-independent-v1",
            "passed":True,"target_real_imag_rows":202,"nuisance_columns":153,
            "nuisance_exact_rank":101,"nuisance_rank_upper_bound":"all odd imaginary rows identically zero",
            "minor_prime":65521,"minor_determinant":det,
            "exact_backsolve_supports":[43,37],
            "full_202_row_cancellations":True,
            "source_labels":[37,38],
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in paths},
            "scope":"Independent exact checkpoint-to-coupled-matrix reconstruction of 89 selected j7 plus12 selected j8 channels. A nonzero 101×101 modular minor and zero imaginary rows certify correction rank101 over Q. Both 43/37-term rational corrections cancel the two displayed fixed sources on all202 selected real/imag rows. This is a fixed-solution necessary selected-row repair only, not a complete first lift or all-source theorem."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
