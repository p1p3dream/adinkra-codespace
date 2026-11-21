#!/usr/bin/env python3
"""Reassemble the fixed-two j6+j7+j8 selected operator and test its duals."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j6_j8_fixed2_duals_independent_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(name):
    path=BASE/name
    return json.loads(path.read_text())


def q(value):
    return Fraction(*value) if isinstance(value,list) else Fraction(value)


def vector_from_sparse(sparse,size):
    out=[Fraction(0)]*size
    for index,value in sparse:
        out[index]=q(value)
    return out


def parse_null(path):
    lines=path.read_text().splitlines()
    assert lines[0]=="82 633 1200"
    answer=[]
    for line in lines[1:]:
        pieces=line.split()
        answer.append({int(key):Fraction(value) for key,value in
                       (token.split(":") for token in pieces[1:])})
    assert len(answer)==82
    return answer


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Fraction(0))


def mod_rank(columns,prime):
    pivots={}
    for col in columns:
        vec={i:int(value.numerator%prime*pow(value.denominator%prime,-1,prime)%prime)
             for i,value in enumerate(col) if value}
        while vec:
            index=min(vec)
            if index not in pivots:
                inv=pow(vec[index],-1,prime)
                pivots[index]={i:value*inv%prime for i,value in vec.items()}
                break
            factor=vec[index]
            for i,value in pivots[index].items():
                updated=(vec.get(i,0)-factor*value)%prime
                if updated:
                    vec[i]=updated
                else:
                    vec.pop(i,None)
    return len(pivots)


def main():
    assert not OUT.exists()
    producer_path=BASE/"theta12_j6_j8_fixed2_exact_duals_v1.json"
    producer=read(producer_path.name)
    assert producer["passed"] and digest(producer_path)=="eae9ae46e36b2813388d31971e74894d066ea5518917c3aeb5bc15aa712401b0"
    for relative,expected in producer["bindings"].items():
        assert digest(ROOT/relative)==expected
    frozen=read("theta12_j7_j8_fixed2_coupled_matrix_v2.json")
    back=read("theta12_j6_fixed2_backspill_v1.json")
    solution=read("theta12_j7_j8_fixed2_exact_backsolve_v1.json")
    checkpoints={branch:read(f"theta12_j6_omitted_correction_{branch}_v1.json")
                 for branch in ("36","126","84p","84n")}
    for branch,checkpoint in checkpoints.items():
        assert checkpoint["passed"]
        assert digest(BASE/f"theta12_j6_omitted_correction_{branch}_v1.json")==read("theta12_j6_j8_fixed2_joint_matrix_v1.json")["checkpoint_sha256"][str((BASE/f"theta12_j6_omitted_correction_{branch}_v1.json").relative_to(ROOT))]
    response={branch:[[q(value) for value in col] for col in checkpoint["responses"]]
              for branch,checkpoint in checkpoints.items()}
    assert [len(response[b]) for b in ("36","126","84p","84n")]==[34,55,51,51]
    assert all(len(col)==226 for cols in response.values() for col in cols)
    correction_j6=response["36"]+response["126"]+[[Fraction(0)]*226 for _ in range(64)]
    assert len(correction_j6)==153
    prior=parse_null(BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.correction_null")
    null_j6=[]
    for sparse in prior:
        col=[Fraction(0)]*226
        for index,weight in sparse.items():
            if 466<=index<517:
                source=response["84p"][index-466]
            elif 517<=index<568:
                source=response["84n"][index-517]
            else:
                continue
            for i,value in enumerate(source):
                col[i]+=weight*value
        null_j6.append(col)
    assert len(null_j6)==82
    fixed_source_j6=[]
    for residual_sparse,correction_sparse in zip(back["nonzero_residuals"],solution["solution_sparse_rows"]):
        residual=vector_from_sparse(residual_sparse,226)
        source=residual.copy()
        for index,value in correction_sparse:
            weight=q(value)
            for row,coefficient in enumerate(correction_j6[index]):
                source[row]-=weight*coefficient
        fixed_source_j6.append(source)
    assert len(fixed_source_j6)==2
    frozen_corrections=[[q(value) for value in col] for col in frozen["nuisance_columns"]]
    frozen_sources=[[q(value) for value in col] for col in frozen["source_columns"]]
    assert len(frozen_corrections)==153 and len(frozen_sources)==2
    nuisance=[a+b for a,b in zip(correction_j6,frozen_corrections)]
    nuisance.extend(col+[Fraction(0)]*202 for col in null_j6)
    sources=[a+b for a,b in zip(fixed_source_j6,frozen_sources)]
    assert len(nuisance)==235 and all(len(col)==428 for col in nuisance+sources)
    matrix=read("theta12_j6_j8_fixed2_joint_matrix_v1.json")
    assert matrix["passed"]
    for actual,archived in zip(nuisance,matrix["nuisance_columns"]):
        assert actual==[q(value) for value in archived]
    for actual,archived in zip(sources,matrix["source_columns"]):
        assert actual==[q(value) for value in archived]
    duals=[vector_from_sparse(row,428) for row in producer["dual_sparse_rational_rows"]]
    assert [sum(bool(x) for x in dual) for dual in duals]==[175,175]
    for dual in duals:
        for col in nuisance:
            assert dot(dual,col)==0
    responses=[[dot(dual,col) for col in sources] for dual in duals]
    assert responses==[[q(value) for value in row] for row in producer["source_response_matrix"]]
    determinant=responses[0][0]*responses[1][1]-responses[0][1]*responses[1][0]
    assert determinant==q(producer["source_response_determinant"]) and determinant
    ranks={str(prime):[mod_rank(nuisance,prime),mod_rank(nuisance+sources,prime)]
           for prime in (65521,65537)}
    assert all(value==[174,176] for value in ranks.values())
    mutated=nuisance[0].copy();mutated[next(i for i,x in enumerate(duals[0]) if x)]+=1
    assert dot(duals[0],mutated)!=0
    report={"schema":"direct-theta12-j6-j8-fixed2-duals-independent-v1","passed":True,
            "target_rows":428,"nuisance_columns":235,"source_columns":2,
            "checkpoint_columns":{"36":34,"126":55,"84p":51,"84n":51},
            "prior_null_columns":82,"exact_reassembled_matrix_match":True,
            "dual_supports":[175,175],"dual_correction_products_zero":470,
            "source_response_matrix":[[str(value) for value in row] for row in responses],
            "source_response_determinant":str(determinant),"modular_ranks":ranks,
            "one_cell_mutation_detected":True,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            [producer_path,BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json",
                             BASE/"theta12_j7_j8_fixed2_coupled_matrix_v2.json",
                             BASE/"theta12_j6_fixed2_backspill_v1.json",
                             BASE/"theta12_j7_j8_fixed2_exact_backsolve_v1.json",
                             BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.correction_null",
                             *(BASE/f"theta12_j6_omitted_correction_{branch}_v1.json" for branch in ("36","126","84p","84n"))]},
            "scope":"Two displayed fixed source directions on 428 selected j6+j7+j8 real/imag rows. Exact duals obstruct this plane under 235 allowed selected-row correction columns. Other leading sources and full target remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
