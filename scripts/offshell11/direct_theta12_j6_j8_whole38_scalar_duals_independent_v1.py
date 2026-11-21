#!/usr/bin/env python3
"""Independent exact whole38 selected j6 scalar pullback audit."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j6_j8_whole38_scalar_duals_independent_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(name):
    return json.loads((BASE/name).read_text())


def q(value):
    return Fraction(*value) if isinstance(value,list) else Fraction(value)


def parse_sparse(path,count):
    lines=path.read_text().splitlines()
    assert lines[0]==f"{count} 633 1200"
    result={}
    for line in lines[1:]:
        parts=line.split(); index=int(parts[0])
        result[index]={int(key):Fraction(value) for key,value in
                       (token.split(":") for token in parts[1:])}
    assert len(result)==count
    return result


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Fraction(0))


def main():
    assert not OUT.exists()
    receipt_path=BASE/"theta12_j6_j8_whole38_exact_scalar_duals_v1.json"
    receipt=read(receipt_path.name)
    assert receipt["passed"] and digest(receipt_path)=="0aeb650b4532461f051b8c28c084486b2391baf6397b1f3b28cc5651903acffc"
    for relative,expected in receipt["bindings"].items():
        assert digest(ROOT/relative)==expected
    nuisance_archive=read("theta12_j6_j8_fixed2_joint_matrix_v1.json")
    nuisance=[[q(x) for x in col] for col in nuisance_archive["nuisance_columns"]]
    assert len(nuisance)==235 and all(len(col)==428 for col in nuisance)
    source6={branch:[[q(x) for x in col] for col in
                    read(f"theta12_j6_omitted_source_{branch}_v1.json")["responses"]]
             for branch in ("84p","84n")}
    correction6={branch:[[q(x) for x in col] for col in
                        read(f"theta12_j6_omitted_correction_{branch}_v1.json")["responses"]]
                 for branch in ("84p","84n")}
    assert all(len(cols)==32 for cols in source6.values())
    assert all(len(cols)==51 for cols in correction6.values())
    blocks={key:[[q(x) for x in col] for col in
                 read(f"theta12_j7_j8_fixed2_block_{key}_v2.json")["responses"]]
            for key in ("momentum_7_36_j7","momentum_7_126_j7","momentum_8_84n_j8")}
    assert [len(blocks[key]) for key in blocks]==[15,23,13]
    relation=read("theta10_j0123_lift_relation_basis.json")
    labels=[tuple(value) for value in relation["source_labels"]]
    scalar=read("theta12_full_j5_exact_survivor_scalar_v1.json")
    frees=scalar["source_kernel_free_relation_indices"]
    assert len(frees)==42
    particular=parse_sparse(BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.corrections",42)
    kernel=read("theta12_j6_j7_full42_kernel_basis_v1.json")
    assert len(kernel["source_free_kernel_sparse_vectors"])==38
    base=[]
    for free in frees:
        target=[Fraction(0)]*428
        for index,weight in relation["fifty_joint_relations"][free]:
            if index<249:
                continue
            for source_index,source_weight in relation["p0_kernel_vectors"][index-249]:
                degree,typ,branch,copy=labels[source_index]
                if degree==6 and branch in source6:
                    response,offset=source6[branch][copy],0
                elif degree==7 and branch in ("36","126"):
                    response,offset=blocks[f"momentum_7_{branch}_j7"][copy],226
                elif degree==8 and branch=="84n":
                    response,offset=blocks["momentum_8_84n_j8"][copy],404
                else:
                    continue
                factor=q(weight)*q(source_weight)
                for row,value in enumerate(response):
                    target[offset+row]+=factor*value
        for index,weight in particular[free].items():
            if 466<=index<517:
                response=correction6["84p"][index-466]
            elif 517<=index<568:
                response=correction6["84n"][index-517]
            else:
                continue
            for row,value in enumerate(response):
                target[row]+=weight*value
        base.append(target)
    assert len(base)==42
    scalar_rows=[[q(x) for x in scalar["scalar_rows"][row]] for row in (18,19,20,21)]
    source38=[];scalar38=[]
    for vector in kernel["source_free_kernel_sparse_vectors"]:
        target=[Fraction(0)]*428
        head=[Fraction(0)]*4
        for index,value in vector:
            if index<133:
                continue
            source_index=index-133
            weight=q(value)
            for row,coefficient in enumerate(base[source_index]):
                target[row]+=weight*coefficient
            for row,values in enumerate(scalar_rows):
                head[row]+=weight*values[source_index]
        source38.append(target);scalar38.append(head)
    archive=read("theta12_j6_j8_whole38_joint_matrix_v1.json")
    assert source38==[[q(x) for x in col] for col in archive["source_columns"]]
    assert scalar38==[[q(x) for x in col] for col in archive["j6_scalar_rows"]]
    fixed=[[q(x) for x in col] for col in nuisance_archive["source_columns"]]
    for free,index in ((37,0),(38,1)):
        assert source38[kernel["source_free_kernel_labels"].index(free)]==fixed[index]
    duals=[]
    for sparse in receipt["dual_sparse_rational_rows"]:
        dual=[Fraction(0)]*428
        for index,value in sparse:
            dual[index]=q(value)
        duals.append(dual)
    assert [sum(bool(value) for value in dual) for dual in duals]==[194,194]
    for dual in duals:
        for col in nuisance:
            assert dot(dual,col)==0
    for col,head in zip(source38,scalar38):
        assert dot(duals[0],col)==head[0]
        assert dot(duals[1],col)==head[2]
        assert head[1]==head[3]==0
    i,j=receipt["j6_scalar_source_rank_two_minor_labels"]
    minor=scalar38[i][0]*scalar38[j][2]-scalar38[j][0]*scalar38[i][2]
    assert minor==q(receipt["j6_scalar_source_rank_two_minor"])==57987072
    mutated=nuisance[0].copy()
    pivot=next(index for index,value in enumerate(duals[0]) if value)
    mutated[pivot]+=1
    assert dot(duals[0],mutated)==duals[0][pivot]!=0
    report={"schema":"direct-theta12-j6-j8-whole38-scalar-duals-independent-v1",
            "passed":True,"selected_target_rows":428,"nuisance_columns":235,
            "source_relations":38,"exact_source_matrix_reassembled":True,
            "dual_supports":[194,194],"exact_nuisance_products_zero":470,
            "exact_source_scalar_pullbacks":76,"imaginary_scalar_rows_zero":True,
            "free37_38_fixed_source_match":True,"scalar_rank_two_minor":str(minor),
            "one_entry_mutation_detected":True,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            [receipt_path,BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json",
                             BASE/"theta12_j6_j8_whole38_joint_matrix_v1.json",
                             BASE/"theta10_j0123_lift_relation_basis.json",
                             BASE/"theta12_full_j5_exact_survivor_scalar_v1.json",
                             BASE/"theta12_j6_j7_full42_kernel_basis_v1.json",
                             BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.corrections",
                             *(BASE/f"theta12_j6_omitted_source_{b}_v1.json" for b in ("84p","84n")),
                             *(BASE/f"theta12_j6_omitted_correction_{b}_v1.json" for b in ("84p","84n")),
                             *(BASE/f"theta12_j7_j8_fixed2_block_{key}_v2.json" for key in blocks)]},
            "scope":"All 38 frozen source relations in the selected 428-row j6+j7+j8 necessary first-lift system. The exact duals force both j6 scalar coordinates to zero for this selected correction family. Full target, alternative parent, and complete lift claims remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
