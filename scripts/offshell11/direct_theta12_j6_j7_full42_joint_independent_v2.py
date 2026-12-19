#!/usr/bin/env python3
"""Independent exact reconstruction of the selected j6+j7 coupled gate."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_j6_j7_full42_joint_independent_v2.json"
PRODUCER=BASE/"theta12_j6_j7_full42_joint_v2.json"
SUPPORT=BASE/"theta12_j6_j7_k7_84p_support_independent_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(x):
    return Fraction(*x) if isinstance(x,list) else Fraction(x)


def read(name):
    path=BASE/name
    data=json.loads(path.read_text())
    assert data["passed"],name
    return data,path


def columns(pattern,total,dimension):
    paths=sorted(BASE.glob(pattern))
    batches=[json.loads(path.read_text()) for path in paths]
    batches.sort(key=lambda item:item["start"])
    index=0
    for item in batches:
        assert item["passed"] and item["start"]==index
        index+=item["count"]
    assert index==total,(pattern,index,total)
    result=[[q(component) for row in col for component in row]
            for item in batches for col in item["responses"]]
    assert len(result)==total and all(len(col)==dimension for col in result)
    return result,paths,batches


def weights(path,expected_rows):
    with path.open() as stream:
        header=list(map(int,stream.readline().split()))
        assert header[0]==expected_rows and header[1]==633 and header[2]==1200
        result={}
        for line in stream:
            parts=line.split()
            if not parts:
                continue
            index=int(parts[0])
            result[index]={int(k):Fraction(v) for k,v in (term.split(":") for term in parts[1:])}
    assert len(result)==expected_rows
    return result


def accumulate(out,col,coefficient):
    if coefficient:
        for i,value in enumerate(col):
            if value:
                out[i]+=coefficient*value


def rank(columns):
    pivots={}
    for column in columns:
        v={i:value for i,value in enumerate(column) if value}
        while v:
            pivot=min(v)
            prior=pivots.get(pivot)
            if prior is None:
                scale=v[pivot]
                pivots[pivot]={i:value/scale for i,value in v.items()}
                break
            factor=v[pivot]
            for i,value in prior.items():
                updated=v.get(i,0)-factor*value
                if updated:
                    v[i]=updated
                else:
                    v.pop(i,None)
    return len(pivots)


def dot(a,b):
    return sum((a[i]*b[i] for i in range(len(a)) if a[i] and b[i]),Fraction(0))


def main():
    assert not OUT.exists()
    producer=json.loads(PRODUCER.read_text())
    assert producer["passed"] and digest(PRODUCER)=="2fbea7a91b164a01482f40254922027aacb4cb23dfdfa4f76546660dd0f18896"
    support=json.loads(SUPPORT.read_text())
    assert support["passed"] and support["nonempty_preadjoint_coefficient_cells"]=={"84p":[0,0],"84n":[1040,833]}
    paths=[PRODUCER,SUPPORT]
    source6={};source7={};correction6={}
    for branch,total in (("36",24),("84p",32),("84n",32),("126",30)):
        source6[branch],used,_=columns(f"theta12_j6_full89_source_{branch}_copy*_v1.json",total,178)
        paths+=used
    for branch,total in (("36",15),("84p",20),("84n",20),("126",23)):
        source7[branch],used,_=columns(f"theta12_j7_full42_source_{branch}_copy*_v1.json",total,88)
        paths+=used
    for branch,total in (("36",34),("84n",47),("126",65)):
        correction6[branch],used,_=columns(f"theta12_j6_full89_correction_{branch}_copy*_v1.json",total,178)
        paths+=used
    correction7,used,correction7_items=columns("theta12_j7_j5scalar_12p_correction_copy*_v1.json",47,88)
    highest84="results/direct_splitting_fourform330_d1_20261031/theta12_source_highest_fast_k5_84.json"
    assert all(highest84 in item["bindings"] for item in correction7_items)
    paths+=used
    for branch in ("84p","84n"):
        assert all(not any(col) for col in source6[branch])
    for branch in ("36","84p","126"):
        assert all(not any(col) for col in source7[branch])

    ppaths=sorted(BASE.glob("theta12_k7_84p_j6_j7_copy*_v1.json"))
    pitems=[json.loads(path.read_text()) for path in ppaths]
    pitems.sort(key=lambda item:item["start"])
    index=0
    for item in pitems:
        assert item["passed"] and item["start"]==index
        index+=item["count"]
    assert index==47
    paths+=ppaths
    p6=[[q(component) for row in col for component in row]
        for item in pitems for col in item["j6_responses"]]
    p7=[[q(component) for row in col for component in row]
        for item in pitems for col in item["j7_responses"]]
    assert len(p6)==len(p7)==47 and all(not any(col) for col in p6+p7)
    npaths=sorted(BASE.glob("theta12_j6_full89_correction_84n_copy*_v1.json"))
    nitems=sorted((json.loads(path.read_text()) for path in npaths),key=lambda item:item["start"])
    assert [value for item in pitems for value in item["basis_supports"]]==[
        value for item in nitems for value in item["basis_supports"]]
    highest="results/direct_splitting_fourform330_d1_20261031/theta12_source_highest_fast_k5_84.json"
    assert all(item["bindings"][highest]==pitems[0]["bindings"][highest]
               for item in pitems+nitems)
    assert all(item["j6_target_rows"]==pitems[0]["j6_target_rows"] and
               item["j7_target_masks"]==pitems[0]["j7_target_masks"] for item in pitems)

    relation,rpath=read("theta10_j0123_lift_relation_basis.json")
    scalar,spath=read("theta12_full_j5_exact_survivor_scalar_v1.json")
    paths += [rpath,spath]
    labels=[tuple(label) for label in relation["source_labels"]]
    correction_path=BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.corrections"
    null_path=BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
    paths += [correction_path,null_path]
    corrections=weights(correction_path,42)
    null=weights(null_path,82)
    frees=scalar["source_kernel_free_relation_indices"]
    assert len(frees)==42 and producer["source_free_indices"]==frees
    sources=[]
    for free in frees:
        j6=[Fraction(0)]*178
        j7=[Fraction(0)]*88
        for index,rel_coeff in relation["fifty_joint_relations"][free]:
            if index<249:
                continue
            for source_index,source_coeff in relation["p0_kernel_vectors"][index-249]:
                degree,typ,branch,copy=labels[source_index]
                coefficient=q(rel_coeff)*q(source_coeff)
                if degree==6:
                    accumulate(j6,source6[branch][copy],coefficient)
                elif degree==7:
                    accumulate(j7,source7[branch][copy],coefficient)
        for column,coefficient in corrections[free].items():
            if 432<=column<=465:
                accumulate(j6,correction6["36"][column-432],coefficient)
            elif 568<=column<=632:
                accumulate(j6,correction6["126"][column-568],coefficient)
        sources.append(j6+j7)
    assert len(sources)==42
    prior=[]
    for vector in null.values():
        out=[Fraction(0)]*178
        active=False
        for column,coefficient in vector.items():
            if 432<=column<=465:
                accumulate(out,correction6["36"][column-432],coefficient)
                active=True
            elif 568<=column<=632:
                accumulate(out,correction6["126"][column-568],coefficient)
                active=True
        if active:
            prior.append(out+[Fraction(0)]*88)
    assert len(prior)==39
    nuisance=prior+[a+b for a,b in zip(p6,p7)]+[
        a+b for a,b in zip(correction6["84n"],correction7)]
    assert len(nuisance)==133 and all(len(col)==266 for col in nuisance+sources)
    ranks=[rank(nuisance),rank(nuisance+sources)]
    assert ranks==[76,80],ranks
    scalars=[[q(value) for value in scalar["scalar_rows"][row]] for row in (14,16)]
    assert all(len(row)==42 for row in scalars)
    augmented=[col+[Fraction(0),Fraction(0)] for col in nuisance]+[
        col+[scalars[0][i],scalars[1][i]] for i,col in enumerate(sources)]
    assert rank(augmented)==80
    duals=[]
    for sparse,scale_pair,scalar_row in zip(producer["j5_scalar_target_dual_sparse_integer_rows"],
                                            producer["j5_scalar_target_dual_scales"],scalars):
        vector=[Fraction(0)]*266
        for index,value in sparse:
            assert vector[index]==0
            vector[index]=Fraction(value)
        scale=q(scale_pair)
        assert sum(bool(value) for value in vector)==80
        assert all(dot(vector,col)==0 for col in nuisance)
        assert all(dot(vector,col)==scale*value for col,value in zip(sources,scalar_row))
        duals.append(vector)
    assert rank(scalars)==2
    row=next(i for i,value in enumerate(duals[0]) if value)
    assert producer["one_entry_mutation"]=={"target_row":row,"first_dual_response":int(duals[0][row])}
    report={"schema":"direct-theta12-j6-j7-full42-joint-independent-v2",
            "passed":True,"target_rows":266,"source_relations":42,
            "nuisance_columns":133,"nuisance_rank":76,"joined_rank":80,
            "compatible_source_dimension":38,"scalar_augmented_rank":80,
            "j5_scalar_rank_on_compatible_kernel":0,
            "dual_supports":[80,80],"dual_nuisance_zero_checks":266,
            "dual_source_pullback_checks":84,
            "k7_84p_structural_zero_and_w_mutation_bound":digest(SUPPORT),
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in paths},
            "scope":"Exact independent selected j6+j7 266-row coupled replay, including 39 prior correction-null variations and all47 k7/84p plus47 k7/84n shared correction columns. The two target duals annihilate all133 nuisance columns and pull back to j5 scalar rows on all42 source relations. Only necessary strict first-lift selected-row information; no full target or generic-null conclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
