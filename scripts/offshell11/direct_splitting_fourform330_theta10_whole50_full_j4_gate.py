#!/usr/bin/env python3
"""Exact full j4 correction membership for the 50D lower-liftable theta10 space."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import struct

from direct_splitting_fourform330_d1_320_theta12_j0123_joint import insert,separator

DIR=Path("results/direct_splitting_fourform330_d1_20261031")
P=65521


def sha(path):return sha256(path.read_bytes()).hexdigest()
def q(value):return Fraction(*value)
def pq(value):return [value.numerator,value.denominator]


def scalar_rank(rows):
    if not rows:return 0
    first=next(((x,y) for x,y in rows if x or y),None)
    if first is None:return 0
    a,b=first
    if any(a*y-b*x for x,y in rows):return 2
    return 1


def inverse(matrix):
    size=len(matrix)
    work=[list(row)+[Fraction(int(i==j)) for j in range(size)]
          for i,row in enumerate(matrix)]
    for col in range(size):
        pivot=next(row for row in range(col,size) if work[row][col])
        work[col],work[pivot]=work[pivot],work[col]
        scale=work[col][col]
        work[col]=[value/scale for value in work[col]]
        for row in range(size):
            if row==col:continue
            factor=work[row][col]
            if factor:
                work[row]=[a-factor*b for a,b in zip(work[row],work[col])]
    return [row[size:] for row in work]


def main():
    paths=[]
    def read(name):
        path=DIR/name;paths.append(path)
        return json.loads(path.read_text())
    old=read("theta12_necessary_j012_rank.json")
    rel=read("theta10_j0123_lift_relation_basis.json")
    scalar=read("theta10_j2_lift_scalar.json")
    fixed=read("theta12_j4_two_j2_witnesses.json")
    joint=read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    low_index={tuple(label):i for i,label in enumerate(old["source_labels"])}
    correction_labels=[tuple(label) for label in joint["source_labels"]]
    source_labels=[tuple(label) for label in rel["source_labels"]]
    assert len(correction_labels)==249 and len(source_labels)==650
    low_sector={};j4_corr={};j4_momentum={}
    branches=(("36","36"),("84","84p"),("84","84n"),("126","126"))
    for k in (3,4):
        for typ,branch in branches:
            for target in ("16","128"):
                low_sector[k,branch,target]=read(f"theta12_adjoint_k{k}_{branch}_j3_{target}.json")
    for typ,branch in branches:
        for target in ("16","128"):
            j4_corr[4,branch,target]=read(f"theta12_adjoint_k4_{branch}_j4_{target}.json")
            j4_corr[5,branch,target]=read(f"theta12_adjoint_k5_{branch}_j4_{target}.json")
            j4_momentum[branch,target]=read(f"theta10_momentum_pullback_k4_{branch}_j4_{target}.json")
    columns=[];labels=[]
    for label in correction_labels:
        k,typ,branch,copy=label
        if k<=3:
            vector=[q(row[low_index[label]]) for row in old["matrix_rows"]]
        else:
            vector=[Fraction(0)]*160
        for target,count in (("16",48),("128",68)):
            if k<3:
                vector += [Fraction(0)]*(2*count)
            else:
                values=low_sector[k,branch,target]["projected_d0_values_rational_pairs"][copy]
                assert len(values)==count
                vector += [q(v) for pair in values for v in pair]
        assert len(vector)==392
        if k<4:
            vector += [Fraction(0)]*356
        else:
            for target,count in (("16",72),("128",106)):
                values=j4_corr[4,branch,target]["projected_d0_values_rational_pairs"][copy]
                assert len(values)==count
                vector += [q(v) for pair in values for v in pair]
        assert len(vector)==748
        columns.append(vector);labels.append(label)
    for typ,branch in branches:
        n={"36":34,"84p":47,"84n":47,"126":55}[branch]
        for copy in range(n):
            vector=[Fraction(0)]*392
            for target,count in (("16",72),("128",106)):
                values=j4_corr[5,branch,target]["projected_d0_values_rational_pairs"][copy]
                assert len(values)==count
                vector += [q(v) for pair in values for v in pair]
            assert len(vector)==748
            columns.append(vector);labels.append((5,typ,branch,copy))
    assert len(columns)==432
    binary=DIR/"theta12_full_j4_mod_matrix.bin";paths.append(binary)
    raw=binary.read_bytes()
    assert raw[:8]==b"J4MOD001" and struct.unpack_from("<3I",raw,8)==(P,434,748)
    for i,vector in enumerate(columns):
        expected=struct.unpack_from("<748H",raw,20+1496*i)
        actual=[v.numerator*pow(v.denominator,-1,P)%P for v in vector]
        assert all(v.denominator%P for v in vector)
        if i<249:
            assert actual==list(expected)
        else:
            first=next(r for r,v in enumerate(expected) if v)
            scale=actual[first]*pow(expected[first],-1,P)%P
            assert scale and all(value==scale*expected[r]%P
                                 for r,value in enumerate(actual))
    kernels=[{i:q(value) for i,value in vector}
             for vector in rel["p0_kernel_vectors"]]
    assert len(kernels)==53
    leading_and_correction=[]
    residuals=[]
    for relation in rel["fifty_joint_relations"]:
        coefficients={i:q(value) for i,value in relation}
        leading=defaultdict(Fraction)
        for index,weight in coefficients.items():
            if index<249:continue
            for source,value in kernels[index-249].items():
                leading[source]+=weight*value
        leading={i:v for i,v in leading.items() if v}
        correction={i:v for i,v in coefficients.items() if i<249 and v}
        vector=[Fraction(0)]*392+[Fraction(0)]*356
        for source,weight in leading.items():
            k,typ,branch,copy=source_labels[source]
            if k!=4:continue
            for target,offset,count in (("16",0,72),("128",72,106)):
                values=j4_momentum[branch,target]["projected_momentum_values_rational_pairs"][copy]
                assert len(values)==count
                for row,pair in enumerate(values):
                    vector[392+2*(offset+row)]+=weight*q(pair[0])
                    vector[392+2*(offset+row)+1]+=weight*q(pair[1])
        for col,weight in correction.items():
            for row,value in enumerate(columns[col][392:],392):
                if value:vector[row]+=weight*value
        leading_and_correction.append((leading,correction))
        residuals.append(vector)
    for witness in scalar["independent_j2_witnesses"]:
        relation_index=witness["relation_index"]
        vector=residuals[relation_index]
        expected=[]
        for target in ("16","128"):
            expected += [q(v) for pair in fixed["sectors"][target]["outputs"][0 if relation_index==3 else 1]
                         for v in pair]
        assert vector[392:]==expected
    basis=[]
    for col,vector in enumerate(columns):insert(basis,vector,{col:Fraction(1)})
    correction_rank=len(basis)
    assert correction_rank>=348
    scalar_rows=[[q(v) for v in scalar["scalar_j2_responses_on_50_relation_basis"][r]]
                 for r in (0,2)]
    liftable=[];augmented=0
    obstruction_pivots=[]
    obstruction_columns=[]
    preliminary_duals=[]
    for t,vector in enumerate(residuals):
        before=list(basis)
        independent,relation=insert(basis,vector,{432+t:Fraction(1)})
        if independent:
            candidate=separator(before,vector,columns+[residuals[i] for i in obstruction_pivots])
            assert candidate is not None
            preliminary_duals.append(candidate[1])
            obstruction_columns.append({augmented:Fraction(1)})
            obstruction_pivots.append(t)
            augmented+=1
            continue
        assert relation.get(432+t)==1
        obstruction_columns.append({i:-relation.get(432+prior,0)
                                    for i,prior in enumerate(obstruction_pivots)
                                    if relation.get(432+prior,0)})
        response=[sum(value*scalar_rows[r][i-432]
                      for i,value in relation.items() if i>=432)
                  for r in range(2)]
        liftable.append((relation,response))
    assert len(liftable)==50-augmented
    scalar_rank_on_liftable=scalar_rank([r for _,r in liftable])
    scalar_factorization=[[scalar_rows[r][t] for t in obstruction_pivots]
                          for r in range(2)]
    assert all(scalar_rows[r][t]==
               sum(scalar_factorization[r][i]*value
                   for i,value in obstruction_columns[t].items())
               for r in range(2) for t in range(50))
    evaluation=[[sum(value*residuals[t][row] for row,value in dual.items())
                 for t in obstruction_pivots] for dual in preliminary_duals]
    evaluation_inverse=inverse(evaluation)
    target_duals=[]
    for scalar_row in scalar_factorization:
        coefficients=[sum(scalar_row[i]*evaluation_inverse[i][a]
                          for i in range(augmented))
                      for a in range(augmented)]
        dual=defaultdict(Fraction)
        for coefficient,preliminary in zip(coefficients,preliminary_duals):
            for row,value in preliminary.items():
                dual[row]+=coefficient*value
        dual={row:value for row,value in dual.items() if value}
        assert all(sum(value*column[row] for row,value in dual.items())==0
                   for column in columns)
        assert all(sum(value*residuals[t][row] for row,value in dual.items())==
                   scalar_rows[len(target_duals)][t] for t in range(50))
        target_duals.append(dual)
    witnesses=[]
    selected_responses=[]
    for relation,response in liftable:
        if scalar_rank(selected_responses+[response])>scalar_rank(selected_responses):
            selected_responses.append(response)
            witnesses.append({"relation_support":[[i,pq(v)] for i,v in sorted(relation.items()) if v],
                              "scalar_j2_response":[pq(v) for v in response]})
            if len(witnesses)==scalar_rank_on_liftable:break
    result={"schema":"theta10_whole50_full_j4_gate_v3","passed":True,
            "source_correction_columns":432,"target_real_rows":748,
            "correction_rank":correction_rank,"leading_lower_liftable_dimension":50,
            "new_j4_obstruction_rank":augmented,
            "j4_necessary_liftable_dimension":len(liftable),
            "scalar_j2_rank_on_j4_necessary_kernel":scalar_rank_on_liftable,
            "obstruction_pivot_relation_indices":obstruction_pivots,
            "obstruction_rows_on_50":[
                [[t,pq(obstruction_columns[t][r])]
                 for t in range(50) if r in obstruction_columns[t]]
                for r in range(augmented)],
            "scalar_j2_as_obstruction_rows":[[pq(value) for value in row]
                                              for row in scalar_factorization],
            "scalar_target_duals":[
                {"rows":[[row,pq(value)] for row,value in sorted(dual.items())],
                 "annihilates_all_correction_columns":True,
                 "pullback_equals_scalar_on_all_50":True}
                for dual in target_duals],
            "scalar_positive_witnesses":witnesses,
            "bindings":{str(path):sha(path) for path in paths},
            "boundary":"Complete invariant j0..4 necessary first-lift screen for the 50D degree-ten lower-liftable source family. Higher target j5+, noninvariant physical ABI holdouts, C_sigma, Fhat and full first lift remain open."}
    out=DIR/"theta10_whole50_full_j4_gate_v3.json"
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(out,sha(out),correction_rank,augmented,len(liftable),scalar_rank_on_liftable)


if __name__=="__main__":main()
