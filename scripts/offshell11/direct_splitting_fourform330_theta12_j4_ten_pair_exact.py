#!/usr/bin/env python3
"""Exact ten-pair j4 quotient gate with all k5 channels annihilated upstream."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta12_adjoint_sector as adj
from direct_splitting_fourform330_d1_320_theta12_j0123_joint import insert, separator

DIR = Path("results/direct_splitting_fourform330_d1_20261031")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value)


def pq(value):
    return [value.numerator,value.denominator]


def main():
    paths=[]
    def read(name):
        path=DIR/name
        paths.append(path)
        return json.loads(path.read_text())
    old=read("theta12_necessary_j012_rank.json")
    joint=read("theta12_j0123_42term_joint_36_84p_84n_126.json")
    defect=read("theta12_j4_two_j2_witnesses.json")
    old_index={tuple(label):i for i,label in enumerate(old["source_labels"])}
    sectors={}
    for k in (3,4):
        for branch in ("36","84p","84n","126"):
            for target in ("16","128"):
                sectors[k,branch,3,target]=read(f"theta12_adjoint_k{k}_{branch}_j3_{target}.json")
    for branch in ("36","84p","84n","126"):
        sectors[4,branch,4,"16"]=read(f"theta12_adjoint_k4_{branch}_j4_16.json")
    columns=[]
    labels=[tuple(label) for label in joint["source_labels"]]
    for label in labels:
        k,typ,branch,copy=label
        if k<=3:
            vector=[q(row[old_index[label]]) for row in old["matrix_rows"]]
        else:
            vector=[Fraction(0)]*160
        for target,count in (("16",48),("128",68)):
            if k<3:
                vector += [Fraction(0)]*(2*count)
            else:
                values=sectors[k,branch,3,target]["projected_d0_values_rational_pairs"][copy]
                assert len(values)==count
                vector += [q(component) for pair in values for component in pair]
        assert len(vector)==392
        if k==4:
            values=sectors[4,branch,4,"16"]["projected_d0_values_rational_pairs"][copy]
            vector += [q(values[r][0])-q(values[r+36][0]) for r in range(10)]
        else:
            vector += [Fraction(0)]*10
        columns.append(vector)
    assert len(columns)==249
    query_checks=[]
    for label,branch in (("36","36"),("84","84p"),("84","84n"),("126","126")):
        query,term_count,target,pair_path=adj.query(5,label,branch,4,"16")
        paths.append(pair_path)
        keys=0
        for by_key in query.values():
            for rows in by_key.values():
                keys += 1
                for r in range(10):
                    assert rows.get(r,(0,0))==rows.get(r+36,(0,0))
        query_checks.append({"branch":branch,"query_keys":keys,"raw_terms":term_count,
                             "paired_rows":10,"all_equal":True})
    fixed=[]
    for witness in range(2):
        values=defect["sectors"]["16"]["outputs"][witness]
        fixed.append([Fraction(0)]*392+
                     [q(values[r][0])-q(values[r+36][0]) for r in range(10)])
    basis=[]
    for i,column in enumerate(columns):insert(basis,column,{i:Fraction(1)})
    rank=len(basis)
    assert rank>=185
    duals=[]
    augmented=[]
    for j,d in enumerate(fixed):
        dual=separator(basis,d,columns+augmented)
        independent,_=insert(basis,d,{-j-1:Fraction(1)})
        if independent:
            assert dual is not None
            duals.append(dual[1])
            augmented.append(d)
    pairings=[[sum(value*d[row] for row,value in dual.items()) for d in fixed]
              for dual in duals]
    determinant=(pairings[0][0]*pairings[1][1]-pairings[0][1]*pairings[1][0]
                 if len(pairings)==2 else Fraction(0))
    result={"schema":"theta12_j4_ten_pair_exact_v1","passed":True,
            "source_columns_k0_4":249,"lower_target_rows":392,
            "ten_pair_target_rows":10,"source_rank":rank,
            "augmented_rank":len(basis),"defect_responses":
                [[pq(x) for x in vector[392:]] for vector in fixed],
            "duals":[{"rows":[[r,pq(v)] for r,v in sorted(dual.items())],
                      "defect_pairings":[pq(x) for x in row]}
                     for dual,row in zip(duals,pairings)],
            "dual_response_determinant":pq(determinant),
            "k5_pre_adjoint_identity":query_checks,
            "bindings":{str(path):sha(path) for path in paths},
            "boundary":"Exact ten-pair j4 necessary quotient for two displayed theta-ten witnesses. k5 annihilation holds on all source weight vectors by pre-adjoint target-row equality. Other theta-ten leading symbols and higher theta-eleven target grades remain open."}
    out=DIR/"theta12_j4_ten_pair_exact.json"
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(out,sha(out),rank,len(basis),pq(determinant),
          [len(dual) for dual in duals])


if __name__=="__main__":main()
