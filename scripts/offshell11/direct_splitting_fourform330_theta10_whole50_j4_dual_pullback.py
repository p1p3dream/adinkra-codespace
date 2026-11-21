#!/usr/bin/env python3
"""Pull two exact j4 correction cokernel rows to the full 50D leading space."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

DIR = Path("results/direct_splitting_fourform330_d1_20261031")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value)


def pq(value):
    return [value.numerator,value.denominator]


def rank(rows):
    basis={}
    for original in rows:
        work={i:value for i,value in enumerate(original) if value}
        for pivot in sorted(basis):
            factor=work.get(pivot,0)
            if not factor:continue
            for key,value in basis[pivot].items():
                next_value=work.get(key,0)-factor*value
                if next_value:work[key]=next_value
                else:work.pop(key,None)
        if work:
            pivot=min(work);scale=work[pivot]
            basis[pivot]={i:value/scale for i,value in work.items()}
    return len(basis)


def main():
    paths=[]
    def read(name):
        path=DIR/name
        paths.append(path)
        return json.loads(path.read_text())
    rel=read("theta10_j0123_lift_relation_basis.json")
    scalar=read("theta10_j2_lift_scalar.json")
    gate=read("theta12_j4_ten_pair_exact.json")
    low=read("theta12_necessary_j012_rank.json")
    labels=[tuple(x) for x in rel["source_labels"]]
    assert len(labels)==650 and len(rel["p0_kernel_vectors"])==53
    assert len(rel["fifty_joint_relations"])==50
    low_index={tuple(x):i for i,x in enumerate(low["target_row_labels"])}
    duals=[{r:q(value) for r,value in entry["rows"]} for entry in gate["duals"]]
    assert len(duals)==2
    momentum={}
    for k in range(5):
        for ext,branch in sorted({(e,b) for degree,e,b,_ in labels if degree==k}):
            for target in ("16","128") if k<4 else ("16",):
                name=f"theta10_momentum_pullback_k{k}_{branch}_j{k}_{target}.json"
                if (DIR/name).exists():momentum[k,ext,branch,target]=read(name)
    pulled=[[Fraction(0)]*650 for _ in duals]
    for column,(k,ext,branch,copy) in enumerate(labels):
        if k<3:
            for target in ("16","128"):
                data=momentum.get((k,ext,branch,target))
                if data is None:continue
                values=data["projected_momentum_values_rational_pairs"][copy]
                for t,(real,imag) in enumerate(values):
                    for i,dual in enumerate(duals):
                        pulled[i][column]+=dual.get(low_index[(k,target,t,"re")],0)*q(real)
                        pulled[i][column]+=dual.get(low_index[(k,target,t,"im")],0)*q(imag)
        elif k==3:
            for target,offset in (("16",0),("128",48)):
                data=momentum.get((k,ext,branch,target))
                if data is None:continue
                values=data["projected_momentum_values_rational_pairs"][copy]
                for t,(real,imag) in enumerate(values):
                    row=160+2*(offset+t)
                    for i,dual in enumerate(duals):
                        pulled[i][column]+=dual.get(row,0)*q(real)+dual.get(row+1,0)*q(imag)
        elif k==4:
            data=momentum[(k,ext,branch,"16")]
            values=data["projected_momentum_values_rational_pairs"][copy]
            for r in range(10):
                pair=q(values[r][0])-q(values[r+36][0])
                for i,dual in enumerate(duals):
                    pulled[i][column]+=dual.get(392+r,0)*pair
    kernel=[]
    for vector in rel["p0_kernel_vectors"]:
        kernel.append({index:q(value) for index,value in vector})
    kernel_response=[[sum(row[col]*value for col,value in vector.items())
                      for vector in kernel] for row in pulled]
    responses=[]
    for relation in rel["fifty_joint_relations"]:
        coefficients={index:q(value) for index,value in relation if index>=249}
        responses.append([sum(row[index-249]*value for index,value in coefficients.items())
                          for row in kernel_response])
    dual_rows=[[response[i] for response in responses] for i in range(2)]
    saved=scalar["scalar_j2_responses_on_50_relation_basis"]
    scalar_rows=[[q(v) for v in saved[i]] for i in (0,2)]
    assert all(len(row)==50 for row in dual_rows+scalar_rows)
    fixed=[entry["relation_index"] for entry in scalar["independent_j2_witnesses"]]
    assert fixed==[3,4]
    # The saved fixed residual already includes the displayed correction,
    # annihilated by each exact dual.
    for i,dual in enumerate(dual_rows):
        for j,index in enumerate(fixed):
            assert dual[index]==q(gate["duals"][i]["defect_pairings"][j])
    dual_rank=rank(dual_rows)
    combined_rank=rank(dual_rows+scalar_rows)
    result={"schema":"theta10_whole50_j4_dual_pullback_v1","passed":True,
            "leading_source_channels":650,"p0_kernel":53,"j0123_liftable_basis":50,
            "dual_rank_on_50":dual_rank,"dual_plus_j2_scalar_rank":combined_rank,
            "remaining_j2_rank_after_two_duals":combined_rank-dual_rank,
            "dual_responses_on_50":[[pq(x) for x in row] for row in dual_rows],
            "scalar_j2_responses_on_50":[[pq(x) for x in row] for row in scalar_rows],
            "fixed_witness_relation_indices":fixed,
            "bindings":{str(path):sha(path) for path in paths},
            "boundary":"Only two exact ten-pair j4 cokernel functionals pulled back to the complete 50D lower-liftable leading space. Passing them is necessary, not sufficient for full j4 or the first lift; other scalar target grades and physical quotient remain open."}
    out=DIR/"theta10_whole50_j4_dual_pullback.json"
    out.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(out,sha(out),dual_rank,combined_rank,combined_rank-dual_rank)


if __name__=="__main__":main()
