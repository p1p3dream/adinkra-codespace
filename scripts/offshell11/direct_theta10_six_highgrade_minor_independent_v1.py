#!/usr/bin/env python3
"""Independent six-row j9 response and Hodge-sign audit."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as selected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta10_six_highgrade_minor_independent_v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()
def read(name):return json.loads((BASE/name).read_text())
def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)


def determinant(matrix):
    rows=[row.copy() for row in matrix]
    value=Fraction(1)
    for j in range(len(rows)):
        pivot=next(i for i in range(j,len(rows)) if rows[i][j])
        if pivot!=j:
            rows[j],rows[pivot]=rows[pivot],rows[j]
            value=-value
        diag=rows[j][j]
        value*=diag
        for i in range(j+1,len(rows)):
            factor=rows[i][j]/diag
            for k in range(j+1,len(rows)):
                rows[i][k]-=factor*rows[j][k]
            rows[i][j]=0
    return value


def main():
    assert not OUT.exists()
    source=read("theta10_six_highgrade_momentum_v1.json")
    minor=read("theta10_six_highgrade_minor_v1.json")
    assert source["passed"] and minor["passed"]
    assert digest(BASE/"theta10_six_highgrade_momentum_v1.json")=="448b60c3261a28a1de3d8c6b40ed6cbbb345bcd76b9dff5e85a147b6d52ebbe5"
    assert digest(BASE/"theta10_six_highgrade_minor_v1.json")=="dfd43745da62082a833abf8ae947ff6deecd139ec479f49cb344cf63d2c960d5"
    for relative,expected in source["bindings"].items():
        assert digest(ROOT/relative)==expected
    relation=read("theta10_j0123_lift_relation_basis.json")
    labels=[tuple(item) for item in relation["source_labels"]]
    weights={}
    for free in range(44,50):
        row=defaultdict(Fraction)
        for index,outer in relation["fifty_joint_relations"][free]:
            if index<249:
                continue
            for source_index,inner in relation["p0_kernel_vectors"][index-249]:
                row[labels[source_index]]+=q(outer)*q(inner)
        weights[free]={key:value for key,value in row.items() if value and key[0]==9}
        archived=[entry for entry in source["source_highgrade_weights"][str(free)]
                  if entry[0][0]==9]
        expected=[[list(key),[value.numerator,value.denominator]]
                  for key,value in sorted(weights[free].items())]
        assert archived==expected
    spinor,inverse=old.source_maps()
    targets=[]
    for typ,copies in (("16",4),("128",2)):
        pivots=read(f"theta11_pair_j2_{typ}.json")["exterior_pivot_rows"]
        for copy in range(copies):
            for pivot in pivots:
                radical=tuple(pivot["active"]);active=tuple(pivot["radical"])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                targets.append({"target_type":typ,"w_covectors":((copy,1),),
                                "physical_mask":mask,"physical_phase":phase,
                                "radical":radical,"active":active})
    assert len(targets)==60
    chosen=[0,1,2,7,8,9]
    selected_targets=[targets[i] for i in chosen]
    _,action=batch.probe.actions()
    pre=read("theta12_lift_preflight.json")
    paction={rho:(beta,sign) for beta,rho,sign in pre["momentum_active_spinor_entries"]}
    responses={free:[Fraction(0)]*6 for free in range(44,50)}
    query_cells={}
    for typ,branch in (("84","84n"),("126","126"),("36","36")):
        query=selected.query(selected_targets,typ,branch,"momentum",9,
                             action,spinor,inverse,paction)
        query_cells[f"{typ}/{branch}"]=sum(len(rows) for by in query.values() for rows in by.values())
        basis=read(f"theta10_source_highest_k9_{typ}.json")["basis"]
        values=old.evaluate(query,typ,basis,6)
        for free,row in weights.items():
            for (degree,item_typ,item_branch,copy),weight in row.items():
                if (item_typ,item_branch)!=(typ,branch):
                    continue
                for i,pair in enumerate(values[copy]):
                    responses[free][i]+=weight*pair[0]
                    assert pair[1]==0
    matrix=[[responses[free][i] for free in range(44,50)] for i in range(6)]
    if matrix!=[[q(value) for value in row] for row in minor["matrix"]]:
        print("ACTUAL",[[str(x) for x in row] for row in matrix])
        print("EXPECTED",[[str(q(x)) for x in row] for row in minor["matrix"]])
        raise AssertionError("j9 minor mismatch")
    value=determinant(matrix)
    assert value==q(minor["determinant"])==Fraction(-1328734486108494102528000,49)
    for free in range(44,50):
        archived={i:q(real) for i,real,imag in source["responses"]["9"]["nonzero_by_free"][str(free)]
                  if q(real)}
        assert all(not q(imag) for i,real,imag in source["responses"]["9"]["nonzero_by_free"][str(free)])
        for row,target_index in enumerate(chosen):
            assert responses[free][row]==archived.get(target_index,Fraction(0))
    # External Hodge pair and metric are applied in the original 84n adapter.
    form=(0,1,2)
    paired,metric=batch.image.inverse_form_metric(form)
    adapter=batch.image.vector_transport(form,"84n")
    assert paired!=form and metric and adapter
    report={"schema":"direct-theta10-six-highgrade-minor-independent-v1","passed":True,
            "source_free_labels":list(range(44,50)),"j9_complex_rows":chosen,
            "query_nonempty_cells":query_cells,"exact_matrix":[[str(x) for x in row] for row in matrix],
            "exact_determinant":str(value),"imaginary_cells_zero":True,
            "hodge_pairing_control":{"external_form":list(form),"paired":list(paired),
                                     "metric":str(metric),"transport_support":len(adapter)},
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (BASE/"theta10_six_highgrade_momentum_v1.json",
                             BASE/"theta10_six_highgrade_minor_v1.json",
                             BASE/"theta10_j0123_lift_relation_basis.json",
                             BASE/"theta10_source_highest_k9_84.json",
                             BASE/"theta10_source_highest_k9_126.json",
                             BASE/"theta10_source_highest_k9_36.json",
                             BASE/"theta11_pair_j2_16.json",
                             BASE/"theta11_pair_j2_128.json",batch.W,batch.PHASE)},
            "scope":"Exact six-row invariant j9 momentum minor for the six displayed source-only lines. Nonzero determinant excludes their nonzero combinations only with the displayed zero correction, not all theta12 corrections or full physical lift."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
