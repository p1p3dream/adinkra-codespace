#!/usr/bin/env python3
"""Exact invariant j9/j10 momentum responses for six selected source lines."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as action
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

def read(name):
    path=BASE/name
    data=json.loads(path.read_text())
    assert data['passed'],name
    return data

def frac(v):return Fraction(*v) if isinstance(v,list) else Fraction(v)
def pair(v):return [v.numerator,v.denominator]
def digest(path):return sha256(path.read_bytes()).hexdigest()

def source_weights(relation, free):
    weights=defaultdict(Fraction)
    for index,outer in relation['fifty_joint_relations'][free]:
        if index<249:continue
        for source_index,inner in relation['p0_kernel_vectors'][index-249]:
            weights[tuple(relation['source_labels'][source_index])]+=frac(outer)*frac(inner)
    return {label:value for label,value in weights.items() if value}

def targets(j,spinor):
    rows=[]
    for typ,count in (('16',4),('128',2)):
        entry=read(f'theta11_pair_j{11-j}_{typ}.json')
        for copy in range(count):
            for pivot in entry['exterior_pivot_rows']:
                radical=tuple(pivot['active']);active=tuple(pivot['radical'])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                rows.append({'target_type':typ,'w_covectors':((copy,1),),
                             'physical_mask':mask,'physical_phase':phase,
                             'radical':list(radical),'active':list(active),
                             'exterior_copy':pivot['copy'],'w_copy':copy})
    return rows

def main():
    relation=read('theta10_j0123_lift_relation_basis.json')
    pre=read('theta12_lift_preflight.json')
    weights={free:source_weights(relation,free) for free in range(44,50)}
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign in pre['momentum_active_spinor_entries']}
    report={}
    for j in (9,10):
        target=targets(j,spinor)
        response={free:[[Fraction(0),Fraction(0)] for _ in target] for free in weights}
        branches=sorted({(typ,branch) for ws in weights.values()
                         for degree,typ,branch,copy in ws if degree==j})
        branch_details={}
        for typ,branch in branches:
            rows=action.query(target,typ,branch,'momentum',j,inverse_action,
                              spinor,inverse_spinor,paction)
            highest=read(f'theta10_source_highest_k{j}_{typ}.json')
            basis=highest['basis']
            values=old.evaluate(rows,typ,basis,len(target))
            for free,ws in weights.items():
                for (degree,item_typ,item_branch,copy),coefficient in ws.items():
                    if (degree,item_typ,item_branch)!=(j,typ,branch):continue
                    for target_index,value in enumerate(values[copy]):
                        response[free][target_index][0]+=coefficient*value[0]
                        response[free][target_index][1]+=coefficient*value[1]
            branch_details[f'{typ}/{branch}']={'query_cells':sum(len(r) for r in rows.values()),
                                               'copies':len(basis)}
        report[str(j)]={'targets':len(target),'branches':branch_details,
                        'nonzero_by_free':{str(free):[[i,pair(v[0]),pair(v[1])]
                                                          for i,v in enumerate(response[free])
                                                          if any(v)] for free in weights}}
    out={'schema':'strict330-theta10-six-highgrade-momentum-v1','passed':True,
         'scope':'Exact Spin9-invariant j9/j10 momentum responses of six source-only selected-kernel representatives at fixed chosen null momentum. No full first-lift or physical quotient claim.',
         'source_free_labels':list(weights),'source_highgrade_weights':{
             str(free):[[list(label),pair(value)] for label,value in sorted(ws.items())
                        if label[0]>=9] for free,ws in weights.items()},
         'responses':report,'bindings':{
             str((BASE/name).relative_to(ROOT)):digest(BASE/name)
             for name in ('theta10_j0123_lift_relation_basis.json','theta12_lift_preflight.json')},
         'script_sha256':digest(Path(__file__))}
    path=BASE/'theta10_six_highgrade_momentum_v1.json'
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(path.relative_to(ROOT)),'sha256':digest(path),
                      'nonzero':{j:{f:len(v) for f,v in part['nonzero_by_free'].items()}
                                 for j,part in report.items()}}))

if __name__=='__main__':main()
